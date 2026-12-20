#include "fft32.h"
#include <ap_int.h>

/*
 * Experiment 01: Ultra-Low-Latency DIF Mixed-Radix 4x8 8-Lane Pipeline
 * Architecture: DIF Mixed-Radix 4x8 Static-Wire 8-Lane Pipeline
 *
 * Decomposition (N = 32 = 4 x 8):
 *   n = 8*n1 + n2,  n1 in {0..3}, n2 in {0..7}
 *   k = 4*k2 + k1,  k1 in {0..3}, k2 in {0..7}
 *   X[4*k2 + k1] = sum_{n2=0..7} W_8^{n2*k2} * ( W_32^{n2*k1} * sum_{n1=0..3} x[8*n1+n2] * W_4^{n1*k1} )
 *
 * Key Artix-7 Silicon Optimizations:
 *   1. Exact bit-growth datapath: ap_int<16> -> ap_int<19> -> ap_int<20> -> ap_int<22> (zero overflow).
 *   2. Round-to-nearest half-up: (prod + 8192) >> 14 fused into DSP48E1 C-port (mac_muladd / mac_mulsub / ama_addmuladd).
 *   3. Stage-1 Radix-4 partial sums (A0, A1, B0, B1) computed on-the-fly during INPUT_LOAD (cycles g=2,3).
 *   4. 100% static compile-time wiring in Stage 1 (Radix-4) and Stage 3 (Radix-8): zero dynamic crossbars.
 *   5. Specialize trivial (n2=0) and +-45-deg (n2=4, W_8^1, W_8^3) rotations to minimize DSP48E1 usage.
 */

typedef ap_int<16> data16_t;
typedef ap_int<17> half4_t;
typedef ap_int<19> stage1_t;
typedef ap_int<20> stage2_t;
typedef ap_int<21> stage3a_t;
typedef ap_int<22> data22_t;
typedef ap_int<16> tw_t;
typedef ap_int<38> prod_t;

/* Q1.14 twiddle factors W_32^m = cos(2*pi*m/32) - j*sin(2*pi*m/32) for m = 0..23 */
static const tw_t TW32_RE[24] = {
     16384,  16069,  15137,  13623,  11585,   9102,   6270,   3196,
         0,  -3196,  -6270,  -9102, -11585, -13623, -15137, -16069,
    -16384, -16069, -15137, -13623, -11585,  -9102,  -6270,  -3196
};

static const tw_t TW32_IM[24] = {
         0,  -3196,  -6270,  -9102, -11585, -13623, -15137, -16069,
    -16384, -16069, -15137, -13623, -11585,  -9102,  -6270,  -3196,
         0,   3196,   6270,   9102,  11585,  13623,  15137,  16069
};

static const tw_t COS_PI4_Q14     =  11585; /*  round(16384 / sqrt(2)) */
static const tw_t NEG_COS_PI4_Q14 = -11585; /* -round(16384 / sqrt(2)) */

/* Complex multiply (xr + j*xi) * (wr + j*wi) mapped to 4 DSP48E1 MACCs (0 fabric 34b adders) */
static void cmul_q14_round(
    stage1_t xr, stage1_t xi,
    tw_t wr, tw_t wi,
    stage2_t &yr, stage2_t &yi
) {
#pragma HLS INLINE
    prod_t p_rr  = (prod_t)xr * (prod_t)wr + (prod_t)8192;
    prod_t acc_r = p_rr - (prod_t)xi * (prod_t)wi;
    prod_t p_ri  = (prod_t)xr * (prod_t)wi + (prod_t)8192;
    prod_t acc_i = p_ri + (prod_t)xi * (prod_t)wr;
    yr = (stage2_t)(acc_r >> 14);
    yi = (stage2_t)(acc_i >> 14);
}

/* Rotate by W_8^1 = (1 - j)/sqrt(2): c*(xr+xi) + j*c*(xi-xr) -> 2 DSP48E1 ama_addmuladd */
static void rot_w8_1(
    stage3a_t xr, stage3a_t xi,
    stage3a_t &yr, stage3a_t &yi
) {
#pragma HLS INLINE
    ap_int<22> sum = (ap_int<22>)xr + (ap_int<22>)xi;
    ap_int<22> dif = (ap_int<22>)xi - (ap_int<22>)xr;
    prod_t pr = (prod_t)sum * (prod_t)COS_PI4_Q14 + (prod_t)8192;
    prod_t pi = (prod_t)dif * (prod_t)COS_PI4_Q14 + (prod_t)8192;
    yr = (stage3a_t)(pr >> 14);
    yi = (stage3a_t)(pi >> 14);
}

/* Rotate by W_8^3 = (-1 - j)/sqrt(2): c*(xi-xr) + j*(-c)*(xr+xi) -> 2 DSP48E1 ama_addmuladd */
static void rot_w8_3(
    stage3a_t xr, stage3a_t xi,
    stage3a_t &yr, stage3a_t &yi
) {
#pragma HLS INLINE
    ap_int<22> sum = (ap_int<22>)xr + (ap_int<22>)xi;
    ap_int<22> dif = (ap_int<22>)xi - (ap_int<22>)xr;
    prod_t pr = (prod_t)dif * (prod_t)COS_PI4_Q14 + (prod_t)8192;
    prod_t pi = (prod_t)sum * (prod_t)NEG_COS_PI4_Q14 + (prod_t)8192;
    yr = (stage3a_t)(pr >> 14);
    yi = (stage3a_t)(pi >> 14);
}

void fft32(
    const int32_t input_re[32],
    const int32_t input_im[32],
    int32_t output_re[32],
    int32_t output_im[32]
) {
#pragma HLS ARRAY_PARTITION variable=input_re cyclic factor=8 dim=1
#pragma HLS ARRAY_PARTITION variable=input_im cyclic factor=8 dim=1
#pragma HLS ARRAY_PARTITION variable=output_re cyclic factor=8 dim=1
#pragma HLS ARRAY_PARTITION variable=output_im cyclic factor=8 dim=1

    /* Partial Radix-4 buffers: A0=x0+x2, A1=x0-x2, B0=x1+x3, B1=x1-x3 */
    data16_t x0_re[8], x0_im[8], x1_re[8], x1_im[8];
    half4_t  a0_re[8], a0_im[8], a1_re[8], a1_im[8];
    half4_t  b0_re[8], b0_im[8], b1_re[8], b1_im[8];
#pragma HLS ARRAY_PARTITION variable=x0_re complete
#pragma HLS ARRAY_PARTITION variable=x0_im complete
#pragma HLS ARRAY_PARTITION variable=x1_re complete
#pragma HLS ARRAY_PARTITION variable=x1_im complete
#pragma HLS ARRAY_PARTITION variable=a0_re complete
#pragma HLS ARRAY_PARTITION variable=a0_im complete
#pragma HLS ARRAY_PARTITION variable=a1_re complete
#pragma HLS ARRAY_PARTITION variable=a1_im complete
#pragma HLS ARRAY_PARTITION variable=b0_re complete
#pragma HLS ARRAY_PARTITION variable=b0_im complete
#pragma HLS ARRAY_PARTITION variable=b1_re complete
#pragma HLS ARRAY_PARTITION variable=b1_im complete

    data22_t out_re_buf[4][8];
    data22_t out_im_buf[4][8];
#pragma HLS ARRAY_PARTITION variable=out_re_buf complete dim=0
#pragma HLS ARRAY_PARTITION variable=out_im_buf complete dim=0

    /* 1. Load 32 complex 16-bit inputs in 4 cycles & compute Radix-4 first-half sums on-the-fly */
INPUT_LOAD:
    for (unsigned g = 0; g < 4; ++g) {
#pragma HLS PIPELINE II=1
    INPUT_LANE:
        for (unsigned l = 0; l < 8; ++l) {
#pragma HLS UNROLL
            unsigned idx = (g << 3) | l;
            data16_t xr = (data16_t)input_re[idx];
            data16_t xi = (data16_t)input_im[idx];

            data16_t prev_r = ((g & 1u) == 0u) ? x0_re[l] : x1_re[l];
            data16_t prev_i = ((g & 1u) == 0u) ? x0_im[l] : x1_im[l];
            half4_t sum_r = (half4_t)prev_r + (half4_t)xr;
            half4_t dif_r = (half4_t)prev_r - (half4_t)xr;
            half4_t sum_i = (half4_t)prev_i + (half4_t)xi;
            half4_t dif_i = (half4_t)prev_i - (half4_t)xi;

            if (g == 0u) {
                x0_re[l] = xr;
                x0_im[l] = xi;
            } else if (g == 1u) {
                x1_re[l] = xr;
                x1_im[l] = xi;
            } else if (g == 2u) {
                a0_re[l] = sum_r;
                a0_im[l] = sum_i;
                a1_re[l] = dif_r;
                a1_im[l] = dif_i;
            } else {
                b0_re[l] = sum_r;
                b0_im[l] = sum_i;
                b1_re[l] = dif_r;
                b1_im[l] = dif_i;
            }
        }
    }

    /* 2. Pipelined DIF 4x8 core: 4 iterations (k1 = 0..3) at II=1 */
COMPUTE_K1:
    for (unsigned k1 = 0; k1 < 4; ++k1) {
#pragma HLS PIPELINE II=1

        stage1_t y_re[8], y_im[8];
#pragma HLS ARRAY_PARTITION variable=y_re complete
#pragma HLS ARRAY_PARTITION variable=y_im complete

        bool k1_odd = (k1 & 1u) != 0u;
        bool k1_hi  = (k1 & 2u) != 0u;
        bool yi_add = ((k1 == 0u) || (k1 == 3u));

        /* Stage 1 (second half): complete 4-point DFT for current k1 */
    STAGE1_RADIX4:
        for (unsigned n2 = 0; n2 < 8; ++n2) {
#pragma HLS UNROLL
            half4_t ar = k1_odd ? a1_re[n2] : a0_re[n2];
            half4_t ai = k1_odd ? a1_im[n2] : a0_im[n2];
            half4_t br = k1_odd ? b1_re[n2] : b0_re[n2];
            half4_t bi = k1_odd ? b1_im[n2] : b0_im[n2];

            half4_t t_re_s1 = k1_odd ? bi : br;
            half4_t t_im_s1 = k1_odd ? br : bi;

            y_re[n2] = k1_hi  ? (stage1_t)((stage1_t)ar - (stage1_t)t_re_s1)
                              : (stage1_t)((stage1_t)ar + (stage1_t)t_re_s1);
            y_im[n2] = yi_add ? (stage1_t)((stage1_t)ai + (stage1_t)t_im_s1)
                              : (stage1_t)((stage1_t)ai - (stage1_t)t_im_s1);
        }

        /* Stage 2: Inter-stage twiddle multiply W_32^(n2 * k1) */
        stage2_t t_re[8], t_im[8];
#pragma HLS ARRAY_PARTITION variable=t_re complete
#pragma HLS ARRAY_PARTITION variable=t_im complete

        /* n2 = 0: W_32^0 = 1 (0 DSPs) */
        t_re[0] = (stage2_t)y_re[0];
        t_im[0] = (stage2_t)y_im[0];

        /* n2 = 1, 2, 3, 5, 6, 7: general complex multiply (4 DSPs each = 24 DSPs) */
        cmul_q14_round(y_re[1], y_im[1], TW32_RE[1u * k1], TW32_IM[1u * k1], t_re[1], t_im[1]);
        cmul_q14_round(y_re[2], y_im[2], TW32_RE[2u * k1], TW32_IM[2u * k1], t_re[2], t_im[2]);
        cmul_q14_round(y_re[3], y_im[3], TW32_RE[3u * k1], TW32_IM[3u * k1], t_re[3], t_im[3]);
        cmul_q14_round(y_re[5], y_im[5], TW32_RE[5u * k1], TW32_IM[5u * k1], t_re[5], t_im[5]);
        cmul_q14_round(y_re[6], y_im[6], TW32_RE[6u * k1], TW32_IM[6u * k1], t_re[6], t_im[6]);
        cmul_q14_round(y_re[7], y_im[7], TW32_RE[7u * k1], TW32_IM[7u * k1], t_re[7], t_im[7]);

        /* n2 = 4: W_32^(4*k1) in {1, W_8^1, -j, W_8^3} -> only 2 DSPs (ama_addmuladd)! */
        {
            ap_int<20> s4 = (ap_int<20>)y_re[4] + (ap_int<20>)y_im[4];
            ap_int<20> d4 = (ap_int<20>)y_im[4] - (ap_int<20>)y_re[4];
            prod_t ps = (prod_t)s4 * (prod_t)COS_PI4_Q14 + (prod_t)8192;
            prod_t pd = (prod_t)d4 * (prod_t)COS_PI4_Q14 + (prod_t)8192;
            stage2_t cs = (stage2_t)(ps >> 14);
            stage2_t cd = (stage2_t)(pd >> 14);

            if (k1 == 0u) {
                t_re[4] = (stage2_t)y_re[4];
                t_im[4] = (stage2_t)y_im[4];
            } else if (k1 == 1u) {
                t_re[4] = cs;
                t_im[4] = cd;
            } else if (k1 == 2u) {
                t_re[4] = (stage2_t)y_im[4];
                t_im[4] = (stage2_t)(-y_re[4]);
            } else {
                t_re[4] = cd;
                t_im[4] = (stage2_t)(-cs);
            }
        }

        /* Stage 3: 8-point DIF DFT (100% static wiring, only 4 DSPs for W_8^1 and W_8^3) */
        stage3a_t u_re[4], u_im[4], v_re[4], v_im[4];
#pragma HLS ARRAY_PARTITION variable=u_re complete
#pragma HLS ARRAY_PARTITION variable=u_im complete
#pragma HLS ARRAY_PARTITION variable=v_re complete
#pragma HLS ARRAY_PARTITION variable=v_im complete

    STAGE3A_STRIDE4:
        for (unsigned i = 0; i < 4; ++i) {
#pragma HLS UNROLL
            u_re[i] = (stage3a_t)t_re[i] + (stage3a_t)t_re[i + 4];
            u_im[i] = (stage3a_t)t_im[i] + (stage3a_t)t_im[i + 4];
            v_re[i] = (stage3a_t)t_re[i] - (stage3a_t)t_re[i + 4];
            v_im[i] = (stage3a_t)t_im[i] - (stage3a_t)t_im[i + 4];
        }

        stage3a_t vp_re[4], vp_im[4];
#pragma HLS ARRAY_PARTITION variable=vp_re complete
#pragma HLS ARRAY_PARTITION variable=vp_im complete

        vp_re[0] = v_re[0];
        vp_im[0] = v_im[0];
        rot_w8_1(v_re[1], v_im[1], vp_re[1], vp_im[1]);
        vp_re[2] = v_im[2];
        vp_im[2] = (stage3a_t)(-v_re[2]);
        rot_w8_3(v_re[3], v_im[3], vp_re[3], vp_im[3]);

        /* Substage 3b: stride-2 butterflies */
        data22_t p_re[4], p_im[4], q_re[4], q_im[4];
#pragma HLS ARRAY_PARTITION variable=p_re complete
#pragma HLS ARRAY_PARTITION variable=p_im complete
#pragma HLS ARRAY_PARTITION variable=q_re complete
#pragma HLS ARRAY_PARTITION variable=q_im complete

        p_re[0] = (data22_t)u_re[0] + (data22_t)u_re[2];
        p_im[0] = (data22_t)u_im[0] + (data22_t)u_im[2];
        p_re[1] = (data22_t)u_re[1] + (data22_t)u_re[3];
        p_im[1] = (data22_t)u_im[1] + (data22_t)u_im[3];
        p_re[2] = (data22_t)u_re[0] - (data22_t)u_re[2];
        p_im[2] = (data22_t)u_im[0] - (data22_t)u_im[2];
        p_re[3] = (data22_t)u_im[1] - (data22_t)u_im[3];
        p_im[3] = (data22_t)u_re[3] - (data22_t)u_re[1];

        q_re[0] = (data22_t)vp_re[0] + (data22_t)vp_re[2];
        q_im[0] = (data22_t)vp_im[0] + (data22_t)vp_im[2];
        q_re[1] = (data22_t)vp_re[1] + (data22_t)vp_re[3];
        q_im[1] = (data22_t)vp_im[1] + (data22_t)vp_im[3];
        q_re[2] = (data22_t)vp_re[0] - (data22_t)vp_re[2];
        q_im[2] = (data22_t)vp_im[0] - (data22_t)vp_im[2];
        q_re[3] = (data22_t)vp_im[1] - (data22_t)vp_im[3];
        q_im[3] = (data22_t)vp_re[3] - (data22_t)vp_re[1];

        /* Substage 3c: stride-1 butterflies -> natural k2 order */
        out_re_buf[k1][0] = p_re[0] + p_re[1];
        out_im_buf[k1][0] = p_im[0] + p_im[1];
        out_re_buf[k1][4] = p_re[0] - p_re[1];
        out_im_buf[k1][4] = p_im[0] - p_im[1];

        out_re_buf[k1][2] = p_re[2] + p_re[3];
        out_im_buf[k1][2] = p_im[2] + p_im[3];
        out_re_buf[k1][6] = p_re[2] - p_re[3];
        out_im_buf[k1][6] = p_im[2] - p_im[3];

        out_re_buf[k1][1] = q_re[0] + q_re[1];
        out_im_buf[k1][1] = q_im[0] + q_im[1];
        out_re_buf[k1][5] = q_re[0] - q_re[1];
        out_im_buf[k1][5] = q_im[0] - q_im[1];

        out_re_buf[k1][3] = q_re[2] + q_re[3];
        out_im_buf[k1][3] = q_im[2] + q_im[3];
        out_re_buf[k1][7] = q_re[2] - q_re[3];
        out_im_buf[k1][7] = q_im[2] - q_im[3];
    }

    /* 3. Store 32 complex outputs in natural frequency order k = 4*k2 + k1 (4 cycles, 8 lanes/cycle) */
OUTPUT_STORE:
    for (unsigned g = 0; g < 4; ++g) {
#pragma HLS PIPELINE II=1
    OUTPUT_LANE:
        for (unsigned l = 0; l < 8; ++l) {
#pragma HLS UNROLL
            unsigned k = (g << 3) | l;
            unsigned k1 = l & 3u;
            unsigned k2 = (g << 1) | (l >> 2);
            output_re[k] = (int32_t)out_re_buf[k1][k2];
            output_im[k] = (int32_t)out_im_buf[k1][k2];
        }
    }
}
