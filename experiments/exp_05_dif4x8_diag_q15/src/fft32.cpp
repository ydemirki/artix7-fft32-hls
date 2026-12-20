#include "fft32.h"
#include <ap_int.h>

/*
 * Experiment 05: Ultra-Low-Latency DIF 4x8 Single-Loop Diagonal-Writeback FFT
 * Architecture: DIF Mixed-Radix 4x8 Single Fused II=1 Loop + Diagonal Writeback
 *               + Q1.15 4-Mult DSP48E1 MACC Cascade (30 DSP, 0 fabric post-adders)
 *
 * Decomposition (N = 32 = 4 x 8):
 *   n = 8*n1 + n2,  n1 in {0..3}, n2 in {0..7}
 *   k = 4*k2 + k1,  k1 in {0..3}, k2 in {0..7}
 *   X[4*k2 + k1] = sum_{n2=0..7} W_8^{n2*k2} * ( W_32^{n2*k1} * sum_{n1=0..3} x[8*n1+n2] * W_4^{n1*k1} )
 *
 * Key Artix-7 Silicon Optimizations over exp_01_pease_speed:
 *   1. Q1.15 twiddles (ap_int<17>, exact +-32768) + (prod + 16384) >> 15 round-to-nearest
 *      fused into DSP48E1 C-port (mac_muladd / mac_mulsub / ama_addmuladd): ~96.1 dB SQNR.
 *   2. Exact bit-growth datapath: ap_int<16> -> ap_int<19> -> ap_int<20> -> ap_int<22> (0 overflow).
 *      19s x 17s fits cleanly inside a single DSP48E1 (25s x 18s), 39s accumulator in 48s P-port.
 *   3. Single Fused II=1 Loop (t = 0..10): eliminates the 2 sequential FSM loop barriers
 *      between INPUT_LOAD, COMPUTE_K1, and OUTPUT_STORE.
 *   4. Diagonal Writeback (0 bank conflict, 0 out_buf crossbar sparsemux):
 *      Since k = 4*k2 + k1, each k1 writes only to banks m=k1 (even k2) and m+4 (odd k2).
 *      g=0 writes directly on t=4+m; remaining 3 pairs drain from constant-tap shift registers
 *      q[m][0..5] -> always read q[m][0], q[m][1] with static bank addresses.
 *   5. Per-lane 4-entry constant twiddle tables (2-bit k1 index) instead of 24-entry dynamic ROM.
 */

typedef ap_int<16> data16_t;
typedef ap_int<17> half4_t;
typedef ap_int<19> stage1_t;
typedef ap_int<20> stage2_t;
typedef ap_int<21> stage3a_t;
typedef ap_int<22> data22_t;
typedef ap_int<17> tw_t;
typedef ap_int<39> prod_t;

/*
 * Q1.15 twiddle factors W_32^(n2*k1) = round(32768 * exp(-j*2*pi*n2*k1/32))
 * Split into 4-entry per-lane constant tables for general lanes n2 in {1, 2, 3, 5, 6, 7}.
 */
static const tw_t TW_GEN_RE[6][4] = {
    { 32768,  32138,  30274,  27246 }, /* n2 = 1: m = 0,  1,  2,  3 */
    { 32768,  30274,  23170,  12540 }, /* n2 = 2: m = 0,  2,  4,  6 */
    { 32768,  27246,  12540,  -6393 }, /* n2 = 3: m = 0,  3,  6,  9 */
    { 32768,  18205, -12540, -32138 }, /* n2 = 5: m = 0,  5, 10, 15 */
    { 32768,  12540, -23170, -30274 }, /* n2 = 6: m = 0,  6, 12, 18 */
    { 32768,   6393, -30274, -18205 }  /* n2 = 7: m = 0,  7, 14, 21 */
};

static const tw_t TW_GEN_IM[6][4] = {
    {     0,  -6393, -12540, -18205 }, /* n2 = 1: m = 0,  1,  2,  3 */
    {     0, -12540, -23170, -30274 }, /* n2 = 2: m = 0,  2,  4,  6 */
    {     0, -18205, -30274, -32138 }, /* n2 = 3: m = 0,  3,  6,  9 */
    {     0, -27246, -30274,  -6393 }, /* n2 = 5: m = 0,  5, 10, 15 */
    {     0, -30274, -23170,  12540 }, /* n2 = 6: m = 0,  6, 12, 18 */
    {     0, -32138, -12540,  27246 }  /* n2 = 7: m = 0,  7, 14, 21 */
};

static const int GEN_N2[6] = { 1, 2, 3, 5, 6, 7 };

static const tw_t C45_Q15     =  23170; /*  round(32768 / sqrt(2)) */
static const tw_t NEG_C45_Q15 = -23170; /* -round(32768 / sqrt(2)) */

/* 4-Mult Q1.15 complex multiply mapped to 4 DSP48E1 MACCs (0 fabric post-adders) */
static void cmul_q15_round(
    stage1_t xr, stage1_t xi,
    tw_t wr, tw_t wi,
    stage2_t &yr, stage2_t &yi
) {
#pragma HLS INLINE
    prod_t p_rr  = (prod_t)xr * (prod_t)wr + (prod_t)16384;
    prod_t acc_r = p_rr - (prod_t)xi * (prod_t)wi;
    prod_t p_ri  = (prod_t)xr * (prod_t)wi + (prod_t)16384;
    prod_t acc_i = p_ri + (prod_t)xi * (prod_t)wr;
    yr = (stage2_t)(acc_r >> 15);
    yi = (stage2_t)(acc_i >> 15);
}

/* Rotate by W_8^1 = (1 - j)/sqrt(2): c*(xr+xi) + j*c*(xi-xr) -> 2 DSP48E1 ama_addmuladd */
static void rot_w8_1_q15(
    stage3a_t xr, stage3a_t xi,
    stage3a_t &yr, stage3a_t &yi
) {
#pragma HLS INLINE
    ap_int<22> sum = (ap_int<22>)xr + (ap_int<22>)xi;
    ap_int<22> dif = (ap_int<22>)xi - (ap_int<22>)xr;
    prod_t pr = (prod_t)sum * (prod_t)C45_Q15 + (prod_t)16384;
    prod_t pi = (prod_t)dif * (prod_t)C45_Q15 + (prod_t)16384;
    yr = (stage3a_t)(pr >> 15);
    yi = (stage3a_t)(pi >> 15);
}

/* Rotate by W_8^3 = (-1 - j)/sqrt(2): c*(xi-xr) + j*(-c)*(xr+xi) -> 2 DSP48E1 ama_addmuladd */
static void rot_w8_3_q15(
    stage3a_t xr, stage3a_t xi,
    stage3a_t &yr, stage3a_t &yi
) {
#pragma HLS INLINE
    ap_int<22> sum = (ap_int<22>)xr + (ap_int<22>)xi;
    ap_int<22> dif = (ap_int<22>)xi - (ap_int<22>)xr;
    prod_t pr = (prod_t)dif * (prod_t)C45_Q15 + (prod_t)16384;
    prod_t pi = (prod_t)sum * (prod_t)NEG_C45_Q15 + (prod_t)16384;
    yr = (stage3a_t)(pr >> 15);
    yi = (stage3a_t)(pi >> 15);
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

    /* Diagonal writeback constant-tap shift queues (3 pairs = 6 words per k1) */
    data22_t q_re[4][6];
    data22_t q_im[4][6];
#pragma HLS ARRAY_PARTITION variable=q_re complete dim=0
#pragma HLS ARRAY_PARTITION variable=q_im complete dim=0

    /*
     * Single Fused II=1 Loop (t = 0..10):
     *   t = 0..3 : Load 8 inputs/cycle & compute A0/A1 (t=2), B0/B1 (t=3)
     *   t = 4..7 : Feed-forward DIF 4x8 pipeline for k1 = 0..3
     *              (g=0 written directly to banks k1, k1+4; g=1..3 pushed to q[k1])
     *   t = 5..10: Diagonal drain of q[m] into fixed banks m (even k2) and m+4 (odd k2)
     */
TICK_LOOP:
    for (int t = 0; t < 11; ++t) {
#pragma HLS PIPELINE II=1

        /* 1. Input load & partial Radix-4 sums */
        if (t < 4) {
            unsigned g = (unsigned)t;
        INPUT_LANE:
            for (unsigned l = 0; l < 8; ++l) {
#pragma HLS UNROLL
                unsigned idx = (g << 3) | l;
                data16_t xr = (data16_t)input_re[idx];
                data16_t xi = (data16_t)input_im[idx];

                data16_t pr = (t == 2) ? x0_re[l] : x1_re[l];
                data16_t pi = (t == 2) ? x0_im[l] : x1_im[l];
                half4_t sr = (half4_t)pr + (half4_t)xr;
                half4_t dr = (half4_t)pr - (half4_t)xr;
                half4_t si = (half4_t)pi + (half4_t)xi;
                half4_t di = (half4_t)pi - (half4_t)xi;

                if (t == 0) {
                    x0_re[l] = xr;
                    x0_im[l] = xi;
                } else if (t == 1) {
                    x1_re[l] = xr;
                    x1_im[l] = xi;
                } else if (t == 2) {
                    a0_re[l] = sr;
                    a0_im[l] = si;
                    a1_re[l] = dr;
                    a1_im[l] = di;
                } else {
                    b0_re[l] = sr;
                    b0_im[l] = si;
                    b1_re[l] = dr;
                    b1_im[l] = di;
                }
            }
        }

        /* 2. Feed-forward DIF 4x8 datapath for k1 = t - 4 (active on t = 4..7) */
        bool compute_en = (t >= 4) && (t < 8);
        ap_uint<2> k1 = (ap_uint<2>)(t - 4);

        stage1_t y_re[8], y_im[8];
#pragma HLS ARRAY_PARTITION variable=y_re complete
#pragma HLS ARRAY_PARTITION variable=y_im complete

        bool k1_odd = (k1 & 1u) != 0u;
        bool k1_hi  = (k1 & 2u) != 0u;
        bool yi_add = ((k1 == 0u) || (k1 == 3u));

        /* Stage 1: complete 4-point DFT for current k1 */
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

        /* Stage 2: Inter-stage twiddle multiply W_32^(n2 * k1) in Q1.15 */
        stage2_t t_re[8], t_im[8];
#pragma HLS ARRAY_PARTITION variable=t_re complete
#pragma HLS ARRAY_PARTITION variable=t_im complete

        /* n2 = 0: W_32^0 = 1 (0 DSPs) */
        t_re[0] = (stage2_t)y_re[0];
        t_im[0] = (stage2_t)y_im[0];

        /* n2 = 1, 2, 3, 5, 6, 7: 4-mult Q1.15 DSP48E1 MACC cascade (24 DSPs) */
    STAGE2_TW_GEN:
        for (unsigned j = 0; j < 6; ++j) {
#pragma HLS UNROLL
            unsigned n2 = (unsigned)GEN_N2[j];
            tw_t wr = TW_GEN_RE[j][k1];
            tw_t wi = TW_GEN_IM[j][k1];
            cmul_q15_round(y_re[n2], y_im[n2], wr, wi, t_re[n2], t_im[n2]);
        }

        /* n2 = 4: W_32^(4*k1) in {1, W_8^1, -j, W_8^3} -> 2 DSPs (ama_addmuladd) */
        {
            ap_int<20> s4 = (ap_int<20>)y_re[4] + (ap_int<20>)y_im[4];
            ap_int<20> d4 = (ap_int<20>)y_im[4] - (ap_int<20>)y_re[4];
            prod_t ps = (prod_t)s4 * (prod_t)C45_Q15 + (prod_t)16384;
            prod_t pd = (prod_t)d4 * (prod_t)C45_Q15 + (prod_t)16384;
            stage2_t cs = (stage2_t)(ps >> 15);
            stage2_t cd = (stage2_t)(pd >> 15);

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

        /* Stage 3: 8-point DIF DFT (100% static wiring, 4 DSPs for W_8^1 and W_8^3) */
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
        /* Register Stage-3a subtractions feeding DSP48E1 pre-adders to break CARRY4=10 critical path */
        stage3a_t v1_re = (stage3a_t)t_re[1] - (stage3a_t)t_re[5];
        stage3a_t v1_im = (stage3a_t)t_im[1] - (stage3a_t)t_im[5];
        stage3a_t v3_re = (stage3a_t)t_re[3] - (stage3a_t)t_re[7];
        stage3a_t v3_im = (stage3a_t)t_im[3] - (stage3a_t)t_im[7];
#pragma HLS BIND_OP variable=v1_re op=sub impl=fabric latency=1
#pragma HLS BIND_OP variable=v1_im op=sub impl=fabric latency=1
#pragma HLS BIND_OP variable=v3_re op=sub impl=fabric latency=1
#pragma HLS BIND_OP variable=v3_im op=sub impl=fabric latency=1
        rot_w8_1_q15(v1_re, v1_im, vp_re[1], vp_im[1]);
        vp_re[2] = v_im[2];
        vp_im[2] = (stage3a_t)(-v_re[2]);
        rot_w8_3_q15(v3_re, v3_im, vp_re[3], vp_im[3]);

        /* Substage 3b: stride-2 butterflies */
        data22_t p_re[4], p_im[4], q_bf_re[4], q_bf_im[4];
#pragma HLS ARRAY_PARTITION variable=p_re complete
#pragma HLS ARRAY_PARTITION variable=p_im complete
#pragma HLS ARRAY_PARTITION variable=q_bf_re complete
#pragma HLS ARRAY_PARTITION variable=q_bf_im complete

        p_re[0] = (data22_t)u_re[0] + (data22_t)u_re[2];
        p_im[0] = (data22_t)u_im[0] + (data22_t)u_im[2];
        p_re[1] = (data22_t)u_re[1] + (data22_t)u_re[3];
        p_im[1] = (data22_t)u_im[1] + (data22_t)u_im[3];
        p_re[2] = (data22_t)u_re[0] - (data22_t)u_re[2];
        p_im[2] = (data22_t)u_im[0] - (data22_t)u_im[2];
        p_re[3] = (data22_t)u_im[1] - (data22_t)u_im[3];
        p_im[3] = (data22_t)u_re[3] - (data22_t)u_re[1];

        q_bf_re[0] = (data22_t)vp_re[0] + (data22_t)vp_re[2];
        q_bf_im[0] = (data22_t)vp_im[0] + (data22_t)vp_im[2];
        q_bf_re[1] = (data22_t)vp_re[1] + (data22_t)vp_re[3];
        q_bf_im[1] = (data22_t)vp_im[1] + (data22_t)vp_im[3];
        q_bf_re[2] = (data22_t)vp_re[0] - (data22_t)vp_re[2];
        q_bf_im[2] = (data22_t)vp_im[0] - (data22_t)vp_im[2];
        q_bf_re[3] = (data22_t)vp_im[1] - (data22_t)vp_im[3];
        q_bf_im[3] = (data22_t)vp_re[3] - (data22_t)vp_re[1];

        /* Substage 3c: stride-1 butterflies ordered in (even k2, odd k2) pairs for g = 0..3 */
        data22_t z_re[8], z_im[8];
#pragma HLS ARRAY_PARTITION variable=z_re complete
#pragma HLS ARRAY_PARTITION variable=z_im complete

        /* g = 0: (k2=0, k2=1) */
        z_re[0] = p_re[0] + p_re[1];
        z_im[0] = p_im[0] + p_im[1];
        z_re[1] = q_bf_re[0] + q_bf_re[1];
        z_im[1] = q_bf_im[0] + q_bf_im[1];
        /* g = 1: (k2=2, k2=3) */
        z_re[2] = p_re[2] + p_re[3];
        z_im[2] = p_im[2] + p_im[3];
        z_re[3] = q_bf_re[2] + q_bf_re[3];
        z_im[3] = q_bf_im[2] + q_bf_im[3];
        /* g = 2: (k2=4, k2=5) */
        z_re[4] = p_re[0] - p_re[1];
        z_im[4] = p_im[0] - p_im[1];
        z_re[5] = q_bf_re[0] - q_bf_re[1];
        z_im[5] = q_bf_im[0] - q_bf_im[1];
        /* g = 3: (k2=6, k2=7) */
        z_re[6] = p_re[2] - p_re[3];
        z_im[6] = p_im[2] - p_im[3];
        z_re[7] = q_bf_re[2] - q_bf_re[3];
        z_im[7] = q_bf_im[2] - q_bf_im[3];

        /*
         * 3. Diagonal Writeback (zero bank conflicts, constant-tap shift registers)
         *    For each m = k1 in {0..3}:
         *      - t == 4+m       : write g=0 directly to banks m, m+4; load z[2..7] into q[m][0..5]
         *      - t in [5+m,7+m] : write g=t-(4+m) from q[m][0..1] to banks m, m+4; shift q[m] by 2
         */
    DIAG_WB:
        for (unsigned m = 0; m < 4; ++m) {
#pragma HLS UNROLL
            bool load_m  = compute_en && (k1 == (ap_uint<2>)m);
            bool drain_m = (t >= (5 + (int)m)) && (t < (8 + (int)m));

            if (load_m || drain_m) {
                unsigned g = (unsigned)(t - (4 + (int)m));
                unsigned idx_e = (g << 3) | m;
                unsigned idx_o = (g << 3) | (m + 4u);

                data22_t out_er = load_m ? z_re[0] : q_re[m][0];
                data22_t out_ei = load_m ? z_im[0] : q_im[m][0];
                data22_t out_or = load_m ? z_re[1] : q_re[m][1];
                data22_t out_oi = load_m ? z_im[1] : q_im[m][1];

                output_re[idx_e] = (int32_t)out_er;
                output_im[idx_e] = (int32_t)out_ei;
                output_re[idx_o] = (int32_t)out_or;
                output_im[idx_o] = (int32_t)out_oi;

                if (load_m) {
                Q_LOAD:
                    for (unsigned s = 0; s < 6; ++s) {
#pragma HLS UNROLL
                        q_re[m][s] = z_re[s + 2];
                        q_im[m][s] = z_im[s + 2];
                    }
                } else {
                Q_SHIFT:
                    for (unsigned s = 0; s < 4; ++s) {
#pragma HLS UNROLL
                        q_re[m][s] = q_re[m][s + 2];
                        q_im[m][s] = q_im[m][s + 2];
                    }
                }
            }
        }
    }
}
