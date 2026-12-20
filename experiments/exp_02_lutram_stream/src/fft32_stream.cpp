#include "fft32_stream.h"

namespace {

// Bit-packed complex types so Vitis HLS keeps each bank as a SINGLE LUTRAM PIPO
// instead of splitting _re and _im into 2x as many PIPO controllers.
typedef ap_uint<32> pack16_t; // [15:0]=re (16s), [31:16]=im (16s)
typedef ap_uint<40> pack20_t; // [19:0]=re (20s), [39:20]=im (20s)
typedef ap_uint<44> pack22_t; // [21:0]=re (22s), [43:22]=im (22s)

static inline pack16_t pack_c16(ap_int<16> re, ap_int<16> im) {
#pragma HLS INLINE
    pack16_t p;
    p.range(15, 0)  = re.range(15, 0);
    p.range(31, 16) = im.range(15, 0);
    return p;
}
static inline ap_int<16> unpack_c16_re(pack16_t p) {
#pragma HLS INLINE
    ap_int<16> v;
    v.range(15, 0) = p.range(15, 0);
    return v;
}
static inline ap_int<16> unpack_c16_im(pack16_t p) {
#pragma HLS INLINE
    ap_int<16> v;
    v.range(15, 0) = p.range(31, 16);
    return v;
}

static inline pack20_t pack_c20(ap_int<20> re, ap_int<20> im) {
#pragma HLS INLINE
    pack20_t p;
    p.range(19, 0)  = re.range(19, 0);
    p.range(39, 20) = im.range(19, 0);
    return p;
}
static inline ap_int<20> unpack_c20_re(pack20_t p) {
#pragma HLS INLINE
    ap_int<20> v;
    v.range(19, 0) = p.range(19, 0);
    return v;
}
static inline ap_int<20> unpack_c20_im(pack20_t p) {
#pragma HLS INLINE
    ap_int<20> v;
    v.range(19, 0) = p.range(39, 20);
    return v;
}

static inline pack22_t pack_c22(ap_int<22> re, ap_int<22> im) {
#pragma HLS INLINE
    pack22_t p;
    p.range(21, 0)  = re.range(21, 0);
    p.range(43, 22) = im.range(21, 0);
    return p;
}
static inline ap_int<22> unpack_c22_re(pack22_t p) {
#pragma HLS INLINE
    ap_int<22> v;
    v.range(21, 0) = p.range(21, 0);
    return v;
}
static inline ap_int<22> unpack_c22_im(pack22_t p) {
#pragma HLS INLINE
    ap_int<22> v;
    v.range(21, 0) = p.range(43, 22);
    return v;
}

// 32-entry Q1.15 Gauss twiddle ROM indexed directly by step = (n0 << 2) | k1 (m = n0 * k1).
// Each 32x17 ROM maps to just 17 LUT6s in Artix-7 (zero sparsemux).
// W_32^m = cos(-2*pi*m/32) + j*sin(-2*pi*m/32), scaled by 32768.
static const ap_int<17> TW_C[32] = {
    32768,  32768,  32768,  32768, // n0=0: m=0,0,0,0
    32768,  32138,  30274,  27246, // n0=1: m=0,1,2,3
    32768,  30274,  23170,  12540, // n0=2: m=0,2,4,6
    32768,  27246,  12540,  -6393, // n0=3: m=0,3,6,9
    32768,  23170,      0, -23170, // n0=4: m=0,4,8,12
    32768,  18205, -12540, -32138, // n0=5: m=0,5,10,15
    32768,  12540, -23170, -30274, // n0=6: m=0,6,12,18
    32768,   6393, -30274, -18205  // n0=7: m=0,7,14,21
};

static const ap_int<17> TW_CPD[32] = {
    32768,  32768,  32768,  32768, // n0=0
    32768,  25745,  17734,   9041, // n0=1
    32768,  17734,      0, -17734, // n0=2
    32768,   9041, -17734, -38531, // n0=3
    32768,      0, -32768, -46340, // n0=4
    32768,  -9041, -42814, -38531, // n0=5
    32768, -17734, -46340, -17734, // n0=6
    32768, -25745, -42814,   9041  // n0=7
};

static const ap_int<17> TW_DMC[32] = {
   -32768, -32768, -32768, -32768, // n0=0
   -32768, -38531, -42814, -45451, // n0=1
   -32768, -42814, -46340, -42814, // n0=2
   -32768, -45451, -42814, -25745, // n0=3
   -32768, -46340, -32768,      0, // n0=4
   -32768, -45451, -17734,  25745, // n0=5
   -32768, -42814,      0,  42814, // n0=6
   -32768, -38531,  17734,  45451  // n0=7
};

// Constant rotation by cos(pi/4) = 23170 / 32768 (Q1.15) -> 1 DSP48E1
static inline ap_int<21> mul_cos45_q15(ap_int<22> x) {
#pragma HLS INLINE
    const ap_int<16> C45 = 23170;
    ap_int<38> prod = x * C45 + (ap_int<38>)16384;
    return (ap_int<21>)(prod >> 15);
}

// Stage 1: Load 32 natural-order samples (32 cycles, II=1) into 4x8 packed LUTRAM PIPO
static void Load_Natural(
    hls::stream<cpx16_t> &in_stream,
    pack16_t in_buf[4][8]
) {
LOAD_LOOP:
    for (int n = 0; n < 32; ++n) {
#pragma HLS PIPELINE II=1
        cpx16_t s = in_stream.read();
        ap_uint<2> bank = (ap_uint<2>)(n >> 3);
        ap_uint<3> addr = (ap_uint<3>)(n & 7);
        in_buf[bank][addr] = pack_c16(s.re, s.im);
    }
}

// Stage 2: Pass 1 - 1 DFT-4 every 4 cycles + 1 shared Gauss complex multiplier (3 DSP48E1)
// Runs 32 iterations (II=1) -> exact 32-cycle throughput, 1 write/cycle into 2x16 mid_buf!
static void Pass1_DFT4(
    const pack16_t in_buf[4][8],
    pack20_t mid_buf[2][16]
) {
    ap_int<19> y_re[4], y_im[4];
#pragma HLS ARRAY_PARTITION variable=y_re complete
#pragma HLS ARRAY_PARTITION variable=y_im complete

PASS1_LOOP:
    for (int step = 0; step < 32; ++step) {
#pragma HLS PIPELINE II=1
        ap_uint<3> n0 = (ap_uint<3>)(step >> 2);
        ap_uint<2> k1 = (ap_uint<2>)(step & 3);

        if (k1 == 0) {
            pack16_t p0 = in_buf[0][n0];
            pack16_t p1 = in_buf[1][n0];
            pack16_t p2 = in_buf[2][n0];
            pack16_t p3 = in_buf[3][n0];

            ap_int<16> a0_r = unpack_c16_re(p0), a0_i = unpack_c16_im(p0);
            ap_int<16> a1_r = unpack_c16_re(p1), a1_i = unpack_c16_im(p1);
            ap_int<16> a2_r = unpack_c16_re(p2), a2_i = unpack_c16_im(p2);
            ap_int<16> a3_r = unpack_c16_re(p3), a3_i = unpack_c16_im(p3);

            ap_int<18> t0_r = (ap_int<18>)a0_r + (ap_int<18>)a2_r;
            ap_int<18> t0_i = (ap_int<18>)a0_i + (ap_int<18>)a2_i;
            ap_int<18> t1_r = (ap_int<18>)a0_r - (ap_int<18>)a2_r;
            ap_int<18> t1_i = (ap_int<18>)a0_i - (ap_int<18>)a2_i;
            ap_int<18> t2_r = (ap_int<18>)a1_r + (ap_int<18>)a3_r;
            ap_int<18> t2_i = (ap_int<18>)a1_i + (ap_int<18>)a3_i;
            ap_int<18> t3_r = (ap_int<18>)a1_r - (ap_int<18>)a3_r;
            ap_int<18> t3_i = (ap_int<18>)a1_i - (ap_int<18>)a3_i;

            y_re[0] = t0_r + t2_r; y_im[0] = t0_i + t2_i;
            y_re[1] = t1_r + t3_i; y_im[1] = t1_i - t3_r;
            y_re[2] = t0_r - t2_r; y_im[2] = t0_i - t2_i;
            y_re[3] = t1_r - t3_i; y_im[3] = t1_i + t3_r;
        }

        ap_int<19> a = y_re[k1];
        ap_int<19> b = y_im[k1];
        ap_int<17> c   = TW_C[step];
        ap_int<17> cpd = TW_CPD[step];
        ap_int<17> dmc = TW_DMC[step];

        ap_int<20> a_plus_b = (ap_int<20>)a + (ap_int<20>)b;
        ap_int<37> m1 = a_plus_b * c;
        ap_int<37> m2 = (ap_int<20>)b * cpd;
        ap_int<37> m3 = (ap_int<20>)a * dmc;

        ap_int<20> zr = (ap_int<20>)((m1 - m2 + (ap_int<38>)16384) >> 15);
        ap_int<20> zi = (ap_int<20>)((m1 + m3 + (ap_int<38>)16384) >> 15);

        // Bank = n0[2] (0 for n0=0..3, 1 for n0=4..7), addr = (k1 << 2) | n0[1:0]
        ap_uint<1> bank = (ap_uint<1>)(n0 >> 2);
        ap_uint<4> addr = ((ap_uint<4>)k1 << 2) | (ap_uint<4>)(n0 & 3);
        mid_buf[bank][addr] = pack_c20(zr, zi);
    }
}

// Stage 3: Pass 2 - 4x DIF DFT-8 in 32 cycles (8 cycles per k1, II=1), ONLY 2 DSP48E1!
// sub = 0..3: Stage-1 butterfly (z[sub] +- z[sub+4]) + W8 twiddle (2 shared cos45 DSPs)
// sub = 4..7: 1 radix-2 butterfly/cycle producing (X[k0_lo], X[k0_lo+4]) -> out_buf[0..1]
static void Pass2_DFT8(
    const pack20_t mid_buf[2][16],
    pack22_t out_buf[2][16]
) {
    ap_int<21> u_re[4], u_im[4];
    ap_int<21> v_re[4], v_im[4];
#pragma HLS ARRAY_PARTITION variable=u_re complete
#pragma HLS ARRAY_PARTITION variable=u_im complete
#pragma HLS ARRAY_PARTITION variable=v_re complete
#pragma HLS ARRAY_PARTITION variable=v_im complete

PASS2_LOOP:
    for (int step = 0; step < 32; ++step) {
#pragma HLS PIPELINE II=1
        ap_uint<2> k1  = (ap_uint<2>)(step >> 3);
        ap_uint<3> sub = (ap_uint<3>)(step & 7);

        if (sub < 4) {
            ap_uint<2> idx = (ap_uint<2>)(sub & 3);
            ap_uint<4> raddr = ((ap_uint<4>)k1 << 2) | (ap_uint<4>)idx;
            pack20_t pa = mid_buf[0][raddr];
            pack20_t pb = mid_buf[1][raddr];

            ap_int<21> ar = (ap_int<21>)unpack_c20_re(pa);
            ap_int<21> ai = (ap_int<21>)unpack_c20_im(pa);
            ap_int<21> br = (ap_int<21>)unpack_c20_re(pb);
            ap_int<21> bi = (ap_int<21>)unpack_c20_im(pb);

            u_re[idx] = ar + br;
            u_im[idx] = ai + bi;

            ap_int<21> dr = ar - br;
            ap_int<21> di = ai - bi;

            // Share ONLY 2 DSP48E1 for sub==1 (W8^1) and sub==3 (W8^3)
            ap_int<22> sum_d = (ap_int<22>)dr + (ap_int<22>)di;
            ap_int<22> dif_d = (ap_int<22>)di - (ap_int<22>)dr;
            ap_int<22> neg_s = -sum_d;
            ap_int<22> m_in0 = (idx == 1) ? sum_d : dif_d;
            ap_int<22> m_in1 = (idx == 1) ? dif_d : neg_s;
            ap_int<21> m_out0 = mul_cos45_q15(m_in0);
            ap_int<21> m_out1 = mul_cos45_q15(m_in1);

            ap_int<21> vr, vi;
            if (idx == 0) {
                vr = dr; vi = di;
            } else if (idx == 2) {
                vr = di; vi = -dr;
            } else {
                vr = m_out0; vi = m_out1;
            }
            v_re[idx] = vr;
            v_im[idx] = vi;
        } else {
            // sub = 4: u0+u2 +- (u1+u3) -> k0=0,4
            // sub = 5: u0-u2 -+ j(u1-u3) -> k0=2,6
            // sub = 6: v0+v2 +- (v1+v3) -> k0=1,5
            // sub = 7: v0-v2 -+ j(v1-v3) -> k0=3,7
            bool use_v   = (sub >= 6);
            bool is_diff = ((sub & 1) == 1);

            ap_int<21> p0_r = use_v ? v_re[0] : u_re[0];
            ap_int<21> p0_i = use_v ? v_im[0] : u_im[0];
            ap_int<21> p1_r = use_v ? v_re[1] : u_re[1];
            ap_int<21> p1_i = use_v ? v_im[1] : u_im[1];
            ap_int<21> p2_r = use_v ? v_re[2] : u_re[2];
            ap_int<21> p2_i = use_v ? v_im[2] : u_im[2];
            ap_int<21> p3_r = use_v ? v_re[3] : u_re[3];
            ap_int<21> p3_i = use_v ? v_im[3] : u_im[3];

            ap_int<22> q0_r = is_diff ? ((ap_int<22>)p0_r - (ap_int<22>)p2_r)
                                      : ((ap_int<22>)p0_r + (ap_int<22>)p2_r);
            ap_int<22> q0_i = is_diff ? ((ap_int<22>)p0_i - (ap_int<22>)p2_i)
                                      : ((ap_int<22>)p0_i + (ap_int<22>)p2_i);
            ap_int<22> q1_r = is_diff ? ((ap_int<22>)p1_r - (ap_int<22>)p3_r)
                                      : ((ap_int<22>)p1_r + (ap_int<22>)p3_r);
            ap_int<22> q1_i = is_diff ? ((ap_int<22>)p1_i - (ap_int<22>)p3_i)
                                      : ((ap_int<22>)p1_i + (ap_int<22>)p3_i);

            // If is_diff, multiply q1 by (-j): q1*(-j) = (q1_i, -q1_r)
            ap_int<22> r1_r = is_diff ? q1_i : q1_r;
            ap_int<22> r1_i = is_diff ? (ap_int<22>)(-q1_r) : q1_i;

            ap_int<22> xlo_r = q0_r + r1_r;
            ap_int<22> xlo_i = q0_i + r1_i;
            ap_int<22> xhi_r = q0_r - r1_r;
            ap_int<22> xhi_i = q0_i - r1_i;

            // k0_lo = bit-reverse of (sub & 3): 0->0, 1->2, 2->1, 3->3
            ap_uint<2> k0_lo = (((ap_uint<2>)(sub & 1)) << 1) | ((ap_uint<2>)((sub >> 1) & 1));
            ap_uint<4> waddr = ((ap_uint<4>)k0_lo << 2) | (ap_uint<4>)k1;
            out_buf[0][waddr] = pack_c22(xlo_r, xlo_i);
            out_buf[1][waddr] = pack_c22(xhi_r, xhi_i);
        }
    }
}

// Stage 4: Unload 32 natural-order frequency outputs (32 cycles, II=1)
static void Unload_Natural(
    const pack22_t out_buf[2][16],
    hls::stream<cpx22_t> &out_stream
) {
UNLOAD_LOOP:
    for (int k = 0; k < 32; ++k) {
#pragma HLS PIPELINE II=1
        ap_uint<1> bank = (ap_uint<1>)(k >> 4);
        ap_uint<4> addr = (ap_uint<4>)(k & 15);
        pack22_t p = out_buf[bank][addr];
        cpx22_t y;
        y.re = unpack_c22_re(p);
        y.im = unpack_c22_im(p);
        out_stream.write(y);
    }
}

} // namespace

void fft32_stream(
    hls::stream<cpx16_t> &in_stream,
    hls::stream<cpx22_t> &out_stream
) {
#pragma HLS INTERFACE axis port=in_stream
#pragma HLS INTERFACE axis port=out_stream
#pragma HLS INTERFACE ap_ctrl_hs port=return
#pragma HLS DATAFLOW

    pack16_t in_buf[4][8];
#pragma HLS ARRAY_PARTITION variable=in_buf complete dim=1
#pragma HLS BIND_STORAGE variable=in_buf type=RAM_S2P impl=lutram

    pack20_t mid_buf[2][16];
#pragma HLS ARRAY_PARTITION variable=mid_buf complete dim=1
#pragma HLS BIND_STORAGE variable=mid_buf type=RAM_S2P impl=lutram

    pack22_t out_buf[2][16];
#pragma HLS ARRAY_PARTITION variable=out_buf complete dim=1
#pragma HLS BIND_STORAGE variable=out_buf type=RAM_S2P impl=lutram

    Load_Natural(in_stream, in_buf);
    Pass1_DFT4(in_buf, mid_buf);
    Pass2_DFT8(mid_buf, out_buf);
    Unload_Natural(out_buf, out_stream);
}
