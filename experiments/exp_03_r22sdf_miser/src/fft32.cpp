#include "fft32.h"

namespace {

template <int W>
struct cpx_ap_t {
    ap_int<W> re;
    ap_int<W> im;
};

// Bit-reversal for 5-bit index: 0-LUT static wire permutation
static inline ap_uint<5> bitrev5(ap_uint<5> x) {
#pragma HLS INLINE
    ap_uint<5> r;
    r[0] = x[4];
    r[1] = x[3];
    r[2] = x[2];
    r[3] = x[1];
    r[4] = x[0];
    return r;
}

// Q1.15 Twiddle 1 tables for W_32^{n' * (k0 + 2*k1)}
// Indexed by t2 = (k0 << 4) | (k1 << 3) | n', where n' in 0..7.
// Gauss 3-mult constants:
//   W1_R[t2]        = round(cos(-2*pi*m/32) * 32768)
//   W1_I_MINUS_R[t2]= W1_I[t2] - W1_R[t2]
//   W1_R_PLUS_I[t2] = W1_R[t2] + W1_I[t2]
// Exact Q1.15 values for W_32^m (m = 0..31):
// m=0: (32768, 0), m=1: (32138, -6393), m=2: (30274, -12540), m=3: (27246, -18205),
// m=4: (23170, -23170), m=5: (18205, -27246), m=6: (12540, -30274), m=7: (6393, -32138),
// m=8: (0, -32768), m=9: (-6393, -32138), m=10: (-12540, -30274), m=11: (-18205, -27246),
// m=12: (-23170, -23170), m=13: (-27246, -18205), m=14: (-30274, -12540), m=15: (-32138, -6393),
// m=18: (-30274, 12540), m=21: (-18205, 27246)
static const ap_int<17> W1_R[32] = {
    // k0=0, k1=0 -> m = 0,0,0,0,0,0,0,0
    32768, 32768, 32768, 32768, 32768, 32768, 32768, 32768,
    // k0=0, k1=1 -> m = 0,2,4,6,8,10,12,14
    32768, 30274, 23170, 12540,     0, -12540, -23170, -30274,
    // k0=1, k1=0 -> m = 0,1,2,3,4,5,6,7
    32768, 32138, 30274, 27246, 23170,  18205,  12540,   6393,
    // k0=1, k1=1 -> m = 0,3,6,9,12,15,18,21
    32768, 27246, 12540, -6393, -23170, -32138, -30274, -18205
};

static const ap_int<17> W1_I_MINUS_R[32] = {
    // k0=0, k1=0 -> m = 0
    -32768, -32768, -32768, -32768, -32768, -32768, -32768, -32768,
    // k0=0, k1=1 -> m = 0,2,4,6,8,10,12,14
    -32768, -42814, -46340, -42814, -32768, -17734,      0,  17734,
    // k0=1, k1=0 -> m = 0,1,2,3,4,5,6,7
    -32768, -38531, -42814, -45451, -46340, -45451, -42814, -38531,
    // k0=1, k1=1 -> m = 0,3,6,9,12,15,18,21
    -32768, -45451, -42814, -25745,      0,  25745,  42814,  45451
};

static const ap_int<17> W1_R_PLUS_I[32] = {
    // k0=0, k1=0 -> m = 0
    32768, 32768, 32768, 32768, 32768, 32768, 32768, 32768,
    // k0=0, k1=1 -> m = 0,2,4,6,8,10,12,14
    32768, 17734,      0, -17734, -32768, -42814, -46340, -42814,
    // k0=1, k1=0 -> m = 0,1,2,3,4,5,6,7
    32768, 25745,  17734,   9041,      0,  -9041, -17734, -25745,
    // k0=1, k1=1 -> m = 0,3,6,9,12,15,18,21
    32768,  9041, -17734, -38531, -46340, -38531, -17734,   9041
};

} // namespace

void fft32(
    hls::stream<cpx16_t> &in_stream,
    hls::stream<cpx32_t> &out_stream
) {
#pragma HLS INTERFACE axis port=in_stream
#pragma HLS INTERFACE axis port=out_stream
#pragma HLS INTERFACE ap_ctrl_hs port=return

    // Delay line storage for Stages 0 and 1: compact RAM_S2P LUTRAM (0 sparsemux)
    ap_uint<34> buf0[16];
#pragma HLS BIND_STORAGE variable=buf0 type=ram_s2p impl=lutram

    ap_uint<38> buf1[8];
#pragma HLS BIND_STORAGE variable=buf1 type=ram_s2p impl=lutram

    // Shift registers for Stages 2, 3, 4 (fixed taps -> pure FF shift registers, 0 muxes)
    cpx_ap_t<20> d2_0, d2_1, d2_2, d2_3;
    cpx_ap_t<21> d3_0, d3_1;
    cpx_ap_t<22> d4_0;

    // Output bit-reversal reorder buffer: 32 x 44b RAM_S2P LUTRAM (prevent auto-partition into FFs + sparsemux)
    ap_uint<44> reord[32];
#pragma HLS ARRAY_PARTITION variable=reord off
#pragma HLS BIND_STORAGE variable=reord type=ram_s2p impl=lutram

    // Total ticks:
    //   Input read:   t = 0..31
    //   Stage 0 out:  t = 16..47  (t1 = t - 16)
    //   Stage 1 out:  t = 24..55  (t2 = t - 24)
    //   Twiddle 1:    t = 24..55  (t2 = t - 24)
    //   Stage 2 out:  t = 28..59  (t3 = t - 28)
    //   Stage 3 out:  t = 30..61  (t4 = t - 30)
    //   Twiddle 2:    t = 30..61  (t4 = t - 30)
    //   Stage 4 out:  t = 31..62  (t5 = t - 31) -> write reord[bitrev5(t5)]
    //   Output read:  t = 53..84  (k  = t - 53) -> read reord[k], >=1 cycle RAW margin
    const int TOTAL_TICKS = 85;

    R22SDF_LOOP:
    for (int t = 0; t < TOTAL_TICKS; ++t) {
#pragma HLS PIPELINE II=1
#pragma HLS DEPENDENCE variable=buf0 inter false
#pragma HLS DEPENDENCE variable=buf1 inter false
#pragma HLS DEPENDENCE variable=reord inter false

        // ============================================================
        // 0. Stream Input (t = 0..31)
        // ============================================================
        cpx_ap_t<17> x_in;
        if (t < 32) {
            cpx16_t raw = in_stream.read();
            x_in.re = (ap_int<17>)raw.re;
            x_in.im = (ap_int<17>)raw.im;
        } else {
            x_in.re = 0;
            x_in.im = 0;
        }

        // ============================================================
        // 1. Stage 0: BF2I (Delay = 16, 0 DSP)
        // ============================================================
        ap_uint<4> idx0 = (ap_uint<4>)(t & 15);
        bool sel0 = ((t >> 4) & 1) != 0;

        ap_uint<34> raw_d0 = buf0[idx0];
        cpx_ap_t<17> d0_out;
        d0_out.re = (ap_int<17>)raw_d0.range(16, 0);
        d0_out.im = (ap_int<17>)raw_d0.range(33, 17);

        cpx_ap_t<17> y0;
        cpx_ap_t<17> d0_in;
        if (!sel0) {
            y0 = d0_out;
            d0_in = x_in;
        } else {
            y0.re = d0_out.re + x_in.re;
            y0.im = d0_out.im + x_in.im;
            d0_in.re = d0_out.re - x_in.re;
            d0_in.im = d0_out.im - x_in.im;
        }
        ap_uint<34> pack_d0;
        pack_d0.range(16, 0)  = (ap_uint<17>)d0_in.re;
        pack_d0.range(33, 17) = (ap_uint<17>)d0_in.im;
        buf0[idx0] = pack_d0;

        // ============================================================
        // 2. Stage 1: BF2II (Delay = 8, trivial -j swap, 0 DSP)
        // ============================================================
        int t1 = t - 16;
        ap_uint<3> idx1 = (ap_uint<3>)(t1 & 7);
        bool sel1 = ((t1 >> 3) & 1) != 0;
        bool rot1 = ((t1 >> 4) & 1) != 0;

        ap_uint<38> raw_d1 = buf1[idx1];
        cpx_ap_t<19> d1_out;
        d1_out.re = (ap_int<19>)raw_d1.range(18, 0);
        d1_out.im = (ap_int<19>)raw_d1.range(37, 19);

        cpx_ap_t<19> y0_ext;
        y0_ext.re = (ap_int<19>)y0.re;
        y0_ext.im = (ap_int<19>)y0.im;

        cpx_ap_t<19> y0_rot;
        if (rot1) {
            y0_rot.re = y0_ext.im;
            y0_rot.im = -y0_ext.re;
        } else {
            y0_rot = y0_ext;
        }

        cpx_ap_t<19> y1;
        cpx_ap_t<19> d1_in;
        if (!sel1) {
            y1 = d1_out;
            d1_in = y0_ext;
        } else {
            y1.re = d1_out.re + y0_rot.re;
            y1.im = d1_out.im + y0_rot.im;
            d1_in.re = d1_out.re - y0_rot.re;
            d1_in.im = d1_out.im - y0_rot.im;
        }
        ap_uint<38> pack_d1;
        pack_d1.range(18, 0)  = (ap_uint<19>)d1_in.re;
        pack_d1.range(37, 19) = (ap_uint<19>)d1_in.im;
        buf1[idx1] = pack_d1;

        // ============================================================
        // 3. Twiddle 1: W_32 (Gauss 3-Mult -> 3 DSP48E1, Q1.15 round)
        // ============================================================
        int t2 = t - 24;
        ap_uint<5> tw1_idx = (ap_uint<5>)(t2 & 31);
        ap_int<17> wr   = W1_R[tw1_idx];
        ap_int<17> wimr = W1_I_MINUS_R[tw1_idx];
        ap_int<17> wrpi = W1_R_PLUS_I[tw1_idx];

        ap_int<20> s_xy = (ap_int<20>)y1.re + (ap_int<20>)y1.im;
        ap_int<37> m_k1 = (ap_int<37>)s_xy * (ap_int<37>)wr;
        ap_int<37> m_k2 = (ap_int<37>)y1.re * (ap_int<37>)wimr;
        ap_int<37> m_k3 = (ap_int<37>)y1.im * (ap_int<37>)wrpi;

        cpx_ap_t<20> y1_tw;
        y1_tw.re = (ap_int<20>)((m_k1 - m_k3 + 16384) >> 15);
        y1_tw.im = (ap_int<20>)((m_k1 + m_k2 + 16384) >> 15);

        // ============================================================
        // 4. Stage 2: BF2I (Delay = 4, FF Shift Register, 0 DSP)
        // ============================================================
        bool sel2 = ((t2 >> 2) & 1) != 0;
        cpx_ap_t<20> d2_out = d2_3;
        cpx_ap_t<20> y2;
        cpx_ap_t<20> d2_in;
        if (!sel2) {
            y2 = d2_out;
            d2_in = y1_tw;
        } else {
            y2.re = d2_out.re + y1_tw.re;
            y2.im = d2_out.im + y1_tw.im;
            d2_in.re = d2_out.re - y1_tw.re;
            d2_in.im = d2_out.im - y1_tw.im;
        }
        d2_3 = d2_2;
        d2_2 = d2_1;
        d2_1 = d2_0;
        d2_0 = d2_in;

        // ============================================================
        // 5. Stage 3: BF2II (Delay = 2, trivial -j swap, 0 DSP)
        // ============================================================
        int t3 = t - 28;
        bool sel3 = ((t3 >> 1) & 1) != 0;
        bool rot3 = ((t3 >> 2) & 1) != 0;

        cpx_ap_t<21> y2_ext;
        y2_ext.re = (ap_int<21>)y2.re;
        y2_ext.im = (ap_int<21>)y2.im;

        cpx_ap_t<21> y2_rot;
        if (rot3) {
            y2_rot.re = y2_ext.im;
            y2_rot.im = -y2_ext.re;
        } else {
            y2_rot = y2_ext;
        }

        cpx_ap_t<21> d3_out = d3_1;
        cpx_ap_t<21> y3;
        cpx_ap_t<21> d3_in;
        if (!sel3) {
            y3 = d3_out;
            d3_in = y2_ext;
        } else {
            y3.re = d3_out.re + y2_rot.re;
            y3.im = d3_out.im + y2_rot.im;
            d3_in.re = d3_out.re - y2_rot.re;
            d3_in.im = d3_out.im - y2_rot.im;
        }
        d3_1 = d3_0;
        d3_0 = d3_in;

        // ============================================================
        // 6. Twiddle 2: W_8 (Shared Pre-Adder -> 2 DSP48E1, Q1.15 round)
        // ============================================================
        int t4 = t - 30;
        bool n0 = (t4 & 1) != 0;
        ap_uint<2> q_idx = (ap_uint<2>)((((t4 >> 1) & 1) << 1) | ((t4 >> 2) & 1));
        ap_uint<2> tw2_sel = n0 ? q_idx : (ap_uint<2>)0;

        const ap_int<16> INV_SQRT2_Q15 = 23170; // round(32768 / sqrt(2))
        ap_int<22> w8_add = (ap_int<22>)y3.re + (ap_int<22>)y3.im;
        ap_int<22> w8_sub = (ap_int<22>)y3.im - (ap_int<22>)y3.re;
        ap_int<38> p1_full = (ap_int<38>)w8_add * (ap_int<38>)INV_SQRT2_Q15 + 16384;
        ap_int<38> p2_full = (ap_int<38>)w8_sub * (ap_int<38>)INV_SQRT2_Q15 + 16384;
        ap_int<21> p1 = (ap_int<21>)(p1_full >> 15);
        ap_int<21> p2 = (ap_int<21>)(p2_full >> 15);

        cpx_ap_t<21> y3_tw;
        switch (tw2_sel) {
            case 0:
                y3_tw = y3;
                break;
            case 1:
                y3_tw.re = p1;
                y3_tw.im = p2;
                break;
            case 2:
                y3_tw.re = y3.im;
                y3_tw.im = -y3.re;
                break;
            default: // case 3
                y3_tw.re = p2;
                y3_tw.im = -p1;
                break;
        }

        // ============================================================
        // 7. Stage 4: BF2I (Delay = 1, 0 DSP)
        // ============================================================
        bool sel4 = n0;
        cpx_ap_t<22> y4;
        cpx_ap_t<22> d4_in;
        if (!sel4) {
            y4 = d4_0;
            d4_in.re = (ap_int<22>)y3_tw.re;
            d4_in.im = (ap_int<22>)y3_tw.im;
        } else {
            y4.re = d4_0.re + (ap_int<22>)y3_tw.re;
            y4.im = d4_0.im + (ap_int<22>)y3_tw.im;
            d4_in.re = d4_0.re - (ap_int<22>)y3_tw.re;
            d4_in.im = d4_0.im - (ap_int<22>)y3_tw.im;
        }
        d4_0 = d4_in;

        // ============================================================
        // 8. Bit-Reversal Output Reorder Buffer (RAM_S2P LUTRAM)
        // ============================================================
        if (t >= 31 && t < 63) {
            ap_uint<5> t5 = (ap_uint<5>)(t - 31);
            ap_uint<5> wr_addr = bitrev5(t5);
            ap_uint<44> pack_out;
            pack_out.range(21, 0)  = (ap_uint<22>)y4.re;
            pack_out.range(43, 22) = (ap_uint<22>)y4.im;
            reord[wr_addr] = pack_out;
        }

        if (t >= 53) {
            ap_uint<5> rd_addr = (ap_uint<5>)(t - 53);
            ap_uint<44> raw_out = reord[rd_addr];
            ap_int<22> out_r = (ap_int<22>)raw_out.range(21, 0);
            ap_int<22> out_i = (ap_int<22>)raw_out.range(43, 22);
            cpx32_t pkt;
            pkt.re = (int32_t)out_r;
            pkt.im = (int32_t)out_i;
            out_stream.write(pkt);
        }
    }
}
