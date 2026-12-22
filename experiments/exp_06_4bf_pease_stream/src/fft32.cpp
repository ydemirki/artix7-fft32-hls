#include "fft32.h"

namespace {

typedef ap_uint<32> pack16_t; // [15:0]=re (16s), [31:16]=im (16s)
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

// 5-bit bit reversal
static inline ap_uint<5> bitrev5(ap_uint<5> x) {
#pragma HLS INLINE
    return (x[0], x[1], x[2], x[3], x[4]);
}

// Bijective conflict-free Pease bank/row mapping for i in 0..31:
//   bank(i) = ((i4 ^ i3 ^ i2) << 2) | (i1 << 1) | i0
//   row(i)  = (i4 << 1) | i3
static inline ap_uint<3> pease_bank(ap_uint<5> i) {
#pragma HLS INLINE
    ap_uint<3> b;
    b[2] = i[4] ^ i[3] ^ i[2];
    b[1] = i[1];
    b[0] = i[0];
    return b;
}

static inline ap_uint<2> pease_row(ap_uint<5> i) {
#pragma HLS INLINE
    ap_uint<2> r;
    r[1] = i[4];
    r[0] = i[3];
    return r;
}

// Q1.15 twiddle table: W_32^k = cos(-2*pi*k/32) + j*sin(-2*pi*k/32), scaled by 32768.
// Exact 17-bit signed values fit inside DSP48E1 B port (18s).
static const ap_int<17> W32_RE[16] = {
     32768,  32138,  30274,  27246,
     23170,  18205,  12540,   6393,
         0,  -6393, -12540, -18205,
    -23170, -27246, -30274, -32138
};

static const ap_int<17> W32_IM[16] = {
         0,  -6393, -12540, -18205,
    -23170, -27246, -30274, -32138,
    -32768, -32138, -30274, -27246,
    -23170, -18205, -12540,  -6393
};

// Stage 2: Single-loop 5-stage Pease DIT core with EXACTLY 4 physical Radix-2 butterflies (16 DSP48E1).
// Uses parallel DSP48E1 multipliers + single-cycle fabric post-add/round to minimize L_rw.
static const int PEASE_T_TOTAL = 26;

static const ap_uint<1> SCHED_VALID[PEASE_T_TOTAL] = {
    1, 1, 1, 1,    // 0..3:   stage 0
    0,             // 4:      bubble
    1, 1, 1, 1,    // 5..8:   stage 1
    0, 0,          // 9..10:  bubble
    1, 1, 1, 1,    // 11..14: stage 2
    0,             // 15:     bubble
    1, 1, 1, 1,    // 16..19: stage 3
    0, 0,          // 20..21: bubble
    1, 1, 1, 1     // 22..25: stage 4
};

// src_sel: 0=in_buf, 1=bufA, 2=bufB
static const ap_uint<2> SCHED_SRC[PEASE_T_TOTAL] = {
    0, 0, 0, 0,
    0,
    1, 1, 1, 1,
    0, 0,
    2, 2, 2, 2,
    0,
    1, 1, 1, 1,
    0, 0,
    2, 2, 2, 2
};

// dst_sel: 0=bufA, 1=bufB, 2=out_buf
static const ap_uint<2> SCHED_DST[PEASE_T_TOTAL] = {
    0, 0, 0, 0,
    0,
    1, 1, 1, 1,
    0, 0,
    0, 0, 0, 0,
    0,
    1, 1, 1, 1,
    0, 0,
    2, 2, 2, 2
};

static const ap_uint<2> SCHED_G[PEASE_T_TOTAL] = {
    0, 1, 2, 3,    // s=0: 0,1,2,3
    0,
    0, 2, 1, 3,    // s=1: 0,2,1,3
    0, 0,
    0, 1, 2, 3,    // s=2: 0,1,2,3
    0,
    0, 2, 1, 3,    // s=3: 0,2,1,3
    0, 0,
    0, 1, 2, 3     // s=4: 0,1,2,3
};

static const ap_uint<4> SCHED_K[PEASE_T_TOTAL][4] = {
    {0,0,0,0}, {0,0,0,0}, {0,0,0,0}, {0,0,0,0},
    {0,0,0,0},
    {0,0,0,0}, {8,8,8,8}, {0,0,0,0}, {8,8,8,8},
    {0,0,0,0}, {0,0,0,0},
    {0,0,0,0}, {4,4,4,4}, {8,8,8,8}, {12,12,12,12},
    {0,0,0,0},
    {0,0,2,2}, {10,10,8,8}, {6,6,4,4}, {12,12,14,14},
    {0,0,0,0}, {0,0,0,0},
    {0,1,2,3}, {6,7,4,5}, {10,11,8,9}, {12,13,14,15}
};

// Stage 1: Load 32 natural-order samples into bit-reversed Pease bank/row positions (32 cyc, II=1)
static void Load_BitRev_Stream(
    hls::stream<cpx16_t> &in_stream,
    pack16_t in_buf[8][4]
) {
LOAD_LOOP:
    for (int n = 0; n < 32; ++n) {
#pragma HLS PIPELINE II=1
        cpx16_t s = in_stream.read();
        ap_uint<5> idx = bitrev5((ap_uint<5>)n);
        ap_uint<3> b   = pease_bank(idx);
        ap_uint<2> r   = pease_row(idx);
        in_buf[b][r]   = pack_c16((ap_int<16>)s.re, (ap_int<16>)s.im);
    }
}

// Stage 2: 1-loop Pease DIT core (EXACTLY 4 physical Radix-2 butterflies = 16 DSP48E1)
static void Core_4BF_Pease(
    const pack16_t in_buf[8][4],
    pack22_t out_buf[8][4]
) {
    pack22_t bufA[8][4];
#pragma HLS ARRAY_PARTITION variable=bufA complete dim=1
#pragma HLS BIND_STORAGE variable=bufA type=RAM_S2P impl=lutram

    pack22_t bufB[8][4];
#pragma HLS ARRAY_PARTITION variable=bufB complete dim=1
#pragma HLS BIND_STORAGE variable=bufB type=RAM_S2P impl=lutram

PEASE_TICK_LOOP:
    for (int t = 0; t < PEASE_T_TOTAL; ++t) {
#pragma HLS PIPELINE II=1
#pragma HLS LATENCY max=4
#pragma HLS DEPENDENCE variable=bufA inter false
#pragma HLS DEPENDENCE variable=bufB inter false

        ap_uint<1> req_v   = SCHED_VALID[t];
        ap_uint<2> req_src = SCHED_SRC[t];
        ap_uint<2> req_dst = SCHED_DST[t];
        ap_uint<2> req_g   = SCHED_G[t];
        ap_uint<1> req_sw  = (ap_uint<1>)(req_g[1] ^ req_g[0]);

        if (req_v) {
            pack22_t y0[4], y1[4];
#pragma HLS ARRAY_PARTITION variable=y0 complete
#pragma HLS ARRAY_PARTITION variable=y1 complete

            for (int l = 0; l < 4; ++l) {
#pragma HLS UNROLL
                ap_int<22> ur, ui, vr, vi;
                if (req_src == 0) {
                    pack16_t pu = in_buf[2 * l][req_g];
                    pack16_t pv = in_buf[2 * l + 1][req_g];
                    ur = (ap_int<22>)unpack_c16_re(pu);
                    ui = (ap_int<22>)unpack_c16_im(pu);
                    vr = (ap_int<22>)unpack_c16_re(pv);
                    vi = (ap_int<22>)unpack_c16_im(pv);
                } else if (req_src == 1) {
                    pack22_t pu = bufA[2 * l][req_g];
                    pack22_t pv = bufA[2 * l + 1][req_g];
                    ur = unpack_c22_re(pu);
                    ui = unpack_c22_im(pu);
                    vr = unpack_c22_re(pv);
                    vi = unpack_c22_im(pv);
                } else {
                    pack22_t pu = bufB[2 * l][req_g];
                    pack22_t pv = bufB[2 * l + 1][req_g];
                    ur = unpack_c22_re(pu);
                    ui = unpack_c22_im(pu);
                    vr = unpack_c22_re(pv);
                    vi = unpack_c22_im(pv);
                }

                ap_uint<4> k  = SCHED_K[t][l];
                ap_int<17> wr = W32_RE[k];
                ap_int<17> wi = W32_IM[k];

                // Parallel DSP48E1 multiplies (16 DSP total, latency=2 -> AREG+MREG shields mux/route)
                ap_int<39> m_rr = vr * wr;
                ap_int<39> m_ii = vi * wi;
                ap_int<39> m_ri = vr * wi;
                ap_int<39> m_ir = vi * wr;
#pragma HLS BIND_OP variable=m_rr op=mul impl=dsp latency=2
#pragma HLS BIND_OP variable=m_ii op=mul impl=dsp latency=2
#pragma HLS BIND_OP variable=m_ri op=mul impl=dsp latency=2
#pragma HLS BIND_OP variable=m_ir op=mul impl=dsp latency=2

                ap_int<38> d_re = (ap_int<38>)m_rr - (ap_int<38>)m_ii;
                ap_int<38> d_im = (ap_int<38>)m_ri + (ap_int<38>)m_ir;
#pragma HLS BIND_OP variable=d_re op=sub impl=fabric latency=0
#pragma HLS BIND_OP variable=d_im op=add impl=fabric latency=0

                // Bit-exact equivalent of (d + 16384) >> 15 with 25-bit increment instead of 40-bit add
                ap_int<25> q_re = (ap_int<25>)(d_re >> 14) + (ap_int<25>)1;
                ap_int<25> q_im = (ap_int<25>)(d_im >> 14) + (ap_int<25>)1;
#pragma HLS BIND_OP variable=q_re op=add impl=fabric latency=0
#pragma HLS BIND_OP variable=q_im op=add impl=fabric latency=0

                ap_int<22> tr = (ap_int<22>)(q_re >> 1);
                ap_int<22> ti = (ap_int<22>)(q_im >> 1);

                y0[l] = pack_c22(ur + tr, ui + ti);
                y1[l] = pack_c22(ur - tr, ui - ti);
            }

            ap_uint<2> g_hi = (ap_uint<2>)(req_g >> 1);
            ap_uint<2> r_lo = g_hi | ((ap_uint<2>)req_sw << 1);
            ap_uint<2> r_hi = g_hi | ((ap_uint<2>)(1 - req_sw) << 1);

            for (int b = 0; b < 4; ++b) {
#pragma HLS UNROLL
                pack22_t w_lo = req_sw ? y1[b ^ 2] : y0[b];
                pack22_t w_hi = req_sw ? y0[b ^ 2] : y1[b];
                if (req_dst == 0) {
                    bufA[b][r_lo]     = w_lo;
                    bufA[b + 4][r_hi] = w_hi;
                } else if (req_dst == 1) {
                    bufB[b][r_lo]     = w_lo;
                    bufB[b + 4][r_hi] = w_hi;
                } else {
                    out_buf[b][r_lo]     = w_lo;
                    out_buf[b + 4][r_hi] = w_hi;
                }
            }
        }
    }
}

// Stage 3: Unload 32 natural-order frequency outputs (32 cycles, II=1)
static void Unload_Natural_Stream(
    const pack22_t out_buf[8][4],
    hls::stream<cpx32_t> &out_stream
) {
UNLOAD_LOOP:
    for (int k = 0; k < 32; ++k) {
#pragma HLS PIPELINE II=1
        ap_uint<3> b = pease_bank((ap_uint<5>)k);
        ap_uint<2> r = pease_row((ap_uint<5>)k);
        pack22_t p   = out_buf[b][r];
        cpx32_t y;
        y.re = (int32_t)unpack_c22_re(p);
        y.im = (int32_t)unpack_c22_im(p);
        out_stream.write(y);
    }
}

} // namespace

void fft32(
    hls::stream<cpx16_t> &in_stream,
    hls::stream<cpx32_t> &out_stream
) {
#pragma HLS INTERFACE axis port=in_stream
#pragma HLS INTERFACE axis port=out_stream
#pragma HLS INTERFACE ap_ctrl_hs port=return
#pragma HLS DATAFLOW

    pack16_t in_buf[8][4];
#pragma HLS ARRAY_PARTITION variable=in_buf complete dim=1
#pragma HLS BIND_STORAGE variable=in_buf type=RAM_S2P impl=lutram

    pack22_t out_buf[8][4];
#pragma HLS ARRAY_PARTITION variable=out_buf complete dim=1
#pragma HLS BIND_STORAGE variable=out_buf type=RAM_S2P impl=lutram

    Load_BitRev_Stream(in_stream, in_buf);
    Core_4BF_Pease(in_buf, out_buf);
    Unload_Natural_Stream(out_buf, out_stream);
}
