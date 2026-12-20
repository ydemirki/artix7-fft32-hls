#include "fft32.h"

/* V6.2: V6.1 with static forwarding select.
 * Same schedule, arithmetic, write-back and interfaces. */
static const uint64_t control_rom[28] = {
    0x0000000003ULL, /* tick 0 */
    0x00000AAAB3ULL, /* tick 1 */
    0x0000155543ULL, /* tick 2 */
    0x00001FFFF3ULL, /* tick 3 */
    0x1010000005ULL, /* tick 4 */
    0x01010AAAA5ULL, /* tick 5 */
    0x1010155555ULL, /* tick 6 */
    0x01011FFFF5ULL, /* tick 7 */
    0x190800000BULL, /* tick 8 */
    0x11808AAAABULL, /* tick 9 */
    0x081915554BULL, /* tick 10 */
    0x00919FFFEBULL, /* tick 11 */
    0x0000000000ULL, /* tick 12 */
    0x1908088881ULL, /* tick 13 */
    0x1D4C422231ULL, /* tick 14 */
    0x11809DDDC1ULL, /* tick 15 */
    0x15C4D77771ULL, /* tick 16 */
    0x0000000000ULL, /* tick 17 */
    0x0000000000ULL, /* tick 18 */
    0x0000000000ULL, /* tick 19 */
    0x0A82141407ULL, /* tick 20 */
    0x0EC6414157ULL, /* tick 21 */
    0x19B13EBEA7ULL, /* tick 22 */
    0x1DF56BEBF7ULL, /* tick 23 */
    0x0000000000ULL, /* tick 24 */
    0x0000000000ULL, /* tick 25 */
    0x0000000000ULL, /* tick 26 */
    0x0000000000ULL, /* tick 27 */
};

/* Bit b selects write-back for active read of bank b.
 * Generated from control_rom[t] and control_rom[t-4].
 * Idle tick operands are irrelevant; their mask is zero. */
static const uint8_t forward_rom[28] = {
    0x00, 0x00, 0x00, 0x00,
    0xFF, 0xFF, 0xFF, 0xFF,
    0xFF, 0xFF, 0xFF, 0xFF,
    0x00, 0xAA, 0x00, 0xAA,
    0x00, 0x00, 0x00, 0x00,
    0x88, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00,
};

static const int16_t tw_re[16] = {
    16384, 16069, 15137, 13623,
    11585, 9102, 6270, 3196,
    0, -3196, -6270, -9102,
    -11585, -13623, -15137, -16069
};

static const int16_t tw_im[16] = {
    0, -3196, -6270, -9102,
    -11585, -13623, -15137, -16069,
    -16384, -16069, -15137, -13623,
    -11585, -9102, -6270, -3196
};

typedef struct {
    int32_t re;
    int32_t im;
} complex32_t;

static unsigned reverse5(unsigned i)
{
#pragma HLS INLINE

    return ((i & 1u) << 4)
         | ((i & 2u) << 2)
         | (i & 4u)
         | ((i & 8u) >> 2)
         | ((i & 16u) >> 4);
}

static void route_input_fused(
    const complex32_t x[8],
    complex32_t a[4],
    complex32_t b[4],
    unsigned mode,
    unsigned flip
)
{
#pragma HLS INLINE
#pragma HLS ARRAY_PARTITION variable=x complete
#pragma HLS ARRAY_PARTITION variable=a complete
#pragma HLS ARRAY_PARTITION variable=b complete

    unsigned select = (mode << 1) | flip;

    for (unsigned k = 0; k < 4; ++k) {
#pragma HLS UNROLL
        unsigned i = 2*k;
        unsigned j = i+1;
        unsigned i1 = (i & 4u) | ((i & 1u) << 1) | ((i & 2u) >> 1);
        unsigned j1 = (j & 4u) | ((j & 1u) << 1) | ((j & 2u) >> 1);
        unsigned i2 = ((i & 1u) << 2) | (i >> 1);
        unsigned j2 = ((j & 1u) << 2) | (j >> 1);

        switch (select) {
        case 0: a[k] = x[i];  b[k] = x[j];  break;
        case 1: a[k] = x[j];  b[k] = x[i];  break;
        case 2: a[k] = x[i1]; b[k] = x[j1]; break;
        case 3: a[k] = x[j1]; b[k] = x[i1]; break;
        case 4: a[k] = x[i2]; b[k] = x[j2]; break;
        default: a[k] = x[j2]; b[k] = x[i2]; break;
        }
    }
}

static void route_output(
    const complex32_t p[8],
    complex32_t x[8],
    unsigned mode
)
{
#pragma HLS INLINE
#pragma HLS ARRAY_PARTITION variable=x complete
#pragma HLS ARRAY_PARTITION variable=p complete

    for (unsigned i = 0; i < 8; ++i) {
#pragma HLS UNROLL

        unsigned j1 =
              (i & 4u)
            | ((i & 1u) << 1)
            | ((i & 2u) >> 1);

        unsigned j2 =
              ((i & 3u) << 1)
            | (i >> 2);

        x[i] = (mode == 0u)
               ? p[i]
               : ((mode == 1u)
                   ? p[j1]
                   : p[j2]);
    }
}


/* Same signed narrowing and Q14 truncation as V5.0. */
static int32_t narrow24_v6(int32_t x)
{
#pragma HLS INLINE
    uint32_t u = (uint32_t)x & 0x00ffffffU;
    return (int32_t)(u ^ 0x00800000U) - 0x00800000;
}

/* C signed division truncates toward zero; arithmetic right shift
 * rounds toward negative infinity. Correct only negative nonmultiples.
 * Requires arithmetic signed right shift (checked by the test harness).
 * Product sums fit in int64_t, and their scaled values fit in int32_t. */
static int32_t q14_scale(int64_t x)
{
#pragma HLS INLINE
    int32_t q = (int32_t)(x >> 14);
    unsigned correction = (x < 0) &&
                          (((uint64_t)x & UINT64_C(0x3fff)) != 0);
    return q + (int32_t)correction;
}

typedef struct {
    complex32_t a, b;
    int16_t wr, wi;
} operand_t;

typedef struct {
    complex32_t a;
    int64_t rr, ii, ri, ir;
} product_t;

typedef struct {
    complex32_t a, t;
} scaled_t;

typedef struct {
    complex32_t y0, y1;
} result_t;

void fft32(const int32_t input_re[32], const int32_t input_im[32],
           int32_t output_re[32], int32_t output_im[32])
{
#pragma HLS ARRAY_PARTITION variable=input_re cyclic factor=8 dim=1
#pragma HLS ARRAY_PARTITION variable=input_im cyclic factor=8 dim=1
#pragma HLS ARRAY_PARTITION variable=output_re cyclic factor=8 dim=1
#pragma HLS ARRAY_PARTITION variable=output_im cyclic factor=8 dim=1
#pragma HLS ARRAY_PARTITION variable=tw_re complete dim=1
#pragma HLS ARRAY_PARTITION variable=tw_im complete dim=1

    complex32_t regfile[8][4];
#pragma HLS ARRAY_PARTITION variable=regfile complete dim=0

    operand_t p0[4] = {0};
    product_t p1[4] = {0};
    scaled_t p2[4] = {0};
    result_t p3[4] = {0};
#pragma HLS ARRAY_PARTITION variable=p0 complete dim=1
#pragma HLS ARRAY_PARTITION variable=p1 complete dim=1
#pragma HLS ARRAY_PARTITION variable=p2 complete dim=1
#pragma HLS ARRAY_PARTITION variable=p3 complete dim=1

    uint64_t c0=0, c1=0, c2=0, c3=0;

INPUT_GROUP:
    for (unsigned g=0; g<4; ++g) {
#pragma HLS PIPELINE II=1
    INPUT_LANE:
        for (unsigned l=0; l<8; ++l) {
#pragma HLS UNROLL
            unsigned i=8*g+l;
            unsigned j=reverse5(i);
            unsigned row=j>>3, bank=(j&7u)^row;
            regfile[bank][row].re=input_re[i];
            regfile[bank][row].im=input_im[i];
        }
    }

TICK_LOOP:
    for (unsigned tick=0; tick<28; ++tick) {
#pragma HLS PIPELINE II=1
        /* No false-dependence pragmas: the feedback is real. */
        uint64_t ctrl=control_rom[tick];
        uint8_t fwd=forward_rom[tick];
        unsigned mode=(unsigned)((ctrl>>2)&3ULL);
        unsigned flip=(unsigned)((ctrl>>4)&1ULL);
        complex32_t bank_in[8], pair_out[8], wb[8], a[4], b[4];
#pragma HLS ARRAY_PARTITION variable=bank_in complete
#pragma HLS ARRAY_PARTITION variable=pair_out complete
#pragma HLS ARRAY_PARTITION variable=wb complete
#pragma HLS ARRAY_PARTITION variable=a complete
#pragma HLS ARRAY_PARTITION variable=b complete

        /* Write-back from the result register, with explicit bypass. */
        unsigned old_mode=(unsigned)((c3>>2)&3ULL);
        unsigned old_flip=(unsigned)((c3>>4)&1ULL);
    WB_PAIRS:
        for (unsigned l=0; l<4; ++l) {
#pragma HLS UNROLL
            pair_out[2*l]=old_flip?p3[l].y1:p3[l].y0;
            pair_out[2*l+1]=old_flip?p3[l].y0:p3[l].y1;
        }
        route_output(pair_out,wb,old_mode);
    BANK_ACCESS:
        for (unsigned bank=0; bank<8; ++bank) {
#pragma HLS UNROLL
            unsigned rd=(unsigned)((ctrl>>(5+2*bank))&3ULL);
            unsigned wr=(unsigned)((c3>>(5+2*bank))&3ULL);
            bank_in[bank]=((fwd>>bank)&1u)
                          ? wb[bank] : regfile[bank][rd];
            if (c3&1ULL) {
                regfile[bank][wr]=wb[bank];
            }
        }
        route_input_fused(bank_in,a,b,mode,flip);

        /* Update in reverse order: each stage consumes OLD registers.
         * Four unrolled lanes, one multiply stage per lane. */
    BUTTERFLY_LANES:
        for (unsigned l=0; l<4; ++l) {
#pragma HLS UNROLL
            p3[l].y0.re=p2[l].a.re+p2[l].t.re;
            p3[l].y0.im=p2[l].a.im+p2[l].t.im;
            p3[l].y1.re=p2[l].a.re-p2[l].t.re;
            p3[l].y1.im=p2[l].a.im-p2[l].t.im;

            p2[l].a=p1[l].a;
            p2[l].t.re=q14_scale(p1[l].rr-p1[l].ii);
            p2[l].t.im=q14_scale(p1[l].ri+p1[l].ir);

            int32_t br=narrow24_v6(p0[l].b.re);
            int32_t bi=narrow24_v6(p0[l].b.im);
            int64_t rr=(int64_t)br*p0[l].wr;
            int64_t ii=(int64_t)bi*p0[l].wi;
            int64_t ri=(int64_t)br*p0[l].wi;
            int64_t ir=(int64_t)bi*p0[l].wr;
#pragma HLS BIND_OP variable=rr op=mul impl=dsp
#pragma HLS BIND_OP variable=ii op=mul impl=dsp
#pragma HLS BIND_OP variable=ri op=mul impl=dsp
#pragma HLS BIND_OP variable=ir op=mul impl=dsp
            p1[l].a=p0[l].a;
            p1[l].rr=rr; p1[l].ii=ii;
            p1[l].ri=ri; p1[l].ir=ir;

            unsigned k=(unsigned)((ctrl>>(21+4*l))&15ULL);
            p0[l].a=a[l]; p0[l].b=b[l];
            p0[l].wr=tw_re[k]; p0[l].wi=tw_im[k];
        }
        c3=c2; c2=c1; c1=c0; c0=ctrl;
    }

OUTPUT_GROUP:
    for (unsigned g=0; g<4; ++g) {
#pragma HLS PIPELINE II=1
    OUTPUT_LANE:
        for (unsigned l=0; l<8; ++l) {
#pragma HLS UNROLL
            unsigned i=8*g+l;
            unsigned bank=l^g;
            output_re[i]=regfile[bank][g].re;
            output_im[i]=regfile[bank][g].im;
        }
    }
}
