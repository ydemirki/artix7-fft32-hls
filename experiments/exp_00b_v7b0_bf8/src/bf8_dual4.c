#include "bf8_dual4.h"

typedef struct { int32_t re, im; } cx;

static cx add(cx a, cx b) {
#pragma HLS INLINE
    cx z = {a.re+b.re, a.im+b.im}; return z;
}
static cx sub(cx a, cx b) {
#pragma HLS INLINE
    cx z = {a.re-b.re, a.im-b.im}; return z;
}
static cx negj(cx a) {
#pragma HLS INLINE
    cx z = {a.im, -a.re}; return z;
}
static int32_t scale(int64_t x) {
#pragma HLS INLINE
    /* Signed division by power of two: truncation toward zero. */
    return (int32_t)(x / INT64_C(16384));
}
static int32_t mul45(int32_t x) {
#pragma HLS INLINE
    return scale((int64_t)x * INT64_C(11585));
}
static void dft4(const cx x[4], cx y[4]) {
#pragma HLS INLINE
#pragma HLS ARRAY_PARTITION variable=x complete
#pragma HLS ARRAY_PARTITION variable=y complete
    cx a=add(x[0],x[2]), b=sub(x[0],x[2]);
    cx c=add(x[1],x[3]), d=negj(sub(x[1],x[3]));
    y[0]=add(a,c); y[2]=sub(a,c);
    y[1]=add(b,d); y[3]=sub(b,d);
}

void bf8_dual4(const int32_t in_re[8], const int32_t in_im[8],
               uint8_t mode, int32_t out_re[8], int32_t out_im[8]) {
#pragma HLS PIPELINE II=1
#pragma HLS ARRAY_PARTITION variable=in_re complete
#pragma HLS ARRAY_PARTITION variable=in_im complete
#pragma HLS ARRAY_PARTITION variable=out_re complete
#pragma HLS ARRAY_PARTITION variable=out_im complete
    cx x[8], a[4], b[4], e[4], o[4], t[4];
#pragma HLS ARRAY_PARTITION variable=x complete
#pragma HLS ARRAY_PARTITION variable=a complete
#pragma HLS ARRAY_PARTITION variable=b complete
#pragma HLS ARRAY_PARTITION variable=e complete
#pragma HLS ARRAY_PARTITION variable=o complete
#pragma HLS ARRAY_PARTITION variable=t complete
    const unsigned dual = mode != 0;
    for (int i=0;i<8;i++) {
#pragma HLS UNROLL
        x[i].re=in_re[i]; x[i].im=in_im[i];
    }
    for (int i=0;i<4;i++) {
#pragma HLS UNROLL
        a[i]=dual ? x[i] : x[2*i];
        b[i]=dual ? x[i+4] : x[2*i+1];
    }
    /* Exactly two source-level DFT4 calls, common to both modes. */
    dft4(a,e); dft4(b,o);
    t[0]=o[0];
    t[1].re=mul45(o[1].re+o[1].im);
    t[1].im=mul45(o[1].im-o[1].re);
    t[2]=negj(o[2]);
    t[3].re=mul45(o[3].im-o[3].re);
    t[3].im=mul45(-o[3].re-o[3].im);
    for (int i=0;i<4;i++) {
#pragma HLS UNROLL
        cx lo=dual ? e[i] : add(e[i],t[i]);
        cx hi=dual ? o[i] : sub(e[i],t[i]);
        out_re[i]=lo.re; out_im[i]=lo.im;
        out_re[i+4]=hi.re; out_im[i+4]=hi.im;
    }
}
