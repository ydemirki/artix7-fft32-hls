#ifndef FFT32_R22SDF_GAPLESS_H
#define FFT32_R22SDF_GAPLESS_H

#include <stdint.h>
#include <ap_int.h>
#include <hls_stream.h>

#define FFT32_N 32

struct cpx16_t {
    int16_t re;
    int16_t im;
};

struct cpx32_t {
    int32_t re;
    int32_t im;
};

void fft32(
    hls::stream<cpx16_t> &in_stream,
    hls::stream<cpx32_t> &out_stream
);

#endif // FFT32_R22SDF_GAPLESS_H
