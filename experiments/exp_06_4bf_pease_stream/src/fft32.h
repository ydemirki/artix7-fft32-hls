#ifndef FFT32_PEASE_4BF_STREAM_H
#define FFT32_PEASE_4BF_STREAM_H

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

#endif // FFT32_PEASE_4BF_STREAM_H
