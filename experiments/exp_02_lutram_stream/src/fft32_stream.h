#ifndef FFT32_STREAM_H
#define FFT32_STREAM_H

#include <ap_int.h>
#include <hls_stream.h>

// Natural-order 16-bit complex input sample (AXI4-Stream, 1 sample/clk)
struct cpx16_t {
    ap_int<16> re;
    ap_int<16> im;
};

// Natural-order 22-bit complex output sample (zero-overflow worst-case N=32 bound)
struct cpx22_t {
    ap_int<22> re;
    ap_int<22> im;
};

// Top-level 1 sample/clock streaming 32-point Forward Complex FFT
void fft32_stream(
    hls::stream<cpx16_t> &in_stream,
    hls::stream<cpx22_t> &out_stream
);

#endif // FFT32_STREAM_H
