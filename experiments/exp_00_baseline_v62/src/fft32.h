#ifndef FFT32_H
#define FFT32_H

#include <stdint.h>

void fft32(
    const int32_t input_re[32],
    const int32_t input_im[32],
    int32_t output_re[32],
    int32_t output_im[32]
);

void butterfly_lane0(
    int32_t ar, int32_t ai,
    int32_t br, int32_t bi,
    int16_t wr, int16_t wi,
    int32_t *yr0, int32_t *yi0,
    int32_t *yr1, int32_t *yi1
);

void butterfly_lane1(
    int32_t ar, int32_t ai,
    int32_t br, int32_t bi,
    int16_t wr, int16_t wi,
    int32_t *yr0, int32_t *yi0,
    int32_t *yr1, int32_t *yi1
);

void butterfly_lane2(
    int32_t ar, int32_t ai,
    int32_t br, int32_t bi,
    int16_t wr, int16_t wi,
    int32_t *yr0, int32_t *yi0,
    int32_t *yr1, int32_t *yi1
);

void butterfly_lane3(
    int32_t ar, int32_t ai,
    int32_t br, int32_t bi,
    int16_t wr, int16_t wi,
    int32_t *yr0, int32_t *yi0,
    int32_t *yr1, int32_t *yi1
);

#endif