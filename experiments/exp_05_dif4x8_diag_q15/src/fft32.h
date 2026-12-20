#ifndef FFT32_H
#define FFT32_H

#include <stdint.h>

void fft32(
    const int32_t input_re[32],
    const int32_t input_im[32],
    int32_t output_re[32],
    int32_t output_im[32]
);

#endif /* FFT32_H */
