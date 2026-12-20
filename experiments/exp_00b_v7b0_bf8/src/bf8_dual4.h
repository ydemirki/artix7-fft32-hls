#ifndef BF8_DUAL4_H
#define BF8_DUAL4_H
#include <stdint.h>
/* mode=0: FFT8, natural order. mode=1: two FFT4s on [0..3], [4..7].
 * Input components must be signed 24-bit values; no wrap/saturation intended. */
void bf8_dual4(const int32_t in_re[8], const int32_t in_im[8],
               uint8_t mode, int32_t out_re[8], int32_t out_im[8]);
#endif
