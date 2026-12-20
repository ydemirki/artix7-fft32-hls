#include <stdint.h>
#include "fft32.h"

/* Signed 24-bit operand narrowing */
static int32_t narrow24(int32_t x)
{
#pragma HLS INLINE

    uint32_t u = (uint32_t)x & 0x00FFFFFFU;

    return (int32_t)(u ^ 0x00800000U)
           - 0x00800000;
}

/* Common butterfly arithmetic */
static void butterfly_core(
    int32_t ar, int32_t ai,
    int32_t br, int32_t bi,
    int16_t wr, int16_t wi,
    int32_t *yr0, int32_t *yi0,
    int32_t *yr1, int32_t *yi1
)
{
#pragma HLS INLINE

    const int32_t br24 = narrow24(br);
    const int32_t bi24 = narrow24(bi);

    int64_t product_re =
        (int64_t)br24 * wr -
        (int64_t)bi24 * wi;

    int64_t product_im =
        (int64_t)br24 * wi +
        (int64_t)bi24 * wr;

    int32_t tr = (int32_t)(product_re / 16384);
    int32_t ti = (int32_t)(product_im / 16384);

    *yr0 = ar + tr;
    *yi0 = ai + ti;

    *yr1 = ar - tr;
    *yi1 = ai - ti;
}

/* Butterfly lane 0 */
void butterfly_lane0(
    int32_t ar, int32_t ai,
    int32_t br, int32_t bi,
    int16_t wr, int16_t wi,
    int32_t *yr0, int32_t *yi0,
    int32_t *yr1, int32_t *yi1
)
{
#pragma HLS INLINE off
#pragma HLS PIPELINE II=1

    butterfly_core(
        ar, ai, br, bi, wr, wi,
        yr0, yi0, yr1, yi1
    );
}

/* Butterfly lane 1 */
void butterfly_lane1(
    int32_t ar, int32_t ai,
    int32_t br, int32_t bi,
    int16_t wr, int16_t wi,
    int32_t *yr0, int32_t *yi0,
    int32_t *yr1, int32_t *yi1
)
{
#pragma HLS INLINE off
#pragma HLS PIPELINE II=1

    butterfly_core(
        ar, ai, br, bi, wr, wi,
        yr0, yi0, yr1, yi1
    );
}

/* Butterfly lane 2 */
void butterfly_lane2(
    int32_t ar, int32_t ai,
    int32_t br, int32_t bi,
    int16_t wr, int16_t wi,
    int32_t *yr0, int32_t *yi0,
    int32_t *yr1, int32_t *yi1
)
{
#pragma HLS INLINE off
#pragma HLS PIPELINE II=1

    butterfly_core(
        ar, ai, br, bi, wr, wi,
        yr0, yi0, yr1, yi1
    );
}

/* Butterfly lane 3 */
void butterfly_lane3(
    int32_t ar, int32_t ai,
    int32_t br, int32_t bi,
    int16_t wr, int16_t wi,
    int32_t *yr0, int32_t *yi0,
    int32_t *yr1, int32_t *yi1
)
{
#pragma HLS INLINE off
#pragma HLS PIPELINE II=1

    butterfly_core(
        ar, ai, br, bi, wr, wi,
        yr0, yi0, yr1, yi1
    );
}