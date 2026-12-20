#include <stdint.h>
#include <stdio.h>

#define FFT_SIZE 32

void fft32(
    const int32_t input_re[FFT_SIZE],
    const int32_t input_im[FFT_SIZE],
    int32_t output_re[FFT_SIZE],
    int32_t output_im[FFT_SIZE]
);

/* Bir FFT testi calistir ve cikislari kontrol et */
static int run_test(
    const char *name,
    const int32_t input_re[FFT_SIZE],
    const int32_t input_im[FFT_SIZE],
    const int32_t expected_re[FFT_SIZE],
    const int32_t expected_im[FFT_SIZE]
)
{
    int32_t output_re[FFT_SIZE] = {0};
    int32_t output_im[FFT_SIZE] = {0};
    int errors = 0;

    printf("\n=== %s ===\n", name);

    fft32(
        input_re,
        input_im,
        output_re,
        output_im
    );

    for (int k = 0; k < FFT_SIZE; k++) {
        if (output_re[k] != expected_re[k] ||
            output_im[k] != expected_im[k]) {

            printf(
                "FAIL: X[%d] = (%ld, %ld), "
                "expected=(%ld, %ld)\n",
                k,
                (long)output_re[k],
                (long)output_im[k],
                (long)expected_re[k],
                (long)expected_im[k]
            );

            errors++;
        }
    }

    printf(
        "X[0] = (%ld, %ld)\n",
        (long)output_re[0],
        (long)output_im[0]
    );

    if (errors == 0) {
        printf("%s PASSED\n", name);
    } else {
        printf("%s FAILED: %d output errors\n", name, errors);
    }

    return errors;
}

int main(void)
{
    int errors = 0;

    int32_t input_re[FFT_SIZE] = {0};
    int32_t input_im[FFT_SIZE] = {0};
    int32_t expected_re[FFT_SIZE] = {0};
    int32_t expected_im[FFT_SIZE] = {0};

    const int32_t ramp_expected_im[FFT_SIZE] = {
        0, 159, 79, 51, 38, 30, 23, 19,
        16, 13, 11, 8, 6, 5, 3, 1,
        0, -1, -3, -5, -6, -8, -11, -13,
        -16, -19, -23, -30, -38, -51, -79, -159
    };

    /* =========================================
     * TEST 1: RAMP
     * Giris: 0, 1, ..., 31
     * ========================================= */

    for (int i = 0; i < FFT_SIZE; i++) {
        input_re[i] = i;
        input_im[i] = 0;

        expected_re[i] = (i == 0) ? 496 : -16;
        expected_im[i] = ramp_expected_im[i];
    }

    errors += run_test(
        "RAMP TEST",
        input_re,
        input_im,
        expected_re,
        expected_im
    );

    /* =========================================
     * TEST 2: IMPULSE
     * Giris: 1024, 0, 0, ..., 0
     * ========================================= */

    for (int i = 0; i < FFT_SIZE; i++) {
        input_re[i] = (i == 0) ? 1024 : 0;
        input_im[i] = 0;

        expected_re[i] = 1024;
        expected_im[i] = 0;
    }

    errors += run_test(
        "IMPULSE TEST",
        input_re,
        input_im,
        expected_re,
        expected_im
    );

    /* =========================================
     * TEST 3: CONSTANT
     * Giris: -100, -100, ..., -100
     * ========================================= */

    for (int i = 0; i < FFT_SIZE; i++) {
        input_re[i] = -100;
        input_im[i] = 0;

        expected_re[i] = (i == 0) ? -3200 : 0;
        expected_im[i] = 0;
    }

    errors += run_test(
        "CONSTANT TEST",
        input_re,
        input_im,
        expected_re,
        expected_im
    );

    /* =========================================
     * TEST 4: COMPLEX IMPULSE
     * Ilk ornek: 100 + 200j
     * Diger ornekler: 0
     * ========================================= */

    for (int i = 0; i < FFT_SIZE; i++) {
        input_re[i] = (i == 0) ? 100 : 0;
        input_im[i] = (i == 0) ? 200 : 0;

        expected_re[i] = 100;
        expected_im[i] = 200;
    }

    errors += run_test(
        "COMPLEX IMPULSE TEST",
        input_re,
        input_im,
        expected_re,
        expected_im
    );

    printf("\n=== FINAL RESULT ===\n");

    if (errors == 0) {
        printf("ALL FFT32 TESTS PASSED\n");
        return 0;
    }

    printf("TOTAL OUTPUT ERRORS: %d\n", errors);
    return 1;
}