#include <stdint.h>
#include <stdio.h>

#define FFT_SIZE 32

/* butterfly.c ile ayni fonksiyon bildirimi */
void butterfly(
    int32_t a_re, int32_t a_im,
    int32_t b_re, int32_t b_im,
    int16_t w_re, int16_t w_im,
    int32_t *y0_re, int32_t *y0_im,
    int32_t *y1_re, int32_t *y1_im
);

/*
 * W32^k katsayilari, k = 0..15.
 * Gercek katsayi = tablodaki deger / 16384.
 */
static const int16_t twiddle_re[16] = {
     16384,  16069,  15137,  13623,
     11585,   9102,   6270,   3196,
         0,  -3196,  -6270,  -9102,
    -11585, -13623, -15137, -16069
};

static const int16_t twiddle_im[16] = {
         0,  -3196,  -6270,  -9102,
    -11585, -13623, -15137, -16069,
    -16384, -16069, -15137, -13623,
    -11585,  -9102,  -6270,  -3196
};

/*
 * Beklenen sonuclar:
 * - input[i] = i
 * - yukaridaki sabit noktali katsayilar
 * - kompleks carpimdan sonra /16384
 * - C tamsayi bolmesinin sifira dogru kesmesi
 * icin gecerlidir.
 */
static const int32_t expected_re[5][FFT_SIZE] = {
    /* Asama 1 */
    {
        16, -16, 32, -16, 24, -16, 40, -16,
        20, -16, 36, -16, 28, -16, 44, -16,
        18, -16, 34, -16, 26, -16, 42, -16,
        22, -16, 38, -16, 30, -16, 46, -16
    },

    /* Asama 2 */
    {
        48, -16, -16, -16, 64, -16, -16, -16,
        56, -16, -16, -16, 72, -16, -16, -16,
        52, -16, -16, -16, 68, -16, -16, -16,
        60, -16, -16, -16, 76, -16, -16, -16
    },

    /* Asama 3 */
    {
        112, -16, -16, -16, -16, -16, -16, -16,
        128, -16, -16, -16, -16, -16, -16, -16,
        120, -16, -16, -16, -16, -16, -16, -16,
        136, -16, -16, -16, -16, -16, -16, -16
    },

    /* Asama 4 */
    {
        240, -16, -16, -16, -16, -16, -16, -16,
        -16, -16, -16, -16, -16, -16, -16, -16,
        256, -16, -16, -16, -16, -16, -16, -16,
        -16, -16, -16, -16, -16, -16, -16, -16
    },

    /* Asama 5 */
    {
        496, -16, -16, -16, -16, -16, -16, -16,
        -16, -16, -16, -16, -16, -16, -16, -16,
        -16, -16, -16, -16, -16, -16, -16, -16,
        -16, -16, -16, -16, -16, -16, -16, -16
    }
};

static const int32_t expected_im[5][FFT_SIZE] = {
    /* Asama 1 */
    {0},

    /* Asama 2 */
    {
        0, 16, 0, -16, 0, 16, 0, -16,
        0, 16, 0, -16, 0, 16, 0, -16,
        0, 16, 0, -16, 0, 16, 0, -16,
        0, 16, 0, -16, 0, 16, 0, -16
    },

    /* Asama 3 */
    {
        0, 38, 16, 6, 0, -6, -16, -38,
        0, 38, 16, 6, 0, -6, -16, -38,
        0, 38, 16, 6, 0, -6, -16, -38,
        0, 38, 16, 6, 0, -6, -16, -38
    },

    /* Asama 4 */
    {
        0, 79, 38, 23, 16, 11, 6, 3,
        0, -3, -6, -11, -16, -23, -38, -79,
        0, 79, 38, 23, 16, 11, 6, 3,
        0, -3, -6, -11, -16, -23, -38, -79
    },

    /* Asama 5 */
    {
        0, 159, 79, 51, 38, 30, 23, 19,
        16, 13, 11, 8, 6, 5, 3, 1,
        0, -1, -3, -5, -6, -8, -11, -13,
        -16, -19, -23, -30, -38, -51, -79, -159
    }
};

/* =========================================
 * BIT-REVERSAL VE BES FFT ASAMASI
 * ========================================= */

static int test_fft_stages(void)
{
    int16_t input[FFT_SIZE];
    int32_t buffer_re[FFT_SIZE] = {0};
    int32_t buffer_im[FFT_SIZE] = {0};
    int errors = 0;

    const int32_t expected_order[FFT_SIZE] = {
         0, 16,  8, 24,  4, 20, 12, 28,
         2, 18, 10, 26,  6, 22, 14, 30,
         1, 17,  9, 25,  5, 21, 13, 29,
         3, 19, 11, 27,  7, 23, 15, 31
    };

    /* 1. Girisleri hazirla */
    for (int i = 0; i < FFT_SIZE; i++) {
        input[i] = (int16_t)i;
    }

    /* 2. Bit-reversal yerlesimi */
    for (int i = 0; i < FFT_SIZE; i++) {
        unsigned int address = (unsigned int)i;
        unsigned int reversed = 0;

        for (int bit = 0; bit < 5; bit++) {
            reversed = (reversed << 1) | (address & 1u);
            address = address >> 1;
        }

        buffer_re[reversed] = input[i];
    }

    printf("\n=== BIT-REVERSAL TEST ===\n");

    for (int i = 0; i < FFT_SIZE; i++) {
        printf(
            "buffer_re[%2d] = %2ld",
            i,
            (long)buffer_re[i]
        );

        if (buffer_re[i] != expected_order[i]) {
            printf(
                "  FAIL: expected %ld\n",
                (long)expected_order[i]
            );
            errors++;
        } else {
            printf("  PASS\n");
        }
    }

    if (errors != 0) {
        printf("BIT-REVERSAL ERRORS: %d\n", errors);
        return errors;
    }

    printf("BIT-REVERSAL TEST PASSED\n");

    /* 3. Bes FFT asamasini sirayla calistir */
    for (int stage = 1; stage <= 5; stage++) {

        /* Grup buyuklukleri: 2, 4, 8, 16, 32 */
        int group_size = 1 << stage;

        /* Eslesen adres uzakliklari: 1, 2, 4, 8, 16 */
        int half = group_size / 2;

        /* W32 tablosunda ilerleme miktari */
        int twiddle_step = FFT_SIZE / group_size;

        printf("\n=== FFT STAGE %d ===\n", stage);

        printf(
            "Group size = %d, pair distance = %d\n",
            group_size,
            half
        );

        for (int base = 0; base < FFT_SIZE;
             base += group_size) {

            for (int offset = 0; offset < half; offset++) {
                int first = base + offset;
                int second = first + half;

                int twiddle_index = offset * twiddle_step;

                int32_t y0_re = 0;
                int32_t y0_im = 0;
                int32_t y1_re = 0;
                int32_t y1_im = 0;

                butterfly(
                    buffer_re[first],
                    buffer_im[first],
                    buffer_re[second],
                    buffer_im[second],
                    twiddle_re[twiddle_index],
                    twiddle_im[twiddle_index],
                    &y0_re,
                    &y0_im,
                    &y1_re,
                    &y1_im
                );

                printf(
                    "Pair (%2d, %2d), W32 index=%2d: "
                    "y0=(%ld, %ld), y1=(%ld, %ld)\n",
                    first,
                    second,
                    twiddle_index,
                    (long)y0_re,
                    (long)y0_im,
                    (long)y1_re,
                    (long)y1_im
                );

                /* Iki sonuc hesaplandiktan sonra geri yaz */
                buffer_re[first]  = y0_re;
                buffer_im[first]  = y0_im;
                buffer_re[second] = y1_re;
                buffer_im[second] = y1_im;
            }
        }

        /* Asama sonucunu cevap anahtariyla karsilastir */
        for (int i = 0; i < FFT_SIZE; i++) {
            if (buffer_re[i] != expected_re[stage - 1][i] ||
                buffer_im[i] != expected_im[stage - 1][i]) {

                printf(
                    "FAIL: stage %d, index %d, "
                    "result=(%ld, %ld), expected=(%ld, %ld)\n",
                    stage,
                    i,
                    (long)buffer_re[i],
                    (long)buffer_im[i],
                    (long)expected_re[stage - 1][i],
                    (long)expected_im[stage - 1][i]
                );

                errors++;
            }
        }

        if (errors != 0) {
            printf(
                "FFT STAGE %d ERRORS: %d\n",
                stage,
                errors
            );
            return errors;
        }

        printf("FFT STAGE %d TEST PASSED\n", stage);
    }

    /* 4. Son FFT ciktilarini yazdir */
    printf("\n=== FINAL 32-POINT FFT RESULT ===\n");

    for (int k = 0; k < FFT_SIZE; k++) {
        printf(
            "X[%2d] = (%ld, %ld)\n",
            k,
            (long)buffer_re[k],
            (long)buffer_im[k]
        );
    }

    return errors;
}

/* =========================================
 * BES BAGIMSIZ BUTTERFLY TESTI
 * ========================================= */

static int test_butterfly(void)
{
    /* a_re, a_im, b_re, b_im, w_re, w_im */
    const int32_t inputs[5][6] = {
        { 16384,     0,   8192,    0, 16384,      0 },
        { 16384,     0,   8192,    0,     0, -16384 },
        {  4096, -8192,   8192, 4096,     0, -16384 },
        {-32768,     0, -32768,    0, 16384,      0 },
        { 60000,     0,  40000,    0, 16384,      0 }
    };

    /* y0_re, y0_im, y1_re, y1_im */
    const int32_t expected[5][4] = {
        { 24576,      0,  8192,    0 },
        { 16384,  -8192, 16384, 8192 },
        {  8192, -16384,     0,    0 },
        {-65536,      0,     0,    0 },
        {100000,      0, 20000,    0 }
    };

    int errors = 0;

    printf("\n=== BUTTERFLY TESTS ===\n");

    for (int i = 0; i < 5; i++) {
        int32_t y0_re = 0;
        int32_t y0_im = 0;
        int32_t y1_re = 0;
        int32_t y1_im = 0;

        butterfly(
            inputs[i][0],
            inputs[i][1],
            inputs[i][2],
            inputs[i][3],
            (int16_t)inputs[i][4],
            (int16_t)inputs[i][5],
            &y0_re,
            &y0_im,
            &y1_re,
            &y1_im
        );

        printf(
            "Test %d: y0=(%ld, %ld), y1=(%ld, %ld)\n",
            i + 1,
            (long)y0_re,
            (long)y0_im,
            (long)y1_re,
            (long)y1_im
        );

        if (y0_re != expected[i][0] ||
            y0_im != expected[i][1] ||
            y1_re != expected[i][2] ||
            y1_im != expected[i][3]) {

            printf(
                "FAIL: expected y0=(%ld, %ld), "
                "y1=(%ld, %ld)\n",
                (long)expected[i][0],
                (long)expected[i][1],
                (long)expected[i][2],
                (long)expected[i][3]
            );

            errors++;
        } else {
            printf("PASS\n");
        }
    }

    return errors;
}

/* =========================================
 * ANA TEST PROGRAMI
 * ========================================= */

int main(void)
{
    int errors = 0;

    errors += test_fft_stages();
    errors += test_butterfly();

    printf("\n=== FINAL RESULT ===\n");

    if (errors == 0) {
        printf("ALL TESTS PASSED\n");
        return 0;
    }

    printf("TOTAL ERRORS: %d\n", errors);
    return 1;
}