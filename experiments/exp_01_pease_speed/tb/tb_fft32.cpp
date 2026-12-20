#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include "../src/fft32.h"
#include "../../../golden_model/vectors/fft32_golden_tb.h"

static void run_and_accumulate(
    const int16_t in_re_16[32],
    const int16_t in_im_16[32],
    const double ref_re[32],
    const double ref_im[32],
    int is_extrema,
    double *sig_pwr,
    double *err_pwr,
    double *max_err,
    double *max_extrema_err,
    int *extrema_overflow_cnt
) {
    int32_t in_re[32], in_im[32], out_re[32], out_im[32];
    for (int n = 0; n < 32; ++n) {
        in_re[n] = (int32_t)in_re_16[n];
        in_im[n] = (int32_t)in_im_16[n];
    }

    fft32(in_re, in_im, out_re, out_im);

    for (int k = 0; k < 32; ++k) {
        double dr = (double)out_re[k] - ref_re[k];
        double di = (double)out_im[k] - ref_im[k];
        double mag_err = sqrt(dr * dr + di * di);
        double abs_r = fabs(dr);
        double abs_i = fabs(di);
        double comp_err = (abs_r > abs_i) ? abs_r : abs_i;

        *sig_pwr += ref_re[k] * ref_re[k] + ref_im[k] * ref_im[k];
        *err_pwr += dr * dr + di * di;
        if (comp_err > *max_err) *max_err = comp_err;

        if (is_extrema) {
            if (comp_err > *max_extrema_err) *max_extrema_err = comp_err;
            /* Check for wraparound/overflow (> 1024 LSB deviation from exact double) */
            if (mag_err > 1024.0) {
                (*extrema_overflow_cnt)++;
            }
        }
    }
}

int main(void) {
    double core_sig_pwr = 0.0, core_err_pwr = 0.0;
    double noise_sig_pwr = 0.0, noise_err_pwr = 0.0;
    double max_err = 0.0, max_extrema_err = 0.0;
    int extrema_overflow_cnt = 0;

    /* 1. Run all 33 golden core frames (impulse, DC, tones, non-bin, extrema, 16x back-to-back) */
    for (int f = 0; f < FFT32_NUM_CORE_FRAMES; ++f) {
        double f_max_before = max_err;
        int ovf_before = extrema_overflow_cnt;
        run_and_accumulate(
            fft32_core_in_re[f],
            fft32_core_in_im[f],
            fft32_core_ref_re[f],
            fft32_core_ref_im[f],
            fft32_core_is_extrema[f],
            &core_sig_pwr,
            &core_err_pwr,
            &max_err,
            &max_extrema_err,
            &extrema_overflow_cnt
        );
        if (extrema_overflow_cnt > ovf_before) {
            printf("OVERFLOW in core frame %d (%s)!\n", f, fft32_core_names[f]);
        }
        (void)f_max_before;
    }

    /* 2. Run 1000-frame deterministic LCG white-noise SQNR suite */
    uint32_t lcg_state = 0x12345678UL;
    const int NUM_NOISE_FRAMES = 1000;
    for (int f = 0; f < NUM_NOISE_FRAMES; ++f) {
        int16_t n_re[32], n_im[32];
        double ref_re[32], ref_im[32];
        fft32_gen_lcg_frame(&lcg_state, n_re, n_im);
        fft32_ref_double(n_re, n_im, ref_re, ref_im);
        run_and_accumulate(
            n_re, n_im, ref_re, ref_im, 0,
            &noise_sig_pwr, &noise_err_pwr,
            &max_err, &max_extrema_err, &extrema_overflow_cnt
        );
    }

    double sqnr_core_db = (core_err_pwr > 0.0) ? 10.0 * log10(core_sig_pwr / core_err_pwr) : 999.0;
    double sqnr_1000_db = (noise_err_pwr > 0.0) ? 10.0 * log10(noise_sig_pwr / noise_err_pwr) : 999.0;
    double rms_err_lsb = sqrt(noise_err_pwr / (double)(NUM_NOISE_FRAMES * 32 * 2));

    int pass = (extrema_overflow_cnt == 0) && (sqnr_1000_db >= 85.0) && (sqnr_core_db >= 85.0);

    fft32_numerical_Summary_t summary;
    summary.sqnr_1000_db = sqnr_1000_db;
    summary.sqnr_core_db = sqnr_core_db;
    summary.max_abs_err_lsb = max_err;
    summary.max_extrema_err_lsb = max_extrema_err;
    summary.rms_err_lsb = rms_err_lsb;
    summary.extrema_overflow_count = extrema_overflow_cnt;
    summary.total_frames_tested = FFT32_NUM_CORE_FRAMES + NUM_NOISE_FRAMES;
    summary.pass = pass;

    fft32_write_metrics_json("numerical_metrics.json", &summary, 1.0);

    printf("============================================================\n");
    printf("exp_01_pease_speed Golden Verification Summary:\n");
    printf("  Core SQNR (33 frames)   : %.4f dB\n", sqnr_core_db);
    printf("  Noise SQNR (1000 frames): %.4f dB\n", sqnr_1000_db);
    printf("  Max Abs Error (LSB)     : %.4f\n", max_err);
    printf("  Max Extrema Error (LSB) : %.4f\n", max_extrema_err);
    printf("  RMS Error (LSB)         : %.4f\n", rms_err_lsb);
    printf("  Extrema Overflow Count  : %d\n", extrema_overflow_cnt);
    printf("  Status                  : %s\n", pass ? "PASS" : "FAIL");
    printf("============================================================\n");

    return pass ? 0 : 1;
}
