#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include "../src/fft32.h"
#include "../../../golden_model/vectors/fft32_golden_tb.h"

static void run_dut_frame(
    const int16_t in_re[FFT32_N],
    const int16_t in_im[FFT32_N],
    int32_t out_re[FFT32_N],
    int32_t out_im[FFT32_N]
) {
    hls::stream<cpx16_t> in_s("in_s");
    hls::stream<cpx32_t> out_s("out_s");

    for (int n = 0; n < FFT32_N; ++n) {
        cpx16_t s;
        s.re = in_re[n];
        s.im = in_im[n];
        in_s.write(s);
    }

    fft32(in_s, out_s);

    for (int k = 0; k < FFT32_N; ++k) {
        cpx32_t r = out_s.read();
        out_re[k] = r.re;
        out_im[k] = r.im;
    }
}

int main(void) {
    fft32_numerical_Summary_t summary;
    summary.sqnr_1000_db = 0.0;
    summary.sqnr_core_db = 0.0;
    summary.max_abs_err_lsb = 0.0;
    summary.max_extrema_err_lsb = 0.0;
    summary.rms_err_lsb = 0.0;
    summary.extrema_overflow_count = 0;
    summary.total_frames_tested = 0;
    summary.pass = 0;

    double core_sig_pow = 0.0;
    double core_err_pow = 0.0;
    int32_t out_re[FFT32_N];
    int32_t out_im[FFT32_N];

    // 1. Run all 33 mandatory core frames (including worst-case extrema & 16 back-to-back)
    for (int f = 0; f < FFT32_NUM_CORE_FRAMES; ++f) {
        run_dut_frame(fft32_core_in_re[f], fft32_core_in_im[f], out_re, out_im);
        summary.total_frames_tested++;

        double frame_max_err = 0.0;
        for (int k = 0; k < FFT32_N; ++k) {
            double ref_r = fft32_core_ref_re[f][k];
            double ref_i = fft32_core_ref_im[f][k];
            double er = (double)out_re[k] - ref_r;
            double ei = (double)out_im[k] - ref_i;
            double abs_er = fabs(er);
            double abs_ei = fabs(ei);
            double max_c = (abs_er > abs_ei) ? abs_er : abs_ei;

            if (max_c > frame_max_err) frame_max_err = max_c;
            if (max_c > summary.max_abs_err_lsb) summary.max_abs_err_lsb = max_c;

            if (fft32_core_is_extrema[f]) {
                if (max_c > summary.max_extrema_err_lsb) summary.max_extrema_err_lsb = max_c;
                if (max_c > 32.0) {
                    summary.extrema_overflow_count++;
                }
            }

            core_sig_pow += ref_r * ref_r + ref_i * ref_i;
            core_err_pow += er * er + ei * ei;
        }

        if (frame_max_err > 16.0) {
            printf("WARN frame %02d (%s): max_err=%.3f\n", f, fft32_core_names[f], frame_max_err);
        }
    }

    summary.sqnr_core_db = (core_err_pow > 0.0)
        ? 10.0 * log10(core_sig_pow / core_err_pow)
        : 150.0;

    // 2. Run 1000-frame LCG White Noise SQNR suite
    uint32_t lcg_state = 0x12345678UL;
    double noise_sig_pow = 0.0;
    double noise_err_pow = 0.0;
    int16_t in_re[FFT32_N];
    int16_t in_im[FFT32_N];
    double ref_re[FFT32_N];
    double ref_im[FFT32_N];

    const int NUM_NOISE_FRAMES = 1000;
    for (int f = 0; f < NUM_NOISE_FRAMES; ++f) {
        fft32_gen_lcg_frame(&lcg_state, in_re, in_im);
        fft32_ref_double(in_re, in_im, ref_re, ref_im);
        run_dut_frame(in_re, in_im, out_re, out_im);
        summary.total_frames_tested++;

        for (int k = 0; k < FFT32_N; ++k) {
            double er = (double)out_re[k] - ref_re[k];
            double ei = (double)out_im[k] - ref_im[k];
            double abs_er = fabs(er);
            double abs_ei = fabs(ei);
            double max_c = (abs_er > abs_ei) ? abs_er : abs_ei;
            if (max_c > summary.max_abs_err_lsb) summary.max_abs_err_lsb = max_c;
            noise_sig_pow += ref_re[k] * ref_re[k] + ref_im[k] * ref_im[k];
            noise_err_pow += er * er + ei * ei;
        }
    }

    summary.sqnr_1000_db = (noise_err_pow > 0.0)
        ? 10.0 * log10(noise_sig_pow / noise_err_pow)
        : 150.0;
    summary.rms_err_lsb = sqrt(noise_err_pow / (double)(NUM_NOISE_FRAMES * FFT32_N * 2));

    summary.pass = (summary.extrema_overflow_count == 0 && summary.sqnr_1000_db >= 96.0) ? 1 : 0;

    printf("=== 4-BF PEASE DIT STREAM (16-DSP, II=32 DATAFLOW) VERIFICATION ===\n");
    printf("Frames Verified:  %d (expected %d)\n", summary.total_frames_tested, FFT32_NUM_CORE_FRAMES + NUM_NOISE_FRAMES);
    printf("Core SQNR:        %.4f dB\n", summary.sqnr_core_db);
    printf("1000-Frame SQNR:  %.4f dB\n", summary.sqnr_1000_db);
    printf("Max Abs Err:      %.4f LSB\n", summary.max_abs_err_lsb);
    printf("Max Extrema Err:  %.4f LSB\n", summary.max_extrema_err_lsb);
    printf("RMS Err:          %.4f LSB\n", summary.rms_err_lsb);
    printf("Extrema Overflow: %d\n", summary.extrema_overflow_count);
    printf("Status:           %s\n", summary.pass ? "PASS" : "FAIL");

    fft32_write_metrics_json("numerical_metrics.json", &summary, 1.0);
    return summary.pass ? 0 : 1;
}
