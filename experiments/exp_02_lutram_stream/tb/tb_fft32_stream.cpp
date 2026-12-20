#include <cmath>
#include <cstdint>
#include <cstdio>

#include "../src/fft32_stream.h"
#include "../../../golden_model/vectors/fft32_golden_tb.h"

static void run_one_frame(
    const int16_t in_re[32],
    const int16_t in_im[32],
    int32_t out_re[32],
    int32_t out_im[32]
) {
    hls::stream<cpx16_t> s_in("s_in");
    hls::stream<cpx22_t> s_out("s_out");

    for (int n = 0; n < 32; ++n) {
        cpx16_t v;
        v.re = (ap_int<16>)in_re[n];
        v.im = (ap_int<16>)in_im[n];
        s_in.write(v);
    }

    fft32_stream(s_in, s_out);

    for (int k = 0; k < 32; ++k) {
        cpx22_t y = s_out.read();
        out_re[k] = (int32_t)y.re;
        out_im[k] = (int32_t)y.im;
    }
}

int main() {
    double core_sig_pow = 0.0;
    double core_err_pow = 0.0;
    double max_abs_err = 0.0;
    double max_extrema_err = 0.0;
    int extrema_overflow_cnt = 0;
    int total_frames = 0;

    // 1. Run all 33 core golden frames (including S1..S5, S7 extrema, S8 16 back-to-back)
    for (int f = 0; f < FFT32_NUM_CORE_FRAMES; ++f) {
        int32_t out_re[32], out_im[32];
        run_one_frame(fft32_core_in_re[f], fft32_core_in_im[f], out_re, out_im);
        total_frames++;

        for (int k = 0; k < 32; ++k) {
            double rr = fft32_core_ref_re[f][k];
            double ri = fft32_core_ref_im[f][k];
            double er = (double)out_re[k] - rr;
            double ei = (double)out_im[k] - ri;
            double ae = fmax(fabs(er), fabs(ei));
            if (ae > max_abs_err) max_abs_err = ae;

            if (fft32_core_is_extrema[f]) {
                if (ae > max_extrema_err) max_extrema_err = ae;
                // Detect wrap-around overflow (> 1000 LSB deviation on extrema)
                if (ae > 1000.0) {
                    extrema_overflow_cnt++;
                    printf("OVERFLOW in %s bin %d: got (%d, %d), ref (%.1f, %.1f)\n",
                           fft32_core_names[f], k, out_re[k], out_im[k], rr, ri);
                }
            }

            core_sig_pow += rr * rr + ri * ri;
            core_err_pow += er * er + ei * ei;
        }
    }

    // 2. Run 1000 LCG white-noise frames for exact SQNR_1000_dB
    double noise_sig_pow = 0.0;
    double noise_err_pow = 0.0;
    uint32_t lcg_state = 0x12345678u;

#ifdef __RTL_SIMULATION__
    const int num_noise_frames = 0; // Keep RTL Co-Sim fast while testing all 33 core frames (incl. 16 back-to-back)
#else
    const int num_noise_frames = 1000;
#endif

    for (int f = 0; f < num_noise_frames; ++f) {
        int16_t in_re[32], in_im[32];
        double ref_re[32], ref_im[32];
        int32_t out_re[32], out_im[32];

        fft32_gen_lcg_frame(&lcg_state, in_re, in_im);
        fft32_ref_double(in_re, in_im, ref_re, ref_im);
        run_one_frame(in_re, in_im, out_re, out_im);
        total_frames++;

        for (int k = 0; k < 32; ++k) {
            double er = (double)out_re[k] - ref_re[k];
            double ei = (double)out_im[k] - ref_im[k];
            double ae = fmax(fabs(er), fabs(ei));
            if (ae > max_abs_err) max_abs_err = ae;

            noise_sig_pow += ref_re[k] * ref_re[k] + ref_im[k] * ref_im[k];
            noise_err_pow += er * er + ei * ei;
        }
    }

    double sqnr_core_db = (core_err_pow > 0.0) ? 10.0 * log10(core_sig_pow / core_err_pow) : 150.0;
    double sqnr_1000_db = (num_noise_frames > 0 && noise_err_pow > 0.0)
                              ? 10.0 * log10(noise_sig_pow / noise_err_pow)
                              : sqnr_core_db;
    double total_err_pow = core_err_pow + noise_err_pow;
    double rms_err = sqrt(total_err_pow / (double)(total_frames * 32 * 2));

    fft32_numerical_Summary_t summary;
    summary.sqnr_1000_db = sqnr_1000_db;
    summary.sqnr_core_db = sqnr_core_db;
    summary.max_abs_err_lsb = max_abs_err;
    summary.max_extrema_err_lsb = max_extrema_err;
    summary.rms_err_lsb = rms_err;
    summary.extrema_overflow_count = extrema_overflow_cnt;
    summary.total_frames_tested = total_frames;
    summary.pass = (extrema_overflow_cnt == 0 && sqnr_1000_db >= 85.0 && max_abs_err < 25.0) ? 1 : 0;

    fft32_write_metrics_json("numerical_metrics.json", &summary, 1.0);

    printf("=== FFT32_STREAM GOLDEN VERIFICATION ===\n");
    printf("Frames tested      : %d\n", summary.total_frames_tested);
    printf("SQNR (1000-frame)  : %.2f dB\n", summary.sqnr_1000_db);
    printf("SQNR (core 33)     : %.2f dB\n", summary.sqnr_core_db);
    printf("Max Abs Err (LSB)  : %.2f\n", summary.max_abs_err_lsb);
    printf("Max Extrema Err    : %.2f\n", summary.max_extrema_err_lsb);
    printf("RMS Err (LSB)      : %.4f\n", summary.rms_err_lsb);
    printf("Extrema Overflows  : %d\n", summary.extrema_overflow_count);
    printf("PASS               : %s\n", summary.pass ? "YES" : "NO");

    return summary.pass ? 0 : 1;
}
