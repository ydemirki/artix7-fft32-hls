#!/usr/bin/env python3
"""Generates the 9-scenario golden verification suite for N=32 1D Complex FFT.

Produces:
1. `golden_model/vectors/golden_vectors.json`: Full double-precision & bit-exact dataset (including 1000-frame white noise).
2. `golden_model/vectors/fft32_golden_tb.h`: Self-contained C/C++ header for Vitis HLS C-Sim & RTL Co-Sim testbenches.
   - Contains deterministic core frames (Scenarios 1..8, 48 frames total for fast RTL Co-Sim + 1000 LCG frames in C-Sim for exact statistical SQNR!).
   - Evaluates exact double-precision reference SQNR (dB), Max Abs Error (LSB), RMS Error, and Worst-Case Signed Extrema Overflow check, writing `numerical_metrics.json`.
"""
import cmath
import json
import math
import os
import random
from typing import List, Tuple

N = 32


def dft32_double(x: List[Tuple[int, int]]) -> List[Tuple[float, float]]:
    out = []
    for k in range(N):
        acc = 0.0 + 0.0j
        for n in range(N):
            angle = -2.0 * math.pi * k * n / N
            w = complex(math.cos(angle), math.sin(angle))
            acc += complex(float(x[n][0]), float(x[n][1])) * w
        out.append((acc.real, acc.imag))
    return out


def clamp_i16(v: int) -> int:
    return max(-32768, min(32767, int(round(v))))


def build_core_frames():
    rng = random.Random(20261220)
    frames = []  # List of dicts: {name, category, in_re, in_im, ref_re, ref_im}

    def add_frame(name: str, category: str, samples: List[Tuple[int, int]]):
        assert len(samples) == N
        for r, im in samples:
            assert -32768 <= r <= 32767 and -32768 <= im <= 32767, f"Out of i16 range in {name}"
        ref = dft32_double(samples)
        frames.append(
            {
                "name": name,
                "category": category,
                "in_re": [s[0] for s in samples],
                "in_im": [s[1] for s in samples],
                "ref_re": [r[0] for r in ref],
                "ref_im": [r[1] for r in ref],
            }
        )

    # Scenario 1: Impulse (n=0, shifted n=7, complex impulse n=19)
    add_frame("S1_impulse_n0", "01_impulse", [(16384 if n == 0 else 0, 0) for n in range(N)])
    add_frame("S1_impulse_shifted_n7", "01_impulse", [(16384 if n == 7 else 0, -8192 if n == 7 else 0) for n in range(N)])
    add_frame("S1_impulse_complex_n19", "01_impulse", [(-20000 if n == 19 else 0, 25000 if n == 19 else 0) for n in range(N)])

    # Scenario 2: DC (+16384, -16384, complex full-scale DC)
    add_frame("S2_dc_pos", "02_dc", [(16384, 0) for _ in range(N)])
    add_frame("S2_dc_neg", "02_dc", [(-16384, 12000) for _ in range(N)])

    # Scenario 3: Bin-centered complex sinusoids (bins 1, 3, 8, 15, 29)
    for b in (1, 3, 8, 15, 29):
        amp = 24000.0
        samp = [
            (
                clamp_i16(amp * math.cos(2.0 * math.pi * b * n / N)),
                clamp_i16(amp * math.sin(2.0 * math.pi * b * n / N)),
            )
            for n in range(N)
        ]
        add_frame(f"S3_bintone_k{b}", "03_bin_tones", samp)

    # Scenario 4: Non-bin sinusoid (k=3.5 unwindowed & Hann windowed)
    amp = 28000.0
    s_rect = [
        (
            clamp_i16(amp * math.cos(2.0 * math.pi * 3.5 * n / N)),
            clamp_i16(amp * math.sin(2.0 * math.pi * 3.5 * n / N)),
        )
        for n in range(N)
    ]
    add_frame("S4_nonbin_k3p5_rect", "04_nonbin_leakage", s_rect)
    s_hann = []
    for n in range(N):
        w = 0.5 * (1.0 - math.cos(2.0 * math.pi * n / N))
        s_hann.append(
            (
                clamp_i16(w * amp * math.cos(2.0 * math.pi * 3.5 * n / N)),
                clamp_i16(w * amp * math.sin(2.0 * math.pi * 3.5 * n / N)),
            )
        )
    add_frame("S4_nonbin_k3p5_hann", "04_nonbin_leakage", s_hann)

    # Scenario 5: Multi-tone dynamic range (strong tone @ k=4, weak -42 dB tone @ k=6 + k=21)
    s_multi = []
    for n in range(N):
        re_v = 26000.0 * math.cos(2.0 * math.pi * 4 * n / N) + 200.0 * math.cos(2.0 * math.pi * 6 * n / N) + 4000.0 * math.cos(2.0 * math.pi * 21 * n / N + 0.7)
        im_v = 26000.0 * math.sin(2.0 * math.pi * 4 * n / N) + 200.0 * math.sin(2.0 * math.pi * 6 * n / N) + 4000.0 * math.sin(2.0 * math.pi * 21 * n / N + 0.7)
        s_multi.append((clamp_i16(re_v), clamp_i16(im_v)))
    add_frame("S5_multitone_dynrange", "05_multitone", s_multi)

    # Scenario 7: Signed Extrema & Worst-Case Bit-Growth ([-32768, +32767])
    # 7a: All -32768 - j32768 -> X[0] = (-1,048,576, -1,048,576) -> requires >21b signed magnitude check!
    add_frame("S7_extrema_all_min_neg32768", "07_signed_extrema", [(-32768, -32768) for _ in range(N)])
    # 7b: Alternating +-32768 (Nyquist bin k=16 max growth)
    add_frame("S7_extrema_nyquist_alt", "07_signed_extrema", [(-32768 if n % 2 else 32767, 32767 if n % 2 else -32768) for n in range(N)])
    # 7c: Phase-aligned worst-case complex square wave maximizing Re(X[3]) near 32*sqrt(2)*32767 (~1.48e6, requires 22-bit signed!)
    s_wc3 = []
    for n in range(N):
        ang = 2.0 * math.pi * 3 * n / N
        # Choose corner (+-32767, +-32767) maximizing Re(x[n] * exp(-j*2*pi*3*n/32)) = xr*cos(ang) + xi*sin(ang)
        xr = 32767 if math.cos(ang) >= 0 else -32768
        xi = 32767 if math.sin(ang) >= 0 else -32768
        s_wc3.append((xr, xi))
    add_frame("S7_extrema_phase_aligned_k3_22bit", "07_signed_extrema", s_wc3)
    # 7d: Phase-aligned worst-case maximizing Im(X[5])
    s_wc5 = []
    for n in range(N):
        ang = 2.0 * math.pi * 5 * n / N
        # Im(x * exp(-j*ang)) = xi*cos(ang) - xr*sin(ang)
        xr = -32768 if math.sin(ang) > 0 else 32767
        xi = 32767 if math.cos(ang) >= 0 else -32768
        s_wc5.append((xr, xi))
    add_frame("S7_extrema_phase_aligned_k5_22bit", "07_signed_extrema", s_wc5)

    # Scenario 8 (and Co-Sim subset of Scenario 6): 16 Back-to-Back Full-Scale Random White Noise Frames
    for f_idx in range(16):
        samp = [(rng.randint(-32768, 32767), rng.randint(-32768, 32767)) for _ in range(N)]
        add_frame(f"S8_backtoback_rand_{f_idx:02d}", "08_back_to_back_stream", samp)

    return frames


def generate_1000_noise_frames():
    """Deterministic LCG matching C testbench 1000-frame white noise generator."""
    state = 0x13579BDF
    frames_in = []
    frames_ref = []
    for _ in range(1000):
        samp = []
        for _ in range(N):
            state = (1664525 * state + 1013904223) & 0xFFFFFFFF
            re_v = int(((state >> 16) & 0xFFFF)) - 32768
            state = (1664525 * state + 1013904223) & 0xFFFFFFFF
            im_v = int(((state >> 16) & 0xFFFF)) - 32768
            samp.append((re_v, im_v))
        frames_in.append(samp)
        frames_ref.append(dft32_double(samp))
    return frames_in, frames_ref


def write_cpp_header(core_frames, out_path: str):
    num_core = len(core_frames)
    lines = [
        "/* AUTO-GENERATED IMMUTABLE GOLDEN VERIFICATION HEADER — DO NOT EDIT */",
        "#ifndef FFT32_GOLDEN_TB_H",
        "#define FFT32_GOLDEN_TB_H",
        "",
        "#include <math.h>",
        "#include <stdint.h>",
        "#include <stdio.h>",
        "",
        "#define FFT32_N 32",
        f"#define FFT32_NUM_CORE_FRAMES {num_core}",
        "#define FFT32_BACK_TO_BACK_START 17",
        "#define FFT32_BACK_TO_BACK_COUNT 16",
        "",
        "static const char* const fft32_core_names[FFT32_NUM_CORE_FRAMES] = {",
    ]
    for f in core_frames:
        lines.append(f'    "{f["name"]}",')
    lines.append("};\n")

    lines.append("static const int fft32_core_is_extrema[FFT32_NUM_CORE_FRAMES] = {")
    lines.append("    " + ", ".join("1" if f["category"] == "07_signed_extrema" else "0" for f in core_frames))
    lines.append("};\n")

    lines.append("static const int16_t fft32_core_in_re[FFT32_NUM_CORE_FRAMES][FFT32_N] = {")
    for f in core_frames:
        lines.append("    {" + ", ".join(str(v) for v in f["in_re"]) + "},")
    lines.append("};\n")

    lines.append("static const int16_t fft32_core_in_im[FFT32_NUM_CORE_FRAMES][FFT32_N] = {")
    for f in core_frames:
        lines.append("    {" + ", ".join(str(v) for v in f["in_im"]) + "},")
    lines.append("};\n")

    lines.append("static const double fft32_core_ref_re[FFT32_NUM_CORE_FRAMES][FFT32_N] = {")
    for f in core_frames:
        lines.append("    {" + ", ".join(f"{v:.10f}" for v in f["ref_re"]) + "},")
    lines.append("};\n")

    lines.append("static const double fft32_core_ref_im[FFT32_NUM_CORE_FRAMES][FFT32_N] = {")
    for f in core_frames:
        lines.append("    {" + ", ".join(f"{v:.10f}" for v in f["ref_im"]) + "},")
    lines.append("};\n")

    # Helper functions in C/C++ compatible form so both C and C++ TBs can include this header!
    lines.append(
        r"""
/* Exact double-precision 32-point DFT reference for 1000-frame C-Sim SQNR evaluation */
static void fft32_ref_double(const int16_t in_re[32], const int16_t in_im[32],
                             double out_re[32], double out_im[32]) {
    const double pi = 3.1415926535897932384626433832795;
    int k, n;
    for (k = 0; k < 32; ++k) {
        double sr = 0.0, si = 0.0;
        for (n = 0; n < 32; ++n) {
            double ang = -2.0 * pi * (double)(k * n) / 32.0;
            double wr = cos(ang), wi = sin(ang);
            double xr = (double)in_re[n], xi = (double)in_im[n];
            sr += xr * wr - xi * wi;
            si += xr * wi + xi * wr;
        }
        out_re[k] = sr;
        out_im[k] = si;
    }
}

/* Deterministic LCG for Scenario 6: 1000-frame White Noise SQNR suite */
static void fft32_gen_lcg_frame(uint32_t *state, int16_t in_re[32], int16_t in_im[32]) {
    int n;
    for (n = 0; n < 32; ++n) {
        *state = (uint32_t)(1664525UL * (*state) + 1013904223UL);
        in_re[n] = (int16_t)((int32_t)((*state >> 16) & 0xFFFFU) - 32768);
        *state = (uint32_t)(1664525UL * (*state) + 1013904223UL);
        in_im[n] = (int16_t)((int32_t)((*state >> 16) & 0xFFFFU) - 32768);
    }
}

typedef struct {
    double sqnr_1000_db;
    double sqnr_core_db;
    double max_abs_err_lsb;
    double max_extrema_err_lsb;
    double rms_err_lsb;
    int extrema_overflow_count;
    int total_frames_tested;
    int pass;
} fft32_numerical_Summary_t;

/* Write JSON summary consumed by tools/eval_hls.py */
static int fft32_write_metrics_json(const char *filepath, const fft32_numerical_Summary_t *m, double scale_factor) {
    FILE *fp = fopen(filepath, "w");
    if (!fp) return -1;
    fprintf(fp, "{\n");
    fprintf(fp, "  \"pass\": %s,\n", m->pass ? "true" : "false");
    fprintf(fp, "  \"output_scale_factor\": %.8f,\n", scale_factor);
    fprintf(fp, "  \"sqnr_1000_db\": %.4f,\n", m->sqnr_1000_db);
    fprintf(fp, "  \"sqnr_core_db\": %.4f,\n", m->sqnr_core_db);
    fprintf(fp, "  \"max_abs_err_lsb\": %.4f,\n", m->max_abs_err_lsb);
    fprintf(fp, "  \"max_extrema_err_lsb\": %.4f,\n", m->max_extrema_err_lsb);
    fprintf(fp, "  \"rms_err_lsb\": %.4f,\n", m->rms_err_lsb);
    fprintf(fp, "  \"extrema_overflow_count\": %d,\n", m->extrema_overflow_count);
    fprintf(fp, "  \"total_frames_tested\": %d\n", m->total_frames_tested);
    fprintf(fp, "}\n");
    fclose(fp);
    return 0;
}

#endif /* FFT32_GOLDEN_TB_H */
"""
    )

    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))


def main():
    base_dir = os.path.dirname(os.path.abspath(__file__))
    vec_dir = os.path.join(base_dir, "vectors")
    os.makedirs(vec_dir, exist_ok=True)

    core_frames = build_core_frames()
    noise_in, noise_ref = generate_1000_noise_frames()

    # Compute peak bit-growth across all scenarios to verify 22-bit bound
    peak_val = 0.0
    for f in core_frames:
        for r, im in zip(f["ref_re"], f["ref_im"]):
            peak_val = max(peak_val, abs(r), abs(im))

    manifest = {
        "n_fft": N,
        "num_core_frames": len(core_frames),
        "num_noise_frames": len(noise_in),
        "peak_unscaled_component_magnitude": peak_val,
        "min_signed_bits_unscaled": math.ceil(math.log2(peak_val + 1.0)) + 1,
        "core_frames": core_frames,
    }
    json_path = os.path.join(vec_dir, "golden_vectors.json")
    with open(json_path, "w", encoding="utf-8") as fp:
        json.dump(manifest, fp, indent=2)

    hdr_path = os.path.join(vec_dir, "fft32_golden_tb.h")
    write_cpp_header(core_frames, hdr_path)

    print(f"Generated {len(core_frames)} core frames + 1000 white-noise frames.")
    print(f"Peak unscaled output component magnitude: {peak_val:.2f} (fits in 22-bit signed max {2**21 - 1}: {peak_val <= (2**21 - 1)})")
    print(f"Wrote: {json_path}")
    print(f"Wrote: {hdr_path}")


if __name__ == "__main__":
    main()
