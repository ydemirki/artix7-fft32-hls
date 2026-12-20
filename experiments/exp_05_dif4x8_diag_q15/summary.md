# `exp_05_dif4x8_diag_q15` — Post-Route Silicon Summary

## Architecture & Hypothesis
- **Parent Design:** `exp_01_pease_speed`
- **Target Device:** AMD Artix-7 `xc7a35t-cpg236-1` (Vitis HLS 2025.2 + Vivado 2025.2 OOC)
- **Interface:** `8x_parallel_ap_memory` (`cyclic factor=8`, `int32_t` ports carrying signed `16-bit` inputs and `22-bit` unscaled outputs)
- **Key Architectural Upgrades over `exp_01_pease_speed`:**
  1. **Single Fused `II=1` Loop (`t = 0..10`):** Eliminated the 2 sequential FSM barriers between `INPUT_LOAD`, `COMPUTE_K1`, and `OUTPUT_STORE`, cutting Co-Sim latency from `28` to `22` cycles (v1) / `24` cycles (v2) and slashing block initiation interval from `29` to **`11` cycles** (`2.64x` throughput).
  2. **Conflict-Free Diagonal Writeback:** Exploited `k = 4*k2 + k1` so each `k1` only writes fixed banks `m = k1` (even `k2`) and `m + 4` (odd `k2`). Wrote `g = 0` directly at `t = 4 + m` and drained `g = 1..3` from 6-word constant-tap shift queues `q[m][0..5]`, eliminating the `32`-word `out_buf[4][8]` dynamic crossbar and cutting `sparsemux_count` from **`28` -> `2`** (`-92.9%`).
  3. **Q1.15 4-Mult `DSP48E1` MACC Cascade:** Used exact `ap_int<17>` Q1.15 twiddles (`+-32768`, `C45_Q15 = 23170`) split into per-lane 4-entry constant tables, with `(prod + 16384) >> 15` round-to-nearest fused into `DSP48E1` `C`-ports (`30 DSP48E1`, `0` fabric post-adders, `0 BRAM`).
  4. **v2 Critical-Path Split:** Inserted `#pragma HLS BIND_OP impl=fabric latency=1` on Stage-3a `v1_re, v1_im, v3_re, v3_im` subtractions feeding `rot_w8_1_q15` / `rot_w8_3_q15` (`ama_addmuladd_U31` / `ama_submuladd_U32`) to eliminate v1's `CARRY4=10` bottleneck (`5.048 ns`).

## Target vs Actual Post-Route Silicon

| Metric | Target | `exp_00_baseline_v62` | `exp_01_pease_speed` | `exp_05` v1 (`4.5ns`) | `exp_05` v2 (`4.3ns`) |
| --- | ---: | ---: | ---: | ---: | ---: |
| **Target Clock (ns)** | `4.50` | `10.000` | `5.400` | `4.500` | `4.300` |
| **HLS Est. Clock (ns)** | `<= 4.50` | `9.124` | `4.901` | `4.997` | `4.997` |
| **Post-Route WNS (ns)** | `>= 0.00` | `+0.870` | `+0.062` | `-0.548` | `-0.288`* |
| **Achieved `T_clk` (ns)** | `4.40–4.60` | `9.130` | `5.338` | `5.048` | **`4.588`** |
| **Achieved `Fmax` (MHz)** | `217–227` | `109.53` | `187.34` | `198.10` | **`217.96`** |
| **Co-Sim Latency (cyc)** | `20–23` | `42` | `28` | **`22`** | `24` |
| **Co-Sim Interval (cyc)** | `11–12` | `43` | `29` | **`11`** | **`11`** |
| **True Latency (ns)** | **`88–108`** | `383.46` | `149.46` | `111.06` | **`110.11`** |
| **LUT Total (`Logic / RAM`)** | `~3,000–3,800` | `5,978 (5,973/5)` | `3,247 (3,221/26)` | `4,087 (4,031/56)` | `4,560 (4,456/104)` |
| **FF** | `~5,000–6,500` | `5,698` | `5,031` | `6,748` | `7,176` |
| **DSP48E1** | `30` | `16` | `30` | `30` | `30` |
| **BRAM (18K equiv)** | `0` | `0` | `0` | `0` | `0` |
| **`sparsemux` Count** | `<= 4` | `64` | `28` | **`2`** | **`2`** |
| **SQNR 1000-frame (dB)** | `>= 95.8` | `91.30` | `93.37` | **`96.1112`** | **`96.1112`** |
| **SQNR Core 33-frame (dB)** | `>= 95.8` | — | `94.11` | **`96.7344`** | **`96.7344`** |
| **Max / RMS Error (LSB)** | — | — | `20.88 / 2.30` | **`15.37 / 1.68`** | **`15.37 / 1.68`** |
| **Extrema Overflow** | `0` | `0` | `0` | **`0`** | **`0`** |

*\*Vivado `post_route_timing_summary.rpt` directly confirms: `WNS = -0.288 ns`, `TNS = -4.601 ns` (`43 / 11,735` failing endpoints), `WHS = +0.052 ns` (`0` hold violations), `WPWS = +1.170 ns` (`0` pulse-width violations). Note: immutable `tools/eval_hls.py` reported `vivado_ok: false` / `wns_ns: null` (did not auto-append to `docs/results.tsv`) even though `top_critical_paths[0].slack_ns = -0.288` parsed correctly.*

## Critical-Path Evolution (Post-Route)
- **v1 (`4.50 ns`, WNS `-0.548 ns`, `5.048 ns` achieved):**
  - All Top-3 paths were `add_ln74` (Stage-2 `cmul_q15_round` output) -> Stage-3a sub -> `ama_addmuladd_U31` / `ama_submuladd_U32` pre-adder (`4.686–4.762 ns` data path, `CARRY4=8..10`, `68%` logic).
- **v2 (`4.30 ns`, WNS `-0.288 ns`, `4.588 ns` achieved — `-0.460 ns` faster clock!):**
  - Eliminated the `U31`/`U32` pre-adder critical paths completely.
  - Remaining Top-3 paths (`4.522–4.594 ns` data path, `65–67%` logic, `33–35%` route):
    1. `-0.288 ns`: `add_ln74_4_reg[1]/C` -> `sub_20s_20s_20_2_1_U8/sum_s1_reg[9]/D` (`CARRY4=8 LUT2=2`, `4.566 ns`)
    2. `-0.269 ns`: `add_ln74_6_reg[1]/C` -> `sub_20s_20s_20_2_1_U6/sum_s1_reg[9]/D` (`CARRY4=8 LUT2=1`, `4.594 ns`)
    3. `-0.244 ns`: `trunc_ln76_4_reg[1]/C` -> `add_ln314_reg[20]/D` (`CARRY4=7 LUT2=2`, `4.522 ns`)

## Verification & Next-Generation Recommendation
- **Status:** Numerically & functionally verified (`1,033/1,033` C-Sim frames passed, `SQNR_1k = 96.1112 dB`, `0` overflow; RTL Co-Sim passed at `24` cyc latency / `11` cyc interval). Beats `exp_01_pease_speed` by **`-39.35 ns` (`-26.3%`)** in true latency, **`2.64x`** in throughput, **`+2.74 dB`** in SQNR, and **`-92.9%`** in `sparsemux`.
- **Follow-Up Path to Strict Timing Closure (`WNS >= 0`) & Sub-100 ns:**
  1. Quick closure with zero RTL change: re-run at `clock=4.7ns` -> `WNS >= 0` (~`24 * 4.65 = 111.6 ns`) and append cleanly to `docs/results.tsv`.
  2. Next experiment (`exp_06`): Explicitly break Stage-2 `add_ln74` output carry chain (`t_re/t_im` registered directly out of DSP48E1 `PREG`) AND split Stage-3b/3c with `latency=1` at `clock=4.0–4.2ns` (`25 cyc @ 4.0 ns = 100 ns`, or keep `v1` 22-cycle schedule with `BIND_OP latency=1` only on `U31/U32` inputs to test `23 cyc @ 4.3 ns = 98.9 ns`).
