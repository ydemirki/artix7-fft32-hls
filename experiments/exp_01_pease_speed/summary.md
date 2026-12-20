# Experiment 01 (`exp_01_pease_speed`) — Ultra-Low-Latency DIF `4x8` Pipeline

## 1. Architectural Hypothesis & First-Principles Decomposition
To beat `exp_00_baseline_v62` (`383.46 ns`, `42 cyc @ 9.13 ns`, `5,978 LUT`, `16 DSP`, `91.30 dB` SQNR) on an identical `8x_parallel_ap_memory` (`cyclic factor=8`) interface, we replaced Baseline-V6.2's dynamic 4-butterfly in-place crossbar (`64` sparsemuxes, `8` stall bubbles, `92.9%` routing delay) with a **DIF Mixed-Radix 4x8 Static-Wire 8-Lane Pipeline**:

$$X[4 k_2 + k_1] = \sum_{n_2=0}^{7} W_8^{n_2 k_2} \left( W_{32}^{n_2 k_1} \sum_{n_1=0}^{3} x[8 n_1 + n_2] \, W_4^{n_1 k_1} \right)$$

Key silicon-aligned optimizations on `xc7a35t-cpg236-1`:
1. **On-the-Fly Radix-4 Input Stage:** First-half sums (`x0 +- x2`, `x1 +- x3`) are computed during `INPUT_LOAD` cycles `g=2, 3`, eliminating 64 top-level add/subs and ~2,500 FFs.
2. **Exact Bit-Growth Datapath:** `ap_int<16> -> ap_int<17> -> ap_int<19> -> ap_int<20> -> ap_int<21> -> ap_int<22>` guarantees zero overflow on all `[-32768, +32767]` phase-aligned extrema while keeping every multiplier operand well within `DSP48E1` (`25s x 18s`).
3. **Fused `DSP48E1` MACCs + C-Port Rounding:** Replacing `/ 16384` truncation with `(prod + 8192) >> 14` and removing explicit `op=mul` barriers allowed Vitis HLS to fuse all 30 DSPs into `mac_muladd`, `mac_mulsub`, `ama_addmuladd`, and `ama_submuladd` chains (`0` fabric 34-bit adders, `+2.07 dB` SQNR gain).
4. **Trivial / $\pm 45^\circ$ Specialization:** `n2=0` uses 0 DSPs; `n2=4`, $W_8^1$, and $W_8^3$ each use only 2 DSPs (`ama_addmuladd`/`ama_submuladd` with pre-adder `xr +- xi`).
5. **100% Static Inter-Stage Wiring:** Zero dynamic crossbars, zero forwarding hazards, zero stall bubbles, and `0 F7/F8` muxes post-route.

## 2. Paper Envelope vs. Actual Vivado Post-Route Silicon

| Metric | Paper Prediction | `exp_00_baseline_v62` | `exp_01_pease_speed` (6.5ns) | `exp_01_pease_speed` (5.4ns Final) | Delta vs Baseline |
|---|---:|---:|---:|---:|---:|
| **True Latency (`ns`)** | `< 150 ns` | `383.46 ns` | `170.72 ns` | **`149.46 ns`** | **`-61.0%` (`2.57x` faster)** |
| **Co-Sim Cycles (`lat / II`)** | `~20–28` | `42 / 43` | `28 / 29` | **`28 / 29`** | **`-33.3%` cycles** |
| **Post-Route `T_clk` (`ns`)** | `5.0–6.0 ns` | `9.130 ns` | `6.097 ns` | **`5.338 ns`** | **`+71.0%` Fmax (`187.34 MHz`)** |
| **Post-Route WNS (`ns`)** | `>= 0` | `+0.870 ns` | `+0.403 ns` | **`+0.062 ns`** | **Timing Met** |
| **Critical Path Route %** | `< 55%` | `92.9%` (`8.43 ns`) | `50.4%` (`2.91 ns`) | **`46.3%` (`2.31 ns`)** | **`-72.6%` net delay** |
| **Post-Route LUT Total** | `2,200–3,500` | `5,978` | `3,257` | **`3,247`** (`3221+26`) | **`-45.7%` LUT** |
| **Post-Route FF** | `~4,500` | `5,698` | `4,699` | **`5,031`** | **`-11.7%` FF** |
| **DSP48E1** | `30` | `16` | `30` | **`30`** (33.3%) | `+14 DSP` |
| **BRAM_18K** | `0` | `0` | `0` | **`0`** | `0` |
| **SQNR 1000-Frame (`dB`)** | `~93.5 dB` | `91.30 dB` | `93.37 dB` | **`93.37 dB`** (`94.11` core) | **`+2.07 dB`** |
| **Extrema Overflow** | `0` | `0` | `0` | **`0`** (`max 20.88 LSB`) | **PASS** |

## 3. Timing & Synthesis Optimization Notes
1. **Synthesis Optimization:** Initial `BIND_OP op=mul impl=dsp` pragmas prevented `DSP48E1` post-adder fusion (emitting 24 fabric 34-bit adders), and computing Radix-4 sums inside `COMPUTE_K1` hoisted 64 add/subs to top-level. Removing `op=mul` pragmas and folding Stage 1 into `INPUT_LOAD` cut HLS FF from `8,914 -> 6,376` and fused all 30 DSPs into `mac_muladd`/`ama_addmuladd`.
2. **Post-Route Timing Optimization:** At `6.5 ns`, Vivado closed at `6.097 ns` (`170.72 ns` True Latency) with `INPUT_LOAD`'s `icmp_ln133` (`g==2`) showing `70.6%` route delay and Substage 3b+3c chaining 2x 22-bit carry chains. Replacing `(g == 2u)` with `(g & 1u) == 0u` and tightening the clock to `5.4 ns` pushed Vivado Post-Route to **`5.338 ns` (`187.34 MHz`, `WNS = +0.062 ns`)**, achieving **`149.46 ns` True Latency** (`KEEP_PARETO`) with balanced logic/route (`53.7% / 46.3%`).

## 4. Next-Step Optimization Headroom
- Top critical path is now purely Stage 3b+3c's 2 cascaded 22-bit adders (`4.975 ns` data path, `CARRY4=5..7`). Inserting a 1-cycle register barrier between Substage 3b and 3c (or adding `DATAFLOW` across `INPUT_LOAD -> COMPUTE_K1 -> OUTPUT_STORE` for `II=4..8` back-to-back throughput) can push `Fmax > 220 MHz` (`T_clk ~ 4.4 ns`) and True Latency to `~125 ns`.
