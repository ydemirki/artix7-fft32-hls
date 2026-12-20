# Experiment `exp_03_r22sdf_miser` — Ultra-Compact 5-Stage `R22SDF` Streaming FFT

## 1. Architectural Hypothesis & First-Principles Paper Envelope

To slash `DSP48E1` (`16 -> <= 8`) and `LUT` (`5,978 -> < 1,800`) on Artix-7 `xc7a35t-cpg236-1` while maintaining `II=1` AXI4-Stream (`1 sample/clk`) processing and natural frequency order (`k = 0..31`), we designed a **single-loop lockstep 5-stage `R22SDF` (He & Torkelson 1996)** for `N = 32 = 4 x 4 x 2`:

- **Zero DATAFLOW FIFO Overhead:** All 5 SDF stages (`D = 16, 8, 4, 2, 1`), both twiddle units, and the bit-reversal reorder buffer execute in lockstep inside a single `PIPELINE II=1` loop (`TOTAL_TICKS = 85`) driven by one 7-bit counter `t`.
- **5-DSP Arithmetic Budget (100% `DSP48E1` Pre-Adder & Post-Adder Utilization):**
  - Stages 0–4 (`BF2I` / `BF2II` with trivial `-j` swaps): **0 DSP**.
  - Twiddle 1 (`W_32^{n'(k_0 + 2 k_1)}`): **Gauss 3-multiplier complex rotation** (`3 DSP48E1`, Q1.15 `ap_int<17>` ROMs, round-to-nearest `(prod + 16384) >> 15`).
  - Twiddle 2 (`W_8^{n_0(k_2 + 2 k_3)}`): Shared pre-adder rotation by `23170/32768` (`2 DSP48E1` with `D +- A` pre-adder and `+16384` post-adder).
- **Zero-Crossbar Memory & Early-Read Bit-Reversal:**
  - Stages 0 & 1 delay lines (`16 x 34b`, `8 x 38b`) and output reorder buffer (`32 x 44b`) bound to `RAM_S2P LUTRAM` (`#pragma HLS ARRAY_PARTITION off`).
  - Stages 2, 3, 4 (`4, 2, 1` words) mapped to explicit scalar FF shift registers (`0` muxes).
  - Exploiting $\max_{k \in [0..31]}(\text{bitrev}_5(k) - k) = 21$ (at $k = 3, 7$), the reorder buffer starts reading at `t = 53` (`22` cycles after Stage 4's first output at `t = 31`, guaranteeing $\ge 1$ cycle RAW margin), saving 10 cycles of latency.
- **Exact Overflow-Free Datapath:** Progressive bit-growth `16 -> 17 -> 19 -> 20 -> 21 -> 22` bits (`ap_int<22>` output) guarantees `0` overflow on worst-case phase-aligned extrema.

## 2. Paper Prediction vs. Actual Vivado Post-Route Silicon

| Metric | Baseline V6.2 (Post-Route) | Target | Run 1 (`7.0 ns`, `T=86`) | **Final (`5.5 ns`, `T=85`)** | Delta vs. Baseline |
|---|---:|---:|---:|---:|---:|
| **LUT Total** | `5,978` | `900–1,200` | `926` (`781` + `145`) | **`961` (`817` logic + `144` LUTRAM)** | **-83.9% (6.22x smaller)** |
| **FF** | `5,698` | `~1,200–1,500` | `1,291` | **`1,417`** | **-75.1% (4.02x smaller)** |
| **DSP48E1** | `16` | `5` | `5` | **`5`** | **-68.8% (3.20x fewer)** |
| **BRAM (18K)** | `0` | `0` | `0` | **`0`** | `0` |
| **F7 / F8 Muxes** | — | `0 / 0` | `0 / 0` | **`0 / 0`** | Zero wide muxes |
| **`sparsemux` Count** | `64` | `0–2` | `2` (13-LUT `W_8` mux) | **`2`** | **-96.9%** |
| **Post-Route WNS** | `+0.870 ns` @ `10.0 ns` | `> 0 ns` | `+1.596 ns` @ `7.0 ns` | **`+0.415 ns` @ `5.5 ns`** | Timing met |
| **Achieved `T_clk` / `Fmax`** | `9.130 ns` (`109.5 MHz`) | `5.0–5.5 ns` | `5.404 ns` (`185.05 MHz`) | **`5.085 ns` (`196.66 MHz`)** | **1.80x higher Fmax** |
| **Co-Sim Latency / Interval** | `42 / 43` cyc | `~95–105` cyc | `105 / 86` cyc | **`104 / 85` cyc** | `1x` stream vs `8x` parallel |
| **True Latency (`ns`)** | `383.46 ns` | `~500–550 ns` | `567.42 ns` | **`528.84 ns`** | Pareto trade-off |
| **1000-Frame SQNR** | `91.30 dB` | `~95–97 dB` | `96.16 dB` | **`96.16 dB`** | **+4.86 dB** |
| **Extrema Overflow** | `0` | `0` | `0` (1,033 frames) | **`0` (1,033 frames)** | **PASS (`KEEP_PARETO`)** |

## 3. Synthesis & Timing Optimization Insights

1. **Preventing Auto-Partition Bloat (`ARRAY_PARTITION off`):** Initial C-Synth auto-partitioned `reord[32]` into `1,408 FFs` + a 148-LUT `sparsemux_65_5_44_1_1`. Adding `#pragma HLS ARRAY_PARTITION variable=reord off` forced `RAM_S2P LUTRAM` binding, eliminating the 65-input `sparsemux` and slashing FFs by ~1,200.
2. **Post-Route Clock Tightening (`7.0 ns -> 5.5 ns`, `T=86 -> 85`):** Run 1 (`7.0 ns`) had `+1.596 ns` slack (`5.404 ns` achieved) dominated by `80.7%` routing delay on a high-fanout control net (`icmp_ln333_reg -> buf1_U/WE`). Tightening the clock target to `5.5 ns` and reducing the reorder RAW margin from 2 cycles to 1 cycle (`t_rd = 53`, `TOTAL_TICKS = 85`) pushed Vivado Post-Route `Fmax` to **`196.66 MHz` (`5.085 ns`)**, cutting true latency by **38.58 ns** (`567.42 -> 528.84 ns`). The remaining critical path (`5.063 ns`: `6x CARRY4 + 1x LUT3` on Stage 4's 22-bit adder) sits right at Artix-7 `-1`'s native 22-bit carry-chain speed limit.
