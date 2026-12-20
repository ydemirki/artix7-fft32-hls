# `exp_02_lutram_stream` — Balanced 1 Sample/Clock AXI4-Stream Dataflow FFT

## 1. Architecture & First-Principles Derivation
- **Algorithm:** Mixed-Radix `4 x 8` Forward Complex FFT (`N = 32 = 4 * 8`), decomposing $n = 8 n_1 + n_0$, $k = 4 k_0 + k_1$ into:
  1. `Load_Natural` (`32 cycles, II=1`): Reads natural-order `16b Re + 16b Im` AXI4-Stream samples (`32-bit TDATA`) into bit-packed `4 x 8` `RAM_S2P` `LUTRAM` PIPO (`in_buf`).
  2. `Pass1_DFT4` (`32 cycles, II=1`): Computes one multiplierless `DFT-4` every 4 cycles and streams 1 complex output/cycle through **1 shared Q1.15 3-mult Gauss complex multiplier (`3 DSP48E1`)** using a 32-entry LUT6 twiddle ROM (`TW_C, TW_CPD, TW_DMC`), writing into a `2 x 16` bit-packed `RAM_S2P` `LUTRAM` PIPO (`mid_buf`).
  3. `Pass2_DFT8` (`32 cycles, II=1`): Computes 4x DIF `DFT-8` (8 cycles per `k1`): cycles `0..3` execute Stage-1 butterflies with **2 shared `cos(pi/4)` multipliers (`2 DSP48E1`)**, and cycles `4..7` execute 1 radix-2 butterfly/cycle, writing natural-split halves into a `2 x 16` bit-packed `RAM_S2P` `LUTRAM` PIPO (`out_buf`).
  4. `Unload_Natural` (`32 cycles, II=1`): Streams natural-order `ap_int<22>` complex outputs (`k = 0..31`) out over AXI4-Stream with a single 1-bit bank select (`k >> 4`).
- **Numerics:** Zero-overflow `ap_int<22>` datapath (`20s x 17s` and `22s x 16s` fit natively inside `DSP48E1` `25s x 18s` multipliers) with Q1.15 round-to-nearest half-up `(prod + 16384) >> 15`.

## 2. Paper Envelope vs. Vivado 2025.2 Post-Route Silicon (`xc7a35t-cpg236-1`)

| Metric | Baseline V6.2 (`exp_00`) | Target | v1 (13-DSP, 4-bank) | **v2 Final (5-DSP, Packed LUTRAM)** |
| :--- | :---: | :---: | :---: | :---: |
| **I/O Mode** | 8x `ap_memory` | 1x `axis` (`II=32`) | 1x `axis` (`II=32`) | **1x `axis` (`II=32`)** |
| **Target Clock (`ns`)** | 10.00 | 8.00 | 8.00 | **8.00** |
| **Post-Route WNS (`ns`)** | +0.870 | >= 0.0 | +1.089 | **+1.273** |
| **Achieved `T_clk` (`ns`) / `Fmax`** | 9.130 / 109.5 MHz | <= 8.0 / >= 125 MHz | 6.911 / 144.7 MHz | **6.727 / 148.65 MHz** |
| **Co-Sim Latency / Interval (cyc)** | 42 / 43 | ~140 / 32 | 99 / 32–33 | **145 / 32–33** |
| **True Latency (`ns`)** | 383.46 | ~1000 | 684.19 | **975.42** |
| **Steady-State Block Time (`ns`)** | 392.59 | <= 256 | 221.15 | **215.26 (148.6 MS/s)** |
| **Post-Route LUT Total** | 5,978 | < 2,500 | 3,828 | **2,460 (-58.8% vs Base)** |
| **LUT Logic / LUTRAM** | 5,973 / 5 | ~1,700 / ~300 | 3,054 / 774 | **2,001 / 459** |
| **Flip-Flops (`FF`)** | 5,698 | ~2,500 | 3,520 | **2,341 (-58.9% vs Base)** |
| **`DSP48E1`** | 16 | 5 | 13 | **5 (-68.8% vs Base)** |
| **`BRAM_18K`** | 0 | 0 | 0 | **0** |
| **`sparsemux` Count** | 64 | <= 4 | 18 | **4 (-93.8% vs Base)** |
| **SQNR 1000-Frame (`dB`)** | 91.30 | >= 95.0 | 96.16 | **96.11 (+4.81 dB)** |
| **Extrema Overflows** | 0 | 0 | 0 | **0** |
| **Verdict** | `BASELINE` | Target | `KEEP_PARETO` | **`KEEP_PARETO`** |

## 3. Key Architectural Optimization Insights
1. **Matching Compute Parallelism to the 32-Cycle Stream Budget:** In v1, `Pass1_DFT4` (8 cycles) and `Pass2_DFT8` (9 cycles) were idle >70% of the time while consuming 13 DSPs and 3,828 LUTs. Re-architecting both compute stages to run at 32 cycles (`II=1`) cut DSPs from `13 -> 5`, FFs from `3,520 -> 2,341`, and LUTs from `3,828 -> 2,460` with zero throughput loss (`II_block = 32`).
2. **Bit-Packing Complex Words in LUTRAM PIPOs:** Packing `{re, im}` into `ap_uint<32/40/44>` prevented Vitis HLS from splitting `_re` and `_im` into 2x as many PIPO controllers and RAM32M banks, cutting `LUTRAM` from `774 -> 459` and `sparsemux` from `18 -> 4`.
3. **Balanced Critical Path:** Post-route critical path in `Pass2_DFT8` (`dr_reg -> DSP48E1 A-port`, `6.073 ns` data path: `52.5%` logic / `47.5%` route) leaves `+1.273 ns` slack at `8.0 ns` (`148.65 MHz` achieved, `4.65 Mframes/s` gapless throughput).
