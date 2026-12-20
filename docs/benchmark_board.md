# 32-Point 1D Complex FFT — Vivado Post-Route Benchmark Board

- **Target Device:** AMD Artix-7 `xc7a35t-cpg236-1` (`20,800 LUT`, `41,600 FF`, `90 DSP48E1`, `100 x BRAM_18K`)
- **Toolchain:** Vitis HLS `2025.2` + Vivado `2025.2` Out-of-Context Post-Route (`route_design`)
- **Design Contract:** `N = 32`, Complex `16-bit signed` (`Re16, Im16`) natural-order input -> natural-order `22-bit` overflow-free output. No vendor FFT IP cores.
- **Machine-Readable Ledger:** [results.tsv](./results.tsv) | **Pareto Front:** [pareto_front.json](./pareto_front.json)

---

## 1. Post-Route Silicon Comparison (Grouped by I/O Interface)

### Class A: Wide Parallel Memory I/O (`8x` parallel `ap_memory`, 8 complex samples/clk)

| Exp ID | Architecture | Co-Sim Cycles (`Lat / II`) | Post-Route $T_{\text{clk}}$ (`Fmax`) | **True Latency (`ns`)** | Post-Route LUT (`Logic / RAM`) | Post-Route FF | DSP48E1 | BRAM | `sparsemux` | 1000-Frame SQNR | Overflow | Notes |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `exp_00_baseline_v62` | 4-BF In-Place FF Regfile + Microcode ROM | `42 / 43` | `9.130 ns` (`109.5 MHz`) | `383.46 ns` | `5,978` (`5973 / 5`, `28.7%`) | `5,698` | `16` | `0` | `64` | `91.30 dB` | `0` | Baseline (`92.9%` route delay) |
| `exp_01_pease_speed` | DIF Mixed-Radix `4x8` Static-Wire (Q1.14 Round) | `28 / 29` | `5.338 ns` (`187.3 MHz`) | `149.46 ns` | `3,247` (`3221 / 26`, `15.6%`) | `5,031` | `30` | `0` | `28` | `93.37 dB` | `0` | `2.57x` faster, `-45.7%` LUT |
| **`exp_05_dif4x8_diag_q15`** | **DIF `4x8` Single Fused Loop + Diagonal Writeback (Q1.15 MACC)** | **`24 / 11`** | **`4.588 ns`** (`218.0 MHz`*) | **`110.11 ns`** | `4,560` (`4456 / 104`, `21.9%`) | `7,176` | `30` | `0` | **`2`** | **`96.11 dB`** | **`0`** | `3.48x` faster vs Base, `2.64x` throughput vs `exp_01` |

*\*Targeted `4.30 ns` (`WNS = -0.288 ns`, `T_clk = 4.588 ns`); strict `WNS >= 0` closes at `4.70 ns` with zero RTL change.*

### Class B: Streaming I/O (`1x` AXI4-Stream, 1 complex sample/clk)

| Exp ID | Architecture | Co-Sim Cycles (`Lat / II`) | Post-Route $T_{\text{clk}}$ (`Fmax`) | **True Latency (`ns`)** | Sustained Throughput | Post-Route LUT (`Logic / RAM`) | FF | DSP48E1 | BRAM | `sparsemux` | 1000-Frame SQNR | Overflow | Notes |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`exp_02_lutram_stream`** | **4-Stage `DATAFLOW` `4x8` + Packed `LUTRAM` (Q1.15)** | `145` (**`32–33` gapless**) | `6.727 ns` (`148.7 MHz`) | `975.41 ns` | **`148.6 MSPS`** | `2,460` (`2001 / 459`, `11.8%`) | `2,341` | **`5`** | `0` | `4` | **`96.11 dB`** | **`0`** | Gapless continuous streaming |
| **`exp_03_r22sdf_miser`** | **5-Stage Unified `R22SDF` (3-DSP Gauss `W32` + 2-DSP `W8`, Q1.15)** | **`104 / 85`** | **`5.085 ns`** (**`196.7 MHz`**) | **`528.84 ns`** | `74.0 MSPS` | **`961`** (`817 / 144`, **`4.6%`**) | **`1,417`** | **`5`** | `0` | **`2`** | **`96.16 dB`** | **`0`** | Ultra-compact (`6.22x` smaller LUT) |

---

## 2. Planned Future Improvements
1. **Gapless `R22SDF` Streaming (`exp_04`):** Add a ping-pong `2x32` LUTRAM output reorder stage to `exp_03` to achieve continuous `II_block = 32` (`~195 MSPS`) at `~1,200 LUT` and `5 DSP`.
2. **Sub-100 ns Strict Timing Closure (`exp_06`):** Register Stage-2 `add_ln74` output carry chains and Stage-3b/3c adders in `exp_05` to close `WNS >= 0` near `4.0–4.2 ns` (`< 100 ns` True Latency).
