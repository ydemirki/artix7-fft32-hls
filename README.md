# 32-Point 1D Complex FFT Architectures on Artix-7 FPGA (Vitis HLS)

Hardware-oriented, vendor-IP-free **1D 32-point Forward Complex FFT** architectures designed in C/C++ for **AMD Vitis HLS 2025.2** and verified through **RTL Co-Simulation** and **Vivado 2025.2 Out-of-Context Post-Route Implementation** on **AMD Artix-7 (`xc7a35t-cpg236-1`)**.

All architectures accept natural-order **16-bit signed complex (`Re16, Im16`)** inputs, produce natural-order **22-bit signed overflow-free** outputs, and are verified against double-precision MATLAB R2025b / Python golden references across **1,033 test frames** (including worst-case phase-aligned `[-32768, +32767]` extrema and 1,000 white-noise frames).

---

## Verified Vivado 2025.2 Post-Route Benchmark (`xc7a35t-cpg236-1`)

> **Measurement Rule:** True Post-Route Latency is strictly computed from cycle-accurate RTL Co-Sim cycles multiplied by post-route achieved clock period ($T_{\text{clk}} = T_{\text{target}} - \text{WNS}$).

### Class A: Wide Parallel Memory I/O (`8×` parallel `ap_memory`, 8 complex samples/clock)

| Experiment | Architecture | Co-Sim Cycles (`Lat / II`) | Post-Route $T_{\text{clk}}$ (`Fmax`) | **True Latency (`ns`)** | Post-Route LUT (`Logic / RAM`) | FF | DSP48E1 | BRAM | 1000-Frame SQNR | Overflow |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `exp_00_baseline_v62` | 4-BF In-Place FF Regfile + Microcode ROM | `42 / 43` | `9.130 ns` (`109.5 MHz`) | `383.46 ns` | `5,978` (`5973 / 5`) | `5,698` | `16` | `0` | `91.30 dB` | `0` |
| `exp_01_pease_speed` | DIF Mixed-Radix `4×8` Static-Wire (Q1.14 Round) | `28 / 29` | `5.338 ns` (`187.3 MHz`) | `149.46 ns` | `3,247` (`3221 / 26`) | `5,031` | `30` | `0` | `93.37 dB` | `0` |
| **`exp_05_dif4x8_diag_q15`** | **DIF `4×8` Single Fused Loop + Diagonal Writeback (Q1.15 MACC)** | **`24 / 11`** | **`4.588 ns`** (`218.0 MHz`*) | **`110.11 ns`** | `4,560` (`4456 / 104`) | `7,176` | `30` | `0` | **`96.11 dB`** | **`0`** |

*\*`exp_05` targeted `4.3 ns` and achieved `WNS = -0.288 ns` (`T_clk = 4.588 ns`); strict `WNS >= 0` closes at `4.7 ns` with zero RTL change.*

### Class B: Streaming I/O (`1×` AXI4-Stream, 1 complex sample/clock)

| Experiment | Architecture | Co-Sim Cycles (`Lat / II`) | Post-Route $T_{\text{clk}}$ (`Fmax`) | **True Latency (`ns`)** | Sustained Throughput | Post-Route LUT (`Logic / RAM`) | FF | DSP48E1 | BRAM | 1000-Frame SQNR | Overflow |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`exp_02_lutram_stream`** | **4-Stage `DATAFLOW` `4×8` + Packed `RAM_S2P` LUTRAM (Q1.15)** | `145 / 32–33` | `6.727 ns` (`148.7 MHz`) | `975.41 ns` | **`148.6 MSPS`** *(gapless)* | `2,460` (`2001 / 459`) | `2,341` | **`5`** | `0` | **`96.11 dB`** | **`0`** |
| **`exp_03_r22sdf_miser`** | **5-Stage Unified `R22SDF` (3-DSP Gauss `W32` + 2-DSP `W8`, Q1.15)** | **`104 / 85`** | **`5.085 ns`** (`196.7 MHz`) | **`528.84 ns`** | `74.0 MSPS` | **`961`** (`817 / 144`) | **`1,417`** | **`5`** | `0` | **`96.16 dB`** | **`0`** |

---

## Repository Structure

```text
fpga-fft-architecture/
├── experiments/
│   ├── exp_00_baseline_v62/      # Baseline 4-BF in-place FFT (V6.2)
│   ├── exp_00b_v7b0_bf8/         # 8-point / dual-4-point shared sub-butterfly study
│   ├── exp_01_pease_speed/       # DIF Mixed-Radix 4x8 static-wire pipeline (149.5 ns)
│   ├── exp_02_lutram_stream/     # 1 sample/clk gapless DATAFLOW + LUTRAM (148.6 MSPS, 5 DSP)
│   ├── exp_03_r22sdf_miser/      # 5-stage R22SDF ultra-compact (961 LUT, 5 DSP, 196.7 MHz)
│   └── exp_05_dif4x8_diag_q15/   # Single-loop DIF 4x8 + diagonal writeback (110.1 ns, II=11)
├── golden_model/
│   ├── generate_golden.py        # Generates 9-scenario golden suite (33 core + 1,000 noise frames)
│   ├── verify_matlab_golden.m    # MATLAB R2025b cross-check against IEEE-754 double fft()
│   ├── analyze_gen1_champions.m  # Bit-exact stage-by-stage bit-growth & SQNR analysis plots
│   ├── model_l1_dif4x8_q15.m     # Pre-HLS Q1.15 bit-exact verification model
│   ├── vectors/                  # Generated C/C++ testbench header & JSON reference
│   └── plots/                    # Spectrum, bit-growth, SQNR, and Pareto figures
├── docs/
│   ├── benchmark_board.md        # Detailed architectural comparison & notes
│   └── results.tsv               # Machine-readable benchmark ledger
└── tools/
    └── eval_hls.py               # Automated C-Sim + C-Synth + Co-Sim + Vivado OOC Post-Route runner
```

---

## How to Run & Reproduce

### 1. Open in AMD Vitis Unified IDE 2025.2
1. Launch **Vitis Unified IDE 2025.2**.
2. Choose **`File -> Set Workspace`** and select the `experiments/` directory.
3. Every `exp_*` folder appears automatically as a ready-to-run HLS Component (`vitis-comp.json` + `hls_config.cfg`).

### 2. Run Full Automated Verification (CLI)
Requires **AMD Vitis HLS 2025.2**, **Vivado 2025.2**, and **Python 3.10+**:
```powershell
# Fast C-Sim + C-Synthesis check:
python tools/eval_hls.py experiments/exp_03_r22sdf_miser --mode synth

# Full Silicon Flow (C-Sim + C-Synth + RTL Co-Sim + Vivado OOC Place & Route):
python tools/eval_hls.py experiments/exp_03_r22sdf_miser --mode full
```

### 3. Run MATLAB Bit-Exact Golden Models
Requires **MATLAB** (tested on R2025b):
```powershell
matlab -batch "run('golden_model/verify_matlab_golden.m')"
matlab -batch "run('golden_model/analyze_gen1_champions.m')"
```
