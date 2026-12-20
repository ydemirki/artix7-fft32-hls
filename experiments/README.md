# Controlled HLS Experiments & Vitis Unified IDE Workspace (`experiments/`)

Each subfolder (`exp_00_*`, `exp_01_*`, ...) is a self-contained Vitis HLS 2025.2 component testing a distinct 32-point 1D Complex FFT micro-architecture on Artix-7 (`xc7a35t-cpg236-1`).

## Opening in AMD Vitis Unified IDE 2025.2
1. Launch Vitis Unified IDE 2025.2 and select **`File -> Set Workspace`**.
2. Point the workspace to the `experiments/` directory of this repository.
3. Every `exp_*` folder appears automatically as an HLS Component via its `vitis-comp.json` and `hls_config.cfg`.

## Standard Experiment Layout
- `vitis-comp.json` : Vitis Unified IDE 2025.2 component descriptor (`work_dir: "work"`).
- `hls_config.cfg` : Target part (`xc7a35tcpg236-1`), clock constraint, and source file list.
- `exp_meta.json` : Architecture metadata and design hypothesis.
- `src/` : Synthesizable HLS C/C++ source files.
- `tb/` : Verification testbench including `golden_model/vectors/fft32_golden_tb.h`.
- `eval_report.json` & `summary.md` : Post-Route Vivado timing, utilization, and SQNR results.
