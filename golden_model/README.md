# Golden Model & Numerical Verification Suite (`golden_model/`)

Bit-exact fixed-point and IEEE-754 double-precision (`fft`) reference models for verifying all 32-point 1D Complex FFT implementations in `experiments/`.

## 9 Mandatory Verification Scenarios
1. `01_impulse` — Unit, shifted, and complex impulses.
2. `02_dc` — Positive and negative constant DC signals.
3. `03_bin_tones` — Bin-centered complex sinusoids.
4. `04_nonbin_leakage` — Off-bin sinusoids (rectangular & Hann windowed) for spectral leakage verification.
5. `05_multitone_dynamic_range` — Strong `0 dBFS` tone adjacent to a weak `-42 dB` tone.
6. `06_random_1000frames_sqnr` — 1,000 deterministic white-noise frames for statistical `SQNR (dB)` and `RMS Error`.
7. `07_signed_extrema_bitgrowth` — Full-scale `[-32768, +32767]` and phase-aligned worst-case bit-growth inputs (`0` overflow check).
8. `08_back_to_back_stream` — 16 consecutive frames to verify frame isolation and steady-state `II_block`.
9. `09_interface_backpressure` — Streaming handshake stall/backpressure checks (for AXI4-Stream designs).
