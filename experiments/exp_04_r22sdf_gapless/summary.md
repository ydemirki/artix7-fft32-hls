# `exp_04_r22sdf_gapless` — Post-Route Silicon Summary

## Hypothesis & Architectural Upgrade
Upgrade `exp_03_r22sdf_miser` (`II_block = 85`, `961 LUT`, `5 DSP`, `5.085 ns`, `96.16 dB`, `0` overflow) into a **gapless `II_block = 32` (`1 sample/clk`) streaming R22SDF FFT** via:
1. Persistent `static` stage storage (`buf0[16]`, `buf1[8]` in `RAM_S2P LUTRAM`; `d2_0..d2_3`, `d3_0..d3_1`, `d4_0` in FF shift registers).
2. A **1-cycle alignment register (`d_align`)** after Stage 4 so total SDF pipeline delay equals **exact `32` cycles (1 frame)** (`16 + 8 + 4 + 2 + 1 + 1 = 32`), with local `mod 32` phase indexing.
3. `#pragma HLS PIPELINE II=1 rewind` on `R22SDF_CORE_LOOP` to overlap the 19-cycle pipeline drain across consecutive calls (`hls_interval: 52 -> 32`).
4. **2-task `DATAFLOW`** (`R22SDF_Core_32` -> `Unload_Natural_32`) connected through a `2x32` Ping-Pong **`RAM_S2P LUTRAM` PIPO** reorder buffer (`reord[32]`).

## Paper Prediction vs Actual Post-Route Silicon (`xc7a35t-cpg236-1`, `@ 5.5 ns`)

| Metric | `exp_03_r22sdf_miser` (Parent) | `exp_04_r22sdf_gapless` (Post-Route) | Delta / Notes |
| --- | ---: | ---: | --- |
| **Status** | `KEEP_PARETO` | **`KEEP_PARETO`** | Timing met (`+0.509 ns`) |
| **SQNR (1000-frame)** | `96.16 dB` | **`96.1603 dB`** | Exact bit-level match (`96.8379 dB` core) |
| **Extrema Overflow** | `0` | **`0`** | Max err `15.3691 LSB`, RMS `1.6678 LSB` |
| **Frames Verified (C-Sim)** | `1,033` | **`1,033`** | Continuous back-to-back stream |
| **Co-Sim Latency (min / max)** | `104 / 104 cyc` | **`86 / 87 cyc`** | `-17 cyc` per call |
| **Co-Sim Interval (`II_block`)** | `85 cyc` | **`33 / 33 cyc`** | **`2.58x` higher throughput** (`34,175` total cyc / `1,034` calls) |
| **Post-Route WNS** | `+0.415 ns` | **`+0.509 ns`** | Timing met |
| **Post-Route `T_clk` / `Fmax`** | `5.085 ns / 196.66 MHz` | **`4.991 ns / 200.36 MHz`** | Breaks **200 MHz** on Artix-7 `-1` |
| **True Latency (per-call)** | `528.84 ns` | **`434.217 ns`** | `87 * 4.991 ns` (`-17.9%`) |
| **True 1-Frame E2E (+32 SDF fill)** | `528.84 ns` | **`593.929 ns`** | `(87 + 32) * 4.991 ns` (cold-start only) |
| **Steady-State Frame Period** | `432.23 ns` | **`164.703 ns`** | `33 * 4.991 ns` (`2.62x` faster frame rate) |
| **LUT Total (`logic / LUTRAM`)** | `961` (`817 / 144`) | **`1,237`** (`1,081 / 156`) | `+276 LUT` (`5.95%` of chip) for Ping-Pong PIPO + `DATAFLOW` |
| **Flip-Flops (FF)** | `1,417` | **`1,943`** | `4.67%` of chip (`0` F7/F8 muxes) |
| **DSP48E1** | `5` | **`5`** | `3` (Gauss `W32`) + `2` (shared pre-adder `W8`) |
| **BRAM (18K eq.)** | `0` | **`0`** | Pure distributed LUTRAM |
| **`sparsemux` Count** | `2` | **`2`** | Zero wide mux explosion |

## Top-3 Post-Route Critical Paths
1. `reord_U/empty_n_reg/C` -> `reord_U/tptr_reg[0]/D`: `data_path = 4.674 ns` (`logic = 1.082 ns`, `route = 3.592 ns` / `76.85%`), `3` logic levels (`LUT2=1 LUT4=1 LUT6=1`), slack `+0.509 ns`.
2. `R22SDF_Core_32_U0/do_init_reg_264_pp0_iter11_reg_reg[0]/C` -> `d2_in_re_1_reg_1820_reg[16]/D`: `data_path = 4.557 ns` (`logic = 2.063 ns`, `route = 2.494 ns` / `54.73%`), `7` logic levels, slack `+0.550 ns`.
3. `R22SDF_Core_32_U0/i_reg_280_pp0_iter3_reg_reg[3]/C` -> `DSP48_0_U/p_reg_reg/D[24]`: `data_path = 4.268 ns` (`logic = 1.790 ns`, `route = 2.478 ns` / `58.06%`), `6` logic levels, slack `+0.557 ns`.

## Reflexion Assessment
All exit criteria met on the first full post-route pass (`WNS = +0.509 ns >= 0`, `cosim_interval = 33 <= 35`, `DSP48E1 = 5 <= 5`, `SQNR = 96.1603 dB`, `0` overflow). No post-route Reflexion iteration required.
