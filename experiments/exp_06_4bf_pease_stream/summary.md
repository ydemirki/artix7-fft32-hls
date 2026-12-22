# `exp_06_4bf_pease_stream` — Post-Route Silicon Summary

## 1. Architecture & Academic Contract Verification
- **Algorithm:** `N = 32` 1D Forward Complex FFT, constant-geometry **Pease DIT**, natural time input (`n=0..31`) -> natural frequency output (`k=0..31`).
- **Physical Butterflies:** **EXACTLY 4** physical Radix-2 butterfly engines (`4 × 4 = 16 DSP48E1`), time-multiplexed across all 5 Radix-2 stages (`5 × 4 = 20` active butterfly ticks inside a 26-tick `II=1` loop, `L_rw = 4`, row-reordered `g = {0,1,2,3}` / `{0,2,1,3}` inter-stage overlap).
- **Fixed-Point Precision:** `16-bit signed` two's complement complex inputs (`[-32768, +32767]`), `ap_int<22>` internal/output datapath, `Q1.15` twiddles (`ap_int<17>`), round-to-nearest half-up (`(d + 16384) >> 15` in Run A; bit-exact `((d >> 14) + 1) >> 1` in Run B).
- **Memory & Streaming:** 3-stage `#pragma HLS DATAFLOW` (`Load_BitRev_Stream` -> `Core_4BF_Pease` -> `Unload_Natural_Stream`) with bit-packed `RAM_S2P impl=lutram` buffers (`in_buf[8][4]`, `out_buf[8][4]`, `bufA[8][4]`, `bufB[8][4]`), bijective conflict-free banking `bank(i) = ((i4^i3^i2)<<2)|(i1<<1)|i0`, `row(i) = (i4<<1)|i3`.
- **Co-Sim Config:** Official `cosim.disable_dependency_check=true` in `hls_config.cfg` eliminated verbose `xsim` monitor log spam while preserving full 1,033-frame bit-exact RTL verification.

## 2. Key Lessons Discovered During Synthesis & Verification
1. **`ARRAY_PARTITION complete dim=0` vs `RAM_S2P impl=lutram`:** Partitioning `bufA`/`bufB` completely blew up `hls_est_clk_ns` from `5.082 ns` to `14.415 ns` and `hls_lut` from `3,445` to `6,617` (`sparsemux: 25 -> 41`), confirming the Artix-7 playbook rule.
2. **Manual double-pipelining bug caught by RTL Co-Sim:** Manual `p0/p1/p2` registers inside an `II=1` loop skewed `bufA` odd-bank read (`iter 1`), even-bank read (`iter 4`), and write (`iter 6`), causing Co-Sim mismatch (`-0.28 dB`). Removing manual registers + binding `mul` (`impl=dsp`) and fabric `add/sub` (`latency=0`) with `#pragma HLS LATENCY max=4` aligned `bufA_1_ce0 = iter 1`, `bufA_ce0 = iter 3`, and `bufA_1_we1 = iter 4` (`L_rw = 4` exact), achieving **1,033-frame RTL Co-Sim PASS**.
3. **True fused `MACC` vs `L_rw`:** Unconstrained `acc = 16384 + vr*wr - vi*wi` produced the smallest HLS footprint (`2,329 LUT`, `5.082 ns`, `16 DSP`, `mac_muladd_22s_17s_15ns_37_4_1`), but Vitis HLS serialized two 3-cycle `DSP48E1` macros (`iter 1 -> iter 8`, `L_rw = 8`), which would prevent `II_block = 32`.

## 3. Paper Envelope vs Actual Post-Route Silicon (`xc7a35t-cpg236-1`)

| Metric | Paper Envelope Target | Run A (`mul lat=1` + 40b `+16384`) | Run B Reflexion (`mul lat=2` `AREG+MREG` + 25b round) |
|---|---|---|---|
| **Golden Frames Verified** | 1,033 (C-Sim + Co-Sim) | **1,033 PASS** | **1,033 PASS** |
| **SQNR (1000-Frame)** | >= 96.0 dB | **96.4073 dB** (Core: 97.5226 dB) | **96.4073 dB** (Core: 97.5226 dB) |
| **Max Abs / Extrema Err** | 0 overflow | 9.0 LSB / **0 overflow** | 9.0 LSB / **0 overflow** |
| **RMS Err** | — | 1.621 LSB | 1.621 LSB |
| **Co-Sim Latency** | ~98–108 cyc | **98–99 cyc** | **98–99 cyc** |
| **Co-Sim `II_block`** | 32–33 cyc | **32–33 cyc** (34,153 total) | **32–33 cyc** (34,153 total) |
| **HLS Est. Clock** | <= 6.0 ns | 9.573 ns | 14.138 ns |
| **Post-Route Target Clk** | 6.0 ns | 6.0 ns | 6.0 ns |
| **Post-Route Worst Slack** | >= 0.0 ns | **`-1.064 ns`** (`VIVADO_FAIL`) | `-2.484 ns` (`VIVADO_FAIL`) |
| **Implied Post-Route `T_clk`** | <= 6.0 ns | **`7.064 ns`** (`141.6 MHz`) | `8.484 ns` (`117.9 MHz`) |
| **Implied True Latency (98–99 cyc)** | <= 594 ns | **`692.27–699.34 ns`** | `831.43–839.92 ns` |
| **Post-Route `LUT_total`** | ~3,500–4,500 | 4,691 | **4,596** (`-95` LUT) |
| **`LUT_logic / LUTRAM`** | — | 3,376 / 1,315 | **3,281 / 1,315** |
| **Post-Route `FF`** | — | 3,484 | **3,315** (`-169` FF) |
| **`F7 / F8` Muxes** | — | 176 / 0 | 176 / 0 |
| **`DSP48E1`** | **16** (strict) | **16** | **16** |
| **`BRAM_18K`** | 0 | **0** | **0** |
| **HLS `sparsemux_count`** | <= 12 | 25 | 25 |

### Top-1 Post-Route Critical Paths
- **Run A (Best Speed — `slack = -1.064 ns`, `T_clk = 7.064 ns`):**
  `in_buf_3_U/reg_q0_reg[7]/C` -> `p_anonymous_namespace_Core_4BF_Pease_U0/mul_22s_17s_39_2_1_U29/buff0_reg/A[7]`
  `data_path = 3.258 ns` (`logic = 0.897 ns`, `route = 2.361 ns`, `72.47%` route, `2 (LUT5=2)`).
  *(The remaining ~3.8 ns is internal `DSP48E1` combinational multiply setup to `MREG`, since `mul latency=1` omits `AREG`.)*
- **Run B Reflexion (Smallest Area — `slack = -2.484 ns`, `T_clk = 8.484 ns`):**
  `p_anonymous_namespace_Core_4BF_Pease_U0/d_im_4_fu_2497_p2/CLK` -> `p_anonymous_namespace_Core_4BF_Pease_U0/bufA_6_U/ram_reg_0_3_42_43/RAMB_D1/I`
  `data_path = 8.172 ns` (`logic = 5.036 ns`, `route = 3.136 ns`, `38.37%` route, `9 (CARRY4=7 LUT3=1 LUT6=1)`).
  *(Adding `AREG` via `latency=2` completely eliminated the `in_buf -> DSP` path and saved 95 LUTs + 169 FFs, but `LATENCY max=4` compressed `d_im + round + y0 + LUTRAM write` into a single `iter 3 -> iter 4` cycle.)*

## 4. Recommended Next Step (Post Max-1-Reflexion Cap)
- **Fastest timing-closed candidate:** Revert `m_rr..m_ir` back to Run A (`mul latency=1` + 25-bit round, keeping `95 LUT` savings) and evaluate at `clock = 7.2 ns` (or keep `6.0 ns` and relax `PEASE_TICK_LOOP` to `L_rw = 5` with `AREG+MREG` + registered `tr/ti`, giving `II_block = 34` and projected `T_clk ~ 5.0–5.3 ns`, **~510–530 ns** true latency with `WNS >= 0`).
- Note: Because both runs ended with `VIVADO_FAIL` (`slack < 0` at `6.0 ns`), `eval_hls.py` leaves `wns_ns`/`t_clk_achieved_ns`/`true_latency_ns` as `null` in `eval_report.json`; all implied timing values above are derived directly from `target_clk_ns - top_critical_paths[0].slack_ns`.
