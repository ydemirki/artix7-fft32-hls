#!/usr/bin/env python3
"""Deterministic Silicon Evaluator for N=32 Complex FFT on Artix-7.

Runs Vitis HLS 2025.2 + Vivado 2025.2 Out-of-Context Post-Route Implementation,
extracts exact cycle latency, timing slack, resource utilization, and Top-3
critical paths, and maintains a 3-objective Pareto archive (`docs/results.tsv`).

Stages executed:
  1. C-Sim (`vitis-run --mode hls --csim`) -> reads `numerical_metrics.json`
  2. C-Synth (`v++ -c --mode hls`) -> parses `hls_data.json` & `hls_compile.rpt` (`sparsemux` count)
  3. RTL Co-Sim (`vitis-run --mode hls --cosim`) -> parses `hls_cosim.rpt` exact cycle latency & interval
  4. Vivado OOC Post-Route (`vivado -mode batch`) -> `synth_design -mode out_of_context` -> `opt_design`
     -> `place_design` -> `phys_opt_design` -> `route_design` on `xc7a35tcpg236-1`.
     Extracts exact post-route WNS, `T_clk_achieved = T_target - WNS`, `True_Latency_ns`,
     `LUT (Logic vs LUTRAM)`, `FF`, `DSP48E1`, `BRAM_18K`, and Top-3 Critical Paths (Logic vs Net delay).
"""
import argparse
import datetime
import glob
import json
import os
import re
import shutil
import subprocess
import sys
from typing import Any, Dict, List, Optional

VITIS_BIN = r"C:\AMDDesignTools\2025.2\Vitis\bin"
VIVADO_BIN = r"C:\AMDDesignTools\2025.2\Vivado\bin"
VPP_BAT = os.path.join(VITIS_BIN, "v++.bat")
VITIS_RUN_BAT = os.path.join(VITIS_BIN, "vitis-run.bat")
VIVADO_BAT = os.path.join(VIVADO_BIN, "vivado.bat")
PART_NAME = "xc7a35tcpg236-1"


def run_cmd(cmd: List[str], cwd: str, log_file: str, timeout_sec: int = 1200) -> int:
    os.makedirs(os.path.dirname(log_file), exist_ok=True)
    with open(log_file, "w", encoding="utf-8") as lf:
        lf.write(f"CMD: {' '.join(cmd)}\nCWD: {cwd}\n{'='*60}\n")
        lf.flush()
        proc = subprocess.run(
            cmd,
            cwd=cwd,
            stdout=lf,
            stderr=subprocess.STDOUT,
            timeout=timeout_sec,
            shell=False,
        )
    return proc.returncode


def get_git_commit(ws_root: str) -> str:
    try:
        out = subprocess.check_output(
            ["git", "rev-parse", "--short", "HEAD"],
            cwd=ws_root,
            stderr=subprocess.DEVNULL,
            text=True,
        ).strip()
        return out or "uncommitted"
    except Exception:
        return "uncommitted"


def parse_cfg_top_and_clock(cfg_path: str) -> Dict[str, Any]:
    top = "fft32"
    clk_ns = 10.0
    if os.path.exists(cfg_path):
        with open(cfg_path, "r", encoding="utf-8", errors="ignore") as f:
            for line in f:
                s = line.strip()
                if s.startswith("syn.top="):
                    top = s.split("=", 1)[1].strip()
                elif s.startswith("clock="):
                    val = s.split("=", 1)[1].strip().lower()
                    if val.endswith("ns"):
                        clk_ns = float(val[:-2].strip())
                    elif val.endswith("mhz"):
                        clk_ns = 1000.0 / float(val[:-3].strip())
    return {"top": top, "clock_ns": clk_ns}


def parse_hls_outputs(work_dir: str, top_name: str) -> Dict[str, Any]:
    res: Dict[str, Any] = {
        "hls_ok": False,
        "hls_est_clk_ns": None,
        "hls_target_clk_ns": None,
        "hls_cycles_best": None,
        "hls_cycles_worst": None,
        "hls_interval": None,
        "hls_lut": None,
        "hls_ff": None,
        "hls_dsp": None,
        "hls_bram_18k": None,
        "sparsemux_count": 0,
    }
    hls_json = os.path.join(work_dir, "hls", "hls_data.json")
    if os.path.exists(hls_json):
        with open(hls_json, "r", encoding="utf-8", errors="ignore") as fp:
            data = json.load(fp)
        metrics = (data.get("ModuleInfo") or {}).get("Metrics") or {}
        top_m = metrics.get(top_name)
        if not top_m and metrics:
            top_m = list(metrics.values())[-1]
        if top_m:
            res["hls_ok"] = True
            tim = top_m.get("Timing") or {}
            lat = top_m.get("Latency") or {}
            area = top_m.get("Area") or {}
            res["hls_target_clk_ns"] = _to_float(tim.get("Target"))
            res["hls_est_clk_ns"] = _to_float(tim.get("Estimate"))
            res["hls_cycles_best"] = _to_int(lat.get("LatencyBest"))
            res["hls_cycles_worst"] = _to_int(lat.get("LatencyWorst"))
            res["hls_interval"] = _to_int(lat.get("PipelineII"))
            res["hls_lut"] = _to_int(area.get("LUT"))
            res["hls_ff"] = _to_int(area.get("FF"))
            res["hls_dsp"] = _to_int(area.get("DSP"))
            res["hls_bram_18k"] = _to_int(area.get("BRAM_18K"))

    compile_rpt = os.path.join(work_dir, "reports", "hls_compile.rpt")
    if os.path.exists(compile_rpt):
        with open(compile_rpt, "r", encoding="utf-8", errors="ignore") as fp:
            txt = fp.read()
        res["sparsemux_count"] = len(re.findall(r"\bsparsemux_\w+", txt))
    return res


def parse_cosim_report(work_dir: str) -> Dict[str, Any]:
    res: Dict[str, Any] = {
        "cosim_pass": False,
        "cosim_cycles_min": None,
        "cosim_cycles_max": None,
        "cosim_interval_min": None,
        "cosim_interval_max": None,
        "cosim_total_cycles": None,
    }
    rpt = os.path.join(work_dir, "reports", "hls_cosim.rpt")
    if not os.path.exists(rpt):
        return res
    with open(rpt, "r", encoding="utf-8", errors="ignore") as fp:
        for line in fp:
            if "Verilog" in line and "|" in line:
                parts = [p.strip() for p in line.split("|") if p.strip()]
                # Expected: ['Verilog', 'Pass', min, avg, max, int_min, int_avg, int_max, total]
                if len(parts) >= 9 and parts[1].lower() == "pass":
                    res["cosim_pass"] = True
                    res["cosim_cycles_min"] = _to_int(parts[2])
                    res["cosim_cycles_max"] = _to_int(parts[4])
                    res["cosim_interval_min"] = _to_int(parts[5])
                    res["cosim_interval_max"] = _to_int(parts[7])
                    res["cosim_total_cycles"] = _to_int(parts[8])
    return res


def run_vivado_ooc_postroute(verilog_dir: str, out_dir: str, top_name: str, target_clk_ns: float) -> Dict[str, Any]:
    os.makedirs(out_dir, exist_ok=True)
    # Copy .dat ROM initialization files into out_dir so Vivado finds relative $readmemh("./*.dat")
    for dat_file in glob.glob(os.path.join(verilog_dir, "*.dat")):
        shutil.copy2(dat_file, os.path.join(out_dir, os.path.basename(dat_file)))

    v_dir_tcl = verilog_dir.replace("\\", "/")
    out_dir_tcl = out_dir.replace("\\", "/")
    xdc_path = os.path.join(out_dir, "ooc_clock.xdc")
    with open(xdc_path, "w", encoding="utf-8") as xf:
        xf.write(f"create_clock -period {target_clk_ns:.3f} -name ap_clk [get_ports ap_clk]\n")

    tcl_path = os.path.join(out_dir, "run_ooc_postroute.tcl")
    tcl_script = f"""
set_param general.maxThreads 8
set v_files [glob -nocomplain "{v_dir_tcl}/*.v" "{v_dir_tcl}/*.sv"]
if {{[llength $v_files] == 0}} {{
    puts "ERROR: No Verilog files found in {v_dir_tcl}"
    exit 2
}}
read_verilog $v_files
set sub_tcls [glob -nocomplain "{v_dir_tcl}/*.tcl"]
foreach st $sub_tcls {{
    source $st
}}
read_xdc "{out_dir_tcl}/ooc_clock.xdc"

synth_design -top {top_name} -part {PART_NAME} -mode out_of_context
opt_design
place_design
phys_opt_design
route_design

report_utilization -file "{out_dir_tcl}/post_route_util.rpt"
report_timing_summary -file "{out_dir_tcl}/post_route_timing_summary.rpt"
report_timing -max_paths 3 -nworst 1 -sort_by group -file "{out_dir_tcl}/post_route_critical_paths.rpt"
exit 0
"""
    with open(tcl_path, "w", encoding="utf-8") as tf:
        tf.write(tcl_script)

    rc = run_cmd(
        [VIVADO_BAT, "-mode", "batch", "-nojournal", "-nolog", "-source", tcl_path],
        cwd=out_dir,
        log_file=os.path.join(out_dir, "vivado_ooc.log"),
        timeout_sec=1800,
    )
    return parse_vivado_reports(out_dir, target_clk_ns, rc == 0)


def parse_vivado_reports(out_dir: str, target_clk_ns: float, run_ok: bool) -> Dict[str, Any]:
    res: Dict[str, Any] = {
        "vivado_ok": False,
        "wns_ns": None,
        "t_clk_achieved_ns": None,
        "fmax_mhz": None,
        "timing_met": False,
        "lut_total": None,
        "lut_logic": None,
        "lut_ram": None,
        "ff": None,
        "f7_muxes": 0,
        "f8_muxes": 0,
        "dsp48e1": None,
        "ramb36": 0,
        "ramb18": 0,
        "bram_18k_equiv": None,
        "top_critical_paths": [],
    }
    util_rpt = os.path.join(out_dir, "post_route_util.rpt")
    tim_rpt = os.path.join(out_dir, "post_route_timing_summary.rpt")
    cp_rpt = os.path.join(out_dir, "post_route_critical_paths.rpt")
    if not (run_ok and os.path.exists(util_rpt) and os.path.exists(tim_rpt)):
        return res

    with open(util_rpt, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if "|" not in line:
                continue
            cols = [c.strip() for c in line.split("|") if c.strip()]
            if len(cols) < 2:
                continue
            key, val = cols[0], cols[1]
            if key == "Slice LUTs":
                res["lut_total"] = _to_int(val)
            elif key == "LUT as Logic":
                res["lut_logic"] = _to_int(val)
            elif key == "LUT as Memory":
                res["lut_ram"] = _to_int(val)
            elif key in ("Slice Registers", "Register as Flip Flop") and res["ff"] is None:
                res["ff"] = _to_int(val)
            elif key == "F7 Muxes":
                res["f7_muxes"] = _to_int(val) or 0
            elif key == "F8 Muxes":
                res["f8_muxes"] = _to_int(val) or 0
            elif key == "DSPs":
                res["dsp48e1"] = _to_int(val)
            elif key == "RAMB36/FIFO*":
                res["ramb36"] = _to_int(val) or 0
            elif key == "RAMB18":
                res["ramb18"] = _to_int(val) or 0

    res["bram_18k_equiv"] = (res["ramb36"] or 0) * 2 + (res["ramb18"] or 0)

    # Parse WNS from Design Timing Summary table in post_route_timing_summary.rpt
    with open(tim_rpt, "r", encoding="utf-8", errors="ignore") as f:
        lines = f.readlines()
    for idx, line in enumerate(lines):
        if "WNS(ns)" in line and "TNS(ns)" in line:
            for sub in lines[idx + 1 : idx + 6]:
                s = sub.strip()
                if s and not s.startswith("-") and re.match(r"^[-+]?\d+\.\d+", s):
                    first_tok = s.split()[0]
                    wns = _to_float(first_tok)
                    if wns is not None:
                        res["wns_ns"] = wns
                        res["vivado_ok"] = True
                        t_ach = round(target_clk_ns - wns, 3)
                        res["t_clk_achieved_ns"] = t_ach
                        res["fmax_mhz"] = round(1000.0 / t_ach, 2) if t_ach > 0 else None
                        res["timing_met"] = wns >= 0.0
                    break
            break

    # Parse Top-3 Critical Paths (logic vs routing delay breakdown)
    if os.path.exists(cp_rpt):
        with open(cp_rpt, "r", encoding="utf-8", errors="ignore") as f:
            cp_txt = f.read()
        blocks = cp_txt.split("Slack (")
        for blk in blocks[1:4]:
            slack_m = re.search(r":\s*([-+]?\d+\.\d+)ns", blk)
            src_m = re.search(r"Source:\s+(\S+)", blk)
            dst_m = re.search(r"Destination:\s+(\S+)", blk)
            dp_m = re.search(
                r"Data Path Delay:\s+([\d\.]+)ns\s+\(logic\s+([\d\.]+)ns\s+\(([\d\.]+)%\)\s+route\s+([\d\.]+)ns\s+\(([\d\.]+)%\)\)",
                blk,
            )
            lvl_m = re.search(r"Logic Levels:\s+(\d+)\s+\(([^)]+)\)", blk)
            res["top_critical_paths"].append(
                {
                    "slack_ns": _to_float(slack_m.group(1)) if slack_m else None,
                    "source": src_m.group(1) if src_m else "?",
                    "destination": dst_m.group(1) if dst_m else "?",
                    "data_path_ns": _to_float(dp_m.group(1)) if dp_m else None,
                    "logic_ns": _to_float(dp_m.group(2)) if dp_m else None,
                    "route_ns": _to_float(dp_m.group(4)) if dp_m else None,
                    "route_pct": _to_float(dp_m.group(5)) if dp_m else None,
                    "logic_levels": f"{lvl_m.group(1)} ({lvl_m.group(2)})" if lvl_m else "?",
                }
            )
    return res


def update_pareto_and_board(ws_root: str) -> None:
    tsv_path = os.path.join(ws_root, "docs", "results.tsv")
    if not os.path.exists(tsv_path):
        return
    rows = []
    with open(tsv_path, "r", encoding="utf-8") as f:
        header = f.readline().rstrip("\n").split("\t")
        for line in f:
            if not line.strip():
                continue
            vals = line.rstrip("\n").split("\t")
            row = dict(zip(header, vals))
            rows.append(row)

    # Filter valid silicon-verified rows (PASS or TIMING_SCALED with valid post-route & numerical pass)
    valid = []
    for r in rows:
        if r.get("status") in ("KEEP_PARETO", "VALID_SUBOPTIMAL", "BASELINE_POSTROUTE"):
            t_ns = _to_float(r.get("true_latency_ns"))
            lut = _to_int(r.get("lut_total"))
            dsp = _to_int(r.get("dsp48e1"))
            if t_ns is not None and lut is not None and dsp is not None:
                valid.append((t_ns, lut, dsp, r))

    # 3-Objective Pareto dominance: (true_latency_ns, lut_total, dsp48e1) — lower is better on all 3
    pareto = []
    for i, (t_i, l_i, d_i, r_i) in enumerate(valid):
        dominated = False
        for j, (t_j, l_j, d_j, _) in enumerate(valid):
            if i == j:
                continue
            if (t_j <= t_i and l_j <= l_i and d_j <= d_i) and (t_j < t_i or l_j < l_i or d_j < d_i):
                dominated = True
                break
        if not dominated:
            pareto.append(r_i)

    pareto.sort(key=lambda x: float(x["true_latency_ns"]))
    pareto_path = os.path.join(ws_root, "docs", "pareto_front.json")
    with open(pareto_path, "w", encoding="utf-8") as pf:
        json.dump(pareto, pf, indent=2)


def _to_float(v: Any) -> Optional[float]:
    try:
        if v is None or v == "" or v == "NA":
            return None
        return float(v)
    except Exception:
        return None


def _to_int(v: Any) -> Optional[int]:
    try:
        if v is None or v == "" or v == "NA":
            return None
        return int(float(v))
    except Exception:
        return None


def main() -> int:
    parser = argparse.ArgumentParser(description="Deterministic HLS + Vivado Post-Route Silicon Evaluator")
    parser.add_argument("exp_dir", help="Path to experiment directory (e.g., experiments/exp_01_...)")
    parser.add_argument(
        "--mode",
        choices=["synth", "full", "vivado-only"],
        default="full",
        help="synth = CSim + CSynth; full = CSim + CSynth + CoSim + Vivado OOC Post-Route; vivado-only = run Vivado OOC on existing Verilog",
    )
    parser.add_argument("--verilog-dir", default=None, help="Override Verilog directory for vivado-only calibration")
    parser.add_argument("--work-dir", default="work", help="Relative work directory inside exp_dir")
    parser.add_argument("--clock-ns", type=float, default=None, help="Override target clock period (ns) for Vivado OOC")
    parser.add_argument("--no-record", action="store_true", help="Do not append row to docs/results.tsv")
    args = parser.parse_args()

    ws_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    exp_dir = os.path.abspath(args.exp_dir)
    exp_id = os.path.basename(exp_dir.rstrip("/\\"))
    work_dir = os.path.join(exp_dir, args.work_dir)
    os.makedirs(work_dir, exist_ok=True)

    # Ensure Vitis Unified IDE 2025.2 component descriptor exists so opening `experiments/` as a Vitis workspace shows every experiment automatically
    vcomp_path = os.path.join(exp_dir, "vitis-comp.json")
    if not os.path.exists(vcomp_path):
        with open(vcomp_path, "w", encoding="utf-8") as vcf:
            json.dump(
                {
                    "name": exp_id,
                    "type": "HLS",
                    "configuration": {
                        "componentType": "HLS",
                        "configFiles": ["hls_config.cfg"],
                        "work_dir": args.work_dir,
                        "csim_args": "",
                    },
                    "useSysrootToolchain": False,
                    "template": "empty_hls_component",
                    "templateFlow": "VITIS",
                },
                vcf,
                indent=2,
            )

    meta_path = os.path.join(exp_dir, "exp_meta.json")
    meta: Dict[str, Any] = {}
    if os.path.exists(meta_path):
        with open(meta_path, "r", encoding="utf-8") as mf:
            meta = json.load(mf)

    cfg_path = os.path.join(exp_dir, "hls_config.cfg")
    cfg_info = parse_cfg_top_and_clock(cfg_path)
    top_name = meta.get("top") or cfg_info["top"]
    target_clk_ns = args.clock_ns or meta.get("clock_target_ns") or cfg_info["clock_ns"]

    report: Dict[str, Any] = {
        "exp_id": exp_id,
        "timestamp": datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
        "commit": get_git_commit(ws_root),
        "meta": meta,
        "target_clk_ns": target_clk_ns,
        "numerical": {},
        "hls": {},
        "cosim": {},
        "vivado_postroute": {},
        "true_latency_ns": None,
        "status": "INCOMPLETE",
    }

    if args.mode in ("synth", "full"):
        print(f"[1/4] Running Vitis HLS C-Simulation for {exp_id}...")
        rc_csim = run_cmd(
            [VITIS_RUN_BAT, "--mode", "hls", "--csim", "--config", cfg_path, "--work_dir", work_dir],
            cwd=exp_dir,
            log_file=os.path.join(work_dir, "eval_csim.log"),
        )
        # Locate numerical_metrics.json (written in csim build/run folder or exp_dir/work)
        num_candidates = glob.glob(os.path.join(work_dir, "**", "numerical_metrics.json"), recursive=True)
        if os.path.exists(os.path.join(exp_dir, "numerical_metrics.json")):
            num_candidates.append(os.path.join(exp_dir, "numerical_metrics.json"))
        if num_candidates:
            newest = max(num_candidates, key=os.path.getmtime)
            with open(newest, "r", encoding="utf-8") as nf:
                report["numerical"] = json.load(nf)
        if rc_csim != 0 or not report["numerical"].get("pass", False):
            report["status"] = "CSIM_OR_NUMERICAL_FAIL"
            _save_report(exp_dir, report)
            print(f"FAIL: C-Sim rc={rc_csim}, numerical={report['numerical']}")
            return 1

        print(f"[2/4] Running Vitis HLS C-Synthesis for {exp_id}...")
        rc_syn = run_cmd(
            [VPP_BAT, "-c", "--mode", "hls", "--config", cfg_path, "--work_dir", work_dir],
            cwd=exp_dir,
            log_file=os.path.join(work_dir, "eval_csynth.log"),
        )
        report["hls"] = parse_hls_outputs(work_dir, top_name)
        if rc_syn != 0 or not report["hls"].get("hls_ok"):
            report["status"] = "CSYNTH_FAIL"
            _save_report(exp_dir, report)
            print(f"FAIL: C-Synth rc={rc_syn}")
            return 1

    if args.mode == "full":
        print(f"[3/4] Running Vitis HLS RTL Co-Simulation for {exp_id}...")
        rc_cosim = run_cmd(
            [VITIS_RUN_BAT, "--mode", "hls", "--cosim", "--config", cfg_path, "--work_dir", work_dir],
            cwd=exp_dir,
            log_file=os.path.join(work_dir, "eval_cosim.log"),
        )
        report["cosim"] = parse_cosim_report(work_dir)
        if rc_cosim != 0 or not report["cosim"].get("cosim_pass"):
            report["status"] = "COSIM_FAIL"
            _save_report(exp_dir, report)
            print(f"FAIL: Co-Sim rc={rc_cosim}")
            return 1

    if args.mode in ("full", "vivado-only"):
        v_dir = os.path.abspath(args.verilog_dir) if args.verilog_dir else os.path.join(work_dir, "hls", "syn", "verilog")
        print(f"[4/4] Running Vivado 2025.2 Out-of-Context Post-Route Implementation on {PART_NAME}...")
        viv_out = os.path.join(work_dir, "vivado_ooc_postroute")
        report["vivado_postroute"] = run_vivado_ooc_postroute(v_dir, viv_out, top_name, target_clk_ns)

        viv = report["vivado_postroute"]
        cyc = (
            report.get("cosim", {}).get("cosim_cycles_max")
            or meta.get("known_cosim_cycles")
            or report.get("hls", {}).get("hls_cycles_worst")
        )
        if viv.get("vivado_ok") and cyc is not None and viv.get("t_clk_achieved_ns"):
            # True latency at achieved Fmax (T_target - WNS)
            t_ach = viv["t_clk_achieved_ns"]
            report["true_latency_ns"] = round(cyc * t_ach, 3)
            if meta.get("is_baseline"):
                report["status"] = "BASELINE_POSTROUTE"
            elif report["numerical"].get("extrema_overflow_count", 0) == 0:
                report["status"] = "KEEP_PARETO"
            else:
                report["status"] = "OVERFLOW_VETO"
        else:
            report["status"] = "VIVADO_FAIL"
    elif args.mode == "synth":
        report["status"] = "SYNTH_ONLY"

    _save_report(exp_dir, report)

    if not args.no_record and args.mode in ("full", "vivado-only") and report["vivado_postroute"].get("vivado_ok"):
        _append_tsv(ws_root, report)
        update_pareto_and_board(ws_root)

    print(json.dumps(report, indent=2))
    return 0


def _save_report(exp_dir: str, report: Dict[str, Any]) -> None:
    out_p = os.path.join(exp_dir, "eval_report.json")
    with open(out_p, "w", encoding="utf-8") as fp:
        json.dump(report, fp, indent=2)


def _append_tsv(ws_root: str, rep: Dict[str, Any]) -> None:
    tsv_path = os.path.join(ws_root, "docs", "results.tsv")
    meta = rep.get("meta") or {}
    hls = rep.get("hls") or {}
    cos = rep.get("cosim") or {}
    viv = rep.get("vivado_postroute") or {}
    num = rep.get("numerical") or {}

    cyc_hls = hls.get("hls_cycles_worst") or meta.get("known_hls_cycles") or ""
    cyc_cos = cos.get("cosim_cycles_max") or meta.get("known_cosim_cycles") or ""
    int_cos = cos.get("cosim_interval_max") or meta.get("known_cosim_interval") or ""
    hls_est = hls.get("hls_est_clk_ns") or meta.get("known_hls_est_clk_ns") or ""
    smux = hls.get("sparsemux_count") if hls.get("sparsemux_count") is not None else meta.get("known_sparsemux", "")

    cols = [
        str(rep.get("timestamp", "")),
        str(rep.get("commit", "")),
        str(rep.get("exp_id", "")),
        str(meta.get("island", "baseline")),
        str(meta.get("arch_family", "unknown")),
        str(meta.get("io_mode", "unknown")),
        f"{rep['target_clk_ns']:.3f}" if rep.get("target_clk_ns") else "",
        str(hls_est),
        f"{viv['wns_ns']:.3f}" if viv.get("wns_ns") is not None else "",
        f"{viv['t_clk_achieved_ns']:.3f}" if viv.get("t_clk_achieved_ns") is not None else "",
        str(cyc_hls),
        str(cyc_cos),
        str(int_cos),
        f"{rep['true_latency_ns']:.2f}" if rep.get("true_latency_ns") is not None else "",
        str(viv.get("lut_total", "")),
        str(viv.get("lut_logic", "")),
        str(viv.get("lut_ram", "")),
        str(viv.get("ff", "")),
        str(viv.get("dsp48e1", "")),
        str(viv.get("bram_18k_equiv", "")),
        str(smux),
        f"{num['sqnr_1000_db']:.2f}" if num.get("sqnr_1000_db") is not None else str(meta.get("known_sqnr_db", "")),
        str(num.get("extrema_overflow_count", 0)),
        str(rep.get("status", "")),
        str(meta.get("hypothesis", "")).replace("\t", " ").replace("\n", " "),
    ]
    with open(tsv_path, "a", encoding="utf-8") as fp:
        fp.write("\t".join(cols) + "\n")


if __name__ == "__main__":
    sys.exit(main())
