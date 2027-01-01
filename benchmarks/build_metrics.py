#!/usr/bin/env python3
"""build_metrics.py — 把基准原始日志汇编成机器可读的 benchmarks/metrics.json 与 results.csv。

输入是 benchmarks/run_server_benchmarks.sh 的输出目录 (以及可选的回归日志);
输出里的每一个数值都能在原始日志里逐行找到, 论文/文档只引用 metrics.json 的键。
本脚本不含任何测量逻辑, 也不做任何插值或推测: 缺失的日志对应的节直接省略。

用法:
  python3 benchmarks/build_metrics.py RESULTS_DIR [--out-dir benchmarks] \
      [--regression LABEL=LOG ...] [--commit HASH] [--repo URL]
    RESULTS_DIR   run_server_benchmarks.sh 的 <out_dir> (含 environment.txt, *.log, *.state)
    --regression  回归日志, 统计 [PASS]/[FAIL] 行数与测试套件数, 可多次给出
生成: metrics.json, results.csv, 以及把原始日志复制到 results/<session>/
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import json
import re
import shutil
import sys
from pathlib import Path

SCHEMA_VERSION = "1.0"
NUM = r"[-+]?\d+\.?\d*(?:[EeDd][-+]?\d+)?"


def fnum(s: str) -> float:
    return float(s.replace("D", "E").replace("d", "e"))


def parse_environment(path: Path) -> dict:
    env: dict = {"benchmark_date_utc": None, "gpu": {}, "cpu": {}, "software": {}}
    if not path.is_file():
        return env
    text = path.read_text(errors="replace")
    m = re.search(r"^(\d{4}-\d\d-\d\dT\d\d:\d\d:\d\dZ)", text, re.M)
    if m:
        env["benchmark_date_utc"] = m.group(1)
    m = re.search(r"--- nvidia-smi\n(.*?)(?=\n--- |\Z)", text, re.S)
    if m:
        rows = [ln.strip() for ln in m.group(1).strip().splitlines() if ln.strip()]
        if len(rows) >= 2:
            keys = [k.strip() for k in rows[0].split(",")]
            vals = [v.strip() for v in rows[1].split(",")]
            env["gpu"] = dict(zip(keys, vals))
    m = re.search(r"--- lscpu\n(.*?)(?=\n--- |\Z)", text, re.S)
    if m:
        for ln in m.group(1).splitlines():
            if ":" in ln:
                k, v = ln.split(":", 1)
                env["cpu"][k.strip()] = v.strip()
    m = re.search(r"--- nvfortran\n(.*?)(?=\n--- |\Z)", text, re.S)
    if m:
        env["software"]["nvfortran"] = " ".join(m.group(1).split())
    m = re.search(r"--- gfortran\n(.*?)(?=\n--- |\Z)", text, re.S)
    if m:
        env["software"]["gfortran"] = " ".join(m.group(1).split())
    return env


def parse_states(results: Path) -> dict:
    """*.state 文件: 每个 GPU 基准开跑前的 GPU/负载状态 (run_server_benchmarks.sh 写入)。"""
    states = {}
    for p in sorted(results.glob("*.state")):
        for ln in p.read_text(errors="replace").splitlines():
            if ln.startswith("gpu_state_before:") or ln.startswith("gpu_state_after:") or \
                    ln.startswith("window:") or ln.startswith("cpu_state_before:"):
                key, val = ln.split(":", 1)
                states[f"{p.stem}:{key}"] = val.strip()
    return states


def parse_node_state(results: Path) -> dict:
    """会话级节点状态: 安静窗口判定 + 各 GPU 基准开跑前的读数 + 计时期间是否有其它 GPU 计算进程。"""
    ns: dict = {"gpu_idle_at_start": None, "cpu_quiet_at_start": None, "idle_window": None,
                "gpu_contended_benchmarks": [], "gpu_flagged_by_utilization_only": [],
                "gpu_idle_benchmarks": []}
    w = results / "window.state"
    if w.is_file():
        txt = w.read_text(errors="replace")
        ns["window_state"] = txt.strip()
        m = re.search(r"gpu_utilization_percent=(\S+) other_compute_processes=(\S+) load1=(\S+)", txt)
        if m:
            ns["gpu_utilization_percent_at_start"] = m.group(1)
            ns["other_gpu_processes_at_start"] = m.group(2)
            ns["load1_at_start"] = m.group(3).rstrip("),")
            try:
                # GPU 空闲 = 利用率 <= 10% 且无其它计算进程 (与 run_server_benchmarks.sh 的判据一致)
                ns["gpu_idle_at_start"] = float(m.group(1)) <= 10.0 and int(m.group(2)) == 0
                ns["load1_at_start_is_below_core_count"] = float(m.group(3)) <= 192.0
            except ValueError:
                pass
        m2 = re.search(r"load1 <= (\d+)", txt)
        if m2:
            ns["max_load1_requested"] = int(m2.group(1))
        # "window: idle" = 脚本的安静窗口判据 (GPU 空闲 且 负载 <= max_load1) 同时满足
        ns["idle_window"] = bool(re.search(r"window: idle", txt))
        if ns.get("gpu_idle_at_start") is not None:
            ns["cpu_quiet_at_start"] = bool(ns["idle_window"]) and ns["gpu_idle_at_start"]
    c = results / "cpu.state"
    if c.is_file():
        m = re.search(r"load average: (\S+)", c.read_text(errors="replace"))
        if m:
            ns["load1_before_cpu_benchmarks"] = m.group(1).rstrip(",")
    # 每个 GPU 基准开跑前的读数 (状态行里的第一组三元组; 新格式在同一行追加全部读数)
    # 与基准内部金丝雀 (12.8 GiB 流读) 的时间范围。
    before: dict = {}
    for p in sorted(results.glob("*.state")):
        if p.name in ("window.state", "cpu.state", "after.state"):
            continue
        txt = p.read_text(errors="replace")
        rec: dict = {"script_label": "CONTENDED" if "CONTENDED" in txt else "idle"}
        m = re.search(r"gpu_utilization_percent=(\S+) other_compute_processes=(\S+) load1=(\S+)", txt)
        if m:
            try:
                rec["gpu_utilization_percent"] = float(m.group(1))
                rec["other_compute_processes"] = int(m.group(2))
            except ValueError:
                rec["gpu_utilization_percent"], rec["other_compute_processes"] = m.group(1), m.group(2)
            rec["load1"] = m.group(3).rstrip("),")
        before[p.stem] = rec
    ns["gpu_state_before_each_benchmark"] = before

    def _shared(rec: dict) -> bool:
        try:
            return int(rec.get("other_compute_processes", 0)) > 0
        except (TypeError, ValueError):
            return True

    # 只有"开跑时确有其它计算进程"才算争用。脚本的 CONTENDED 标签还覆盖"利用率读数 > 10%
    # 但无其它进程"的情形 (nvidia-smi 的利用率是上一采样周期的均值, 前一个基准刚退出时
    # 读数会滞后非零), 这类单独列出; 计时期间是否真有干扰看基准内部的金丝雀范围。
    ns["gpu_contended_benchmarks"] = [b for b, r in before.items() if _shared(r)]
    ns["gpu_flagged_by_utilization_only"] = [
        b for b, r in before.items() if not _shared(r) and r["script_label"] == "CONTENDED"]
    ns["gpu_idle_benchmarks"] = [b for b, r in before.items() if r["script_label"] == "idle"]
    canary: dict = {}
    for p in sorted(results.glob("*.log")):
        vals = [fnum(x) for x in re.findall(
            r"\[canary\] 12\.8 GiB stream:\s*(" + NUM + r") ms", p.read_text(errors="replace"))]
        if vals:
            canary[p.stem] = [min(vals), max(vals)]
    if canary:
        ns["canary_12p8GiB_ms_range"] = canary
    return ns


def parse_sop_log(path: Path) -> list[dict]:
    """bench_sop: 每行一个规模. CPU 构建里 'dev' 列是主机路径的重跑 (无 GPU)."""
    rows = []
    if not path.is_file():
        return rows
    pat = re.compile(
        rf"(\d+)x\s*(\d+)x\s*(\d+)\s+N=\s*(\d+)\s+host\s*({NUM}) ms\s*({NUM}) GF/s\s+"
        rf"dev\s*({NUM}) ms\s*({NUM}) GF/s\s+\|dev-host\|/\|host\|=\s*({NUM})\s+sum\(host\)=\s*({NUM})"
    )
    for ln in path.read_text(errors="replace").splitlines():
        m = pat.search(ln)
        if m:
            rows.append(
                {
                    "n1": int(m.group(1)),
                    "n2": int(m.group(2)),
                    "n3": int(m.group(3)),
                    "points": int(m.group(4)),
                    "host_ms": fnum(m.group(5)),
                    "host_gflops": fnum(m.group(6)),
                    "dev_ms": fnum(m.group(7)),
                    "dev_gflops": fnum(m.group(8)),
                    "rel_diff_dev_host": fnum(m.group(9)),
                    "sum_host": fnum(m.group(10)),
                }
            )
    return rows


def parse_fft_log(path: Path) -> dict:
    """bench_fft_scale: fft_1d 节 (n= 行) 与 fft_2d 节 (m= 行), 每次调用耗时 (往返对 / 2)."""
    out = {"thresholds": {}, "fft_1d": [], "fft_2d": []}
    if not path.is_file():
        return out
    section = None
    pat1 = re.compile(rf"n=\s*(\d+)\s+reps=\s*(\d+)\s+t=\s*({NUM}) ms\s+roundtrip=\s*({NUM})\s+canary\s*({NUM})")
    pat2 = re.compile(rf"m=\s*(\d+)\s+reps=\s*(\d+)\s+t=\s*({NUM}) ms\s+roundtrip=\s*({NUM})\s+canary\s*({NUM})")
    for ln in path.read_text(errors="replace").splitlines():
        m = re.search(r"thresholds n1d>=\s*(\d+)\s+n2d>=\s*(\d+)", ln)
        if m:
            out["thresholds"] = {"GPUFFT_MIN_N1D": int(m.group(1)), "GPUFFT_MIN_N2D": int(m.group(2))}
        if "fft_1d" in ln and "ms per call" in ln:
            section = "fft_1d"
        elif "fft_2d" in ln and "ms per call" in ln:
            section = "fft_2d"
        m = pat1.search(ln) if section == "fft_1d" else None
        if m:
            out["fft_1d"].append(
                {"n": int(m.group(1)), "reps": int(m.group(2)), "ms_per_call": fnum(m.group(3)),
                 "roundtrip_rel_err": fnum(m.group(4)), "canary_ms": fnum(m.group(5))}
            )
        m = pat2.search(ln) if section == "fft_2d" else None
        if m:
            out["fft_2d"].append(
                {"m": int(m.group(1)), "reps": int(m.group(2)), "ms_per_call": fnum(m.group(3)),
                 "roundtrip_rel_err": fnum(m.group(4)), "canary_ms": fnum(m.group(5))}
            )
    return out


def parse_qhw_log(path: Path) -> list[dict]:
    rows = []
    if not path.is_file():
        return rows
    pat = re.compile(
        rf"N=\s*(\d+)\s+host\s*({NUM}) ms =\s*({NUM}) ms/step\s+dev\s*({NUM}) ms =\s*({NUM}) ms/step\s+"
        rf"rel diff=\s*({NUM})\s+P_surv=\s*({NUM})\s+\|C\(T\)\|=\s*({NUM})\s+P_min=\s*({NUM})"
    )
    steps = None
    text = path.read_text(errors="replace")
    for ln in text.splitlines():
        m = pat.search(ln)
        if m:
            rows.append(
                {
                    "n": int(m.group(1)),
                    "host_ms": fnum(m.group(2)),
                    "host_ms_per_step": fnum(m.group(3)),
                    "dev_ms": fnum(m.group(4)),
                    "dev_ms_per_step": fnum(m.group(5)),
                    "rel_diff_dev_host": fnum(m.group(6)),
                    "p_surv": fnum(m.group(7)),
                    "abs_c_end": fnum(m.group(8)),
                    "p_step_min": fnum(m.group(9)),
                }
            )
    return rows


def parse_cublas_log(path: Path) -> list[dict]:
    rows = []
    if not path.is_file():
        return rows
    pat = re.compile(rf"n=\s*(\d+)\s+({NUM})\s+({NUM})\s+({NUM})\s+({NUM})\s+({NUM})\s+({NUM})\s+({NUM})\s+({NUM})\s+({NUM})")
    for ln in path.read_text(errors="replace").splitlines():
        m = pat.search(ln)
        if m:
            g = [fnum(x) for x in m.groups()[1:]]
            rows.append(
                {
                    "n": int(m.group(1)),
                    "k1_us": g[0], "k1_tflops": g[1],
                    "k2_us": g[2], "k2_tflops": g[3],
                    "k3_us": g[4], "k3_tflops": g[5],
                    "rel_err_k1": g[6], "rel_err_k2": g[7], "rel_err_k3": g[8],
                }
            )
    return rows


def parse_access_log(path: Path) -> list[dict]:
    rows = []
    if not path.is_file():
        return rows
    pat = re.compile(rf"\s+(v\d)\s+(.*?):\s*({NUM}) us\s+sum\(o\) =\s*({NUM})")
    for ln in path.read_text(errors="replace").splitlines():
        m = pat.search(ln)
        if m:
            rows.append({"variant": m.group(1), "operands": " ".join(m.group(2).split()),
                         "us_per_call": fnum(m.group(3)), "sum_o": fnum(m.group(4))})
    return rows


def parse_bench_gpu_log(path: Path) -> dict:
    out = {}
    if not path.is_file():
        return out
    text = path.read_text(errors="replace")
    for key, pat in (
        ("sop_48cubed_8terms_ms", r"SOP 3D n=\s*48 M=\s*8\s+t=\s*(" + NUM + r") ms"),
        ("fft_1d_2pow22_ms", r"FFT n=\s*4194304\s+t=\s*(" + NUM + r") ms"),
        ("fft_2d_4096sq_ms", r"FFT2D 4096\^2\s+t=\s*(" + NUM + r") ms"),
        ("fft_1d_roundtrip_rel_err", r"\[observe\] FFT1D roundtrip rel err=\s*(" + NUM + r")"),
        ("fft_2d_roundtrip_rel_err", r"\[observe\] FFT2D roundtrip rel err=\s*(" + NUM + r")"),
    ):
        m = re.search(pat, text)
        if m:
            out[key] = fnum(m.group(1))
    return out


def parse_grid3d_log(path: Path) -> dict:
    """bench_grid3d: 每个规模三行 (apply / krylov / traj); 返回 {n: row}. CPU 构建里 dev 列是主机路径的重跑。"""
    rows: dict = {}
    if not path.is_file():
        return rows
    pat_apply = re.compile(rf"n=\s*(\d+)\s+N=\s*(\d+)\s+apply\s+host\s*({NUM}) ms\s*({NUM}) GF/s \| dev\s*({NUM}) ms\s*({NUM}) GF/s \| reldiff\s*({NUM})")
    pat_step = re.compile(rf"n=\s*(\d+)\s+N=\s*(\d+)\s+krylov host\s*({NUM}) ms/step \| dev\s*({NUM}) ms/step \| reldiff\s*({NUM})\s+m_used\s*(\d+)\s+err\s*({NUM})")
    pat_traj = re.compile(rf"n=\s*(\d+)\s+N=\s*(\d+)\s+traj\s+host\s*({NUM}) ms \(\s*(\d+) steps\) \| dev\s*({NUM}) ms \(\s*(\d+) steps\) \| reldiff\s*({NUM})\s+normdrift\s*({NUM})\s+maxerr\s*({NUM})\s+sum\s*({NUM})")
    pat_stab = re.compile(rf"n=\s*(\d+)\s+N=\s*(\d+)\s+stab\s+noise-gain m(\d+)\s*({NUM}) \| m(\d+)\s*({NUM}) \| traj \|m(\d+)-m(\d+)\|\s*({NUM}) \| two-run m(\d+)\s*({NUM})")
    for ln in path.read_text(errors="replace").splitlines():
        m = pat_apply.search(ln)
        if m:
            rows[int(m.group(1))] = {"n": int(m.group(1)), "points": int(m.group(2)), "apply_host_ms": fnum(m.group(3)),
                                     "apply_host_gflops": fnum(m.group(4)), "apply_dev_ms": fnum(m.group(5)),
                                     "apply_dev_gflops": fnum(m.group(6)), "apply_rel_diff_dev_host": fnum(m.group(7))}
            continue
        m = pat_step.search(ln)
        if m and int(m.group(1)) in rows:
            rows[int(m.group(1))].update({"step_host_ms": fnum(m.group(3)), "step_dev_ms": fnum(m.group(4)),
                                          "step_rel_diff_dev_host": fnum(m.group(5)), "m_used": int(m.group(6)),
                                          "err_est_host": fnum(m.group(7))})
            continue
        m = pat_traj.search(ln)
        if m and int(m.group(1)) in rows:
            rows[int(m.group(1))].update({"traj_host_ms": fnum(m.group(3)), "traj_steps": int(m.group(4)),
                                          "traj_dev_ms": fnum(m.group(5)), "traj_rel_diff_dev_host": fnum(m.group(7)),
                                          "traj_norm_drift_host": fnum(m.group(8)), "traj_max_err_host": fnum(m.group(9)),
                                          "traj_abs_sum_host": fnum(m.group(10))})
            continue
        m = pat_stab.search(ln)
        if m and int(m.group(1)) in rows:
            rows[int(m.group(1))].update({f"noise_gain_m{m.group(3)}": fnum(m.group(4)), f"noise_gain_m{m.group(5)}": fnum(m.group(6)),
                                          f"traj_rel_diff_m{m.group(7)}_m{m.group(8)}": fnum(m.group(9)),
                                          f"traj_two_run_rel_diff_m{m.group(10)}": fnum(m.group(11))})
    return rows


def parse_bind_probe(path: Path) -> dict:
    """benchmarks/omp_bind_probe 的汇总行: 每个线程实际允许运行的 CPU 集合 (sched_getaffinity)。"""
    rec: dict = {}
    if not path.is_file():
        return rec
    text = path.read_text(errors="replace")
    m = re.search(r"cpus_online=\s*(\d+)", text)
    if m:
        rec["cpus_online"] = int(m.group(1))
    m = re.search(r"max_threads=\s*(\d+)", text)
    if m:
        rec["max_threads"] = int(m.group(1))
    m = re.search(rf"threads=\s*(\d+)\s+restricted=\s*(\d+)\s+cpus_allowed_per_thread=\s*(\d+)", text)
    if m:
        rec["threads"], rec["threads_restricted"], rec["cpus_allowed_per_thread"] = (int(m.group(1)), int(m.group(2)), int(m.group(3)))
    m = re.search(rf"first_cpu_range=\s*(\d+)\.\.(\d+)\s+last_cpu_range=\s*(\d+)\.\.(\d+)", text)
    if m:
        rec["first_cpu_range"] = [int(m.group(1)), int(m.group(2))]
        rec["last_cpu_range"] = [int(m.group(3)), int(m.group(4))]
    rec["built_without_openmp"] = "built without OpenMP" in text
    return rec


def parse_cpu_scaling(res: Path) -> dict:
    """run_cpu_scaling.sh 的输出目录: 线程数扫描 (pass 1) 与线程放置扫描 (pass 2), 含每次运行前的负载与金丝雀。"""
    out: dict = {"thread_scaling": [], "placement": [], "bind_probes": []}
    if not res.is_dir():
        return out
    name_re = re.compile(r"(sop|fft)_cpu_(gfortran|nvfortran)_t(\d+)(?:_(none|close|spread))?$")
    for p in sorted(res.glob("*_cpu_*_t*.log")):
        m = name_re.match(p.stem)
        if not m:
            continue
        bench, fc, threads, placement = m.group(1), m.group(2), int(m.group(3)), m.group(4)
        rec: dict = {"benchmark": "sop_apply_3d" if bench == "sop" else "fft",
                     "compiler": fc, "threads": threads, "placement": placement or "unbound", "log": p.name}
        st = p.with_suffix(".state")
        if st.is_file():
            ms = re.search(r"cpu_state_before:.*?load1=(\S+)", st.read_text(errors="replace"))
            if ms:
                rec["load1_before"] = ms.group(1)
        vals = [fnum(x) for x in re.findall(r"\[canary\] 12\.8 GiB stream:\s*(" + NUM + r") ms", p.read_text(errors="replace"))]
        if vals:
            rec["canary_ms_range"] = [min(vals), max(vals)]
        if bench == "sop":
            rec["rows"] = [{"points": r["points"], "n": r["n1"], "host_ms": r["host_ms"], "host_gflops": r["host_gflops"]}
                           for r in parse_sop_log(p)]
        else:
            d = parse_fft_log(p)
            rec["rows"] = [{"kind": "fft_1d", "n": r["n"], "ms_per_call": r["ms_per_call"]} for r in d["fft_1d"]] + \
                          [{"kind": "fft_2d", "n": r["m"], "ms_per_call": r["ms_per_call"]} for r in d["fft_2d"]]
        (out["placement"] if placement else out["thread_scaling"]).append(rec)
    for p in sorted(res.glob("bindprobe_*_t*_*.log")):
        m = re.match(r"bindprobe_(gfortran|nvfortran)_t(\d+)_(none|close|spread)$", p.stem)
        if m:
            out["bind_probes"].append({"compiler": m.group(1), "threads": int(m.group(2)),
                                       "placement": m.group(3), "log": p.name, **parse_bind_probe(p)})
    w = res / "window.state"
    if w.is_file():
        out["window_state"] = w.read_text(errors="replace").strip()
    runlog = res / "run.log"
    if runlog.is_file():
        ms = re.findall(r"settled after (\d+)s \(load1=(\S+)\)", runlog.read_text(errors="replace"))
        if ms:
            out["settled_s"], out["load1_after_settle"] = int(ms[-1][0]), ms[-1][1]
    return out


def parse_regression(path: Path) -> dict:
    text = path.read_bytes().decode("utf-8", errors="replace")
    return {
        "log": path.name,
        "pass_assertion_lines": len(re.findall(r"\[PASS\]", text)),
        "fail_assertion_lines": len(re.findall(r"\[FAIL\]", text)),
        "all_passed_banner": "ALL UNIT TESTS PASSED" in text,
        "suites_compiled_line": (re.search(r">> Compiling and running (\d+) test suites", text) or [None, None])[1],
    }


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("results_dir", type=Path)
    ap.add_argument("--out-dir", type=Path, default=Path("benchmarks"))
    ap.add_argument("--regression", action="append", default=[])
    ap.add_argument("--commit", default="")
    ap.add_argument("--repo", default="https://github.com/l1Ha/QuantumGeneralModule")
    ap.add_argument("--software", action="append", default=[],
                    help="可选 KEY=VALUE: 写入 provenance.software 的补充事实 (可多次给出)")
    ap.add_argument("--local-gfortran", default="",
                    help="可选: 本地 gfortran 回归所用编译器版本字符串 (写入 provenance.software.local_gfortran)")
    ap.add_argument("--notes", type=Path, default=None,
                    help="可选 JSON: 另一次会话的测量 (如交互式会话的转录数据), 以 session_id 为键并入 additional_sessions")
    ap.add_argument("--status-file", type=Path, default=None,
                    help="可选: 回归驱动写出的 KEY=VALUE 状态文件 (如服务器上的 GM_reg_status.txt, 含 ELAPSED_S), 原样并入 provenance.regression_status")
    ap.add_argument("--cpu-scaling", type=Path, default=None,
                    help="可选: benchmarks/run_cpu_scaling.sh 的输出目录 (线程数扫描 + 线程放置 + 绑定探针), 并入 cpu_thread_scaling 节")
    args = ap.parse_args()

    res = args.results_dir.resolve()
    if not res.is_dir():
        print(f"[build_metrics] results dir not found: {res}", file=sys.stderr)
        return 1

    # 多线程构建的线程数: 取文件名 omp<N>.log 中最大的 N (omp1.log 是单线程参考, 字典序排在 omp32.log 之前)
    threads = 32
    found = [int(x) for x in re.findall(r"omp(\d+)\.log", " ".join(p.name for p in res.glob("*_omp*.log")))]
    if found:
        threads = max(found)

    metrics: dict = {
        "schema_version": SCHEMA_VERSION,
        "title": "GeneralModule GPU / performance benchmark metrics",
        "generated_at_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "generator": "benchmarks/build_metrics.py (assembles raw benchmark logs; no measurement logic)",
        "units": {"time": "millisecond unless the key says otherwise", "gflops": "1e9 floating-point operations per second"},
        "license": {"this_file_and_raw_logs": "CC-BY-4.0 (LICENSE-DATA.md)", "code": "MIT (LICENSE)"},
        "provenance": {
            "code_repository": args.repo,
            "code_commit": args.commit or None,
            "benchmark_script": "benchmarks/run_server_benchmarks.sh",
            **parse_environment(res / "environment.txt"),
            "gpu_state": parse_states(res),
            "node_state": parse_node_state(res),
            "timing_protocol": (
                "wall-clock per call; result observers (checksums, round-trip errors) defeat dead-code "
                "elimination; bench_sop, bench_fft_scale, bench_qhw and bench_gpu print a device-resident 12.8 GiB "
                "stream canary before each timed section to reveal contention from other processes sharing the GPU "
                "(ranges in provenance.node_state.canary_12p8GiB_ms_range); bench_cublas_kernels and bench_acc_access "
                "have no canary and rely on repeated calls (min of 6, mean of 20) compared against a host reference"
            ),
        },
        "dispatch_thresholds": {
            "SOP_GPU_MIN_N": {"value": 2048, "meaning": "sop_apply_3d offloads to the device when n1*n2*n3 >= value"},
            "QHW_GPU_MIN_N": {"value": 4096, "meaning": "qhw_complex_potential_circuit uses the device-resident path when N >= value"},
            "GPUFFT_MIN_N1D": {"value": 8192, "meaning": "fft_1d dispatches to cuFFT when n >= value"},
            "GPUFFT_MIN_N2D": {"value": 1024, "meaning": "fft_2d dispatches to cuFFT when n1*n2 >= value"},
            "GRID3D_GPU_MIN_N": {"value": 2048, "meaning": "grid_h_apply_3d offloads one application when n1*n2*n3 >= value; "
                                      "the Krylov propagators use the device whenever one is visible (no threshold)"},
        },
        "regression": {},
    }

    for item in args.software:
        k, _, v = item.partition("=")
        metrics["provenance"].setdefault("software", {})[k.strip()] = v.strip()
    if args.local_gfortran:
        metrics["provenance"].setdefault("software", {})["local_gfortran"] = args.local_gfortran

    # ---- 回归 ----
    for item in args.regression:
        label, _, p = item.partition("=")
        pth = Path(p)
        if pth.is_file():
            metrics["regression"][label] = parse_regression(pth)
        else:
            print(f"[build_metrics] regression log missing: {pth}", file=sys.stderr)
    if args.status_file and args.status_file.is_file():
        status: dict = {}
        for ln in args.status_file.read_text(errors="replace").splitlines():
            k, sep, v = ln.partition("=")
            if sep and k.strip():
                status[k.strip()] = v.strip()
        if status:
            metrics["provenance"]["regression_status"] = status
    elif args.status_file:
        print(f"[build_metrics] status file missing: {args.status_file}", file=sys.stderr)

    # ---- SOP ----
    g_cublas = parse_sop_log(res / "sop_gpu_cublas.log")
    g_fallback = parse_sop_log(res / "sop_gpu_fallback.log")
    cpu_gcc = {r["points"]: r for r in parse_sop_log(res / f"sop_cpu_gfortran_omp{threads}.log")}
    cpu_gcc1 = {r["points"]: r for r in parse_sop_log(res / "sop_cpu_gfortran_omp1.log")}
    cpu_nv = {r["points"]: r for r in parse_sop_log(res / f"sop_cpu_nvfortran_omp{threads}.log")}
    fb = {r["points"]: r for r in g_fallback}
    if g_cublas:
        rows = []
        for r in g_cublas:
            pts = r["points"]
            row = {
                "n1": r["n1"], "n2": r["n2"], "n3": r["n3"], "points": pts, "terms": 8,
                "gflop_per_call": round(2.0 * 7 * (r["n1"] + r["n2"] + r["n3"]) * pts * 1e-9, 6),
                "device_cublas_ms": r["dev_ms"],
                "device_cublas_gflops": r["dev_gflops"],
                "rel_diff_device_vs_host": r["rel_diff_dev_host"],
                "host_serial_nvfortran_ms": r["host_ms"],
            }
            if pts in fb:
                row["device_acc_fallback_ms"] = fb[pts]["dev_ms"]
                row["device_acc_fallback_gflops"] = fb[pts]["dev_gflops"]
            for name, src in (("host_gfortran_openmp32_ms", cpu_gcc), ("host_gfortran_1thread_ms", cpu_gcc1),
                              ("host_nvfortran_openmp32_ms", cpu_nv)):
                if pts in src:
                    row[name] = src[pts]["host_ms"]
                    row[name.replace("_ms", "_gflops")] = src[pts]["host_gflops"]
            if "host_gfortran_openmp32_ms" in row:
                row["speedup_cublas_vs_gfortran_openmp32"] = round(row["host_gfortran_openmp32_ms"] / r["dev_ms"], 3)
            row["speedup_cublas_vs_host_serial_nvfortran"] = round(r["host_ms"] / r["dev_ms"], 3)
            rows.append(row)
        metrics["sop_apply_3d"] = {
            "description": (
                "out = H*in for a 3-D sum-of-products Hamiltonian with 8 terms (7 non-zero, dense random "
                "n x n factor matrices); flop count 2*7*(n1+n2+n3)*n1*n2*n3; one call = factors packed and "
                "uploaded once, 21 GEMMs (cuBLAS) or 21 OpenACC kernels (fallback), result copied back"
            ),
            "openmp_threads": threads,
            "rows": rows,
        }

    for key, fname in (("cublas_kernels", "cublas_kernels.log"), ("acc_access_micro_64cubed", "acc_access.log")):
        rows = parse_cublas_log(res / fname) if key == "cublas_kernels" else parse_access_log(res / fname)
        if rows:
            metrics[key] = {
                "description": (
                    "per-GEMM device time (min of 6, data resident on device) for the three contractions of one "
                    "SOP term: K1 single GEMM h1^T*X, K2 batched GEMM over n planes, K3 accumulating GEMM; "
                    "relative errors against a naive host reference"
                    if key == "cublas_kernels" else
                    "OpenACC one-output-per-thread dot-product kernels on a 64^3 grid; variants differ only in "
                    "the two operand indices; isolates L1-bandwidth cost of per-lane 8-byte operand fetches"
                ),
                "rows": rows,
            }

    for key, fname in (("fft", "fft_gpu.log"), ("fft_cpu_gfortran_openmp", f"fft_cpu_gfortran_omp{threads}.log"),
                       ("fft_cpu_gfortran_1thread", "fft_cpu_gfortran_omp1.log"),
                       ("fft_cpu_nvfortran_openmp", f"fft_cpu_nvfortran_omp{threads}.log")):
        d = parse_fft_log(res / fname)
        if d["fft_1d"] or d["fft_2d"]:
            metrics[key] = {
                "description": "ms per call = (forward+inverse round-trip pair)/2; roundtrip_rel_err is the observer",
                "fft_1d": d["fft_1d"],
                "fft_2d": d["fft_2d"],
            }
            if d["thresholds"]:
                metrics[key]["build_thresholds"] = d["thresholds"]

    for key, fname in (("qhw", "qhw_gpu.log"), ("qhw_cpu_gfortran_openmp", f"qhw_cpu_gfortran_omp{threads}.log"),
                       ("qhw_cpu_gfortran_1thread", "qhw_cpu_gfortran_omp1.log"),
                       ("qhw_cpu_nvfortran_openmp", f"qhw_cpu_nvfortran_omp{threads}.log")):
        rows = parse_qhw_log(res / fname)
        if rows:
            metrics[key] = {
                "description": (
                    "complex-potential split-operator propagation (harmonic well + localized absorption, "
                    "Gaussian wave packet) on 2^k points, 400 steps over 60 a.u.; host = forced host path, "
                    "dev = forced device path (3 fused kernels + 2 cuFFT per step); rel_diff_dev_host compares "
                    "p_surv, p_step_min, c_end and the full autocorrelation series"
                ),
                "n_steps": 400,
                "rows": rows,
            }

    # ---- 三维网格哈密顿量: 作用 + 设备驻留 Krylov ----
    g3 = {k: parse_grid3d_log(res / f) for k, f in (
        ("cublas", "grid3d_gpu_cublas.log"), ("fallback", "grid3d_gpu_fallback.log"),
        ("gcc32", f"grid3d_cpu_gfortran_omp{threads}.log"), ("gcc1", "grid3d_cpu_gfortran_omp1.log"),
        ("nv", f"grid3d_cpu_nvfortran_omp{threads}.log"))}
    if g3["cublas"]:
        rows = []
        for n, r in g3["cublas"].items():
            row = {"n": n, "points": r["points"],
                   "gflop_per_apply": round(2.0 * (6 * n + 3) * r["points"] * 1e-9, 6)}
            for key, out in (("apply_host_ms", "host_serial_nvfortran_apply_ms"), ("apply_host_gflops", "host_serial_nvfortran_apply_gflops"),
                             ("step_host_ms", "host_serial_nvfortran_step_ms"), ("traj_host_ms", "host_serial_nvfortran_traj_ms"),
                             ("apply_dev_ms", "device_cublas_apply_ms"), ("apply_dev_gflops", "device_cublas_apply_gflops"),
                             ("apply_rel_diff_dev_host", "apply_rel_diff_dev_host"), ("step_dev_ms", "device_cublas_step_ms"),
                             ("step_rel_diff_dev_host", "step_rel_diff_dev_host"), ("m_used", "m_used"), ("err_est_host", "err_est_host"),
                             ("traj_dev_ms", "device_cublas_traj_ms"), ("traj_steps", "traj_steps"),
                             ("traj_rel_diff_dev_host", "traj_rel_diff_dev_host"), ("traj_norm_drift_host", "traj_norm_drift_host"),
                             ("traj_max_err_host", "traj_max_err_host"), ("noise_gain_m10", "noise_gain_m10"),
                             ("noise_gain_m18", "noise_gain_m18"), ("traj_rel_diff_m10_m14", "traj_rel_diff_m10_m14"),
                             ("traj_two_run_rel_diff_m18", "traj_two_run_rel_diff_m18")):
                if key in r:
                    row[out] = r[key]
            if n in g3["fallback"]:
                f = g3["fallback"][n]
                for key, out in (("apply_dev_ms", "device_acc_fallback_apply_ms"), ("step_dev_ms", "device_acc_fallback_step_ms"),
                                 ("traj_dev_ms", "device_acc_fallback_traj_ms")):
                    if key in f:
                        row[out] = f[key]
            for tag, name in (("gcc32", "host_gfortran_openmp32"), ("gcc1", "host_gfortran_1thread"), ("nv", "host_nvfortran_openmp32")):
                if n in g3[tag]:
                    for key, out in (("apply_host_ms", f"{name}_apply_ms"), ("step_host_ms", f"{name}_step_ms"), ("traj_host_ms", f"{name}_traj_ms")):
                        if key in g3[tag][n]:
                            row[out] = g3[tag][n][key]
            for dev, base in (("device_cublas_step_ms", "host_gfortran_openmp32_step_ms"), ("device_cublas_traj_ms", "host_gfortran_openmp32_traj_ms"),
                              ("device_cublas_apply_ms", "host_gfortran_openmp32_apply_ms")):
                if dev in row and base in row:
                    row[f"speedup_{dev.replace('device_cublas_', 'cublas_')}_vs_gfortran_openmp32"] = round(row[base] / row[dev], 3)
            rows.append(row)
        metrics["grid_hamiltonian_krylov"] = {
            "description": (
                "3-D grid Hamiltonian T1(x)I(x)I + I(x)T2(x)I + I(x)I(x)T3 (sinc-DVR kinetic, dense) + diagonal potential "
                "(three-mode harmonic oscillator, omega = 1/1.3/0.8) + one sum-of-products term q1(x)q2(x)q3 (lam = 0.1); "
                "n x n x n grid; apply = grid_h_apply_3d (stateless, in/out transferred per call); step = one Krylov step "
                "grid_h_krylov_step_3d (m = 10, dt = 0.1, Gaussian wave packet); traj = grid_h_krylov_propagate_3d, 20 steps "
                "in one data region; flop count per application 2*(6n+3)*n^3; host columns are the forced host path "
                "(host_serial_nvfortran from the GPU build logs; gfortran/nvfortran OpenMP columns from the CPU trees)"
            ),
            "krylov_dim": 10, "dt_au": 0.1, "traj_steps": 20, "openmp_threads": threads,
            "rows": rows,
        }

    bg = parse_bench_gpu_log(res / "bench_gpu.log")
    if bg:
        metrics["bench_gpu"] = {"description": "benchmarks/bench_gpu.f90 (5-call means on the GPU + cuBLAS build)", **bg}

    if args.cpu_scaling:
        cs_dir = args.cpu_scaling.resolve()
        if cs_dir.is_dir():
            cs = parse_cpu_scaling(cs_dir)
            cs["description"] = (
                "OpenMP thread-count sweep (pass 1: OMP_NUM_THREADS only) and thread-placement sweep (pass 2: "
                "OMP_PLACES=cores with OMP_PROC_BIND=close/spread versus none) of the host paths on the benchmark node; "
                "each record carries the 1-min load before the run and the 12.8 GiB host-stream canary range; "
                "bind_probes report the CPU set each thread was actually allowed to run on (sched_getaffinity)"
            )
            cs["environment"] = parse_environment(cs_dir / "environment.txt")
            metrics["cpu_thread_scaling"] = cs
        else:
            print(f"[build_metrics] cpu-scaling dir not found: {cs_dir}", file=sys.stderr)
            return 1

    if args.notes and args.notes.is_file():
        notes = json.loads(args.notes.read_text())
        sid = str(notes.get("session_id") or args.notes.parent.name)
        metrics["additional_sessions"] = {sid: notes}

    # ---- 写出 ----
    out_dir = args.out_dir
    (out_dir / "results").mkdir(parents=True, exist_ok=True)
    session = res.name
    dst = out_dir / "results" / session
    if dst.exists():
        shutil.rmtree(dst)
    shutil.copytree(res, dst, ignore=shutil.ignore_patterns("build.log"))
    metrics["provenance"]["raw_results_dir"] = f"benchmarks/results/{session}"
    metrics["provenance"]["raw_file_sha256"] = {
        p.name: sha256_file(p) for p in sorted(dst.iterdir()) if p.is_file() and p.name != "environment.txt"
    }
    # 线程扩展会话的原始日志同样入库 (独立目录), 与主会话一样记录 SHA-256
    if "cpu_thread_scaling" in metrics and args.cpu_scaling:
        cs_src = args.cpu_scaling.resolve()
        cs_dst = out_dir / "results" / cs_src.name
        if cs_dst.exists():
            shutil.rmtree(cs_dst)
        shutil.copytree(cs_src, cs_dst, ignore=shutil.ignore_patterns("build.log"))
        metrics["cpu_thread_scaling"]["raw_results_dir"] = f"benchmarks/results/{cs_src.name}"
        metrics["cpu_thread_scaling"]["raw_file_sha256"] = {
            p.name: sha256_file(p) for p in sorted(cs_dst.iterdir()) if p.is_file() and p.name != "environment.txt"}

    # results.csv: 长表 (section, variant, size, metric, value, unit)
    fields = ["section", "variant", "size", "metric", "value", "unit"]
    csv_rows: list[dict] = []

    def add(section, variant, size, metric, value, unit="ms"):
        csv_rows.append({"section": section, "variant": variant, "size": size, "metric": metric, "value": value, "unit": unit})

    for r in metrics.get("sop_apply_3d", {}).get("rows", []):
        sz = f"{r['n1']}x{r['n2']}x{r['n3']}"
        for k, v in r.items():
            if k in ("n1", "n2", "n3"):
                continue
            unit = "ms" if k.endswith("_ms") else ("GF/s" if k.endswith("_gflops") else ("1" if k.startswith("rel_diff") or k.startswith("speedup") else "count"))
            add("sop_apply_3d", "call", sz, k, v, unit)
    for r in metrics.get("cublas_kernels", {}).get("rows", []):
        for k in ("k1", "k2", "k3"):
            add("cublas_kernels", k, str(r["n"]), "us", r[f"{k}_us"], "us")
            add("cublas_kernels", k, str(r["n"]), "tflops", r[f"{k}_tflops"], "TF/s")
    for r in metrics.get("acc_access_micro_64cubed", {}).get("rows", []):
        add("acc_access_micro_64cubed", r["variant"], "64x64x64", "us_per_call", r["us_per_call"], "us")
    for key in ("fft", "fft_cpu_gfortran_openmp", "fft_cpu_gfortran_1thread", "fft_cpu_nvfortran_openmp"):
        for r in metrics.get(key, {}).get("fft_1d", []):
            add(key, "fft_1d", str(r["n"]), "ms_per_call", r["ms_per_call"])
        for r in metrics.get(key, {}).get("fft_2d", []):
            add(key, "fft_2d", f"{r['m']}x{r['m']}", "ms_per_call", r["ms_per_call"])
    for key in ("qhw", "qhw_cpu_gfortran_openmp", "qhw_cpu_gfortran_1thread", "qhw_cpu_nvfortran_openmp"):
        for r in metrics.get(key, {}).get("rows", []):
            add(key, "host", str(r["n"]), "ms_per_step", r["host_ms_per_step"])
            add(key, "dev", str(r["n"]), "ms_per_step", r["dev_ms_per_step"])
            add(key, "dev", str(r["n"]), "rel_diff_dev_host", r["rel_diff_dev_host"], "1")
    for r in metrics.get("grid_hamiltonian_krylov", {}).get("rows", []):
        for k, v in r.items():
            if k in ("n", "points"):
                continue
            unit = "ms" if k.endswith("_ms") else ("GF/s" if k.endswith("_gflops") else ("1" if k.startswith("rel_diff") or k.startswith("speedup") or k.startswith("norm") or k.startswith("err") else "count"))
            add("grid_hamiltonian_krylov", "call", f"{r['n']}x{r['n']}x{r['n']}", k, v, unit)
    for key in ("thread_scaling", "placement"):
        for rec in metrics.get("cpu_thread_scaling", {}).get(key, []):
            for r in rec["rows"]:
                size = f"{r['n']}x{r['n']}x{r['n']}" if "n" in r and rec["benchmark"] == "sop_apply_3d" else str(r.get("n", r.get("points")))
                if rec["benchmark"] == "sop_apply_3d":
                    add("cpu_thread_scaling", f"{rec['compiler']}_t{rec['threads']}_{rec['placement']}", size, "ms", r["host_ms"])
                else:
                    add("cpu_thread_scaling", f"{rec['compiler']}_t{rec['threads']}_{rec['placement']}", f"{r['kind']}:{size}", "ms_per_call", r["ms_per_call"])
    for rec in metrics.get("cpu_thread_scaling", {}).get("bind_probes", []):
        add("cpu_thread_scaling", f"{rec['compiler']}_t{rec['threads']}_{rec['placement']}", "probe", "threads_restricted", rec.get("threads_restricted"), "count")
    with (out_dir / "results.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(csv_rows)

    (out_dir / "metrics.json").write_text(json.dumps(metrics, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"[build_metrics] wrote {out_dir / 'metrics.json'} ({len(json.dumps(metrics)) // 1024} KiB), "
          f"{out_dir / 'results.csv'} ({len(csv_rows)} rows), raw logs -> {dst}")
    print("[build_metrics] sections:", ", ".join(k for k in metrics if k not in ("schema_version", "title", "generated_at_utc", "generator", "units", "provenance")))
    return 0


if __name__ == "__main__":
    sys.exit(main())
