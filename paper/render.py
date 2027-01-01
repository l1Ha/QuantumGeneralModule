#!/usr/bin/env python3
"""render.py — 由 benchmarks/metrics.json 渲染论文 (paper/paper.md) 与全部图表。

论文里的每一个数值都来自 metrics.json: 正文用 {{M:...}} 占位符, 表格用 {{T:...}},
图用 {{F:...}}。本脚本不做任何计算或测量, 只做查表、排版与绘图; 解析不到的占位符
原样保留并列出, 以便人工修正正文 (绝不填 0 或猜测值)。

用法:
  python3 paper/render.py [--metrics benchmarks/metrics.json] [--out paper/paper.md]
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).resolve().parent
FIGDIR = HERE / "figures"
INTERACTIVE = "2026-12-25_interactive"


# --------------------------------------------------------------------------- 取数
class Data:
    def __init__(self, metrics: dict):
        self.m = metrics
        prov = metrics.get("provenance", {})
        self.raw_session = Path(prov.get("raw_results_dir", "")).name or None
        # 主会话的 GPU 是否空闲 (与 CPU 负载分开记录): 设备路径数字以它为准
        idle = (prov.get("node_state") or {}).get("gpu_idle_at_start")
        if idle is None:
            idle = (prov.get("node_state") or {}).get("idle_window")
        self.raw_is_idle = bool(idle)
        add = metrics.get("additional_sessions", {})
        if metrics.get("sop_apply_3d", {}).get("rows") and idle:
            self.sop_source = "raw"
        elif INTERACTIVE in add and add[INTERACTIVE].get("sop_apply_3d", {}).get("rows"):
            self.sop_source = "interactive"
        else:
            self.sop_source = "raw"
        if self.sop_source == "raw":
            self.sop = metrics.get("sop_apply_3d", {}).get("rows", [])
            self.sop_session = self.raw_session
        else:
            self.sop = add[INTERACTIVE]["sop_apply_3d"]["rows"]
            self.sop_session = INTERACTIVE
        self.sop_by_n = {r["n1"]: r for r in self.sop}
        self.sop_raw_by_n = {r["n1"]: r for r in metrics.get("sop_apply_3d", {}).get("rows", [])}
        # 内核级与访存微基准: 优先取带原始日志的会话, 其次取交互式会话的转录数据
        inter = add.get(INTERACTIVE, {})
        self.kernels_source = "raw" if metrics.get("cublas_kernels", {}).get("rows") else ("interactive" if inter.get("cublas_kernels") else None)
        self.cublas = {r["n"]: r for r in metrics.get("cublas_kernels", {}).get("rows", []) or inter.get("cublas_kernels", {}).get("rows", [])}
        self.access_source = "raw" if metrics.get("acc_access_micro_64cubed", {}).get("rows") else ("interactive" if inter.get("acc_access_micro_64cubed") else None)
        self.access = metrics.get("acc_access_micro_64cubed", {}).get("rows", []) or inter.get("acc_access_micro_64cubed", {}).get("rows", [])
        self.regression = metrics.get("regression", {})

    # --- 通用占位符 {{M:path:fmt}} ---
    def value(self, path: str):
        parts = path.split(".")
        cur = self.m
        for p in parts:
            if isinstance(cur, dict) and p in cur:
                cur = cur[p]
            elif isinstance(cur, list):
                try:
                    cur = cur[int(p)]
                except (ValueError, IndexError):
                    return None
            else:
                return None
        return cur

    def sop_fmt(self, n: int, key: str, fmt: str) -> str:
        r = self.sop_by_n.get(int(n))
        if not r or key not in r:
            return "n/a"
        return format(r[key], fmt)


def fmt(v, spec: str = "") -> str:
    if v is None:
        return "n/a"
    if isinstance(v, bool):
        return "yes" if v else "no"
    if isinstance(v, float) and spec:
        return format(v, spec)
    if isinstance(v, float) and not spec:
        return f"{v:g}"
    return str(v)


# --------------------------------------------------------------------------- 表格
def table_regression(d: Data) -> str:
    gcc_ver = (d.m.get("provenance", {}).get("software", {}) or {}).get("gfortran_local", "")
    gcc_ver = (re.search(r"(\d+\.\d+\.\d+)", gcc_ver) or [None, ""])[1]
    gname = "gfortran " + gcc_ver if gcc_ver else "gfortran"
    labels = [
        ("gfortran_serial", f"{gname}, serial (20-core workstation)"),
        ("gfortran_openmp", f"{gname}, OpenMP, 2 threads per suite (20-core workstation)"),
        ("nvfortran_openmp", "nvfortran 25.5, OpenMP (12 threads per suite)"),
        ("gpu_cublas", "nvfortran 25.5, OpenACC + cuFFT + cuBLAS (device paths active)"),
        ("gpu_fallback", "nvfortran 25.5, OpenACC + cuFFT, no cuBLAS (device paths active)"),
    ]
    out = ["| Build configuration | Suites | Assertions passed | Failed | Banner | Log |",
           "|---|---:|---:|---:|---|---|"]
    for key, name in labels:
        r = d.regression.get(key)
        if not r:
            out.append(f"| {name} | n/a | n/a | n/a | n/a | not supplied |")
            continue
        out.append(f"| {name} | {r.get('suites_compiled_line') or 'n/a'} | {r['pass_assertion_lines']} | "
                   f"{r['fail_assertion_lines']} | {'yes' if r['all_passed_banner'] else 'NO'} | `{r['log']}` |")
    return "\n".join(out)


def table_sop(d: Data) -> str:
    rows = d.sop
    has_fb = any("device_acc_fallback_ms" in r for r in rows)
    out = ["| n | points N | GFLOP per call | device, cuBLAS (ms) | device, cuBLAS (GF/s) | "
           + ("device, OpenACC kernels (ms) | " if has_fb else "")
           + "host, nvfortran serial (ms) | host, gfortran, 32 threads (ms) | host, gfortran, 1 thread (ms) | "
             "speed-up vs 32 threads | speed-up vs serial |",
           "|---:|---:|---:|---:|---:|" + ("---:|" if has_fb else "") + "---:|---:|---:|---:|---:|"]
    for r in rows:
        cells = [str(r["n1"]), f"{r['points']:,}", f"{r['gflop_per_call']:.3f}", f"{r['device_cublas_ms']:.4f}",
                 f"{r['device_cublas_gflops']:.0f}"]
        if has_fb:
            cells.append(f"{r['device_acc_fallback_ms']:.3f}" if "device_acc_fallback_ms" in r else "not run")
        cells += [f"{r['host_serial_nvfortran_ms']:.4f}" if "host_serial_nvfortran_ms" in r else "n/a",
                  f"{r['host_gfortran_openmp32_ms']:.2f}" if "host_gfortran_openmp32_ms" in r else "n/a",
                  f"{r['host_gfortran_1thread_ms']:.2f}" if "host_gfortran_1thread_ms" in r else "n/a",
                  f"{r['speedup_cublas_vs_gfortran_openmp32']:.1f}" if "speedup_cublas_vs_gfortran_openmp32" in r else "n/a",
                  f"{r['speedup_cublas_vs_host_serial_nvfortran']:.1f}" if "speedup_cublas_vs_host_serial_nvfortran" in r else "n/a"]
        out.append("| " + " | ".join(cells) + " |")
    return "\n".join(out)


def table_cublas(d: Data) -> str:
    out = ["| n | K1 time (us) | K1 (TF/s) | K2 time (us) | K2 (TF/s) | K3 time (us) | K3 (TF/s) |",
           "|---:|---:|---:|---:|---:|---:|---:|"]
    for n in sorted(d.cublas):
        r = d.cublas[n]
        out.append(f"| {n} | {r['k1_us']:.0f} | {r['k1_tflops']:.2f} | {r['k2_us']:.0f} | {r['k2_tflops']:.2f} | "
                   f"{r['k3_us']:.0f} | {r['k3_tflops']:.2f} |")
    return "\n".join(out)


def table_access(d: Data) -> str:
    if not d.access:
        return "(not measured)"
    out = ["| Variant | Operand indices | Time per call (us) |", "|---|---|---:|"]
    for r in d.access:
        out.append(f"| {r['variant']} | `{r['operands']}` | {r['us_per_call']:.1f} |")
    return "\n".join(out)


def fft_pairs(d: Data, which: str):
    """(size, gpu_ms, omp_ms, omp1_ms, gpu_err) 对齐表; GPU 键为 'fft', CPU 键按线程数命名。"""
    gpu = {r["n"] if which == "fft_1d" else r["m"]: r for r in d.m.get("fft", {}).get(which, [])}
    omp = {r["n"] if which == "fft_1d" else r["m"]: r for r in d.m.get("fft_cpu_gfortran_openmp", {}).get(which, [])}
    omp1 = {r["n"] if which == "fft_1d" else r["m"]: r for r in d.m.get("fft_cpu_gfortran_1thread", {}).get(which, [])}
    return gpu, omp, omp1


def table_fft(d: Data, which: str) -> str:
    gpu, omp, omp1 = fft_pairs(d, which)
    unit = "n" if which == "fft_1d" else "m (m x m)"
    out = [f"| {unit} | GPU build, cuFFT (ms) | host, gfortran 32 threads (ms) | host, gfortran 1 thread (ms) | "
             f"round-trip rel. error (GPU) | ratio 32 threads / cuFFT |", "|---:|---:|---:|---:|---:|---:|"]
    thr = 8192 if which == "fft_1d" else 32          # GPUFFT_MIN_N1D / sqrt(GPUFFT_MIN_N2D)
    for s in sorted(gpu):
        g = gpu[s]
        o = omp.get(s, {}).get("ms_per_call")
        o1 = omp1.get(s, {}).get("ms_per_call")
        mark = "" if s >= thr else " †"
        ratio = f"{(o / g['ms_per_call']):.1f}" if o is not None else "n/a"
        out.append(f"| {s:,} | {g['ms_per_call']:.4f}{mark} | {fmt(o, '.3f')} | {fmt(o1, '.3f')} | {g['roundtrip_rel_err']:.1e} | {ratio} |")
    return "\n".join(out)


def table_replication(d: Data) -> str:
    """两个空闲 GPU 会话的设备耗时对照 (主会话 = 带原始日志的会话; 另一会话 = 交互式转录数据)。"""
    other = d.sop_by_n if d.sop_source != "raw" else d.sop_raw_by_n
    if d.sop_source == "raw":
        other = {r["n1"]: r for r in d.m.get("additional_sessions", {}).get(INTERACTIVE, {}).get("sop_apply_3d", {}).get("rows", [])}
    rows = [r for r in d.sop if r["n1"] in other]
    if not rows:
        return "(not available)"
    out = ["| n | device, cuBLAS (ms), logged session | device, cuBLAS (ms), interactive session | ratio logged / interactive | "
           "host, nvfortran serial (ms), logged | host, nvfortran serial (ms), interactive | ratio logged / interactive |",
           "|---:|---:|---:|---:|---:|---:|---:|"]
    for r in rows:
        o = other[r["n1"]]
        if "host_serial_nvfortran_ms" not in o or "host_serial_nvfortran_ms" not in r:
            continue
        out.append(f"| {r['n1']} | {r['device_cublas_ms']:.3f} | {o['device_cublas_ms']:.3f} | {r['device_cublas_ms'] / o['device_cublas_ms']:.2f} | "
                   f"{r['host_serial_nvfortran_ms']:.2f} | {o['host_serial_nvfortran_ms']:.2f} | {r['host_serial_nvfortran_ms'] / o['host_serial_nvfortran_ms']:.2f} |")
    return "\n".join(out)


def table_thresholds(d: Data) -> str:
    sop = d.sop_by_n
    out = ["| Public entry point | Threshold constant | Value | Measured cross-over against the single-thread host | Device speed-up at the threshold |",
           "|---|---|---:|---|---:|"]
    # SOP: 12^3 / 16^3
    if 12 in sop and 16 in sop and "host_serial_nvfortran_ms" in sop[12]:
        out.append(f"| `sop_apply_3d` | `SOP_GPU_MIN_N` | 2048 points | between 12³ = 1728 (device {sop[12]['device_cublas_ms']:.3f} against host {sop[12]['host_serial_nvfortran_ms']:.3f} ms) and 16³ = 4096 | "
                   f"{sop[16]['speedup_cublas_vs_host_serial_nvfortran']:.1f}× at 16³ |")
    q = d.m.get("qhw", {}).get("rows", [])
    qh = {r["n"]: r for r in q}
    lo = next((r["n"] for r in q if r["dev_ms_per_step"] < r["host_ms_per_step"]), None)
    if lo:
        r = qh[lo]
        nxt = next((x["n"] for x in q if x["n"] > lo), None)
        sp = f"{qh[nxt]['host_ms_per_step'] / qh[nxt]['dev_ms_per_step']:.1f}× at N = {nxt:,}" if nxt in qh else "n/a"
        out.append(f"| `qhw_complex_potential_circuit` | `QHW_GPU_MIN_N` | 4096 points | between N = {lo // 2:,} and {lo:,} (first size where the device is faster: {lo:,}) | {sp} |")
    g1 = {r["n"]: r for r in d.m.get("fft", {}).get("fft_1d", [])}
    c1 = {r["n"]: r for r in d.m.get("fft_cpu_gfortran_1thread", {}).get("fft_1d", [])}
    if 8192 in g1 and 8192 in c1:
        out.append(f"| `fft_1d` | `GPUFFT_MIN_N1D` | 8192 points | at the threshold itself: device {g1[8192]['ms_per_call']:.3f} ms against {c1[8192]['ms_per_call']:.3f} ms (gfortran, 1 thread) | "
                   f"{c1[8192]['ms_per_call'] / g1[8192]['ms_per_call']:.1f}× |")
    g2 = {r["m"]: r for r in d.m.get("fft", {}).get("fft_2d", [])}
    c2 = {r["m"]: r for r in d.m.get("fft_cpu_gfortran_1thread", {}).get("fft_2d", [])}
    if 32 in g2 and 32 in c2:
        out.append(f"| `fft_2d` | `GPUFFT_MIN_N2D` | 1024 elements | at the smallest measured order, 32×32 = 1024 elements: device {g2[32]['ms_per_call']:.3f} ms against {c2[32]['ms_per_call']:.3f} ms (gfortran, 1 thread) | "
                   f"{c2[32]['ms_per_call'] / g2[32]['ms_per_call']:.1f}× |")
    return "\n".join(out)


def table_qhw(d: Data) -> str:
    rows = d.m.get("qhw", {}).get("rows", [])
    omp = {r["n"]: r for r in d.m.get("qhw_cpu_gfortran_openmp", {}).get("rows", [])}
    omp1 = {r["n"]: r for r in d.m.get("qhw_cpu_gfortran_1thread", {}).get("rows", [])}
    out = ["| N | device (ms/step) | host in GPU build (ms/step) | host, gfortran 32 threads (ms/step) | "
           "host, gfortran 1 thread (ms/step) | rel. diff device vs host | P_surv |", "|---:|---:|---:|---:|---:|---:|---:|"]
    for r in rows:
        o = omp.get(r["n"], {}).get("host_ms_per_step")
        o1 = omp1.get(r["n"], {}).get("host_ms_per_step")
        out.append(f"| {r['n']:,} | {r['dev_ms_per_step']:.4f} | {r['host_ms_per_step']:.4f} | {fmt(o, '.4f')} | "
                   f"{fmt(o1, '.4f')} | {r['rel_diff_dev_host']:.1e} | {r['p_surv']:.6f} |")
    return "\n".join(out)


def doc_sop_table(d: Data) -> str:
    rows = d.sop
    has_fb = any("device_acc_fallback_ms" in r for r in rows)
    out = ["| n | 点数 N | GFLOP/次 | 设备 cuBLAS (ms) | 设备 cuBLAS (GF/s) | "
           + ("设备 手写 OpenACC 核 (ms) | " if has_fb else "")
           + "主机 nvfortran 串行 (ms) | 主机 gfortran 32 线程 (ms) | 主机 gfortran 单线程 (ms) | 对 32 线程加速比 | 对串行加速比 |",
           "|---:|---:|---:|---:|---:|" + ("---:|" if has_fb else "") + "---:|---:|---:|---:|---:|"]
    for r in rows:
        cells = [str(r["n1"]), f"{r['points']:,}", f"{r['gflop_per_call']:.3f}", f"{r['device_cublas_ms']:.4f}", f"{r['device_cublas_gflops']:.0f}"]
        if has_fb:
            cells.append(f"{r['device_acc_fallback_ms']:.3f}" if "device_acc_fallback_ms" in r else "未测")
        cells += [f"{r['host_serial_nvfortran_ms']:.4f}", f"{r['host_gfortran_openmp32_ms']:.2f}", f"{r['host_gfortran_1thread_ms']:.2f}",
                  f"{r['speedup_cublas_vs_gfortran_openmp32']:.1f}", f"{r['speedup_cublas_vs_host_serial_nvfortran']:.1f}"]
        out.append("| " + " | ".join(cells) + " |")
    return "\n".join(out)


def doc_cublas_table(d: Data) -> str:
    out = ["| n | K1 (µs) | K1 (TF/s) | K2 (µs) | K2 (TF/s) | K3 (µs) | K3 (TF/s) | 峰值占比 (三者最小–最大) |",
           "|---:|---:|---:|---:|---:|---:|---:|---|"]
    for n in sorted(d.cublas):
        r = d.cublas[n]
        lo = min(r["k1_tflops"], r["k2_tflops"], r["k3_tflops"]) / 9700.0 * 100.0
        hi = max(r["k1_tflops"], r["k2_tflops"], r["k3_tflops"]) / 9700.0 * 100.0
        out.append(f"| {n} | {r['k1_us']:.0f} | {r['k1_tflops']:.2f} | {r['k2_us']:.0f} | {r['k2_tflops']:.2f} | "
                   f"{r['k3_us']:.0f} | {r['k3_tflops']:.2f} | {lo:.0f}–{hi:.0f}% |")
    return "\n".join(out)


def doc_access_table(d: Data) -> str:
    if not d.access:
        return "(未测)"
    out = ["| 变体 | 操作数下标 | 每次调用 (µs) | 相对 v5 |", "|---|---|---:|---:|"]
    v5 = next((r["us_per_call"] for r in d.access if r["variant"] == "v5"), None)
    for r in d.access:
        ratio = f"{r['us_per_call'] / v5:.1f}×" if v5 else "n/a"
        out.append(f"| {r['variant']} | `{r['operands']}` | {r['us_per_call']:.1f} | {ratio} |")
    return "\n".join(out)


def _pairs(d: Data, which: str):
    gpu = {r["n"] if which == "fft_1d" else r["m"]: r for r in d.m.get("fft", {}).get(which, [])}
    omp = {r["n"] if which == "fft_1d" else r["m"]: r for r in d.m.get("fft_cpu_gfortran_openmp", {}).get(which, [])}
    omp1 = {r["n"] if which == "fft_1d" else r["m"]: r for r in d.m.get("fft_cpu_gfortran_1thread", {}).get(which, [])}
    return gpu, omp, omp1


def doc_fft_table(d: Data, which: str) -> str:
    gpu, omp, omp1 = _pairs(d, which)
    thr = 8192 if which == "fft_1d" else 32
    out = ["| 规模 | GPU 构建 (ms) | gfortran 32 线程 (ms) | gfortran 单线程 (ms) | 往返误差 (GPU) | 32 线程 / GPU |",
           "|---:|---:|---:|---:|---:|---:|"]
    for s in sorted(gpu):
        g = gpu[s]
        o = omp.get(s, {}).get("ms_per_call")
        o1 = omp1.get(s, {}).get("ms_per_call")
        out.append(f"| {s:,} | {g['ms_per_call']:.4f}{'' if s >= thr else ' †'} | {fmt(o, '.3f')} | {fmt(o1, '.3f')} | "
                   f"{g['roundtrip_rel_err']:.1e} | {fmt(o / g['ms_per_call'] if o else None, '.1f')} |")
    return "\n".join(out)


def doc_qhw_table(d: Data) -> str:
    rows = d.m.get("qhw", {}).get("rows", [])
    omp = {r["n"]: r.get("host_ms_per_step") for r in d.m.get("qhw_cpu_gfortran_openmp", {}).get("rows", [])}
    omp1 = {r["n"]: r.get("host_ms_per_step") for r in d.m.get("qhw_cpu_gfortran_1thread", {}).get("rows", [])}
    out = ["| N | 设备 (ms/步) | 主机路径, 同一构建 (ms/步) | gfortran 32 线程 (ms/步) | gfortran 单线程 (ms/步) | 设备对主机相对差 | P_surv |",
           "|---:|---:|---:|---:|---:|---:|---:|"]
    for r in rows:
        out.append(f"| {r['n']:,} | {r['dev_ms_per_step']:.4f} | {r['host_ms_per_step']:.4f} | {fmt(omp.get(r['n']), '.3f')} | "
                   f"{fmt(omp1.get(r['n']), '.3f')} | {r['rel_diff_dev_host']:.1e} | {r['p_surv']:.6f} |")
    return "\n".join(out)


def doc_x(d: Data, key: str) -> str:
    """文档里的派生数值 (与稿件同一套规则)。"""
    return resolve_m(d, key)


PENDING = "*（待填：本节由基准会话的 `metrics.json` 渲染；相应的会话尚未在空闲窗口完成。）*"


def doc_grid3d_table(d: Data) -> str:
    """三维网格哈密顿量: 作用 / 单步 Krylov / 整条轨迹, 设备对主机。"""
    rows = d.m.get("grid_hamiltonian_krylov", {}).get("rows", [])
    if not rows:
        return PENDING
    out = ["| n | 点数 N | GFLOP/次 | 作用: 设备 cuBLAS (ms) | 作用: 主机 gfortran 32 线程 (ms) | Krylov 步: 设备 (ms/步) | 主机 gfortran 32 线程 (ms/步) | "
           "轨迹 20 步: 设备 (ms) | 主机 gfortran 32 线程 (ms) | 轨迹加速比 (对 32 线程) | 设备对主机相对差 (单步) | m_used | 后验误差: 首步 / 轨迹最大 (主机) |",
           "|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for r in rows:
        sp = r.get("speedup_cublas_traj_ms_vs_gfortran_openmp32")
        out.append(f"| {r['n']} | {r['points']:,} | {r['gflop_per_apply']:.4g} | {fmt(r.get('device_cublas_apply_ms'), '.4f')} | "
                   f"{fmt(r.get('host_gfortran_openmp32_apply_ms'), '.3f')} | {fmt(r.get('device_cublas_step_ms'), '.4f')} | "
                   f"{fmt(r.get('host_gfortran_openmp32_step_ms'), '.3f')} | {fmt(r.get('device_cublas_traj_ms'), '.3f')} | "
                   f"{fmt(r.get('host_gfortran_openmp32_traj_ms'), '.3f')} | {fmt(sp, '.1f')} | "
                   f"{r['step_rel_diff_dev_host']:.1e} | {r['m_used']} | {r['err_est_host']:.1e} / {fmt(r.get('traj_max_err_host'), '.1e')} |")
    return "\n".join(out)


def doc_grid3d_stability(d: Data) -> str:
    """三维网格哈密顿量: 稳定性观察行 (白噪声放大率, m = 10 与 m = 14 轨迹的差)。"""
    rows = d.m.get("grid_hamiltonian_krylov", {}).get("rows", [])
    if not rows:
        return PENDING
    out = ["| n | 白噪声放大率: m = 10 | m = 18 | 轨迹 m = 10 对 m = 14 的相对差 (截断误差) | 两次 m = 18 轨迹的差 (只差归约次序) |",
           "|---:|---:|---:|---:|---:|"]
    for r in rows:
        out.append(f"| {r['n']} | {fmt(r.get('noise_gain_m10'), '.3g')} | {fmt(r.get('noise_gain_m18'), '.3g')} | "
                   f"{fmt(r.get('traj_rel_diff_m10_m14'), '.1e')} | {fmt(r.get('traj_two_run_rel_diff_m18'), '.1e')} |")
    return "\n".join(out)


def doc_cpu_scaling_tables(d: Data) -> str:
    """主机路径的 OpenMP 线程数扫描 (128³ 的 sop_apply_3d 与 2D FFT) 与线程放置扫描。"""
    cs = d.m.get("cpu_thread_scaling") or {}
    ts = cs.get("thread_scaling", [])
    if not ts:
        return PENDING
    def pick(bench, comp):
        return {rec["threads"]: rec for rec in ts if rec["benchmark"] == bench and rec["compiler"] == comp}
    sop_g, sop_n = pick("sop_apply_3d", "gfortran"), pick("sop_apply_3d", "nvfortran")
    fft_g, fft_n = pick("fft", "gfortran"), pick("fft", "nvfortran")
    threads = sorted(set(sop_g) | set(sop_n))
    def sop_ms(src, T):
        rec = src.get(T)
        if not rec:
            return None
        row = next((r for r in rec["rows"] if r.get("points") == 128**3), None)
        return row and row["host_ms"]
    def fft_ms(src, T):
        rec = src.get(T)
        if not rec:
            return None
        row = next((r for r in rec["rows"] if r.get("kind") == "fft_2d" and r.get("n") == 256), None)
        return row and row["ms_per_call"]
    out = ["| 线程数 | sop_apply_3d 128³ gfortran (ms) | nvfortran (ms) | fft_2d 256² gfortran (ms) | nvfortran (ms) | gfortran 对 1 线程加速比 (sop) | 开跑前 load1 |",
           "|---:|---:|---:|---:|---:|---:|---:|"]
    base = sop_ms(sop_g, 1)
    for T in threads:
        s = sop_ms(sop_g, T)
        sp = (base / s) if (base and s) else None
        out.append(f"| {T} | {fmt(s, '.3f')} | {fmt(sop_ms(sop_n, T), '.3f')} | {fmt(fft_ms(fft_g, T), '.4f')} | {fmt(fft_ms(fft_n, T), '.4f')} | "
                   f"{fmt(sp, '.2f')} | {fmt((sop_g.get(T) or {}).get('load1_before'), '')} |")
    text = ["**线程数扫描**（只设 `OMP_NUM_THREADS`；128³ 的 `sop_apply_3d` 与 256² 的 `fft_2d`；每次运行前的 1 分钟负载随行给出）", "",
            "\n".join(out), ""]
    pl = cs.get("placement", [])
    if pl:
        def pl_ms(bench, comp, T, place):
            rec = next((r for r in pl if r["benchmark"] == bench and r["compiler"] == comp and r["threads"] == T and r["placement"] == place), None)
            if not rec:
                return None
            row = next((r for r in rec["rows"] if r.get("points") == 128**3), None)
            return row and row["host_ms"]
        pt = sorted({r["threads"] for r in pl})
        rows2 = ["| 线程数 | 编译器 | none (ms) | close (ms) | spread (ms) | 绑定探针: 受限线程数 / 每线程允许 CPU 数 (none / close / spread) |",
                 "|---:|---|---:|---:|---:|---|"]
        probes = {(b["compiler"], b["threads"], b["placement"]): b for b in cs.get("bind_probes", [])}
        for T in pt:
            for comp in ("gfortran", "nvfortran"):
                pr = {place: probes.get((comp, T, place)) for place in ("none", "close", "spread")}
                if not any(pr.values()) and comp == "nvfortran" and not pl_ms("sop_apply_3d", comp, T, "none"):
                    continue
                def prtxt(place):
                    b = pr[place]
                    return "未建探针" if b is None else f"{b.get('threads_restricted', '—')}/{b.get('cpus_allowed_per_thread', '—')}"
                rows2.append(f"| {T} | {comp} | {fmt(pl_ms('sop_apply_3d', comp, T, 'none'), '.3f')} | {fmt(pl_ms('sop_apply_3d', comp, T, 'close'), '.3f')} | "
                             f"{fmt(pl_ms('sop_apply_3d', comp, T, 'spread'), '.3f')} | {prtxt('none')} / {prtxt('close')} / {prtxt('spread')} |")
        text += ["**线程放置扫描**（`OMP_PLACES=cores` 下 `OMP_PROC_BIND=close` / `spread` 对 `none`；128³ 的 `sop_apply_3d`；"
                 "探针报告每个线程实际允许运行的 CPU 数——以探针输出为准, 不以环境变量为准）", "", "\n".join(rows2), ""]
    w = cs.get("window_state")
    if w:
        text += [f"会话窗口：`{w}`", ""]
    return "\n".join(text)


DOCS = {"SOP_TABLE": doc_sop_table, "CUBLAS_TABLE": doc_cublas_table, "ACCESS_TABLE": doc_access_table,
        "REPLICATION_TABLE": lambda d: table_replication(d).replace("device, cuBLAS (ms), logged session", "设备 cuBLAS (ms), 日志会话 B")
        .replace("device, cuBLAS (ms), interactive session", "设备 cuBLAS (ms), 交互式会话 A").replace("ratio logged / interactive", "B / A")
        .replace("host, nvfortran serial (ms), logged", "主机 nvfortran 串行 (ms), B").replace("host, nvfortran serial (ms), interactive", "主机 nvfortran 串行 (ms), A"),
        "FFT1D_TABLE": lambda d: doc_fft_table(d, "fft_1d"), "FFT2D_TABLE": lambda d: doc_fft_table(d, "fft_2d"),
        "QHW_TABLE": doc_qhw_table,
        "GRID3D_TABLE": doc_grid3d_table, "GRID3D_STABILITY": doc_grid3d_stability, "CPU_SCALING_TABLE": doc_cpu_scaling_tables,
        "X_DEV_RATIO": lambda d: doc_x(d, "ratio@128.device_cublas_ms:.2f"), "X_HOST_RATIO": lambda d: doc_x(d, "ratio@128.host_serial_nvfortran_ms:.2f"),
        "X_FFT1D_8192_SP1": lambda d: doc_x(d, "fft1d@8192.speedup_omp1_gpu:.1f"), "X_FFT2D_32_SP1": lambda d: doc_x(d, "fft2d@32.speedup_omp1_gpu:.1f"),
        "X_FFT1D_22": lambda d: doc_x(d, "fft1d@4194304.gpu.ms:.1f"), "X_FFT2D_4096": lambda d: doc_x(d, "fft2d@4096.gpu.ms:.1f"),
        "X_FFT1D_22_SP1": lambda d: doc_x(d, "fft1d@4194304.speedup_omp1_gpu:.0f"), "X_FFT2D_4096_SP1": lambda d: doc_x(d, "fft2d@4096.speedup_omp1_gpu:.0f"),
        "X_FFT1D_22_OMP": lambda d: doc_x(d, "fft1d@4194304.speedup_omp32_gpu:.0f"), "X_FFT2D_4096_OMP": lambda d: doc_x(d, "fft2d@4096.speedup_omp32_gpu:.1f"),
        "X_FFT2D_MINSP": lambda d: fmt(min(r["ms_per_call"] for r in d.m.get("fft_cpu_gfortran_openmp", {}).get("fft_2d", [])) and
                                        min(o["ms_per_call"] / g["ms_per_call"] for g, o in zip(d.m.get("fft", {}).get("fft_2d", []),
                                        d.m.get("fft_cpu_gfortran_openmp", {}).get("fft_2d", []))), ".1f"),
        "X_FFT2D_MAXSP": lambda d: fmt(max(o["ms_per_call"] / g["ms_per_call"] for g, o in zip(d.m.get("fft", {}).get("fft_2d", []),
                                        d.m.get("fft_cpu_gfortran_openmp", {}).get("fft_2d", []))), ".1f"),
        "X_FFT_MAXERR": lambda d: doc_x(d, "x_fft_max_err:.1e"), "X_BENCHGPU_FFT1D": lambda d: doc_x(d, "bench_gpu.fft_1d_2pow22_ms:.2f"),
        "X_QHW_DEV_MIN": lambda d: doc_x(d, "qhw@64.gpu.dev:.3f"), "X_QHW_DEV_4096": lambda d: doc_x(d, "qhw@4096.gpu.dev:.3f"),
        "X_QHW_SPEED_4096": lambda d: doc_x(d, "qhw@4096.speedup_hostgpu_gpu:.1f"), "X_QHW_DEV_65536": lambda d: doc_x(d, "qhw@65536.gpu.dev:.3f"),
        "X_QHW_HOST_65536": lambda d: doc_x(d, "qhw@65536.gpu.host:.1f"), "X_QHW_OMP_65536": lambda d: doc_x(d, "qhw@65536.omp.host:.2f")}


def render_docs(d: Data) -> int:
    """benchmarks/GPU_RESULTS.template.md -> benchmarks/GPU_RESULTS.md (同一份 metrics.json)。"""
    src = HERE.parent / "benchmarks" / "GPU_RESULTS.template.md"
    if not src.is_file():
        return 0
    text = src.read_text(encoding="utf-8")
    unresolved = []
    for m in sorted(set(re.finditer(r"\{\{([A-Z0-9_]+)\}\}", text)), key=lambda m: m.start(), reverse=True):
        key = m.group(1)
        fn = DOCS.get(key)
        rep = fn(d) if fn else None
        if rep is None or rep == "n/a":
            unresolved.append(key)
            continue
        text = text[: m.start()] + rep + text[m.end():]
    (HERE.parent / "benchmarks" / "GPU_RESULTS.md").write_text(text, encoding="utf-8")
    print("[render] GPU_RESULTS.md written from template", "(unresolved: %s)" % unresolved if unresolved else "")
    return 0


TABLES = {"regression": table_regression, "replication": table_replication, "thresholds": table_thresholds, "sop": table_sop, "cublas": table_cublas,
          "access": table_access, "fft1d": lambda d: table_fft(d, "fft_1d"),
          "fft2d": lambda d: table_fft(d, "fft_2d"), "qhw": table_qhw}


# --------------------------------------------------------------------------- 图
def _style():
    plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": 0.3, "figure.dpi": 160,
                         "axes.spines.top": False, "axes.spines.right": False})


def fig_sop_time(d: Data, path: Path):
    rows = [r for r in d.sop]
    if not rows:
        return False
    n = [r["n1"] for r in rows]
    fig, ax = plt.subplots(figsize=(5.2, 3.9))
    series = [("device_cublas_ms", "device, cuBLAS GEMMs", "o", "#d62728"),
              ("device_acc_fallback_ms", "device, hand-written OpenACC kernels", "s", "#ff7f0e"),
              ("host_serial_nvfortran_ms", "host, nvfortran serial", "^", "#1f77b4"),
              ("host_gfortran_openmp32_ms", "host, gfortran OpenMP, 32 threads", "D", "#2ca02c"),
              ("host_gfortran_1thread_ms", "host, gfortran, 1 thread", "v", "#7f7f7f")]
    for key, lab, mk, col in series:
        xs = [r["n1"] for r in rows if key in r]
        ys = [r[key] for r in rows if key in r]
        if xs:
            ax.plot(xs, ys, marker=mk, ms=4, lw=1.4, label=lab, color=col)
    ax.set_xscale("log", base=2)
    ax.set_yscale("log")
    ax.set_xticks(n)
    ax.set_xticklabels([str(v) for v in n])
    ax.set_xlabel("grid edge n (n x n x n points, 8 terms)")
    ax.set_ylabel("time per sop_apply_3d call (ms)")
    ax.set_title(f"SOP operator application ({d.sop_session})")
    ax.legend(fontsize=7.2, frameon=False)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def fig_sop_speedup(d: Data, path: Path):
    rows = [r for r in d.sop if "speedup_cublas_vs_gfortran_openmp32" in r]
    if not rows:
        return False
    fig, ax = plt.subplots(figsize=(5.2, 3.6))
    ax.plot([r["n1"] for r in rows], [r["speedup_cublas_vs_gfortran_openmp32"] for r in rows], "o-", label="vs gfortran OpenMP, 32 threads")
    r2 = [r for r in d.sop if "speedup_cublas_vs_host_serial_nvfortran" in r]
    ax.plot([r["n1"] for r in r2], [r["speedup_cublas_vs_host_serial_nvfortran"] for r in r2], "^-", label="vs nvfortran serial host path")
    ax.axhline(1.0, color="k", lw=0.8, ls=":")
    ax.set_xscale("log", base=2)
    ax.set_yscale("log")
    ax.set_xticks([r["n1"] for r in d.sop])
    ax.set_xticklabels([str(r["n1"]) for r in d.sop])
    ax.set_xlabel("grid edge n")
    ax.set_ylabel("speed-up of device path (cuBLAS)")
    ax.set_title(f"Speed-up ({d.sop_session})")
    ax.legend(fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def fig_cublas(d: Data, path: Path):
    ns = sorted(d.cublas)
    if not ns:
        return False
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.6, 3.4))
    for k, lab, col in (("k1", "K1 h1^T X (single GEMM)", "#1f77b4"), ("k2", "K2 per-plane (batched GEMM)", "#ff7f0e"),
                        ("k3", "K3 T h3^T (accumulating GEMM)", "#2ca02c")):
        a1.plot(ns, [d.cublas[n][f"{k}_us"] for n in ns], "o-", ms=4, label=lab, color=col)
        a2.plot(ns, [d.cublas[n][f"{k}_tflops"] for n in ns], "o-", ms=4, label=lab, color=col)
    a2.axhline(9.7, color="k", ls="--", lw=1)
    a2.text(ns[0], 9.9, "A100 FP64 peak 9.7 TF/s", fontsize=7.5, va="bottom")
    a1.set_xscale("log", base=2); a1.set_yscale("log")
    a2.set_xscale("log", base=2); a2.set_yscale("log")
    for a in (a1, a2):
        a.set_xticks(ns); a.set_xticklabels([str(v) for v in ns]); a.set_xlabel("n (one SOP term on an n x n x n grid)")
    a1.set_ylabel("device time (us, min of 6)")
    a2.set_ylabel("throughput (TF/s)")
    a1.legend(fontsize=7.2, frameon=False)
    fig.suptitle("The three GEMM kernels of one SOP term (data resident on device)", fontsize=9)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def fig_access(d: Data, path: Path):
    if not d.access:
        return False
    fig, ax = plt.subplots(figsize=(5.6, 3.4))
    xs = [r["variant"] for r in d.access]
    ys = [r["us_per_call"] for r in d.access]
    ax.bar(xs, ys, color="#1f77b4")
    for x, y in zip(xs, ys):
        ax.text(x, y, f"{y:.1f}", ha="center", va="bottom", fontsize=7.5)
    ax.set_ylabel("time per call (us)")
    ax.set_title("One-output-per-thread dot-product kernels, 64^3 grid")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return True


def fig_fft(d: Data, path: Path):
    g1 = d.m.get("fft", {}).get("fft_1d", [])
    g2 = d.m.get("fft", {}).get("fft_2d", [])
    o1 = {r["n"]: r["ms_per_call"] for r in d.m.get("fft_cpu_gfortran_openmp", {}).get("fft_1d", [])}
    o2 = {r["m"]: r["ms_per_call"] for r in d.m.get("fft_cpu_gfortran_openmp", {}).get("fft_2d", [])}
    o1s = {r["n"]: r["ms_per_call"] for r in d.m.get("fft_cpu_gfortran_1thread", {}).get("fft_1d", [])}
    o2s = {r["m"]: r["ms_per_call"] for r in d.m.get("fft_cpu_gfortran_1thread", {}).get("fft_2d", [])}
    if not g1 and not g2:
        return False
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.8, 3.4))

    def panel(ax, rows, key, omp, omp1, label):
        xs = [r[key] for r in rows]
        ax.plot(xs, [r["ms_per_call"] for r in rows], "o-", ms=4, label="GPU build (cuFFT)", color="#d62728")
        if omp:
            ax.plot(list(omp), list(omp.values()), "^-", ms=4, label="gfortran OpenMP, 32 threads", color="#2ca02c")
        if omp1:
            ax.plot(list(omp1), list(omp1.values()), "v-", ms=4, label="gfortran, 1 thread", color="#7f7f7f")
        ax.set_xscale("log", base=2); ax.set_yscale("log")
        ax.set_xlabel(label); ax.set_ylabel("ms per transform")

    panel(a1, g1, "n", o1, o1s, "fft_1d length n")
    panel(a2, g2, "m", o2, o2s, "fft_2d order m (m x m)")
    a1.legend(fontsize=7.2, frameon=False)
    fig.suptitle("FFT time per call (mean of forward+inverse round trip)", fontsize=9)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return True


def fig_qhw(d: Data, path: Path):
    rows = d.m.get("qhw", {}).get("rows", [])
    if not rows:
        return False
    omp = {r["n"]: r["host_ms_per_step"] for r in d.m.get("qhw_cpu_gfortran_openmp", {}).get("rows", [])}
    omp1 = {r["n"]: r["host_ms_per_step"] for r in d.m.get("qhw_cpu_gfortran_1thread", {}).get("rows", [])}
    fig, ax = plt.subplots(figsize=(5.2, 3.6))
    ns = [r["n"] for r in rows]
    ax.plot(ns, [r["dev_ms_per_step"] for r in rows], "o-", ms=4, label="device-resident path (cuFFT + OpenACC)", color="#d62728")
    ax.plot(ns, [r["host_ms_per_step"] for r in rows], "^-", ms=4, label="host path (same build)", color="#1f77b4")
    if omp:
        ax.plot(list(omp), list(omp.values()), "D-", ms=4, label="gfortran OpenMP, 32 threads", color="#2ca02c")
    if omp1:
        ax.plot(list(omp1), list(omp1.values()), "v-", ms=4, label="gfortran, 1 thread", color="#7f7f7f")
    ax.set_xscale("log", base=2); ax.set_yscale("log")
    ax.set_xticks(ns); ax.set_xticklabels([f"{v:,}" for v in ns], rotation=45, fontsize=7)
    ax.set_xlabel("grid points N"); ax.set_ylabel("ms per propagation step")
    ax.legend(fontsize=7.2, frameon=False)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return True


FIGURES = {"sop_time": fig_sop_time, "sop_speedup": fig_sop_speedup, "cublas_kernels": fig_cublas,
           "acc_access": fig_access, "fft": fig_fft, "qhw": fig_qhw}


# --------------------------------------------------------------------------- 渲染
def resolve_m(d: Data, expr: str) -> str:
    """{{M:<what>[:fmt]}}; what 取 JSON 路径或 sop@n.key / cublas@n.key / qhw@N.key / session.<field>。"""
    what, _, spec = expr.partition(":")
    spec = spec.lstrip(":")
    if what.startswith("sop@"):
        head, key = what[4:].split(".", 1)
        return d.sop_fmt(int(head), key, spec or "g")
    if what.startswith("cublas@"):
        head, key = what[7:].split(".", 1)
        r = d.cublas.get(int(head))
        return fmt(None if r is None else r.get(key), spec)
    # 派生比值 (仅对 metrics.json 中已有数值做除法; 公式即此处所示)
    n128, n16 = d.sop_by_n.get(128, {}), d.sop_by_n.get(16, {})
    acc = {r["variant"]: r["us_per_call"] for r in d.access}
    c128 = d.cublas.get(128, {})
    # 会话 B 的金丝雀范围与"仅利用率读数超标"的基准 (provenance.node_state), 以及交互式会话的
    # 被否决变体读数 (additional_sessions): 稿件里这些数字同样只从 metrics.json 渲染
    nstate = d.m.get("provenance", {}).get("node_state", {})
    canary = nstate.get("canary_12p8GiB_ms_range", {})
    gpu_can = {k: v for k, v in canary.items() if "cpu" not in k}
    flagged = nstate.get("gpu_flagged_by_utilization_only", [])
    sess_a = d.m.get("additional_sessions", {}).get(INTERACTIVE, {})
    a128 = next((r for r in sess_a.get("sop_apply_3d", {}).get("rows", []) if r.get("n1") == 128), {})
    derived = {
        "xcanary_gpu_min": lambda: min(v[0] for v in gpu_can.values()),
        "xcanary_gpu_max": lambda: max(v[1] for v in gpu_can.values()),
        "xcanary_flag_min": lambda: min(canary[b][0] for b in flagged),
        "xcanary_flag_max": lambda: max(canary[b][1] for b in flagged),
        "xflag_utils": lambda: " and ".join(
            f"{nstate['gpu_state_before_each_benchmark'][b]['gpu_utilization_percent']:.0f}%" for b in flagged),
        "xreg_elapsed_s": lambda: float(d.m["provenance"]["regression_status"]["ELAPSED_S"]),
        "xa_dotform_ms": lambda: sess_a["regression_variants_sop_ms"]["host_nvfortran_dot_product_form_128cubed_ms"],
        "xa_dotform_ratio": lambda: sess_a["regression_variants_sop_ms"]["host_nvfortran_dot_product_form_128cubed_ms"]
        / a128["host_serial_nvfortran_ms"],
        "x128_gfs": lambda: n128["device_cublas_gflops"] / 1000.0,                 # GF/s -> TF/s
        "x128_pct": lambda: n128["device_cublas_gflops"] / 9700.0 * 100.0,         # share of A100 FP64 peak (9.7 TF/s)
        "x128_ompscale": lambda: n128["host_gfortran_1thread_ms"] / n128["host_gfortran_openmp32_ms"],
        "x128_fb_ratio": lambda: n128["device_acc_fallback_ms"] / n128["device_cublas_ms"],
        "x16_fb_ratio": lambda: n16["device_acc_fallback_ms"] / n16["device_cublas_ms"],
        "xk_min_pct": lambda: min(c128[k] for k in ("k1_tflops", "k2_tflops", "k3_tflops")) / 9.7 * 100.0,    # 内核吞吐单位是 TF/s
        "xk_max_pct": lambda: max(c128[k] for k in ("k1_tflops", "k2_tflops", "k3_tflops")) / 9.7 * 100.0,
        "xacc_v1": lambda: acc["v1"], "xacc_v2": lambda: acc["v2"], "xacc_v3": lambda: acc["v3"],
        "xacc_v4": lambda: acc["v4"], "xacc_v5": lambda: acc["v5"], "xacc_v6": lambda: acc["v6"],
        "xk_sum128": lambda: 7.0 * (c128["k1_us"] + c128["k2_us"] + c128["k3_us"]) / 1000.0,   # 7 项 x 三个内核 (ms)
        "xk_rest128": lambda: n128["device_cublas_ms"] - 7.0 * (c128["k1_us"] + c128["k2_us"] + c128["k3_us"]) / 1000.0,
        "xacc_ratio": lambda: acc["v1"] / acc["v5"],
        "xacc_ratio3": lambda: acc["v3"] / acc["v5"],
    }
    if what in derived:
        try:
            return fmt(derived[what](), spec)
        except (KeyError, ZeroDivisionError, TypeError):
            return "n/a"
    if what.startswith("cmp@") or what.startswith("ratio@"):
        # {{M:cmp@<n>.<field>:fmt}} -> "主会话 (交互式会话)"; {{M:ratio@<n>.<field>:fmt}} -> 主会话 / 交互式会话
        head, key = what.split(".", 1)
        n = int(head.split("@")[1])
        inter = d.m.get("additional_sessions", {}).get(INTERACTIVE, {}).get("sop_apply_3d", {}).get("rows", [])
        o = next((r for r in inter if r["n1"] == n), None)
        r = d.sop_raw_by_n.get(n)
        if not o or not r or key not in o or key not in r:
            return "n/a"
        if head.startswith("cmp@"):
            return f"{format(r[key], spec)} ({format(o[key], spec)})"
        return fmt(r[key] / o[key], spec)
    if what.startswith(("fft1d@", "fft2d@", "qhw@")) and "." in what[5:]:
        # {{M:fft1d@<n>.<src>.<fld>:fmt}} / {{M:fft2d@<m>.<src>.<fld>}} / {{M:qhw@<N>.<src>.<fld>}}
        #   src: gpu (GPU 构建) | omp (gfortran 32 线程) | omp1 (gfortran 单线程)
        #   fld: ms | err | canary | dev (ms/step, 设备路径) | host (ms/step, 主机路径)
        # {{M:...@<size>.speedup_<num>_<den>:fmt}}: 两列之比 (num / den ∈ gpu, hostgpu, omp, omp32, omp1;
        #   hostgpu = GPU 构建里的主机路径; 仅写 gpu 时 FFT 取设备路径耗时, 传播器按 fld 的 dev/host 语义取)。
        head, key = what.split(".", 1)
        kind, sz = head.split("@")
        size = int(sz)
        if kind == "qhw":
            base = {"gpu": d.m.get("qhw", {}).get("rows", []), "omp": d.m.get("qhw_cpu_gfortran_openmp", {}).get("rows", []),
                    "omp1": d.m.get("qhw_cpu_gfortran_1thread", {}).get("rows", [])}
            getk = lambda r: r.get("n")
            dev_keys = ("gpu",)
            val = lambda r, src: r.get("dev_ms_per_step" if src in dev_keys else "host_ms_per_step")
        else:
            sec = "fft_1d" if kind == "fft1d" else "fft_2d"
            base = {"gpu": d.m.get("fft", {}).get(sec, []), "omp": d.m.get("fft_cpu_gfortran_openmp", {}).get(sec, []),
                    "omp1": d.m.get("fft_cpu_gfortran_1thread", {}).get(sec, [])}
            getk = lambda r: r.get("n") or r.get("m")
            val = lambda r, src: r.get("ms_per_call")
        by = {k: {getk(r): r for r in v} for k, v in base.items()}
        canon = {"gpu": "gpu", "dev": "gpu", "hostgpu": "gpu", "omp": "omp", "omp32": "omp", "omp1": "omp1"}
        if key.startswith("speedup_"):
            parts = key.split("_")
            a = by.get(canon.get(parts[1]), {}).get(size)
            b = by.get(canon.get(parts[-1]), {}).get(size)
            if a and b and val(a, parts[1]) and val(b, parts[-1]):
                return fmt(val(a, parts[1]) / val(b, parts[-1]), spec)
            return "n/a"
        parts = key.split(".")
        src = canon.get(parts[0])
        fld = parts[1] if len(parts) > 1 else "ms"
        r = by.get(src, {}).get(size)
        if not r:
            return "n/a"
        if fld == "err":
            return fmt(r.get("roundtrip_rel_err"), spec)
        if fld == "canary":
            return fmt(r.get("canary_ms"), spec)
        if kind == "qhw":
            if fld == "dev":
                return fmt(r.get("dev_ms_per_step"), spec)
            if fld in ("host", "ms"):
                return fmt(r.get("host_ms_per_step"), spec)
        return fmt(val(r, parts[0]), spec)
    if what.startswith("fft_cross."):
        # 交叉点: 设备耗时首次低于某 CPU 参考的最小规模 (无则 n/a)
        which, sec = what.split(".")[1], what.split(".")[2]
        gpu = d.m.get("fft", {}).get(sec, [])
        ref = {r.get("n") or r.get("m"): r["ms_per_call"] for r in d.m.get(which, {}).get(sec, [])}
        for r in gpu:
            s = r.get("n") or r.get("m")
            if s in ref and r["ms_per_call"] < ref[s]:
                return str(s)
        return "none in range"
    if what.startswith("sopraw_speed_"):
        # A / B 会话在 n^3 上对串行主机的加速比
        which, n = what[len("sopraw_speed_"):].split("@")
        rows_b = d.sop_raw_by_n
        rows_a = {r["n1"]: r for r in d.m.get("additional_sessions", {}).get(INTERACTIVE, {}).get("sop_apply_3d", {}).get("rows", [])}
        r = (rows_a if which.startswith("a") else rows_b).get(int(n))
        if r and "host_serial_nvfortran_ms" in r:
            return fmt(r["host_serial_nvfortran_ms"] / r["device_cublas_ms"], spec)
        return "n/a"
    if what.startswith("x_first_fft"):
        # 设备 (cuFFT) 耗时首次低于 gfortran 32 线程的最小规模
        sec = "fft_1d" if what.startswith("x_first_fft1d") else "fft_2d"
        thr = 8192 if sec == "fft_1d" else 32
        ref = {(r.get("n") or r.get("m")): r["ms_per_call"] for r in d.m.get("fft_cpu_gfortran_openmp", {}).get(sec, [])}
        for r in sorted(d.m.get("fft", {}).get(sec, []), key=lambda r: r.get("n") or r.get("m")):
            s = r.get("n") or r.get("m")
            if s >= thr and s in ref and r["ms_per_call"] < ref[s]:
                return str(s)
        return "none in range"
    if what == "x_sop_max_reldiff":
        vals = [r.get("rel_diff_device_vs_host") for r in d.sop if r.get("rel_diff_device_vs_host") is not None]
        return fmt(max(vals), spec or ".1e") if vals else "n/a"
    if what in ("x_fft_max_err", "x_qhw_max_rel"):
        if what == "x_fft_max_err":
            errs = [r["roundtrip_rel_err"] for sec in ("fft_1d", "fft_2d") for r in d.m.get("fft", {}).get(sec, [])]
        else:
            errs = [r["rel_diff_dev_host"] for r in d.m.get("qhw", {}).get("rows", [])]
        return fmt(max(errs), spec or ".1e") if errs else "n/a"
    if what.startswith("sopraw@"):
        # 主会话 (带原始日志) 的 SOP 行
        head, key = what[7:].split(".", 1)
        r = d.sop_raw_by_n.get(int(head))
        return fmt(None if not r else r.get(key), spec)
    if what.startswith("sopa@"):
        # 交互式会话 A 的 SOP 行
        head, key = what[5:].split(".", 1)
        r = next((x for x in d.m.get("additional_sessions", {}).get(INTERACTIVE, {}).get("sop_apply_3d", {}).get("rows", []) if x["n1"] == int(head)), None)
        return fmt(None if not r else r.get(key), spec)
    if what.startswith("kernelsession"):
        return d.kernels_source or "n/a"
    if what.startswith("cublasmax."):
        key = what.split(".", 1)[1]
        vals = [r[key] for r in d.cublas.values() if key in r]
        return fmt(max(vals) if vals else None, spec)
    if what.startswith("session."):
        field = what.split(".", 1)[1]
        v = {"sop_session": d.sop_session, "raw_session": d.raw_session, "raw_idle": d.raw_is_idle}[field]
        return fmt(v, spec)
    if what.startswith("maxrelerr"):
        errs = []
        for r in d.cublas.values():
            errs += [r[k] for k in ("rel_err_k1", "rel_err_k2", "rel_err_k3") if k in r]
        if not errs:
            ck = d.m.get("additional_sessions", {}).get(INTERACTIVE, {}).get("cublas_kernels", {})
            errs = [ck["rel_err_max_over_all_sizes"]] if "rel_err_max_over_all_sizes" in ck else []
        return fmt(max(errs) if errs else None, spec or ".1e")
    return fmt(d.value(what), spec)


def render(d: Data, template: str, made: dict | None = None) -> tuple[str, list[str]]:
    """{{M:path[:fmt]}} 数值; {{T:name}} 表格; {{F:name|Caption}} 图 (无数据时留注释标记)."""
    unresolved: list[str] = []
    made = made or {}

    def sub(m: re.Match) -> str:
        kind, body = m.group(1), m.group(2)
        if kind == "M":
            return resolve_m(d, body)
        if kind == "T":
            return TABLES[body](d)
        if kind == "F":
            name, _, caption = body.partition("|")
            if not made.get(name):
                return f"<!-- FIGURE WITHOUT DATA: {name} -->"
            return f"![{caption.strip()}](figures/{name}.png)"
        return m.group(0)

    pat = re.compile(r"\{\{([MTF]):([^{}]+)\}\}")
    text = pat.sub(sub, template)
    for m in re.finditer(r"\{\{[MTF]:[^{}]+\}\}", text):
        unresolved.append(m.group(0))
    return text, unresolved


# --------------------------------------------------------------------------- 参考文献
def parse_bib(path: Path) -> dict:
    """极简 BibTeX 解析 (本仓库 references.bib 的写法: 每个字段一行)."""
    text = path.read_text(encoding="utf-8")
    entries = {}
    for m in re.finditer(r"(?ms)^@(\w+)\{([^,]+),(.*?)^\}", text):
        kind, key, body = m.group(1).lower(), m.group(2).strip(), m.group(3)
        fields = dict((k.lower(), " ".join(v.split())) for k, v in re.findall(r"(?m)^\s*(\w+)\s*=\s*\{(.*?)\},?\s*$", body))
        fields["_kind"] = kind
        entries[key] = fields
    return entries


def _authors(s: str) -> str:
    out = []
    for name in s.split(" and "):
        name = name.strip().strip("{}")
        if "," in name:
            last, first = (x.strip() for x in name.split(",", 1))
            initials = " ".join(p[0] + "." for p in first.replace("-", " - ").split() if p and p[0].isalpha())
            name = f"{initials} {last}".replace(" - ", "-")
        out.append(name)
    if len(out) > 2:
        return ", ".join(out[:-1]) + ", and " +out[-1]
    if len(out) == 2:
        return out[0] + " and " + out[1]
    return out[0] if out else ""


LATEX_ACCENTS = {r'{\"a}': "ä", r'{\"o}': "ö", r'{\"u}': "ü", r'{\"e}': "ë", r'{\"i}': "ï", r'{\"A}': "Ä", r'{\"O}': "Ö", r'{\"U}': "Ü",
                 r"{\'u}": "ú", r"{\'e}": "é", r"{\'a}": "á", r"{\'i}": "í", r"{\'o}": "ó", r"{\'n}": "ñ", r"{\'E}": "É",
                 r"{\'A}": "Á", r"{\'O}": "Ó", r"{\'U}": "Ú", r"{\~n}": "ñ", r"{\c{c}}": "ç", r"{\o}": "ø", r"{\aa}": "å",
                 r"{\l}": "ł", r"{\ss}": "ß", "---": "—"}


def _plain(s: str) -> str:
    """BibTeX 的 LaTeX 重音 / \\url / 破折号 -> 纯文本."""
    s = re.sub(r"\\url\{([^}]*)\}", r"\1", s)
    for k, v in LATEX_ACCENTS.items():
        s = s.replace(k, v)
    return s.replace("{", "").replace("}", "")


def format_entry(f: dict) -> str:
    kind = f["_kind"]
    title = _plain(f.get("title", ""))
    f = {k: (_plain(v) if isinstance(v, str) else v) for k, v in f.items()}
    f["_kind"] = kind
    doi = f" doi:{f['doi']}" if f.get("doi") else ""
    if kind == "article":
        s = f"{_authors(f.get('author', ''))}, {title}, *{f.get('journal', '')}*"
        if f.get("volume"):
            s += f" **{f['volume']}**"
        if f.get("number"):
            s += f"({f['number']})"
        if f.get("pages"):
            s += f", {f['pages'].replace('--', '–')}"
        return s + f" ({f.get('year', '')}).{doi}"
    if kind == "incollection":
        return (f"{_authors(f.get('author', ''))}, {title}, in *{f.get('booktitle', '')}*, Vol. **{f.get('volume', '')}**, "
                f"{f.get('pages', '').replace('--', '–')} ({f.get('year', '')}).{doi}")
    if kind == "book":
        ed = f", {f['edition']} ed." if f.get("edition") else ""
        return f"{_authors(f.get('author', ''))}, *{title}*{ed} ({f.get('publisher', '')}, {f.get('address', '')}, {f.get('year', '')}).{doi}"
    auth = _authors(f.get("author", "")) if f.get("author") else ""
    hp = f.get("howpublished", "")
    year = f" ({f.get('year')})" if f.get("year") else ""
    return (auth + ", " if auth else "") + f"*{title}*{year}. {hp}".rstrip()


def number_citations(text: str, bib_path: Path) -> str:
    """[@key] / [@a; @b] -> [n] (按首次引用编号), 并在文末 '## References' 之后写出编号列表."""
    bib = parse_bib(bib_path)
    order: list[str] = []

    def repl(m: re.Match) -> str:
        nums = []
        for k in (x.strip().lstrip("@") for x in m.group(1).split(";")):
            if k not in order:
                order.append(k)
            nums.append(order.index(k) + 1)
        return "[" + ", ".join(str(n) for n in nums) + "]"

    text = re.sub(r"\[(@[^\]]+)\]", repl, text)
    missing = [k for k in order if k not in bib]
    if missing:
        raise SystemExit(f"[render] citation keys missing from {bib_path.name}: {missing}")
    unused = sorted(set(bib) - set(order))
    if unused:
        print(f"[render] note: bib entries not cited: {unused}")
    lines = [f"{i + 1}. {format_entry(bib[k])}" for i, k in enumerate(order)]
    head, sep, _tail = text.rpartition("## References")
    if not sep:
        raise SystemExit("[render] template has no '## References' heading")
    return head + sep + "\n\n" + "\n".join(lines) + "\n"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--metrics", type=Path, default=HERE.parent / "benchmarks" / "metrics.json")
    ap.add_argument("--template", type=Path, default=HERE / "paper.template.md")
    ap.add_argument("--out", type=Path, default=HERE / "paper.md")
    ap.add_argument("--bib", type=Path, default=HERE / "references.bib")
    ap.add_argument("--force", action="store_true",
                    help="re-render paper/paper.md, which is otherwise kept as the version of record of AIR-2026-0006")
    args = ap.parse_args()
    d = Data(json.loads(args.metrics.read_text(encoding="utf-8")))
    # paper/paper.md 是 AIR-2026-0006 的版本记录 (期刊仓库的 publication_record.json 存有其 SHA-256):
    # metrics.json 在发表后继续演进, 从它重渲染会悄悄改掉稿件里的表格, 所以缺省只重渲染文档, 不碰稿件
    # (发表后的变化记在 paper/POST_PUBLICATION.md)。--force 或 --out <file> 才从当前 metrics 渲染稿件。
    vor = (HERE / "paper.md").resolve()
    if args.out.resolve() == vor and not args.force and vor.exists():
        print("[render] paper/paper.md is the version of record of AIR-2026-0006 (see paper/POST_PUBLICATION.md): "
              "kept as is; pass --force or --out <file> to render the manuscript from the current metrics.json")
        return render_docs(d)
    _style()
    FIGDIR.mkdir(exist_ok=True)
    made = {}
    for name, fn in FIGURES.items():
        made[name] = fn(d, FIGDIR / f"{name}.png") is not False
    template = args.template.read_text(encoding="utf-8")
    # 没有数据的图: 占位符原样保留以便人工删改
    text, unresolved = render(d, template, made)
    if not unresolved:
        text = number_citations(text, args.bib)
    text += "\n"
    args.out.write_text(text, encoding="utf-8")
    print(f"[render] sop rows from session: {d.sop_session} (raw session idle: {d.raw_is_idle}); figures: "
          + ", ".join(k for k, v in made.items() if v))
    if unresolved:
        print("[render] UNRESOLVED placeholders:", file=sys.stderr)
        for u in sorted(set(unresolved)):
            print("   ", u, file=sys.stderr)
        return 2
    print("[render] all placeholders resolved ->", args.out)
    return render_docs(d)


if __name__ == "__main__":
    sys.exit(main())
