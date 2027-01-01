#!/usr/bin/env python3
"""validate_metrics.py — 校验 benchmarks/metrics.json 的自洽性 (CI 步, 也可本地运行)。

三项检查, 任一失败退出码 1:
  1. 按 metrics.schema.json (JSON Schema 2020-12) 校验整个文件;
  2. provenance.raw_file_sha256 列出的每个原始日志都存在于 provenance.raw_results_dir, 且 SHA-256 相符
     (论文引用的数字由此可逐行回溯到未被改动的原始日志);
  3. provenance.node_state 的分类互斥且覆盖全部 GPU 基准: gpu_contended_benchmarks (开跑时确有其它
     计算进程) / gpu_flagged_by_utilization_only (仅利用率读数超标) / gpu_idle_benchmarks。

用法: python3 benchmarks/validate_metrics.py [benchmarks/metrics.json] [benchmarks/metrics.schema.json]
       (路径相对仓库根目录)
"""

from __future__ import annotations

import hashlib
import json
import re
import sys
from pathlib import Path

import jsonschema

ROOT = Path(__file__).resolve().parent.parent


def main(argv: list[str]) -> int:
    mp = Path(argv[1]) if len(argv) > 1 else Path("benchmarks/metrics.json")
    sp = Path(argv[2]) if len(argv) > 2 else Path("benchmarks/metrics.schema.json")
    metrics = json.loads(mp.read_text(encoding="utf-8"))
    schema = json.loads(sp.read_text(encoding="utf-8"))
    ok = True

    jsonschema.Draft202012Validator.check_schema(schema)
    errors = sorted(jsonschema.Draft202012Validator(schema).iter_errors(metrics), key=lambda e: list(e.path))
    for e in errors[:20]:
        print(f"[schema] {'/'.join(map(str, e.path)) or '<root>'}: {e.message}", file=sys.stderr)
    if errors:
        ok = False
    print(f"[schema] {'FAILED' if errors else 'passed'} ({len(errors)} error{'s' if len(errors) != 1 else ''})")

    prov = metrics.get("provenance", {})
    raw_dir = ROOT / str(prov.get("raw_results_dir", ""))
    sha = prov.get("raw_file_sha256", {})
    bad = []
    for name, digest in sorted(sha.items()):
        p = raw_dir / name
        if not p.is_file():
            bad.append(f"{name}: missing")
        elif hashlib.sha256(p.read_bytes()).hexdigest() != digest:
            bad.append(f"{name}: SHA-256 mismatch")
    if bad:
        ok = False
    for b in bad[:20]:
        print(f"[raw logs] {b}", file=sys.stderr)
    print(f"[raw logs] {'FAILED' if bad else 'passed'} ({len(sha)} files checked against their fingerprints)")

    # 线程扩展会话的原始日志 (独立目录) 同样逐文件核对指纹
    cs = metrics.get("cpu_thread_scaling") or {}
    if cs:
        cs_dir = ROOT / str(cs.get("raw_results_dir", ""))
        bad = []
        for name, digest in sorted((cs.get("raw_file_sha256") or {}).items()):
            p = cs_dir / name
            if not p.is_file():
                bad.append(f"{name}: missing")
            elif hashlib.sha256(p.read_bytes()).hexdigest() != digest:
                bad.append(f"{name}: SHA-256 mismatch")
        for b in bad[:20]:
            print(f"[cpu_thread_scaling raw logs] {b}", file=sys.stderr)
        if bad:
            ok = False
        n_runs = len(cs.get("thread_scaling", [])) + len(cs.get("placement", []))
        print(f"[cpu_thread_scaling] {'FAILED' if bad else 'passed'} "
              f"({len(cs.get('raw_file_sha256') or {})} files, {n_runs} runs, {len(cs.get('bind_probes', []))} affinity probes)")

    ns = prov.get("node_state", {})
    before = ns.get("gpu_state_before_each_benchmark", {})
    groups = {g: set(ns.get(g, [])) for g in
              ("gpu_contended_benchmarks", "gpu_flagged_by_utilization_only", "gpu_idle_benchmarks")}
    union = set().union(*groups.values())
    problems = []
    for g, s in groups.items():
        unknown = sorted(s - set(before))
        if unknown:
            problems.append(f"{g} lists benchmarks without a state record: {unknown}")
    for g, s in groups.items():
        for h, t in groups.items():
            if g < h and s & t:
                problems.append(f"{g} and {h} overlap: {sorted(s & t)}")
    if union != set(before):
        problems.append(f"groups do not cover the state records exactly: unclassified {sorted(set(before) - union)}")
    for name in groups["gpu_contended_benchmarks"] & set(before):
        if int(before[name].get("other_compute_processes", 0)) <= 0:
            problems.append(f"{name} is listed as contended but no other compute process was recorded")
    for name in groups["gpu_flagged_by_utilization_only"] & set(before):
        r = before[name]
        if int(r.get("other_compute_processes", 1)) != 0 or float(r.get("gpu_utilization_percent", 0)) <= 10.0:
            problems.append(f"{name} is listed as flagged-by-utilization-only but its record says otherwise: {r}")
    for p in problems:
        print(f"[node_state] {p}", file=sys.stderr)
    if problems:
        ok = False
    print(f"[node_state] {'FAILED' if problems else 'passed'} "
          f"({len(before)} GPU benchmarks: {len(groups['gpu_contended_benchmarks'])} contended, "
          f"{len(groups['gpu_flagged_by_utilization_only'])} flagged by a utilization reading only, "
          f"{len(groups['gpu_idle_benchmarks'])} idle)")

    commit = str(prov.get("code_commit") or "")
    if not re.fullmatch(r"[0-9a-f]{40}", commit):
        print(f"[provenance] code_commit is not a full commit hash: {commit!r}", file=sys.stderr)
        ok = False
    print("[provenance] " + ("code_commit is a full hash" if ok else "see messages above"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
