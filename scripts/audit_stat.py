#!/usr/bin/env python3
"""静态审计: intent(out) 的 stat 哑元在成功路径上是否被赋值。

Fortran 规定 intent(out) 实参在进入时即变为未定义: 被调过程若在成功路径上不赋值,
调用方读到的就是残值 (nvfortran/gfortran 都不会报警)。benchmarks/GPU_RESULTS.md 的 S13
(mod_gpu_fft 成功时不写 stat -> fft_1d 静默回落 CPU) 即由此发现。

启发式: 过程体内须有无条件的 `stat = ...` (或经 present 守卫的同样赋值), 或把 stat 原样
传给另一个带 intent(out) stat 的过程 (由后者定义)。这是"至少被定义"的检查, 不保证成功路径上
恰好是 0; 两者皆无的过程记为 FLAGGED, 需人工复核。用法: python3 scripts/audit_stat.py src   (有 FLAGGED 时退出码 1)"""
import re, glob, sys

def strip_comment(l):
    out = []; q = None
    for ch in l:
        if q:
            out.append(ch)
            if ch == q: q = None
        elif ch in "'\"":
            q = ch; out.append(ch)
        elif ch == '!':
            break
        else:
            out.append(ch)
    return ''.join(out)

proc_re = re.compile(r'(?i)^\s*(?:(?:pure|impure|elemental|recursive|module)\s+)*(subroutine|function)\s+(\w+)')
end_re = re.compile(r'(?i)^\s*end\s+(subroutine|function)\b')
decl_stat = re.compile(r'(?i)intent\s*\(\s*out\s*\)[^!]*::\s*[^!]*\bstat\b')
ok_zero = re.compile(r'(?i)^\s*stat\s*=\s*[^=].+$')                     # 无条件赋值
ok_guard = re.compile(r'(?i)^\s*if\s*\(\s*present\s*\(\s*stat\s*\)\s*\)\s*\s*stat\s*=\s*[^=].+$')
passthrough = re.compile(r'(?i)^\s*call\s+(\w+)\b[^!]*\bstat\b')
tot = 0; flagged = []; passthru = []
proc_ok = {}          # 过程名 -> 是否自身无条件定义 stat (用于判定 pass-through 是否成立)
for f in sorted(glob.glob(sys.argv[1] + '/*.f90')):
    raw = open(f, encoding='utf-8', errors='replace').read().split('\n')
    lines = [strip_comment(l) for l in raw]
    i = 0
    while i < len(lines):
        m = proc_re.match(lines[i])
        if not m:
            i += 1; continue
        kind, name = m.group(1).lower(), m.group(2)
        # 头部: 到 implicit none / contains / 第一条可执行语句之前
        j = i
        while j < len(lines) and j < i + 80:
            j += 1
            if re.search(r'(?i)^\s*implicit\s+none', lines[j]) or re.search(r'(?i)^\s*contains\s*$', lines[j]):
                break
            if end_re.match(lines[j]): break
        header = '\n'.join(lines[i:j + 1])
        has_stat = bool(decl_stat.search(header))
        # 过程结束
        k = i + 1
        while k < len(lines) and not end_re.match(lines[k]):
            k += 1
        body = lines[i + 1:k]
        # 续行拼接: "... &" + "& ..." 合成一行, 便于识别跨行的 call ... stat=stat
        joined = []
        for l in body:
            if joined and joined[-1].rstrip().endswith('&'):
                joined[-1] = joined[-1].rstrip()[:-1] + ' ' + l.strip().lstrip('&')
            else:
                joined.append(l)
        body = joined
        if has_stat:
            tot += 1
            ok = False
            for s in body:
                if ok_zero.match(s) or ok_guard.match(s):
                    ok = True; break
            assigns = [l.strip() for l in body if re.match(r'(?i)^\s*(if\s*\(.*\)\s*)?stat\s*=', l)]
            if not ok:
                callees = sorted({m.group(1) for l in body for m in [passthrough.match(l)] if m})
                if callees:
                    passthru.append((f, i + 1, kind, name, callees))
                else:
                    flagged.append((f, i + 1, kind, name, assigns))
            else:
                proc_ok[name] = True
        i = k + 1
# pass-through 复核: 只有当至少一个接收 stat 的被调过程自身无条件定义 stat 时才算已定义;
# 仅交给 *fail / *error 之类的报错辅助过程不算 (它们只在出错分支被调用)。
for f, ln, kind, name, callees in list(passthru):
    if not any(proc_ok.get(c) for c in callees if not re.search(r'(?i)(fail|error)', c)):
        passthru.remove((f, ln, kind, name, callees))
        flagged.append((f, ln, kind, name, [f'stat only handed to: {", ".join(callees)} (no unconditional definition)']))
print(f'procedures with intent(out) stat: {tot}')
print(f'FLAGGED (no unconditional success assignment and not passed to a callee): {len(flagged)}')
for f, ln, kind, name, assigns in flagged:
    print(f'  {f}:{ln} {kind} {name}')
    for a in assigns[:6]:
        print('        ', a[:110])
print(f'pass-through (stat handed to another procedure with intent(out) stat; defined iff the callee defines it): {len(passthru)}')
for f, ln, kind, name, callees in passthru:
    print(f'  {f}:{ln} {kind} {name}  -> callees receiving stat: {", ".join(callees)}')
print('  (manual review point: a status handed only to an error-reporting helper is NOT defined on success)')
sys.exit(1 if flagged else 0)
