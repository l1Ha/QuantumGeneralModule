#!/bin/bash
# ==============================================================================
# compile_modules.sh - 依赖自愈的并行模块编译器 (GeneralModule)
#
# 用法: compile_modules.sh <src_dir> [njobs]
#   FC/FFLAGS 环境变量可覆盖编译器与编译选项 (默认 gfortran / -O2 -fPIC)。
#   并行度取第二参数, 否则 nproc/sysctl 自动侦测。
#
# 原理: 不硬编码模块依赖顺序。每轮并行编译全部未完成文件, 依赖未就绪的
# 文件会因缺少 .mod 而快速失败, 下一轮重试; 依赖链深度约 5 层, 因此通常
# 3-5 个波次内全部完成。若某一轮无任何进展 (存在真实编译错误), 则对剩余
# 文件逐一详细编译、打印编译器原始错误并退出非零, 不会静默吞掉失败。
#
# 可移植性: 并行 worker 通过"脚本自调用"(--compile-one)实现, 不依赖
# bash 的 export -f 函数导出与 bash -c 语义 (macOS /bin/bash 3.2 上函数
# 导出行为不可靠, 曾导致全部子进程静默失败)。
# ==============================================================================
set -u

# ---- 自调用路径先转成绝对路径 (必须在任何 cd 之前): worker 靠 bash "$SELF" 自调用,
# 相对的 $0 在 cd 进源目录后失效, 全部 worker 失败并被误报成
# "Cannot open MODULE file" (实际是找不到脚本)
case "$0" in
    */*) SELF="$(cd "${0%/*}" 2>/dev/null && pwd)/${0##*/}" ;;
    *)    SELF="$PWD/$0" ;;
esac

# ---- 构建产物卫生 (非 worker 模式): 清除源目录中遗留的 *.mod ----
# gfortran 优先搜索源文件所在目录的 .mod, 陈旧文件会遮蔽本脚本生成的模块,
# 造成 "Symbol has no IMPLICIT type" 类假编译错误 (曾两次踩坑)。
if [ "${1:-}" != "--compile-one" ] && [ -n "${1:-}" ]; then
    # 源目录与当前工作目录的陈旧 .mod 一并清除: gfortran 搜索顺序为
    # CWD -> -I 路径, 任一处的遗留模块都会遮蔽新构建 (三处踩坑记录:
    # src/ 内遗留、仓库根目录手工编译遗留)。
    rm -f "$1"/mod_*.mod "$1"/general_module.mod 2>/dev/null || true
    rm -f ./mod_*.mod ./general_module.mod 2>/dev/null || true
    # 编译始终在源目录内进行 (CWD 即 .mod 落点与首选搜索位置)
    cd "$1" || exit 1
    # 位置参数换成绝对路径: cd 之后相对的 <src_dir> 已失效 —— 相对路径 (如 make 传的
    # src) 曾让本脚本静默输出 "compiled 0 modules", make 再把陈旧 .o 打包进库
    set -- "$PWD" "${2-}"
fi

FC="${FC:-gfortran}"
# nvfortran: 预处理开关是 -Mpreprocess (gfortran 为 -cpp); 无 -fPIC 也能产出位置无关目标
FFLAGS="${FFLAGS:--O2 -fPIC -cpp}"

# ---- 单文件 worker 模式 (由 xargs 调用; 必须先于任何其他逻辑) ----------------
if [ "${1:-}" = "--compile-one" ]; then
    SRC_DIR_W="${2:?}"; f_W="${3:?}"; mark_W="${4:-}"
    # 模块输出目录: gfortran -J <dir> / NVHPC nvfortran -module <dir>
    case "$(basename "$FC")" in
        nvfortran|pgf90|pgfortran) MODFLAG=(-module "$SRC_DIR_W") ;;
        *) MODFLAG=(-J "$SRC_DIR_W") ;;
    esac
    # shellcheck disable=SC2086
    if "$FC" $FFLAGS -I"$SRC_DIR_W" "${MODFLAG[@]}" -c "$f_W" -o "${f_W%.f90}.o"; then
        if [ -n "$mark_W" ]; then
            : > "$mark_W/$(basename "$f_W").ok"
        fi
        exit 0
    fi
    exit 1
fi

if [ -n "${GITHUB_ACTIONS:-}" ]; then
    trap 'rc=$?; echo "::error::compile_modules.sh aborted at line $LINENO (exit $rc)"' ERR
    echo "::notice::compile_modules.sh start: bash $BASH_VERSION"
fi

SRC_DIR="${1:?usage: compile_modules.sh <src_dir> [njobs]}"
if [ "${2:-}" != "" ]; then
    NJOBS="$2"
else
    NJOBS="$( (nproc 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null) || echo 1)"
fi
# 模块输出目录标志 (与 worker 分支一致): gfortran -J / nvfortran -module
case "$(basename "$FC")" in
    nvfortran|pgf90|pgfortran) MODFLAG=(-module "$SRC_DIR") ;;
    *) MODFLAG=(-J "$SRC_DIR") ;;
esac

# 清理旧产物, 健康起点: 成功文件必然在本脚本运行期间生成
rm -f "$SRC_DIR"/*.o "$SRC_DIR"/*.mod

# 收集全部模块源 (glob 顺序无关, 由重试机制自然收敛到拓扑序)
pending=()
for f in "$SRC_DIR"/mod_*.f90 "$SRC_DIR"/general_module.f90; do
    [ -e "$f" ] && pending+=("$f")
done
n_total="${#pending[@]}"
if [ "$n_total" -eq 0 ]; then
    echo "[compile_modules] FAILED: no module sources (mod_*.f90 / general_module.f90) under $SRC_DIR" >&2
    exit 1
fi

MARK="$(mktemp -d)"
trap 'rm -rf "$MARK"' EXIT

wave=0
while [ "${#pending[@]}" -gt 0 ]; do
    wave=$((wave + 1))
    rm -f "$MARK"/*.ok
    printf '%s\n' "${pending[@]}" | \
        xargs -P "$NJOBS" -I '{}' bash "$SELF" --compile-one "$SRC_DIR" '{}' "$MARK" \
        >/dev/null 2>&1 || true

    next=()
    n_next=0
    n_pending=0
    for f in "${pending[@]}"; do
        n_pending=$((n_pending + 1))
        if [ ! -f "$MARK/$(basename "$f").ok" ]; then
            next+=("$f")
            n_next=$((n_next + 1))
        fi
    done

    if [ "$n_next" -eq "$n_pending" ]; then
        # 无进展: 逐文件详细编译, 编译器原始错误直接呈现并转发为公开注解
        echo "[compile_modules] no progress in wave $wave; compiling remaining files verbosely..." >&2
        for f in "${next[@]}"; do
            if ! cerr="$("$FC" $FFLAGS -I"$SRC_DIR" "${MODFLAG[@]}" -c "$f" -o "${f%.f90}.o" 2>&1)"; then
                echo "[compile_modules] FAILED: $f" >&2
                echo "$cerr" >&2
                if [ -n "${GITHUB_ACTIONS:-}" ]; then
                    cerr_esc="${cerr//\%/\%25}"
                    cerr_esc="${cerr_esc//$'\n'/%0A}"
                    echo "::error::compile_modules FAILED: $(basename "$f") :: ${cerr_esc}"
                fi
                exit 1
            fi
        done
        n_next=0
    fi
    # 注意: 不用 pending=("${next[@]}"): 空数组值展开在 set -u + bash<4.4
    # (macOS /bin/bash 3.2) 下报 unbound variable, 曾导致 CI 在最后一波死亡
    if [ "$n_next" -gt 0 ]; then
        pending=("${next[@]}")
    else
        pending=()
    fi
done

echo "[compile_modules] compiled $n_total modules in $wave wave(s) with up to $NJOBS parallel jobs"
