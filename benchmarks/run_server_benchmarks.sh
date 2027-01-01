#!/bin/bash
# ==============================================================================
# run_server_benchmarks.sh — 在 (空闲的) GPU 服务器上一键复现全部 GPU/性能基准
#
# 用法 (在仓库根目录或其副本里执行; 各构建树均为本仓库的副本):
#   bash benchmarks/run_server_benchmarks.sh <out_dir> <gpu_cublas_tree> <gpu_fallback_tree> \
#        <nv_cpu_tree> <gfortran_tree> [omp_threads=32] [max_wait_idle_s=0] [max_load1=0]
#
# 四棵构建树分别以这些标志编译 (与 Makefile / README 的 GPU 构建说明一致):
#   gpu_cublas_tree   : nvfortran -fPIC -Mpreprocess -acc=gpu -cudalib=cufft -cudalib=cublas -DGM_HAVE_CUBLAS
#   gpu_fallback_tree : nvfortran -fPIC -Mpreprocess -acc=gpu -cudalib=cufft
#   nv_cpu_tree       : nvfortran -fPIC -Mpreprocess -mp
#   gfortran_tree     : gfortran  -fPIC -ffree-line-length-none -cpp -fopenmp
# nvfortran 需在 PATH 中 (NVHPC SDK: 先 source 其 env.sh, 或 source ~/nvhpc_env.sh)。
#
# 计时协议 (共享 GPU 上的有效读数):
#   1. max_wait_idle_s > 0 时, 开跑前轮询等待"安静窗口": GPU 空闲 (利用率 <= 10% 且无其它
#      计算进程) 且 1 分钟负载 <= max_load1 (max_load1 = 0 时不限), 连续 3 次轮询满足才开跑;
#      超时则如实记录 "CONTENDED" 后继续. 每个基准开跑前再把 GPU/负载状态写进 <name>.state;
#   2. 每个基准内部自带金丝雀 (设备驻留带宽流) 与结果观察者 (校验和/往返误差), 见 bench_common.f90;
#   3. 输出目录同时保存环境信息 (nvcc/nvfortran/gfortran 版本、nvidia-smi、lscpu) 与全部原始日志,
#      由 benchmarks/build_metrics.py 汇编成 benchmarks/metrics.json 与 benchmarks/results.csv。
# ==============================================================================
set -u
OUT="${1:?usage: run_server_benchmarks.sh <out_dir> <gpu_cublas_tree> <gpu_fallback_tree> <nv_cpu_tree> <gfortran_tree> [threads] [max_wait_idle_s]}"
TG="${2:?}"; TF="${3:?}"; TN="${4:?}"; TGCC="${5:?}"
THREADS="${6:-32}"
MAXWAIT="${7:-0}"
MAXLOAD="${8:-0}"
BENCHES_GPU="bench_gpu bench_fft_scale bench_sop bench_qhw bench_cublas_kernels bench_acc_access bench_grid3d"
BENCHES_CPU="bench_gpu bench_fft_scale bench_sop bench_qhw"

mkdir -p "$OUT"
log() { echo "[run_server_benchmarks] $*"; echo "[run_server_benchmarks] $*" >> "$OUT/run.log"; }

# ---- 环境信息 ----------------------------------------------------------------
{
    date -u +"%Y-%m-%dT%H:%M:%SZ"
    echo "--- uname"; uname -a
    echo "--- nvfortran"; nvfortran --version 2>&1 | grep -i "nvfortran\|version\|release" | head -3
    echo "--- gfortran"; gfortran --version 2>&1 | head -1
    echo "--- nvidia-smi"; nvidia-smi --query-gpu=name,driver_version,memory.total,clocks.max.sm,compute_cap --format=csv
    echo "--- lscpu"; lscpu | grep -i "model name\|^CPU(s)\|Thread(s) per core\|NUMA node(s)\|MHz"
    echo "--- load"; uptime
} > "$OUT/environment.txt" 2>&1

load1() { cut -d' ' -f1 /proc/loadavg; }
gpu_state() {
    local u apps
    u=$(nvidia-smi --query-gpu=utilization.gpu --format=csv,noheader,nounits 2>/dev/null | head -1)
    apps=$(nvidia-smi --query-compute-apps=pid --format=csv,noheader 2>/dev/null | grep -c .)
    echo "gpu_utilization_percent=${u:-?} other_compute_processes=${apps:-?} load1=$(load1)"
}
gpu_idle() {
    local u apps
    u=$(nvidia-smi --query-gpu=utilization.gpu --format=csv,noheader,nounits 2>/dev/null | head -1)
    apps=$(nvidia-smi --query-compute-apps=pid --format=csv,noheader 2>/dev/null | grep -c .)
    [ "${u:-100}" -le 10 ] && [ "${apps:-1}" -eq 0 ]
}
# 安静窗口: GPU 空闲且 (可选) 1 分钟负载不超过 MAXLOAD
quiet() {
    gpu_idle || return 1
    [ "$MAXLOAD" -gt 0 ] || return 0
    awk -v m="$MAXLOAD" '{ exit !($1 <= m) }' /proc/loadavg
}
wait_window() {
    local t0 n ok
    if quiet; then
        echo "window: idle at start ($(gpu_state))" > "$OUT/window.state"; return 0
    fi
    if [ "$MAXWAIT" -le 0 ]; then
        echo "window: CONTENDED at start, no wait requested ($(gpu_state))" > "$OUT/window.state"; return 1
    fi
    log "waiting up to ${MAXWAIT}s for a quiet window (GPU idle, load1 <= ${MAXLOAD:-unlimited})"
    t0=$(date +%s)
    while [ $(( $(date +%s) - t0 )) -lt "$MAXWAIT" ]; do
        sleep 15; n=0; ok=0
        while [ $n -lt 3 ]; do
            if quiet; then ok=$((ok + 1)); else ok=0; fi
            n=$((n + 1)); sleep 3
        done
        [ "$ok" -ge 3 ] && break
    done
    if quiet; then
        echo "window: idle after $(( $(date +%s) - t0 ))s wait ($(gpu_state))" > "$OUT/window.state"; return 0
    fi
    echo "window: CONTENDED after $(( $(date +%s) - t0 ))s wait ($(gpu_state))" > "$OUT/window.state"
    log "WARNING: no quiet window within ${MAXWAIT}s; recording contended measurements"
    return 1
}
# 一次采样存入全局变量: 决策与记录用同一读数 (旧实现先 gpu_idle 再 gpu_state, 两次
# nvidia-smi 调用读数不同, .state 里记下的并不是据以判定的那一次)
GPU_U=""; GPU_APPS=""
gpu_read() {
    GPU_U=$(nvidia-smi --query-gpu=utilization.gpu --format=csv,noheader,nounits 2>/dev/null | head -1)
    GPU_APPS=$(nvidia-smi --query-compute-apps=pid --format=csv,noheader 2>/dev/null | grep -c .)
}
gpu_readout() { echo "gpu_utilization_percent=${GPU_U:-?} other_compute_processes=${GPU_APPS:-?} load1=$(load1)"; }
gpu_quiet() { [ "${GPU_U:-100}" -le 10 ] && [ "${GPU_APPS:-1}" -eq 0 ]; }
# 每个基准开跑前记录 GPU/负载状态 (不再逐项等待, 避免同一会话内状态混杂)。
# nvidia-smi 的利用率是上一采样周期的均值: 前一个基准刚退出时读数会滞后非零, 而"是否有
# 其它计算进程"是即时的。有其它进程 -> CONTENDED; 仅利用率读数 > 10% -> 隔 2 s 重读 (最多
# 3 次), 以末次读数定标签, 全部读数写进 .state。计时期间是否真受干扰由基准内的金丝雀判断
# (gm_bench_20261226b 的 fft_gpu / sop_gpu_fallback 即属滞后读数: 旧实现标为 CONTENDED,
#  但无其它进程, 金丝雀与其余基准无异)。
ensure_idle() {
    local name="$1" readings n
    gpu_read; readings="$(gpu_readout)"; n=0
    while ! gpu_quiet && [ "${GPU_APPS:-1}" -eq 0 ] && [ $n -lt 2 ]; do
        n=$((n + 1)); sleep 2
        gpu_read; readings="$readings | $(gpu_readout)"
    done
    if gpu_quiet; then
        echo "gpu_state_before: $(gpu_readout) (idle; readings: $readings)" > "$OUT/$name.state"; return 0
    fi
    echo "gpu_state_before: $(gpu_readout) (CONTENDED — timings may be pessimistic; readings: $readings)" > "$OUT/$name.state"
    log "WARNING: GPU is not idle for $name; recording contended measurement"
    return 1
}

# ---- 构建 --------------------------------------------------------------------
build_tree() {
    local tree="$1" fc="$2"; shift 2
    local tmp inc
    ( cd "$tree" && FC="$fc" FFLAGS="$*" bash scripts/compile_modules.sh src 16 && ar rcs src/libgeneral_module.a src/*.o ) \
        || { log "BUILD FAILED: $tree"; return 1; }
    tmp=$(mktemp -d)
    case "$(basename "$fc")" in
        nvfortran|pgf90|pgfortran) inc="-module $tmp" ;;
        *) inc="-J $tmp" ;;
    esac
    # shellcheck disable=SC2086
    "$fc" -O2 "$@" -I"$tree/src" $inc -c "$tree/benchmarks/bench_common.f90" -o "$tmp/bench_common.o" || { log "bench_common FAILED: $tree"; return 1; }
    mkdir -p "$tree/bin"
    for b in $BENCHES_GPU; do
        # shellcheck disable=SC2086
        "$fc" -O2 "$@" -I"$tree/src" -I"$tmp" $inc "$tree/benchmarks/$b.f90" "$tmp/bench_common.o" \
            "$tree/src/libgeneral_module.a" -o "$tree/bin/$b" 2>> "$OUT/build.log" || log "note: $b not built in $tree"
    done
    rm -rf "$tmp"
}

run_bench() {
    local tree="$1" b="$2" out="$3"; shift 3
    [ -x "$tree/bin/$b" ] || { log "skip $b in $tree (not built)"; return 0; }
    log "running $b in $tree -> $out"
    ( cd "$tree" && env "$@" "./bin/$b" ) > "$OUT/$out" 2>&1
    log "  exit=$? lines=$(wc -l < "$OUT/$out")"
}

# 构建阶段不计时, 先构建再等窗口 (构建只占 CPU)
log "building four trees"
build_tree "$TG"   nvfortran -fPIC -Mpreprocess -acc=gpu -cudalib=cufft -cudalib=cublas -DGM_HAVE_CUBLAS || exit 1
build_tree "$TF"   nvfortran -fPIC -Mpreprocess -acc=gpu -cudalib=cufft || exit 1
build_tree "$TN"   nvfortran -fPIC -Mpreprocess -mp || exit 1
build_tree "$TGCC" gfortran -fPIC -ffree-line-length-none -cpp -fopenmp || exit 1

wait_window
echo "load_before_session: $(uptime)" >> "$OUT/run.log"
log "=== GPU + cuBLAS tree: $TG"
ensure_idle sop_gpu_cublas;   run_bench "$TG" bench_sop              sop_gpu_cublas.log
ensure_idle fft_gpu;          run_bench "$TG" bench_fft_scale         fft_gpu.log
ensure_idle qhw_gpu;          run_bench "$TG" bench_qhw              qhw_gpu.log
ensure_idle cublas_kernels;   run_bench "$TG" bench_cublas_kernels   cublas_kernels.log
ensure_idle acc_access;       run_bench "$TG" bench_acc_access       acc_access.log
ensure_idle bench_gpu;        run_bench "$TG" bench_gpu              bench_gpu.log
ensure_idle grid3d_gpu_cublas; run_bench "$TG" bench_grid3d          grid3d_gpu_cublas.log
echo "gpu_state_after: $(gpu_state)" > "$OUT/after.state"

log "=== GPU + hand-written OpenACC kernels tree: $TF"
ensure_idle sop_gpu_fallback; run_bench "$TF" bench_sop              sop_gpu_fallback.log
ensure_idle grid3d_gpu_fallback; run_bench "$TF" bench_grid3d       grid3d_gpu_fallback.log

log "=== CPU trees (OMP_NUM_THREADS=$THREADS and 1)"
echo "cpu_state_before: $(uptime) | $(gpu_state)" > "$OUT/cpu.state"
run_bench "$TGCC" bench_sop        sop_cpu_gfortran_omp${THREADS}.log  OMP_NUM_THREADS=$THREADS
run_bench "$TGCC" bench_fft_scale  fft_cpu_gfortran_omp${THREADS}.log OMP_NUM_THREADS=$THREADS
run_bench "$TGCC" bench_qhw        qhw_cpu_gfortran_omp${THREADS}.log OMP_NUM_THREADS=$THREADS
run_bench "$TGCC" bench_grid3d     grid3d_cpu_gfortran_omp${THREADS}.log OMP_NUM_THREADS=$THREADS
run_bench "$TGCC" bench_sop        sop_cpu_gfortran_omp1.log          OMP_NUM_THREADS=1
run_bench "$TGCC" bench_fft_scale  fft_cpu_gfortran_omp1.log          OMP_NUM_THREADS=1
run_bench "$TGCC" bench_qhw        qhw_cpu_gfortran_omp1.log          OMP_NUM_THREADS=1
run_bench "$TN"   bench_sop        sop_cpu_nvfortran_omp${THREADS}.log OMP_NUM_THREADS=$THREADS
run_bench "$TN"   bench_fft_scale  fft_cpu_nvfortran_omp${THREADS}.log OMP_NUM_THREADS=$THREADS
run_bench "$TN"   bench_qhw        qhw_cpu_nvfortran_omp${THREADS}.log OMP_NUM_THREADS=$THREADS
run_bench "$TN"   bench_grid3d     grid3d_cpu_nvfortran_omp${THREADS}.log OMP_NUM_THREADS=$THREADS
echo "load_after: $(uptime)" >> "$OUT/run.log"
log "DONE -> $OUT"
