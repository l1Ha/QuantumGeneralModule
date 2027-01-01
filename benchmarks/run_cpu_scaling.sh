#!/bin/bash
# ==============================================================================
# run_cpu_scaling.sh — 主机路径的 OpenMP 线程扩展测量 (在 CPU 空闲的节点上运行)
#
# 用法 (在仓库根目录或其副本里执行; 两棵构建树均为本仓库的副本):
#   bash benchmarks/run_cpu_scaling.sh <out_dir> <gfortran_tree> <nvfortran_tree> \
#        ["线程数列表"] ["绑定线程数列表"] [max_wait_idle_s=0] [max_load1=16]
#   默认: 线程数列表 "1 2 4 8 16 24 32 48 64 96 128 192", 绑定线程数列表 "8 32 96 192"
#
# 两棵树分别以这些标志编译 (与 run_server_benchmarks.sh 的 CPU 树相同):
#   gfortran_tree  : gfortran  -fPIC -ffree-line-length-none -cpp -fopenmp
#   nvfortran_tree : nvfortran -fPIC -Mpreprocess -mp
# nvfortran 需在 PATH 中 (NVHPC SDK: 先 source 其 env.sh, 或 source ~/nvhpc_env.sh)。
#
# 回答的问题: 与设备路径对比时, 主机基线取多少线程才是公平的 —— 只有扩展曲线能回答。
#   1. 对线程数列表里的每个 T 运行 bench_sop 与 bench_fft_scale (只设 OMP_NUM_THREADS,
#      与 run_server_benchmarks.sh 的 CPU 部分相同);
#   2. 对绑定线程数列表里的每个 T 测线程放置 (OMP_PLACES / OMP_PROC_BIND) 的影响:
#        none   : 只设 OMP_NUM_THREADS
#        close  : OMP_PLACES=cores OMP_PROC_BIND=close   —— 线程聚在相邻的核上
#        spread : OMP_PLACES=cores OMP_PROC_BIND=spread  —— 线程均匀铺开到所有核
#      omp_bind_probe 打印每个线程实际允许运行的 CPU 集合, 用来核对放置是否真的生效
#      (编译器/运行时不支持时不作绑定 —— 以探针输出为准, 不以环境变量为准)。
#
# 测量协议:
#   1. max_wait_idle_s > 0 时, 开跑前轮询等待 CPU 安静 (1 分钟负载 <= max_load1, 连续 3 次
#      满足); 超时或 max_wait_idle_s = 0 时如实记录后继续;
#   2. 每次运行前把负载与 GPU 状态写进 <log>.state;
#   3. 基准自带的 12.8 GiB 主机流读给出该线程数下的存储带宽上界 (12.8 GiB / 金丝雀时间),
#      与结果观察者 (校验和/往返误差) 见 bench_common.f90;
#   4. 输出目录保存环境信息 (含 NUMA 拓扑) 与全部原始日志, 由 benchmarks/build_metrics.py
#      的 cpu_thread_scaling 节汇编。
# ==============================================================================
set -u
OUT="${1:?usage: run_cpu_scaling.sh <out_dir> <gfortran_tree> <nvfortran_tree> [threads] [bind threads] [max_wait_idle_s] [max_load1]}"
TGCC="${2:?}"; TNV="${3:?}"
THREADS_LIST="${4:-1 2 4 8 16 24 32 48 64 96 128 192}"
BIND_LIST="${5:-8 32 96 192}"
MAXWAIT="${6:-0}"
MAXLOAD="${7:-16}"
BENCHES="bench_sop bench_fft_scale"

mkdir -p "$OUT"
log() { echo "[run_cpu_scaling] $*"; echo "[run_cpu_scaling] $*" >> "$OUT/run.log"; }

# ---- 环境信息 ----------------------------------------------------------------
{
    date -u +"%Y-%m-%dT%H:%M:%SZ"
    echo "--- uname"; uname -a
    echo "--- gfortran"; gfortran --version 2>&1 | head -1
    echo "--- nvfortran"; nvfortran --version 2>&1 | grep -i "nvfortran" | head -1
    echo "--- lscpu"; lscpu | grep -i "model name\|^CPU(s)\|Thread(s) per core\|NUMA\|MHz"
    echo "--- numa"; numactl -H 2>/dev/null || echo "numactl not available"
    echo "--- governor"; cat /sys/devices/system/cpu/cpu0/cpufreq/scaling_governor 2>/dev/null
    echo "--- load"; uptime
    echo "--- nvidia-smi"; nvidia-smi --query-gpu=name,utilization.gpu --format=csv,noheader 2>/dev/null
} > "$OUT/environment.txt" 2>&1

load1() { cut -d' ' -f1 /proc/loadavg; }
load_ok() { awk -v m="$MAXLOAD" '{ exit !($1 <= m) }' /proc/loadavg; }
gpu_state() {
    local u apps
    u=$(nvidia-smi --query-gpu=utilization.gpu --format=csv,noheader,nounits 2>/dev/null | head -1)
    apps=$(nvidia-smi --query-compute-apps=pid --format=csv,noheader 2>/dev/null | grep -c .)
    echo "gpu_utilization_percent=${u:-?} other_compute_processes=${apps:-?} load1=$(load1)"
}
wait_quiet() {
    local t0 n ok
    if load_ok; then
        echo "window: idle at start (load1=$(load1))" > "$OUT/window.state"; return 0
    fi
    if [ "$MAXWAIT" -le 0 ]; then
        echo "window: BUSY at start, no wait requested (load1=$(load1))" > "$OUT/window.state"
        log "WARNING: load1=$(load1) > $MAXLOAD; recording measurements on a loaded node"; return 1
    fi
    log "waiting up to ${MAXWAIT}s for a quiet CPU (load1 <= ${MAXLOAD})"
    t0=$(date +%s)
    while [ $(( $(date +%s) - t0 )) -lt "$MAXWAIT" ]; do
        sleep 15; n=0; ok=0
        while [ $n -lt 3 ]; do
            if load_ok; then ok=$((ok + 1)); else ok=0; fi
            n=$((n + 1)); sleep 3
        done
        [ "$ok" -ge 3 ] && break
    done
    if load_ok; then
        echo "window: idle after $(( $(date +%s) - t0 ))s wait (load1=$(load1))" > "$OUT/window.state"; return 0
    fi
    echo "window: BUSY after $(( $(date +%s) - t0 ))s wait (load1=$(load1))" > "$OUT/window.state"
    log "WARNING: no quiet CPU window within ${MAXWAIT}s; recording measurements on a loaded node"
    return 1
}
run_one() {
    # run_one <tree> <bench> <log 名> [VAR=VALUE ...]: 状态先于计时写入, 负载紧随其后记录
    local tree="$1" b="$2" name="$3"; shift 3
    [ -x "$tree/bin/$b" ] || { log "skip $b in $tree (not built)"; return 0; }
    echo "cpu_state_before: $(uptime) | $(gpu_state)" > "$OUT/$name.state"
    ( cd "$tree" && env "$@" "./bin/$b" ) > "$OUT/$name.log" 2>&1
    local rc=$?
    echo "cpu_state_after: $(uptime) | $(gpu_state)" >> "$OUT/$name.state"
    log "  exit=$rc $name lines=$(wc -l < "$OUT/$name.log") load1=$(load1)"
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
    "$fc" -O2 "$@" -I"$tree/src" $inc -c "$tree/benchmarks/bench_common.f90" -o "$tmp/bench_common.o" \
        || { log "bench_common FAILED: $tree"; return 1; }
    mkdir -p "$tree/bin"
    for b in $BENCHES; do
        # shellcheck disable=SC2086
        "$fc" -O2 "$@" -I"$tree/src" -I"$tmp" $inc "$tree/benchmarks/$b.f90" "$tmp/bench_common.o" \
            "$tree/src/libgeneral_module.a" -o "$tree/bin/$b" 2>> "$OUT/build.log" || log "note: $b not built in $tree"
    done
    # 探针不依赖库, 单文件编译
    # shellcheck disable=SC2086
    "$fc" -O2 "$@" "$tree/benchmarks/omp_bind_probe.f90" -o "$tree/bin/omp_bind_probe" 2>> "$OUT/build.log" \
        || log "note: omp_bind_probe not built in $tree"
    rm -rf "$tmp"
}

log "building two CPU trees"
build_tree "$TGCC" gfortran  -fPIC -ffree-line-length-none -cpp -fopenmp || exit 1
build_tree "$TNV"  nvfortran -fPIC -Mpreprocess -mp                 || exit 1
log "load before session: $(uptime)"
# 构建的并行编译会抬高 1 分钟负载均值, 而它衰减需要一两分钟: 先等它落定 (最多 180 s), 免得
# 开头几次运行带着构建的尾巴, 或者因负载门控被误判为"忙"
settle_t0=$(date +%s)
while [ $(( $(date +%s) - settle_t0 )) -lt 180 ]; do
    n=0; ok=0
    while [ $n -lt 3 ]; do
        if load_ok; then ok=$((ok + 1)); else ok=0; fi
        n=$((n + 1)); sleep 2
    done
    [ "$ok" -ge 3 ] && break
    sleep 5
done
log "settled after $(( $(date +%s) - settle_t0 ))s (load1=$(load1))"

wait_quiet
echo "load_before_session: $(uptime)" >> "$OUT/run.log"

log "=== pass 1: thread counts (OMP_NUM_THREADS only)"
for T in $THREADS_LIST; do
    log "--- threads=$T"
    run_one "$TGCC" bench_sop       "sop_cpu_gfortran_t${T}"  OMP_NUM_THREADS=$T
    run_one "$TGCC" bench_fft_scale "fft_cpu_gfortran_t${T}"  OMP_NUM_THREADS=$T
    run_one "$TNV"  bench_sop       "sop_cpu_nvfortran_t${T}" OMP_NUM_THREADS=$T
    run_one "$TNV"  bench_fft_scale "fft_cpu_nvfortran_t${T}" OMP_NUM_THREADS=$T
done

log "=== pass 2: thread placement at selected thread counts"
for T in $BIND_LIST; do
    for pl in none close spread; do
        case "$pl" in
            none)   ENVS=(OMP_NUM_THREADS=$T) ;;
            close)  ENVS=(OMP_NUM_THREADS=$T OMP_PLACES=cores OMP_PROC_BIND=close) ;;
            spread) ENVS=(OMP_NUM_THREADS=$T OMP_PLACES=cores OMP_PROC_BIND=spread) ;;
        esac
        log "--- threads=$T placement=$pl"
        for pair in "gfortran:$TGCC" "nvfortran:$TNV"; do
            fc="${pair%%:*}"; tree="${pair#*:}"
            run_one "$tree" omp_bind_probe  "bindprobe_${fc}_t${T}_${pl}" "${ENVS[@]}"
            run_one "$tree" bench_sop       "sop_cpu_${fc}_t${T}_${pl}"   "${ENVS[@]}"
            run_one "$tree" bench_fft_scale "fft_cpu_${fc}_t${T}_${pl}"   "${ENVS[@]}"
        done
    done
done
echo "load_after: $(uptime)" >> "$OUT/run.log"
log "DONE -> $OUT"
