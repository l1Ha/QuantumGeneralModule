# GPU 实测结果与更正记录（NVIDIA A100-SXM4-40GB）

> **数字的唯一来源是 [`metrics.json`](metrics.json)**（由 `build_metrics.py` 从原始日志汇编，含环境、GPU/负载状态与
> 原始日志的 SHA-256）。本文件解释这些数字是怎么来的、哪些旧结论已作废；文中引用的数值都注明来源会话。
> 若本文件与 `metrics.json` 不一致，以 `metrics.json` 为准。

执行节点：192.168.6.24 —— 2 × AMD EPYC 9654（共 192 核，无 SMT，2 个 NUMA 节点）、755 GB 内存、
1 块 A100-SXM4-40GB（108 SM，FP64 峰值 9.7 TF/s，HBM2e 1.56 TB/s）。**该节点与 GPU 均为共享资源。**
编译器：NVHPC SDK 25.5 `nvfortran`（用户级安装 `~/nvhpc/inst129`）；CPU 参考为同一源码的 gfortran 构建。

## 0. 先读：对旧版本文档的更正

本文件的旧版本（提交 63241ed 及更早）含三处已被证伪的结论，全部源于同一个"静默回退"：

| 旧结论 | 现状 | 错因 |
|---|---|---|
| `sop_apply_3d`（48³）CPU 749.8 ms → GPU 7.65 ms，**100.6×** | 作废。7.65 ms 是早期手写内核的读数，749.8 ms 是"每硬件线程一个 OpenMP 线程"的 CPU 读数；现行数字见 §3.1 | 基线与设备两端的条件都未记录 |
| nvfortran 预定义宏是 `__NVCOMPILER__` / `__PGI__` | **错**。nvfortran 25.5 预定义的是 `__PGI`（无尾下划线）；`__NVCOMPILER__`、`__PGI__`、`__NVFORTRAN__` 均不存在 | 守卫写错时模块静默编译成回退壳 |
| 库级 `fft_2d` 链路 1762 ms/次，归因于"接口结合层 / 假定形哑元"开销 | **作废**。当时守卫用的就是上面的错宏，`fft_2d` 从未进入 cuFFT；1762 ms 是 nvfortran 串行 CPU 路径做 4096² 变换的时间 | 同一静默回退；"编译器缺陷"假设经容器内/模块内、显形/假定形多组受控变体检验后撤回 |
| micro5/micro6 "0.000 ms" | 已在旧版本中更正：死代码消除（被变换数组事后无人读取） | 计时循环缺结果观察者 |

教训写在 §4（S1–S12）：这些失败**没有一个是编译器或运行时报告的**，全部靠"设备路径对强制主机路径""库对朴素参考""方阵对长方阵"的差分检验，以及让构建配置把自己打印出来才被发现。

## 1. 现行架构

三条 GPU 路径，全部位于既有公开接口之后，默认 gfortran 构建不受影响：

| 入口 | 设备实现 | 规模阈值 | 无 GPU 时的行为 |
|---|---|---|---|
| `fft_1d` / `fft_2d` | `mod_gpu_fft`：cuFFT（计划按尺寸缓存；设备端归一化） | `GPUFFT_MIN_N1D = 8192` 点 / `GPUFFT_MIN_N2D = 1024` 元素 | 走原 CPU/OpenMP 路径 |
| `sop_apply_3d` | `mod_gpu_blas`：每项 3 个 GEMM（单次 / 步幅批量 / 累加）；未链接 cuBLAS 时退到手写 OpenACC 核 | `SOP_GPU_MIN_N = 2048` 点 | 同上 |
| `qhw_complex_potential_circuit` | 设备驻留时间循环：每步 3 个融合 OpenACC 内核 + 2 次 cuFFT，全程首尾各一次传输 | `QHW_GPU_MIN_N = 4096` 点 | 同上 |

- **调度是三级的**：编译期常量（后端是否编入，非 GPU 构建里分支被折叠）+ 运行时设备探测 + 规模阈值；
  `use_gpu=` 可强制任一路径（测试据此做差分断言）。
- **状态码契约**：所有可选 `stat` 都是 `intent(out)`——进入即未定义，因此成功路径也必须赋值（S13）。
- **回退壳绝不静默**：非 GPU 构建中 `mod_gpu_fft` / `mod_gpu_blas` 编译为显式回退壳，直呼返回非零状态码
  （传入 `stat`）或以常量停止码 `error stop`，不会返回未变换的数据。
- **守卫宏**：`#if defined(_OPENACC) && (defined(__PGI) || defined(__NVCOMPILER__) || defined(_NVHPC))`。
  `_OPENACC` 仅在 `-acc=` 下定义，用于区分"nvfortran CPU 构建"与"nvfortran GPU 构建"。

构建方式：

```bash
make GPU=1 FC=nvfortran            # -acc=gpu -cudalib=cufft -cudalib=cublas -DGM_HAVE_CUBLAS -Mpreprocess
# 或 cmake -DENABLE_GPU=ON；仅 cuFFT 不链接 cuBLAS 时去掉 -cudalib=cublas 与 -DGM_HAVE_CUBLAS
```

## 2. 计时协议（共享 GPU 上的有效读数）

1. **结果观察者**：每个计时循环之后都读取结果（范数 / 校验和 / 往返误差 / 与主机路径的相对差），防止死代码消除（S7）。
2. **金丝雀**：`bench_sop`、`bench_fft_scale`、`bench_qhw`、`bench_gpu` 在每个计时节之前让 12.8 GiB 数据流过设备并打印耗时；明显偏慢即说明有其它进程争用。两个微基准（`bench_cublas_kernels`、`bench_acc_access`）没有金丝雀，取 6 次的最小值 / 20 次的平均并靠结果观察者把关。
3. **记录状态**：`run_server_benchmarks.sh` 在每个 GPU 基准开跑前把 GPU 利用率、其它计算进程数、1 分钟负载写入
   `<基准>.state`，会话级 `window.state` 记录是否等到了安静窗口（GPU 利用率 ≤ 10%、无其它计算进程、负载 ≤ `max_load1`）。
4. **重复次数**：主机计时目标 ≥ 0.5 s、设备计时 ≥ 0.3 s（由一次预热调用定时长确定）。

S13 修复前的那次 GPU 回归（619 条断言）在 **GPU 被另一作业占用** 的条件下通过（运行中 agent 的 `nvidia-smi` 读数约 90%，属 agent 观察记录：`results/server_regression_2026-12-26/agent_observations.json`）——这说明设备路径在争用下
正确，不说明任何速度。

## 3. 结果

### 3.1 `sop_apply_3d`（8 项，其中 7 项非零；稠密随机因子矩阵；每次调用含因子打包上传与结果回传）

来源会话：`2026-12-25_interactive`（空闲 GPU；逐块计时前 `nvidia-smi` 核对利用率 0%、无其它计算进程；见 §5 关于该会话
"转录数据"的说明）。单位 ms。

{{SOP_TABLE}}

- **固定开销区**（≤ 16³ 点）：设备耗时是一条 0.16–0.19 ms 的平线（21 次 GEMM 启动 + 5 次传输）。对 nvfortran 串行主机路径，
  交叉点在 12³（0.188 对 0.180 ms）；gfortran 32 线程路径自身的 OpenMP 开销在所有规模上约 0.3 ms，对它设备从最小网格起就更快。
  `SOP_GPU_MIN_N = 2048`（≈ 12.7³）取在串行交叉点处。
- **传输受限区**（≥ 32³）：设备耗时随数据量增长。128³ 一次调用 3.11 ms / 11.27 GFLOP = 3.6 TF/s（FP64 峰值的 37%，**含传输**）。
  Nsight Systems 轨迹给出的拆分：16.78 MB 的传输主机→设备 0.72 ms、设备→主机 0.78 ms（合计约占一半），21 个 GEMM 每项
  53.6 / 64.0 / 57.6 µs（7 项共 1.23 ms）。传输速率约 23 GB/s，接近主机链路对可分页内存的实际上限。
  **含义**：对"主机数组进、主机数组出"的无状态接口，剩余收益在 GEMM 一侧；传播循环里保持数据驻留可把每次调用再减半。
- **手写 OpenACC 核 vs GEMM**：同一运算，手写核 128³ 需 23.8 ms，是 GEMM 路径的 7.6 倍，且差距随规模扩大（16³ 时 1.9 倍）——
  它受每线程取操作数的带宽限制（§3.3），不是浮点吞吐限制。手写核的第一个正确版本（仅 gang 映射）128³ 需 139.7 ms（S8）。
  手写核读数的代码修订未记录（早于最终版），仅作指示性参考。

### 3.2 三个 GEMM 内核（数据常驻设备；6 次取最小值；每次调用后等待）

{{CUBLAS_TABLE}}

n = 128 时三个 GEMM 分别为 8.66 / 7.26 / 7.90 TF/s，即 FP64 峰值的 75–89%（含启动开销；Nsight 的内核时长比它短 10–15%）。
吞吐随 n 陡降：n = 32 时一个 GEMM 只有 13–20 µs，就是启动延迟的量级。三个内核对朴素主机参考的相对误差 ≤ 2.6×10⁻¹⁶。

### 3.3 访存模式微基准（64³，每线程一个输出点，沿 k 串行点积）

{{ACCESS_TABLE}}

六个变体只改两个操作数的下标，其余完全相同。凡是每次乘加都要从 L1 取一个新的 8 字节操作数（warp 级 256 B）的变体都慢
5–15 倍：这类内核没有数据复用，是 **L1 带宽受限**，指令级并行展开无济于事，应交给 GEMM（cuBLAS）而不是手写。

### 3.4 会话说明

全部表格来自带原始日志的会话 `gm_bench_20261226b`（GPU 空闲、无其它计算进程；节点负载 ≈ 186 / 192 核，即主机侧被其它用户
的作业占到约 97%）。脚本在 `fft_gpu`、`sop_gpu_fallback` 开跑前的一次 `nvidia-smi` 读数为 13%、15%（前一个 GPU 进程刚退出，读数滞后），超过其 10% 阈值，因此这两个 `.state` 带 `CONTENDED` 标签；但二者无其它计算进程，基准内金丝雀 21.7–23.0 ms 与会话内其余 GPU 基准（21.6–23.0 ms）一致，`metrics.json` 把它们记在 `gpu_flagged_by_utilization_only`，`gpu_contended_benchmarks` 为空。主机负载会同时拖慢"设备"调用的主机侧（因子打包、可分页内存传输、启动）与主机路径：与交互式会话
`2026-12-25_interactive` 相比，128³ 的设备耗时是 {{X_DEV_RATIO}} 倍、串行主机耗时是 {{X_HOST_RATIO}} 倍，而数据常驻设备的
GEMM 内核反而更快。因此本会话的绝对时间对双方都是保守的。另有首次会话 `session_2026-12-26_first_attempt`（GPU 与他人共享，
已终止）的日志，仅作 S13 / S14 的证据保留，数值不采用。

{{REPLICATION_TABLE}}

### 3.5 `fft_1d` / `fft_2d`（每次变换含主机↔设备往返；低于阈值的规模在 GPU 构建里走 CPU 路径，标 †）

`fft_1d`：

{{FFT1D_TABLE}}

`fft_2d`：

{{FFT2D_TABLE}}

- 设备路径的固定开销约 0.05–0.09 ms（最小规模：32×32 与 n = 8192）：两次小数组传输、一次计划查找、两次启动。
  `GPUFFT_MIN_N1D = 8192`、`GPUFFT_MIN_N2D = 1024` 取在"固定开销仍低于单线程主机耗时"处，设备路径从被启用的第一个规模起就领先：
  对 gfortran 单线程分别是 {{X_FFT1D_8192_SP1}} 倍与 {{X_FFT2D_32_SP1}} 倍。
- 2²² 点（64 MiB）{{X_FFT1D_22}} ms，4096²（256 MiB）{{X_FFT2D_4096}} ms；对 gfortran 单线程快 {{X_FFT1D_22_SP1}} 与
  {{X_FFT2D_4096_SP1}} 倍，对 gfortran 32 线程快 {{X_FFT1D_22_OMP}} 与 {{X_FFT2D_4096_OMP}} 倍。差别在主机一侧：库的 1D 变换
  在这些规模上从 OpenMP 得不到增益，2D 变换并行良好（设备对 32 线程的优势在 {{X_FFT2D_MINSP}}–{{X_FFT2D_MAXSP}} 倍之间）。
  往返误差 ≤ {{X_FFT_MAXERR}}。
- **S13 的量化**：修复前（首次会话）同一基准的 2²² 点 `fft_1d` 读数是 1035.68 ms——串行 CPU 变换的量级；修复后是
  {{X_BENCHGPU_FFT1D}} ms。差的是一个状态码赋值。

### 3.6 量子电路传播器（设备驻留时间循环；每步 3 个融合内核 + 2 次 cuFFT）

{{QHW_TABLE}}

- 设备路径每步耗时在 N ≤ 4096 上几乎恒定（{{X_QHW_DEV_MIN}}–{{X_QHW_DEV_4096}} ms）：5 次启动各约 15 µs，是**启动受限**的。
- 主机路径（同一构建，串行）在 N ≤ 2048 上大致随 N 线性增长，之后更快；交叉点在 N = 1024–2048 之间，
  `QHW_GPU_MIN_N = 4096` 取在其两倍处（此处设备比串行主机快 {{X_QHW_SPEED_4096}} 倍）。
- N = 65536：设备 {{X_QHW_DEV_65536}} ms/步，对串行主机 {{X_QHW_HOST_65536}} ms/步、gfortran 32 线程 {{X_QHW_OMP_65536}} ms/步。
- 与无状态的 FFT 接口对照：经 `fft_1d` 公开接口做一次 N ≤ 8192 的变换约 0.09 ms（含往返），而包含两次同样变换和另外三个
  内核的整个设备步也是这个量级——数据驻留正是差别所在。

## 4. 踩坑记录（静默或误导性失败）

| # | 症状 | 根因 | 现在的检测手段 |
|---|---|---|---|
| S1 | "GPU 构建"跑在 CPU 上，其计时被当成 GPU 计时发布 | 守卫宏名写错（`__PGI` 无尾下划线），回退壳生效 | 每个基准与测试的首行打印编译期常量；回归日志必须出现 `device path: OpenACC GPU` |
| S2 | `sop_apply_3d` 返回全零，无报错 | 数据区域内的累加语句读的是设备数组的**主机副本**（陈旧） | 输出范数对强制主机路径（`test_sop_hamiltonian`） |
| S3 | cuFFT 变换的是零 | 同一数组的 `copyin(a) copyout(a)` 被 nvfortran 编成两次 `present+create+copyout`，copyin 标志丢失 | 往返 / 参考观察者；改用单个 `copy(a)` |
| S4 | cuFFT 路径方阵正确、长方阵错误 | `cufftPlan2d(nx, ny)` 的 nx 是最慢变化维；列主序 `(n1, n2)` 须传 `(n2, n1)` | `test_fft2d` 的长方形状 |
| S5 | "parameter number 1 had an illegal value" → "parameter number 8" → 段错误 | cuBLAS C ABI：`cublasOperation_t` 是 0/1 而非 111/112；`alpha`/`beta` 是指针，按值声明会让其后所有参数错位 | 内核基准把每个 GEMM 与朴素主机参考比较 |
| S6 | GEMM 算了，结果消失 | 对不在数据区域内的数组做 `host_data use_device` 会建临时副本，算完即弃 | 包装层 `acc_is_present` 检查 → `ERR_NOT_PRESENT` |
| S7 | 微基准读数 "0.000 ms" | 被变换数组事后无人读取，编译器删除了 cuFFT 调用 | 每个计时循环都有结果观察者 |
| S8 | 手写 SOP 核只有峰值约 1% | `parallel loop collapse(3)` + 内层缩并被映射成仅 gang，内层循环成 128 lane 的向量归约 | 例行阅读 `-Minfo=accel` 映射报告；对照 GEMM 吞吐做 roofline 比较 |
| S9 | 展开后的内核结果错误 | 余数循环未写 `seq`，得到隐式向量归约，破坏私有累加器 | 强制设备对朴素顺序参考；改为循环内边界守卫 |
| S10 | 串行 0.8 秒的套件 22 分钟跑不完，耗 8.4 万 CPU 秒 | 每个测试 192 个 OpenMP 线程、16 个测试并发，节点负载已达 375：屏障等待的线程被反复抢占，非自愿上下文切换 4×10⁷ 次 | 测试脚本未显式设置时把 `OMP_NUM_THREADS` 默认为 核数 ÷ 并发套件数（下限 2）并打印；三套服务器回归总计 106 秒（`GM_reg_status.txt`）；本行数字为 agent 的进程观察记录（`agent_observations.json`） |
| S11 | `fft_2d` 对长方阵越界写，方阵结果正常 | **既有的 CPU 缺陷**：转置还原的循环界照抄了转置的 | 为验证 cuFFT 后端而写的 `test_fft2d` 长方形状 |
| S12 | "优化"后的主机内核更慢（128³：1280 ms 对 725 ms）；点积形式的主机内核慢 31 倍（128³：88 977 ms 对 2 872 ms，均转录自交互会话） | 四列分块在访问跨步中间数组时抖动 TLB；点积次序以 1024 字节跨步访问 X | 带观察者的 A/B 计时，同一输入两种变体；已回退 |
| S13 | `fft_1d` 的 2²² 点变换 1035 ms（与 CPU 路径同量级，"GPU 不比 CPU 快"）；量子电路传播器在 N=64 上"瞬间完成"且与主机不符 | **库内缺陷**：`mod_gpu_fft` 两个例程的 `stat` 是 `intent(out)`，成功路径上没有赋值（只在出错分支写）。调用方的 `if (st /= GPUFFT_OK)` 读到寄存器残值：`fft_1d` 据此静默回落 CPU，传播器据此首步即判失败提前返回。首个端到端基准会话的结果观察者暴露了它 | 例程开头无条件写 `stat = GPUFFT_OK`；三处调用点调用前预置失败码；`scripts/audit_stat.py` 静态审计全库 130 个 `intent(out) stat`（确认仅此两例）；测试新增"cuFFT 变换计数 = 2 × 步数""阈值以上 fft_1d 确实分派到 cuFFT""小 N 强制设备路径返回 stat = 0"三条断言 |
| S14 | 访存微基准的观察者 `sum(o)` 对六个变体全部打印 0 | 观察者读的是设备数组的**宿主副本**（初值 0），从未执行 `update host`——观察者本身失效，计时无法被证明有效 | 计时后 `!$acc update host(o)` 再求和；校验和为 0 时打印 `[observer] WARNING` |

首个端到端会话还暴露了两类**响的**失败（不计入静默失败，但说明基准程序自身也要先冒烟运行）：两处 `write` 的格式描述符与实参个数/类型不符（`bench_fft_scale` 的 4096² 行、`bench_cublas_kernels` 的数据行），运行时以 FIO-F-235 中止。

另有几条没有造成错误数字但耗时费力的经验：

- `make lib` 曾静默编译 0 个模块并把陈旧目标文件打包进库（脚本在 `cd` 之后收到相对路径）。`compile_modules.sh` 现在先解析
  自身绝对路径，找不到模块源文件时报错退出。
- 每次调用分配 2 个 16 MiB 的自动数组会让 nvfortran 做栈探测，128³ 上约 1.1 ms（与全部 GEMM 同量级）。工作数组现为模块级、复用。
  **因此设备路径非线程安全**：多线程并发调用须由调用方串行化。
- 派生类型组件数组（`sop%h1(m)%mat`）不会被隐式数据子句拷贝，直接引用触发 `CUDA_ERROR_ILLEGAL_ADDRESS`（这一条至少是响的）。
- nvfortran 25.5 下曾观察到一次：经假定形哑元重新分配模块级可分配数组后其边界陈旧。改为经模块变量本身重新分配后规避；
  未保留最小复现，仅记录。
- 不要把每个小循环（或 FFT 的每个蝶形阶段）各自写成 OpenACC 区域：没有外层数据区域时每个区域自带一次往返传输，
  128 点网格上比主机慢 4 个量级。
- 不要在数据区域内用主机语句读取设备数组（S2 的根源）；设备结果只在区域结束后读取。
- `-std=f2008` 下 `error stop` 只接受常量停止码：动态消息用 `write` 打印后再 `error stop 1`。
- F2018 的假定秩 `(..)` 在 `-std=f2008` 下不可用；cuBLAS 包装用假定大小 `(*)`（接受任意秩实参）。
- 两步 1D 跨步批计划（行向 `istride = n1`）在 cuFFT 上内核退化，须用单个 `cufftPlan2d`。
- cuFFT 发往 legacy 流、OpenACC 同步队列是 `cudaStreamPerThread`，二者有隐式同步，无需 `cufftSetStream`。

## 5. 复现与数据

```bash
# 在 (尽量空闲的) GPU 服务器上, 仓库副本根目录; 四棵树均为本仓库的副本
bash benchmarks/run_server_benchmarks.sh <out_dir> <gpu_cublas_tree> <gpu_fallback_tree> <nv_cpu_tree> <gfortran_tree> \
     [omp_threads=32] [max_wait_idle_s=0] [max_load1=0]
python3 benchmarks/build_metrics.py <out_dir> --regression <label>=<log> ... [--commit <hash>] [--notes <json>]
python3 paper/render.py            # 由 metrics.json 渲染论文与全部图表
```

会话说明：

- **`2026-12-25_interactive`**（`results/session_2026-12-25_interactive/notes.json`）：交互式会话中各基准程序打印到控制台的读数，
  由代理从会话记录转录；当时未把控制台输出落盘。**属次级证据**，与带原始日志的会话不一致时以后者为准。
- **`server_regression_2026-12-26`**：五套构建的回归原始日志（本地 gfortran 串行 / OpenMP；服务器 nvfortran OpenMP、GPU+cuBLAS、GPU 回退）。

## 6. 历史对照（便于解读旧提交信息里的数字）

| 中间变体 | 128³ 耗时 (ms) | 备注 |
|---|---:|---|
| 主机点积次序（1024 B 跨步访问 X） | 88 977 | 条件未完整记录，仅作指示 |
| 主机单列行累加（现行形式，nvfortran 串行） | 2 872.5 | 空闲会话 |
| 手写 OpenACC 核，仅 gang 映射 | 139.69 | S8 |
| 手写 OpenACC 核，正确映射 | 23.8 | §3.1 |
| cuBLAS GEMM（现行） | 3.11 | §3.1 |
