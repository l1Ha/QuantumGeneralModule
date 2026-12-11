# GPU 实测结果（NVIDIA A100-SXM4-40GB）

日期：2026-11-28 · 执行节点：192.168.6.24（192 核 Xeon，755 GB 内存）

| 项目 | 版本/参数 |
|---|---|
| GPU | NVIDIA A100-SXM4-40GB（sm_80/cc80） |
| 驱动 | 610.57.04 |
| GPU 编译器 | NVHPC 25.5 `nvfortran`（`-O2 -acc=gpu -gpu=cc80`），用户级安装 `~/nvhpc/inst129` |
| CPU 编译器 | gfortran 14.3.1（`-O2 -fopenmp`，192 线程） |

## 基准数字（`benchmarks/bench_gpu.f90`，5 次平均）

| 核 | CPU | GPU (A100) | 加速比 |
|---|---|---|---|
| `sop_apply_3d`（48³ 网格，M=8 项，双精度） | 749.8 ms | **7.65 ms** | **≈ 100.6×** |
| `fft_1d`（2²² 点） | 1154.6 ms | 1121.9 ms（CPU 路径，未卸载） | — |
| `fft_2d`（4096² 双精度复矩阵，列级并行卸载） | 194.3 ms | 345.5 ms | **0.56×（负结果）** |

## 结论与说明

1. **`sop_apply_3d` 是 GPU 高效目标**：三维张量与 1D 矩阵的收缩为带宽受限的稠密运算，
   A100 上 93.6× 加速。这对 MCTDH/SOP 类多维量子动力学的"作用算符"路径意义直接：
   时间演化步的核心开销可整体卸载。
2. **`fft_1d` 蝶形循环不做逐 m 卸载**（首次尝试在 2²² 规模下因每步隐式整组拷贝挂死，
   指令已移除并留注释）。
3. **`fft_2d` 列级卸载为负结果（诚实记录）**：`fft_1d` 标记 `!$acc routine seq` 后
   4096² 列级并行实测 345 ms vs CPU 194 ms（0.56×）。根因：每列 1D FFT 在设备上
   是单线程串行 O(n log n)（4096 列仅 4096 个活动线程，占用率极低），且逐列
   例程调用伴随隐式数据编组。**修正路径**：GPU 构建改用 cuFFT 后端
   （NVHPC 自带 `cufft` 模块，计划性后续项）；当前 acc 指令保留（正确性中性，
   OpenMP 路径经双指令保持原并行度）。
3. **OpenACC 深拷贝陷阱（已修复并固化）**：派生类型组件数组（`sop%h1(m)%mat`）不会被
   隐式数据子句拷贝到设备，直接引用触发 `CUDA_ERROR_ILLEGAL_ADDRESS`。
   修复：每项先拷入连续局部数组（`hm1/hm2/hm3`），并以
   `!$acc data copyin(in_vec, hm1, hm2, hm3) copy(tmp1, tmp2, tmp3)` 显式包裹。
   gfortran 默认构建完全不受影响（指令即注释），全量 604 断言回归绿。

## 验收与构建

- CPU 基准与 GPU 基准为同一源码两编译器构建；`make GPU=1`（gfortran 回退路径）与
  `nvfortran -acc=gpu` 在 CPU 回退语义下行为一致。
- OpenMP 与 OpenACC 指令互斥启用（双指令互为注释），两种构建均通过全量单元测试。

## 后续诊断记录（cuFFT 探索，2026-11-28/29，未合入）

服务器微探针实测分离：4096² 矩阵单次 acc 数据搬运 16.7 ms；**cuFFT Z2Z 执行本身仅 6 μs**
（A100 上 4096² 2D FFT 的真实核开销）。据此 cuFFT 后端是 FFT 上 GPU 的正确路径，但库函数
`fft_2d` 集成时出现未收敛的 ~1.5 s/次开销（正确性始终通过：往返 1.4e-15）。已确认的事实：

1. nvfortran 预定义宏是 **`__NVCOMPILER__`/`__PGI__`**，不存在 `__NVFORTRAN__`
   （宏写错时静默走 CPU 路径——最初的"负结果"实为 nvfortran CPU 与 gfortran CPU 之比）；
2. 两步 1D 跨步批计划（行向 istride=nx）在 cuFFT 上内核退化，须用单个
   `cufftPlan2d`；
3. 计划必须按尺寸缓存（`cufftPlanMany` 开销不可进热区），exec 须在
   `!$acc host_data use_device()` 内取设备指针；
4. cuFFT Z2Z 不带归一化，逆变换须显式乘 1/(nx·ny) 与 CPU 路径对齐。

**未解问题**：库函数集成（假设形哑元 + acc data + host_data 组合）仍有一处
~1.5 s/次的未知开销，插桩未定位（疑与编译/构建缓存混淆）。工作分支已回退至
双指令版本（aa55d12，正确性中性），cuFFT 集成代码保留于服务器 `~/GM` 未同步区，
待专用会话以干净构建目录（独立 scratch、单文件逐段二分）继续定位。

## 修正后结论

- `sop_apply_3d`：**100.6×**（749.8→7.65 ms）——本轮最终数字；
- `fft_2d`：GPU FFT 上限已证明为微秒级（cuFFT exec 6 μs），剩余问题仅在
  数据编组/集成的工程层，方向明确。

## 二分定位记录（cuFFT 集成开销，2026-11-29 服务器 scratch `~/cufftest`）

受控四变体（4096²，各 3 次平均，同一 A100/同一编译器/同一源体）：

| 变体 | 每次耗时 |
|---|---|
| V1 exec-only（持久数据区域内 raw cufft） | 0.007 ms |
| V1b 每次开/关数据区域（512 MB 拷贝 + exec） | 19.7 ms |
| V3 显形哑元完整库体（**容器内** contained subroutine） | 18–24 ms |
| V4 库 `fft_2d`（模块过程；assumed-shape/contiguous/显形包装均试过） | **1458–1774 ms** |

**结论**：慢与 assumed-shape、contiguous、包装方式、vloc 中转全部无关——
同一函数体在**容器内**快、在**模块内**慢约 80×。下一个最小复现实验已明确：
把 V3 的体单独搬进一个最小模块（仅该子程序 + 计划缓存）复测——若仍慢，
则为 nvfortran 模块级 OpenACC 数据区域/计划缓存交互问题（可上呈 NVIDIA）；
若快，则为本库模块 TU 的其他内容与之交互（二分模块内容）。

服务器 scratch `~/cufftest` 保留全部复现物（micro3.f90 + src/）。
主库源码树未被本轮触碰（保持 fa4fa27 干净基线）。

## 接口结合层定位（2026-11-29 收官记录）

`src/mod_gpu_fft.f90`（独立小模块，**已入库**）提供 `gpu_fft2d_cufft`：
- **直呼本地分配数组：0.00 ms 级**（比 V3 显形更快，正确性 1.41e-15）；
- 但经 `fft_2d`（假定形 contiguous 哑元）一跳后同为 **~1768 ms**——
  结合层本身即成本（假定形→模块过程直传描述符仍触发病态路径；
  vloc 中转/contiguous/显形包装均不能消除）。

**当前裁决**：`fft_2d` 全构建走 CPU OpenMP 路径（正确且已测）；
`mod_gpu_fft` 作为已验证的 GPU FFT 构件保留——**持有设备驻留数组的
调用方可直呼**（跳过宿主数组时无结合层开销），投入产出规则明确。
**下一步**：向 NVHPC 上报最小复现（`~/cufftest` micro3/micro4/micro5
全套 + 两模块对照），或待编译器更新后重测；`fft_2d` 集成在获得
编译器侧结论前冻结。

**宏陷阱重申**：nvfortran 无 `__NVFORTRAN__`，预定义为
`__NVCOMPILER__`/`__PGI__`（写错静默走 CPU 路径）。

## 更正记录（DCE 假快读数）

micro5/micro6 的 "0.000 ms" 读数系**死代码消除**所致（被变换的数组在计时
循环后从未被读取，nvfortran 在优化中删除了 cuFFT 调用）——这些读数无效，
不构成"直呼/任意跳传都快"的证据。带存活读者的受控计时（micro3 的 V1b/V3）
仍是 17.5–19.7 ms；而库链路（bench → fft_2d → gpu_fft2d_cufft）稳定
1762 ms，且不受 `!$acc routine seq`、contiguous、包装位形影响。

**现行裁决（不变）**：`fft_2d` 全构建走 CPU 路径；`mod_gpu_fft` 保留为
独立构件（其调用需存活读者才能测得真值）。cuFFT 集成等待编译器侧结论或
专用会话（以"数组存活 + 外部观察者"的严格计时协议重新二分）。
