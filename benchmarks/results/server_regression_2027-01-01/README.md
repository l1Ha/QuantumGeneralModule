# server_regression_2027-01-01 — 五套构建的回归原始日志

每行数字为测试程序打印的 `[PASS]` 断言数 (由 `grep -c '\[PASS\]'` 统计; `[FAIL]` 为 0, 成功横幅存在)。
与 `server_regression_2026-12-26` (稿件 AIR-2026-0006 的 623 条) 的差别: 新增 `test_grid_hamiltonian_3d` (44 条),
其余套件不变。`test_grid_hamiltonian_3d` 里带 `use_gpu=.true.` 标签的断言在五套构建上都运行: 设备构建上走设备路径,
CPU 构建上走回落路径 (标签里写明 `[device path active]` / `[fell back to host]`), 所以五套构建的断言数相同。

| 文件 | 构建 | 机器 | 断言 |
|---|---|---|---|
| `local_gfortran_serial.log` | gfortran 11.4.0, 串行 | 本地 20 核工作站 | 667 / 0 |
| `local_gfortran_openmp2.log` | gfortran 11.4.0, OpenMP (每套件 2 线程 x 20 并发) | 本地 20 核工作站 | 667 / 0 |
| `local_pygenmod_pytest.log` | Python 伴侣包 | 本地 | 53 tests OK |
| `GM_reg_nvcpu.log` | nvfortran 25.5 `-mp` | 服务器 (A100 节点, EPYC 9654) | 667 / 0 |
| `GM_reg_gpu_cublas.log` | nvfortran 25.5 `-acc=gpu -cudalib=cufft -cudalib=cublas -DGM_HAVE_CUBLAS` | 服务器 | 667 / 0 |
| `GM_reg_gpu_fallback.log` | nvfortran 25.5 `-acc=gpu -cudalib=cufft` (无 cuBLAS, 手写 OpenACC 内核) | 服务器 | 667 / 0 |

服务器三套于 2027-01-01 17:45–17:48 (CST) 顺序运行; **GPU 当时被另一位用户的作业占用 (100% 利用率, 约 23 GB)**,
所以两套 GPU 构建里 `test_grid_hamiltonian_3d` 的设备断言耗时 30–43 s (与另一个作业分时), 断言本身全部通过——
设备路径的正确性检查与设备是否独占无关, 计时则只在空闲窗口做 (`GPU_RESULTS.md` §2)。

- `GM_reg_status.txt`：回归驱动脚本写出的状态文件 (自服务器原样复制): 三套返回码 0, `ELAPSED_S=125`。
- 设备路径上 `test_grid_hamiltonian_3d` 的几个观察值 (cuBLAS 构建 / 手写内核构建): 对**精确稠密矩阵指数** (全对角化
  $Ze^{-i\Lambda t}Z^{T}\psi_0$, 与任何 Lanczos 实现无关) 的相对差 $4.9\times10^{-13}$ (与主机相同); H = 0 恒等 $1.0\times10^{-16}$;
  可分离哈密顿量的解析相位 $5.8\times10^{-16}$ / $5.6\times10^{-16}$; 故意不收敛的刚性格点 (有限差分拉普拉斯直和, dt = 0.5, m = 5)
  50 步范数漂移: 设备 < $10^{-16}$ (两种 GPU 构建都打印为 0), 主机 $1.8\times10^{-15}$; 而库的实部 / 虚部
  分开传播的通用传播器在同一区间漂移 0.46 (`[info]` 行, 不断言; 本地 gfortran 日志里是 0.29——未收敛的映射对舍入敏感,
  数值随编译器不同, 量级不变)。cuBLAS 构建的 GEMM 计数器在整个套件内增加 432 次 (设备路径确实执行)。
- 三棵服务器树的 `src/mod_grid_hamiltonian_3d.f90` 与 `tests/test_grid_hamiltonian_3d.f90` 与本仓库的工作树
  逐字节一致 (md5 核对), 由 `gm_tree.tgz` 解包。
