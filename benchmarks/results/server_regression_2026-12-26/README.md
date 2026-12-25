# server_regression_2026-12-26 — 五套构建的回归原始日志

每行数字为测试程序打印的 `[PASS]` 断言数 (由 `grep -c '\[PASS\]'` 统计; `[FAIL]` 为 0, 成功横幅存在)。

| 文件 | 构建 | 机器 | 断言 |
|---|---|---|---|
| `local_gfortran_serial.log` | gfortran 11.4.0, 串行 | 本地 20 核工作站 | 623 / 0 |
| `local_gfortran_openmp2.log` | gfortran 11.4.0, OpenMP (每套件 2 线程 x 20 并发) | 本地 20 核工作站 | 623 / 0 |
| `local_pygenmod_pytest.log` | Python 伴侣包 pytest | 本地 | 53 passed |
| `GM_reg_nvcpu.log` | nvfortran 25.5 `-mp` (每套件 12 线程 x 16 并发) | 服务器 (A100 节点) | 623 / 0 |
| `GM_reg_gpu_cublas.log` | nvfortran 25.5 `-acc=gpu -cudalib=cufft -cudalib=cublas -DGM_HAVE_CUBLAS` | 服务器 | 623 / 0 |
| `GM_reg_gpu_fallback.log` | nvfortran 25.5 `-acc=gpu -cudalib=cufft` (无 cuBLAS) | 服务器 | 623 / 0 |

服务器三套于 2026-12-26 01:16–01:18 (CST) 运行, GPU 无其它计算进程, 节点负载约 185 / 192 核。

- `GM_reg_status.txt`：回归驱动脚本写出的状态文件（自服务器原样复制）：三套返回码 0，`ELAPSED_S=106`。
- `agent_observations.json`：agent 在会话中观察到、但没有机器日志的读数——OpenMP 超订阅事故的进程统计（S10），
  以及 S13 修复前那次 GPU 回归（619 断言全部通过）运行中的 GPU 利用率；稿件与 `GPU_RESULTS.md` 引用时均标为 agent 观察记录。
