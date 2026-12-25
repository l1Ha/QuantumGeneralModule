# session_2026-12-26_first_attempt — 首个端到端基准会话 (已被取代, 仅作 S13/S14 的证据保留)

这是 `run_server_benchmarks.sh` 的第一次完整运行 (2026-12-26 00:38–00:45, GPU 与另一作业共享, 节点负载 ~180)。
它在 GPU 基准部分跑完后被终止, CPU 基准未完成; **其数值不用于论文的任何结论**, 保留它是因为它的日志是两处缺陷的原始证据:

- `bench_gpu.log`:  `FFT n= 4194304  t= 1035.6800 ms` —— `fft_1d` 的 2^22 点变换耗时与 CPU 路径同量级。
  修复 S13 (`mod_gpu_fft` 成功路径未写 `intent(out)` 状态码, 调用方读到寄存器残值后静默回落 CPU) 之后,
  同一基准在 `session_2026-12-26b` 里是 8.92 ms。
- `qhw_gpu.log`:    `N= 64 ... dev 0.0810 ms ... rel diff= 1.8+308` —— 传播器首步即判失败提前返回。
  修复后同一行是 `dev 38.17 ms ... rel diff= 8.1E-14`。
- `acc_access.log`: 六个变体的 `sum(o)` 全为 0 —— 观察者读的是设备数组的宿主副本 (S14)。
- `fft_gpu.log` / `cublas_kernels.log`: 两个基准因 `write` 格式描述符与实参不符而中止 (FIO-F-235), 已修正。
