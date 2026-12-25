# session_2026-12-25_interactive

交互式会话的转录数据 (非原始日志)。`notes.json` 中的数值是 2026-12-25 各基准程序在服务器
(A100-SXM4-40GB / EPYC 9654) 控制台上的打印结果, 由代理从会话记录转录; 当时没有把控制台输出落盘,
因此这份数据是**次级证据**, 与带原始日志的会话 (`../<session>/`) 不一致时以后者为准。
GPU 状态在每个计时块前用 `nvidia-smi` 核对为空闲 (利用率 0%、无其它计算进程); CPU 负载未逐块记录。
由 `python3 benchmarks/build_metrics.py <results_dir> --notes benchmarks/results/session_2026-12-25_interactive/notes.json` 并入 `metrics.json`。
