# CPU thread-scaling session, 2027-01-01 (`gm_cpu_scaling_20270101`)

Raw logs of `benchmarks/run_cpu_scaling.sh` on the A100 node (AMD EPYC 9654, 2 × 96 cores,
SMT off, 2 NUMA nodes; `environment.txt` has `lscpu` and `numactl -H`). Purpose: answer the
reviewer's question *"is a 32-thread host baseline on a 192-core node fair (NUMA / memory
bandwidth)?"* — only a scaling curve can.

- **Window**: `window.state` says `idle at start (load1=4.04)` — the load was the tail of the
  parallel build and decayed during the first runs (`load1` before every run is in the
  `*.state` files and in `run.log`). The GPU was busy with another user's job throughout
  (`gpu_utilization_percent=100 other_compute_processes=1` in the state lines); nothing here
  touches the GPU.
- **Pass 1** (`*_cpu_<fc>_t<T>.log`, `T = 1 … 192`): `bench_sop` and `bench_fft_scale` with
  `OMP_NUM_THREADS` only, gfortran and nvfortran trees.
- **Pass 2** (`*_cpu_<fc>_t<T>_<none|close|spread>.log` at `T = 8, 32, 96, 192`): thread
  placement, plus the affinity probe (`bindprobe_*`) reporting the CPU set each thread was
  actually allowed to run on. The nvfortran tree had no probe binary during the session
  (`run.log`: "skip omp_bind_probe in /storage/home/lih/BM_n (not built)"); the twelve
  `bindprobe_nvfortran_*` logs were added right after the session with the same tree and the
  fixed probe source (`nv_probe_note.txt`).
- **Code base**: working tree on top of `da6ebac` (the new `mod_grid_hamiltonian_3d` and its
  test/benchmark were present but are not exercised here; the host `sop_apply_3d` and FFT code
  under test is unchanged since the benchmark commit `eead744`).

Machine-readable assembly: `benchmarks/build_metrics.py … --cpu-scaling <this dir>` →
`cpu_thread_scaling` section of `benchmarks/metrics.json` (SHA-256 of every file in
`raw_file_sha256`), rendered into `benchmarks/GPU_RESULTS.md` §3.8 by `paper/render.py`.
