# GeneralModule: verified GPU back-ends (cuFFT, cuBLAS, OpenACC) for a zero-dependency Fortran 2008 quantum-dynamics library, and a catalogue of the silent failures they exposed

**LI Hao**<sup>1,\*</sup>, **ZCode Research Agent**<sup>2</sup>

<sup>1</sup> Southern University of Science and Technology, Shenzhen, China
<sup>2</sup> ZCode agent harness (model: GLM-5.4)
<sup>\*</sup> Corresponding author: lih_ao@outlook.com

**Keywords:** GPU offload; OpenACC; cuFFT; cuBLAS; Fortran 2008; quantum dynamics; split-operator; sum-of-products Hamiltonian; silent failure; benchmark provenance

## Abstract

GeneralModule is a Fortran 2008 library for quantum-dynamics simulation with no external dependencies. We describe how three GPU back-ends — cuFFT for one- and two-dimensional FFTs, cuBLAS for applying sum-of-products (SOP) Hamiltonians, and hand-written OpenACC kernels for a device-resident split-operator propagator — were added behind the existing APIs without changing the default gfortran build, and how every device path is compared against a forced host path inside the ordinary regression suite. Dispatch is explicit (a compile-time constant, a runtime device probe and a size threshold, with an override argument used by the tests), and in non-GPU builds the back-end modules compile to fallback shells that return an error status instead of silently doing nothing. All 623 assertions pass in five build configurations, from serial gfortran to two GPU builds; an earlier GPU regression also passed while another job was using the GPU. Benchmarks were taken on a shared A100 node under a protocol that records the state of the GPU and the node with every timing, and are published as a machine-readable metrics file with raw logs and SHA-256 fingerprints. For a 128³ grid the cuBLAS path applies an eight-term SOP operator in 5.52 ms (2041 GF/s including host–device transfers), 196 times faster than 32 OpenMP threads on the 192-core EPYC host; the individual GEMM kernels reach 8.7–9.3 TF/s, 89–95% of the device's FP64 peak. The main scientific lesson is a catalogue of fourteen silent or misleading failures met on the way — a wrong predefined macro, host statements inside data regions, a data clause that drops its copy-in, argument-order conventions, a mis-mapped OpenACC loop, dead-code-eliminated benchmarks, an out-of-bounds write and an undefined status argument in pre-existing or freshly written code, and an OpenMP oversubscription pathology in which a test that needs 0.8 s serially did not finish in 22 minutes — each with the check that detects it. Two of them were found by the observers of the first end-to-end benchmark run of code that had already passed the full regression suite. Two earlier performance claims of this project are retracted as artefacts of these failures.

## 1 Introduction

Many quantum-dynamics codes are written in Fortran and increasingly have to run on GPU nodes. The standard routes — directive-based offload (OpenACC) and vendor libraries (cuFFT, cuBLAS) — are well documented for C/C++ and for large frameworks, but less so for small, dependency-free Fortran libraries in which the default build must keep working with gfortran and no CUDA Fortran is acceptable. Two things make this harder than porting kernels.

First, offload code can be *silently wrong or silently absent*. A misnamed predefined macro, a host statement inside a data region, a data clause that drops its copy-in, or a library argument-order convention each leaves a program that compiles, runs, finishes quickly, and returns plausible-looking but wrong or stale numbers. Timing such a program produces confident nonsense: several intermediate "GPU" results of this project turned out to be CPU timings, zero-output timings, or dead code.

Second, performance measurement on a shared GPU node is unreliable unless the state of the device is recorded with every timing. The node used here is routinely shared with other users' jobs; a benchmark run without that record cannot be interpreted later.

GeneralModule is a Fortran 2008 library of quantum-dynamics algorithms — discrete-variable representations, split-operator and polynomial propagators, FFTs, laser pulses, absorbing boundaries, time-independent and time-dependent scattering, optimal control, open-system dynamics, quasi-classical trajectories, surface hopping, sum-of-products (SOP) operators and tensor-train and sparse-grid methods — with 63 test suites and a Python companion package. This paper reports the addition of GPU back-ends to three of its computational kernels and, more importantly, the verification and measurement methodology that made the addition trustworthy. The work was carried out by an AI agent under the direction of the corresponding author. That provenance is relevant to the content: the agent committed most of the mistakes catalogued in Section 7, several of them more than once, and the methodology described here is largely the set of checks that were needed to catch them.

The contributions are:

1. **Three verified GPU back-ends behind unchanged APIs** (Sections 3–4): cuFFT for `fft_1d`/`fft_2d`, cuBLAS for the SOP operator `sop_apply_3d`, and a device-resident OpenACC/cuFFT loop for a quantum-circuit propagator — each with explicit dispatch, fallback shells in non-GPU builds, and forced-path differential tests that run in every build configuration.
2. **A benchmark protocol for shared GPUs and a machine-readable metrics file** (Sections 5–6): result observers against dead-code elimination, a device-resident canary, recorded GPU and node state, raw logs and SHA-256 fingerprints; every number in this paper is rendered from the metrics file by a script.
3. **A GEMM formulation of SOP operator application** with a kernel-level performance analysis (Section 6), explaining why hand-written one-output-per-thread kernels are bound by L1 bandwidth and reach only a fraction of what library GEMMs deliver on the same operation.
4. **A catalogue of fourteen silent or misleading failures** with the symptom, root cause and detecting check for each (Section 7), including an out-of-bounds write in pre-existing CPU code, an undefined status argument in the new GPU wrappers that made `fft_1d` fall back to the CPU silently, an observer that observed nothing, and an OpenMP oversubscription pathology; and the retraction of two earlier performance claims of this project that were artefacts of the first of them (Section 8).

## 2 The library and its build configurations

GeneralModule consists of 64 Fortran modules plus an umbrella module (`use general_module`), about 24,400 lines of Fortran source, 36 example programs and a Python package. It builds with Make, CMake or fpm under gfortran and NVIDIA's nvfortran, optionally with OpenMP. It is written in standard Fortran 2008 [1]. Numerical kernels that predate this work — an in-house Cooley–Tukey FFT [2] rather than a library such as FFTW [3], dense eigensolvers of the EISPACK/LAPACK lineage [4], propagators of the split-operator family [5, 6], DVR grids [7], log-derivative scattering [8], surface hopping [9], tensor-train methods [10] and SOP operators in the spirit of MCTDH [11] — have no external dependencies. That constraint is what rules out vendor module files or CUDA source and shapes the design of Section 3.

Five build configurations are used throughout the paper (Table 1): serial gfortran; gfortran with OpenMP; nvfortran with OpenMP (CPU only); and two GPU builds, both `nvfortran -acc=gpu -Mpreprocess -cudalib=cufft`, one additionally linking cuBLAS (`-cudalib=cublas -DGM_HAVE_CUBLAS`). The two GPU builds exist because cuBLAS should be optional: without it the SOP operator falls back to hand-written OpenACC kernels, and the difference between the two is itself a measurement (Section 6).

## 3 Design of the GPU back-ends

### 3.1 Principles

The tools are the OpenACC directive language [12] and the CUDA libraries cuFFT [13] and cuBLAS [14], accessed from Fortran through nvfortran; the CPU reference is gfortran [15]. Five principles govern the integration.

**P1 — unchanged APIs.** The public entry points `fft_1d(data, isign)`, `fft_2d(mat, isign)`, `sop_apply_3d(sop, x, y[, use_gpu])` and `qhw_complex_potential_circuit(...[, use_gpu])` keep their signatures and numerical conventions; the device is an implementation choice behind them.

**P2 — fallback shells that cannot be silent.** The GPU modules (`mod_gpu_fft`, `mod_gpu_blas`) are compiled in every build. When the compile-time guard is not satisfied the module body is replaced by a shell in which `gpu_fft_available` / `gpublas_available` are `.false.` *parameters*, so the compiler folds the callers' GPU branches away, and a direct call returns a non-zero status through an optional `stat` argument or stops with a constant `error stop` code (Fortran 2008 permits only constant stop codes). Nothing returns untransformed data.

**P3 — explicit, three-level dispatch.** A GPU path is taken only if (i) the back-end was compiled in, (ii) a device is visible at run time (probed once through `acc_get_num_devices`), and (iii) the problem is large enough that the fixed cost of offload pays off. The size thresholds are named public constants: `SOP_GPU_MIN_N = 2048` grid points, `QHW_GPU_MIN_N = 4096`, `GPUFFT_MIN_N1D = 8192` and `GPUFFT_MIN_N2D = 1024` elements; Section 6.7 shows how they follow from the measured cross-overs. The optional `use_gpu` argument overrides the size test, which is what lets the tests force either path.

**P4 — forced-path differential tests in the ordinary regression.** `test_sop_hamiltonian`, `test_quantum_hardware` and `test_fft2d` call both paths explicitly and compare them (Section 4). In a non-GPU build both "paths" are the host and the comparison is trivially zero; in a GPU build it is a real device-versus-host check that runs every time the suite is executed.

**P5 — no hidden failure.** Every device call reports a status; the callers fall back to the CPU path when a library call fails, and the wrappers check preconditions (device presence of the arrays) that would otherwise produce silently discarded results (Section 7, item S6). Because a status argument with `intent(out)` is undefined on entry, the callee must assign it on the success path as well; the first version violated this and turned the status test of the callers into a coin toss (item S13). The callers now pre-set the status to a failure code, a static audit checks all 130 status arguments of the library, and the tests assert that the device path was *executed* (by counting cuFFT transforms) rather than inferring it from timing.

### 3.2 cuFFT back-end and FFT dispatch

`mod_gpu_fft` provides `gpu_fft1d_cufft` and `gpu_fft2d_cufft` through the NVHPC `cufft` Fortran module (guard macro `GM_GPUFFT_DEPS`: the dependency scanner of fpm does not understand `#if`, so the `use` statement itself is generated by the preprocessor). The compile guard is `_OPENACC && (__PGI || __NVCOMPILER__ || _NVHPC)`; with nvfortran 25.5 only `__PGI` is predefined (no trailing underscore), and `_OPENACC` is defined only under `-acc=`, which separates GPU builds from nvfortran CPU builds. Plans are cached per size and created and destroyed inside a named critical section so that concurrent calls are safe; the transform is executed inside `!$acc host_data use_device` on an array that is either already resident in a caller's data region or brought in with a single `copy` clause. Conventions match the CPU code: `isign = -1` is the unnormalized $e^{+i}$ transform (cuFFT `INVERSE`) and `isign = +1` is $e^{-i}$ followed by division by $N$ on the device.

`fft_1d` and `fft_2d` dispatch to cuFFT when the build has the back-end, a device is present, the actual argument is contiguous, and the size exceeds the threshold. The CPU `fft_2d` (column FFTs, blocked transposes, OpenMP over columns) remains the fallback. Its correctness for *non-square* matrices is guaranteed only since this work: the transpose-back step had the same loop bounds as the transpose-forward step, which is harmless for square matrices but writes outside the array for rectangular ones (Section 7, item S11).

### 3.3 A device-resident split-operator propagator for a quantum-circuit algorithm

`mod_quantum_hardware` simulates, on a state-vector, the circuit that would propagate a wave function on a quantum computer with a non-unitary complex potential, following the photodissociation algorithm of Zhuang *et al.* [16] as transferred to Penning ionization: grid-state initialization, second-order split-operator propagation with a QFT kinetic phase, the dilation-ancilla construction $U_{\mathrm{dil}}|0\rangle_a|\psi\rangle = |0\rangle_a M|\psi\rangle + |1\rangle_a\sqrt{I-M^2}|\psi\rangle$ for the non-unitary step $M = e^{-\Gamma(x)\,\Delta t/2}$, and read-out of the survival probability as the product of post-selection probabilities [17]. The classical simulator reproduces the circuit exactly (no sampling noise).

Each propagation step is a kinetic half-step (FFT, multiply by the free phase, inverse FFT), a potential and absorbing half-step, and bookkeeping (norm, absorbed probability, autocorrelation). None of these is individually worth offloading: a one-dimensional FFT of $2^{16}$ points costs microseconds of device time, far less than a host–device round trip. The GPU path therefore keeps the wave function and all precomputed phase factors in a single OpenACC data region for the whole time loop and issues three fused kernels and two cuFFT transforms per step, returning only the recorded observables at the end. The host path shares the same loop structure with OpenMP on its element-wise loops and uses a precomputed twiddle table in the FFT instead of evaluating complex exponentials in the butterfly. An earlier variant that placed each small loop in its own OpenACC region (hence one round trip per region) was four orders of magnitude slower than the host on a 128-point grid and was removed; the code carries a comment forbidding it.

### 3.4 Applying a sum-of-products Hamiltonian: host path and device path

For $H = \sum_{\alpha=1}^{M} c_\alpha\, h_\alpha^{(1)}\otimes h_\alpha^{(2)}\otimes h_\alpha^{(3)}$ acting on a tensor $X(i_1,i_2,i_3)$ with factor matrices $h_\alpha^{(k)}$ of size $n_k\times n_k$, the matrix-free application costs $2M(n_1+n_2+n_3)\,n_1n_2n_3$ flops instead of forming the $\prod_k n_k$-sized dense matrix.

**Host path.** Each of the three contractions is written as a column-wise accumulation along the contiguous first index, with $h^{(1)}$ stored transposed so that the innermost loop reads contiguous memory. An attempt to improve instruction-level parallelism with a four-column blocking was slower and was reverted after an A/B measurement (Section 7, item S12). OpenMP `collapse(2)` parallelizes the first two contractions and a `do i3` loop the third.

**Device path (cuBLAS).** Each contraction is a GEMM. With the column-major conventions of BLAS [18, 19], the first contraction is a single GEMM `h1ᵀ·X` with $X$ viewed as an $n_1\times(n_2n_3)$ matrix; the second is a batched GEMM over the $n_3$ planes, `tmp1(:,:,i3)·h2ᵀ` with stride $n_1n_2$ for the matrices and 0 for the shared factor; the third is `tmp2·h3ᵀ` with `tmp2` viewed as $(n_1n_2)\times n_3$ and accumulated into the output with $\beta=1$ (or $\beta=0$ for the first term, which also removes a separate zeroing pass). The coefficient $c_\alpha$ is folded into $\alpha$. Factor matrices are packed once per call into three $(n,n,M)$ arrays and uploaded with the input; two work arrays are reused across calls.

**Device path (OpenACC fallback).** Without cuBLAS the same three contractions run as hand-written `parallel loop collapse(3)` kernels with one output element per thread, four accumulators for partial unrolling and an inner `loop seq` dot product, with `gang vector vector_length(128)` written explicitly. Section 6.3 and 6.4 show why this form is bounded well below the GEMM path.

### 3.5 A minimal cuBLAS binding layer

`mod_gpu_blas` declares `cublasDgemm` and `cublasDgemmStridedBatched` through `iso_c_binding` interfaces rather than `use`-ing NVHPC's `cublas` module files: the dependency scanner of fpm does not understand `#if` guards, and the module's handle and array dummy types could not be matched from Fortran. The binding layer is small but every one of its conventions had to be established empirically (Section 7, item S5): `cublasOperation_t` is the C enum 0/1 for N/T; `alpha` and `beta` are passed by reference; batch strides are 64-bit integers. The handle is created lazily in a named critical section and bound to the OpenACC synchronous queue's CUDA stream (`acc_get_cuda_stream`), so GEMMs keep program order with data regions and kernels without further synchronization. The wrappers take assumed-size arrays (`a(*)`), verify with `acc_is_present` that each array is in a data region, obtain device pointers inside `host_data use_device`, and return one of seven status codes. They never move data: the caller owns the data region.

## 4 Verification

| Build configuration | Suites | Assertions passed | Failed | Banner | Log |
|---|---:|---:|---:|---|---|
| gfortran, serial (20-core workstation) | 63 | 623 | 0 | yes | `local_gfortran_serial.log` |
| gfortran, OpenMP, 2 threads per suite (20-core workstation) | 63 | 623 | 0 | yes | `local_gfortran_openmp2.log` |
| nvfortran 25.5, OpenMP (12 threads per suite) | 63 | 623 | 0 | yes | `GM_reg_nvcpu.log` |
| nvfortran 25.5, OpenACC + cuFFT + cuBLAS (device paths active) | 63 | 623 | 0 | yes | `GM_reg_gpu_cublas.log` |
| nvfortran 25.5, OpenACC + cuFFT, no cuBLAS (device paths active) | 63 | 623 | 0 | yes | `GM_reg_gpu_fallback.log` |

Table 1. Regression results. "Assertions" counts `[PASS]` lines printed by the test programs; a non-zero `[FAIL]` count or a missing success banner fails the run. The gfortran runs were on a 20-core workstation, the nvfortran runs on the 192-core server described in Section 5. Raw logs are in `benchmarks/results/server_regression_2026-12-26/` of the code repository.

The three GPU-related suites check the following.

- **`test_fft2d` (13 assertions).** On a CPU build: the fallback shell reports `ERR_NOT_BUILT` and leaves the data untouched. On every build: `fft_2d` agrees with a row/column `fft_1d` reference on six shapes including the rectangular 16×32, 48×80, 100×64 and 5×7 ones (relative error at most $7\times10^{-16}$), Parseval's identity for the unnormalized forward transform (max relative deviation $\le 4\times10^{-15}$), forward-plus-inverse round trip ($\le 2\times10^{-14}$), an analytic single spectral peak at the expected wave numbers, and a non-contiguous actual argument. Above that, `fft_1d` at $n = 8192$ (the dispatch threshold) must turn a single complex tone into a single spectral peak of height $n$ and satisfy Parseval's identity — a test that does not use `fft_1d` as its own reference, so a transform applied twice would fail it — and, on GPU builds, the cuFFT transform counter must increase by exactly one (the device path was taken) while a direct cuFFT call must return `GPUFFT_OK`.
- **`test_sop_hamiltonian` (7 assertions).** The matrix-free action agrees with the explicitly formed Kronecker product ($\le 1\times10^{-15}$); linearity; the forced-device and forced-host paths agree (on the GPU builds: $4\times10^{-16}$, "GPU path active = T"); forced-host and forced-device each agree with a naive sequential reference, including a non-cubic 16×16×8 grid and a term with zero coefficient.
- **`test_quantum_hardware` (7 assertions).** The dilation post-selection identity, convergence in the time step, circuit versus classical resources, agreement of the device-resident and host propagation (relative difference $1.5\times10^{-13}$ on the GPU + cuBLAS build) on the survival probability, the minimum per-step post-selection probability, the final autocorrelation and the whole autocorrelation series, proof that the device path executed (the cuFFT counter increases by exactly twice the number of steps), and a forced-device run on a small grid of 256 points that must return status 0 and agree with the host.

An earlier GPU regression — before the status fix of item S13, with 619 assertions — also passed while another job was using the GPU (about 90% utilization in the agent's `nvidia-smi` checks during the run, recorded as an agent observation in `agent_observations.json` next to the regression logs); the final one of Table 1 ran with the GPU idle. A regression says that the device paths are correct, under contention or not; it says nothing about speed, and, as S13 shows, passing it does not mean that every path is exercised at every size. The oversubscription pathology that first prevented the nvfortran/OpenMP row from completing is item S10 of Section 7.

## 5 Measurement methodology

**Hardware and software.** One NVIDIA A100-SXM4-40GB (108 SMs, FP64 peak 9.7 TF/s, HBM2e bandwidth 1.56 TB/s) in a node with two AMD EPYC 9654 processors (192 cores in total, one thread per core, two NUMA nodes) and 755 GB of memory, driven by nvfortran 25.5 from the NVIDIA HPC SDK [20]; gfortran builds of the same source provide the CPU reference. The exact driver, compiler and processor strings are stored in the metrics file (`provenance`).

**Workloads.** (i) *SOP*: `sop_apply_3d` on $n\times n\times n$ grids with $n = 6\ldots128$, eight terms of which seven have non-zero coefficient, dense random factor matrices — the least cache-friendly case — and the flop count $2\cdot 7\cdot 3n\cdot n^3$. One call uploads the packed factors and the input, performs 21 GEMMs (or launches 21 kernels) and copies the result back. (ii) *GEMM kernels*: the three contractions of a single term, data resident on the device, minimum of six repetitions, each followed by a wait, with the result compared to a naive host reference. (iii) *FFT*: `fft_1d` for $2^{10}\ldots2^{22}$ points and `fft_2d` for orders $32\ldots4096$; the timed unit is a forward-plus-inverse pair divided by two. (iv) *Circuit propagator*: 400 split-operator steps over 60 a.u. on $2^{6}\ldots2^{16}$ points for a Gaussian wave packet in a harmonic well with a localized absorber.

**Protocol.** (a) *Result observers.* Every timed loop is followed by a use of its result — a norm, a checksum, a round-trip error, or an explicit comparison with the host path — so that the compiler cannot eliminate the work (item S7). (b) *Canary.* `bench_sop`, `bench_fft_scale`, `bench_qhw` and `bench_gpu` stream 12.8 GiB through the device before each timed section and report the time; a canary far slower than the uncontended value flags interference. The two micro-benchmarks, `bench_cublas_kernels` and `bench_acc_access`, have no canary; they take the minimum of six and the mean of twenty repetitions and rely on their result observers. (c) *Recorded state.* The session script writes, before each GPU benchmark, the GPU utilization, the number of other compute processes and the one-minute load average into `<benchmark>.state` files, and a session-level `window.state` records whether the script found a quiet window (GPU utilization ≤ 10%, no other compute process, one-minute load below a configurable limit) before starting or gave up waiting. (d) *Repetitions.* `bench_sop` and `bench_qhw` choose the number of repetitions from a warm-up call to target at least 0.5 s (host) or 0.3 s (device) per point; `bench_fft_scale` uses a fixed count that decreases with size.

**Machine-readable output.** `benchmarks/run_server_benchmarks.sh` builds four trees (GPU + cuBLAS, GPU without cuBLAS, nvfortran OpenMP, gfortran OpenMP), runs the benchmarks and stores all raw logs; `benchmarks/build_metrics.py` parses the logs — without any measurement logic — into `benchmarks/metrics.json` and a flat `benchmarks/results.csv`, copies the raw logs next to them and records their SHA-256. A JSON Schema describes the file. The present manuscript is rendered from `metrics.json` by `paper/render.py`: every number in the text and tables is a placeholder resolved against the file, and the renderer refuses to finish if a placeholder cannot be resolved.

**Sessions.** Three measurement sets exist. (A) *Interactive session, 2026-12-25*: GPU utilization 0% and no other compute process before each timed block, checked with `nvidia-smi`; the node load was not recorded. The console output was not written to disk; the agent transcribed the values into `benchmarks/results/session_2026-12-25_interactive/notes.json`, where they are flagged as secondary evidence. (B) *Logged session, 2026-12-26* (`gm_bench_20261226b`), produced by the scripts above: no other compute process was resident on the GPU during any GPU benchmark, but the node's cores were about 97% busy with other users' jobs (one-minute load 186 on 192 cores when the session started). The script's single `nvidia-smi` reading before `fft_gpu` and `sop_gpu_fallback` was 13% and 15% — above its 10% threshold, taken just after the preceding GPU process had exited — so their `.state` files carry the script's `CONTENDED` label; the canary inside them (21.7–23.0 ms) is the same as in every other GPU benchmark of the session (21.6–23.0 ms), and the metrics file lists them under `gpu_flagged_by_utilization_only`, with `gpu_contended_benchmarks` empty. (C) *First logged attempt* (`session_2026-12-26_first_attempt`), run while another job held the GPU and stopped after its GPU part; its numbers are not used, but its logs are the evidence for items S13 and S14. All tables come from session B; Table 2b compares B with A. The comparison is instructive. Between A and B the device time of `sop_apply_3d` at 128³ rises by a factor 1.78, from 3.11 to 5.52 ms, and the serial host time by a factor 1.70, from 2872 to 4877 ms, whereas the GEMM kernels with data resident on the device are *faster* in B (Table 3; A: 62, 74 and 68 µs at n = 128). A busy host therefore slows the host side of a "device" call — factor packing, pageable transfers, launches — about as much as it slows the host path, and the device-to-host ratios move only from 923 to 883. Absolute times in session B are conservative for both sides.

## 6 Results

### 6.1 SOP operator application

| n | points N | GFLOP per call | device, cuBLAS (ms) | device, cuBLAS (GF/s) | device, OpenACC kernels (ms) | host, nvfortran serial (ms) | host, gfortran, 32 threads (ms) | host, gfortran, 1 thread (ms) | speed-up vs 32 threads | speed-up vs serial |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 216 | 0.000 | 0.2101 | 0 | 0.242 | 0.0151 | 0.50 | 0.10 | 2.4 | 0.1 |
| 8 | 512 | 0.000 | 0.2026 | 1 | 0.248 | 0.0455 | 0.40 | 0.30 | 2.0 | 0.2 |
| 10 | 1,000 | 0.000 | 0.2030 | 2 | 0.257 | 0.1075 | 0.40 | 0.85 | 2.0 | 0.5 |
| 12 | 1,728 | 0.001 | 0.2260 | 4 | 0.262 | 0.2116 | 0.60 | 1.75 | 2.7 | 0.9 |
| 16 | 4,096 | 0.003 | 0.2180 | 13 | 0.269 | 0.6382 | 0.85 | 5.35 | 3.9 | 2.9 |
| 24 | 13,824 | 0.014 | 0.2649 | 53 | 0.308 | 3.1525 | 2.50 | 28.06 | 9.4 | 11.9 |
| 32 | 32,768 | 0.044 | 0.2844 | 155 | 0.429 | 10.3258 | 6.40 | 87.80 | 22.5 | 36.3 |
| 40 | 64,000 | 0.108 | 0.3853 | 279 | 0.573 | 24.8880 | 14.55 | 211.50 | 37.8 | 64.6 |
| 48 | 110,592 | 0.223 | 0.4997 | 446 | 0.921 | 56.8595 | 29.00 | 435.00 | 58.0 | 113.8 |
| 64 | 262,144 | 0.705 | 0.8617 | 818 | 1.937 | 170.7265 | 76.00 | 1440.00 | 88.2 | 198.1 |
| 80 | 512,000 | 1.720 | 1.3091 | 1314 | 4.002 | 421.5120 | 166.50 | 3263.00 | 127.2 | 322.0 |
| 96 | 884,736 | 3.567 | 2.1740 | 1641 | 8.376 | 822.4470 | 299.00 | 6717.00 | 137.5 | 378.3 |
| 128 | 2,097,152 | 11.274 | 5.5245 | 2041 | 26.891 | 4877.2850 | 1085.00 | 21139.00 | 196.4 | 882.8 |

Table 2. `sop_apply_3d` on $n\times n\times n$ grids, logged session B (`gm_bench_20261226b`; GPU idle, node load 186). Device times include packing and uploading the factor matrices and the input and copying the result back (the API is stateless). GF/s uses $2\cdot 7\cdot 3n\cdot n^3$ flops.

![Figure 1. Time per `sop_apply_3d` call (log–log).](figures/sop_time.png)

![Figure 2. Speed-up of the cuBLAS device path over the host paths (log scale).](figures/sop_speedup.png)

Three regimes are visible.

*Fixed cost.* Below about $16^3$ points the device time is a flat line between 0.21 and 0.22 ms: 21 GEMM launches and five transfers dominate. The serial nvfortran host path is faster up to $12^3$ (0.212 against 0.226 ms) and loses by a factor 2.9 at $16^3$. The 32-thread gfortran host path costs at least 0.5 ms even at the smallest grid, so against it the device wins from the start. `SOP_GPU_MIN_N = 2048` lies between $12^3 = 1728$ and $16^3 = 4096$, i.e. at the cross-over against the serial host path.

*Limited by transfers and host-side work.* Above $32^3$ the device time grows with the data volume. At $128^3$ a call takes 5.52 ms for 11.27 GFLOP, i.e. 2.0 TF/s — 21% of the FP64 peak, *transfers included*. The arithmetic itself is a minor part of this: the 21 GEMMs of the call take 1.25 ms in isolation (Table 3, seven terms of three kernels), so the remaining 4.3 ms is factor packing on the host, five transfers — the input and the output of 16.78 MB each and three packed factor arrays of 1.05 MB each — and launch latency under a loaded node. An Nsight Systems trace taken in session A, where the whole call took 3.11 ms, showed the host-to-device transfer at 0.72 ms and the return transfer at 0.78 ms — about half of that call — with kernels of 53.6, 64.0 and 57.6 µs per term; the two large transfers ran at 21–23 GB/s, close to what the host link delivers for pageable memory. For the stateless API of principle P1, then, the remaining headroom is modest; inside a propagation loop a device-resident variant that kept the wave function on the GPU would remove most of the non-GEMM time.

*Against the host.* The single-column host path needs 4877 ms at $128^3$ under nvfortran and 21139 ms with one gfortran thread; 32 gfortran threads bring this to 1085 ms (a factor 19.5 on 32 threads). The cuBLAS path is 196 times faster than the 32-thread host and 883 times faster than the serial host path at $128^3$; since the device time grows as $n^4$ with a much smaller constant, the ratio increases with size (23 at $32^3$, 88 at $64^3$).

*Hand-written kernels against GEMMs.* On the same operation the hand-written OpenACC kernels take 26.9 ms at $128^3$, 4.9 times the GEMM path, and the gap widens with size (1.2 at $16^3$): they are limited by the per-thread operand fetch analysed in Section 6.3, not by floating-point work. Their first correct version, mapped to gangs only, took 139.7 ms at $128^3$ in session A (item S8).

The device and forced-host paths of the same build agree to a relative difference of at most 1.2e-15 over all sizes (the `rel_diff_device_vs_host` field of the metrics file).

### 6.2 The three GEMM kernels

| n | K1 time (us) | K1 (TF/s) | K2 time (us) | K2 (TF/s) | K3 time (us) | K3 (TF/s) |
|---:|---:|---:|---:|---:|---:|---:|
| 32 | 13 | 0.16 | 20 | 0.10 | 13 | 0.16 |
| 48 | 15 | 0.71 | 22 | 0.48 | 15 | 0.71 |
| 64 | 21 | 1.60 | 24 | 1.40 | 17 | 1.97 |
| 96 | 36 | 4.72 | 39 | 4.36 | 32 | 5.31 |
| 128 | 58 | 9.26 | 62 | 8.66 | 59 | 9.10 |

Table 3. Device time (minimum of six repetitions, data resident) and throughput of the three contractions of one SOP term.

![Figure 3. The three GEMM kernels of one SOP term: time and throughput against $n$.](figures/cublas_kernels.png)

At $n = 128$ the three GEMMs run at 9.26, 8.66 and 9.10 TF/s — between 89 and 95% of the A100's 9.7 TF/s FP64 peak, launch overhead included. Session A gave 8.66, 7.26 and 7.90 TF/s for the same three kernels. Throughput falls steeply with $n$ because a GEMM on an $n^3$ grid has only $2n^4$ flops: at $n = 32$ each takes 13–20 µs, which is launch latency, and achieves only 0.10–0.16 TF/s. The batched second contraction, whose $n$ batches are $n\times n$ problems, is the slowest of the three at $n \ge 64$. All three agree with a naive host reference to a relative error of at most 1.2e-15.

### 6.3 Why one-output-per-thread kernels are slow: an access-pattern experiment

| Variant | Operand indices | Time per call (us) |
|---|---|---:|
| v1 | `a(k,i1)*x(k,i2,i3) (sop dim-1 contraction)` | 138.7 |
| v2 | `a(k,i2)*x(k,i2,i3) (both operands broadcast)` | 28.5 |
| v3 | `a(k,i1)*x(k,i1,i3) (both operands per-lane)` | 236.6 |
| v4 | `a(k,i1) only` | 124.4 |
| v5 | `x(k,i2,i3) only (broadcast)` | 18.5 |
| v6 | `v1 with gang collapse(2) + separate vector dim` | 132.2 |

Table 4. Six OpenACC kernels on a $64^3$ grid with one output element per thread and a serial dot product along $k$; the variants differ only in the two operand indices.

![Figure 4. Access-pattern micro-benchmark at $64^3$.](figures/acc_access.png)

The hand-written SOP kernel computes, for each output point, a dot product of length $n$ and has no data reuse within a thread. Table 4 isolates the cost of operand fetch by changing only the indices of the two operands. When both operands are broadcast across the lanes of a warp (v2) the kernel takes 28 µs and the single broadcast operand alone (v5) 18 µs; as soon as each multiply–add needs a new 8-byte operand per lane — 256 bytes per warp per instruction — the time rises to 139 µs (v1, the dimension-1 contraction of the SOP operator), 124 µs for that operand alone (v4) and 237 µs when both operands are per-lane (v3), a factor 7–13. Changing the loop mapping (v6) does not help. Such kernels are bound by L1 bandwidth; instruction-level parallelism through unrolling is irrelevant, and the right formulation is the GEMM of Section 3.4, which reuses each operand $n$ times through the cache. This experiment is what motivated replacing the hand-written kernels by cuBLAS rather than tuning them.

### 6.4 Two idle-GPU sessions compared

| n | device, cuBLAS (ms), logged session | device, cuBLAS (ms), interactive session | ratio logged / interactive | host, nvfortran serial (ms), logged | host, nvfortran serial (ms), interactive | ratio logged / interactive |
|---:|---:|---:|---:|---:|---:|---:|
| 6 | 0.210 | 0.193 | 1.09 | 0.02 | 0.01 | 1.18 |
| 8 | 0.203 | 0.164 | 1.23 | 0.05 | 0.04 | 1.20 |
| 10 | 0.203 | 0.167 | 1.21 | 0.11 | 0.09 | 1.18 |
| 12 | 0.226 | 0.188 | 1.20 | 0.21 | 0.18 | 1.18 |
| 16 | 0.218 | 0.167 | 1.31 | 0.64 | 0.53 | 1.20 |
| 24 | 0.265 | 0.231 | 1.15 | 3.15 | 2.72 | 1.16 |
| 32 | 0.284 | 0.242 | 1.17 | 10.33 | 9.00 | 1.15 |
| 40 | 0.385 | 0.335 | 1.15 | 24.89 | 21.69 | 1.15 |
| 48 | 0.500 | 0.415 | 1.20 | 56.86 | 44.26 | 1.28 |
| 64 | 0.862 | 0.615 | 1.40 | 170.73 | 139.07 | 1.23 |
| 80 | 1.309 | 0.971 | 1.35 | 421.51 | 340.20 | 1.24 |
| 96 | 2.174 | 1.585 | 1.37 | 822.45 | 698.60 | 1.18 |
| 128 | 5.524 | 3.111 | 1.78 | 4877.28 | 2872.50 | 1.70 |

Table 2b. Device and serial-host times of `sop_apply_3d` in the logged session (B) and in the transcribed interactive session (A); the latter ran on an otherwise unloaded node as far as is known, the former with the node's cores 97% busy.

### 6.5 FFT

| n | GPU build, cuFFT (ms) | host, gfortran 32 threads (ms) | host, gfortran 1 thread (ms) | round-trip rel. error (GPU) | ratio 32 threads / cuFFT |
|---:|---:|---:|---:|---:|---:|
| 1,024 | 0.0106 † | 0.040 | 0.037 | 7.9e-14 | 3.8 |
| 4,096 | 0.0912 † | 0.205 | 0.177 | 1.5e-13 | 2.2 |
| 8,192 | 0.0908 | 0.463 | 0.432 | 3.5e-14 | 5.1 |
| 16,384 | 0.1536 | 1.050 | 1.038 | 3.9e-14 | 6.8 |
| 32,768 | 0.1924 | 2.485 | 2.428 | 4.0e-14 | 12.9 |
| 65,536 | 0.3576 | 6.045 | 5.697 | 4.6e-14 | 16.9 |
| 262,144 | 1.0787 | 35.742 | 34.508 | 1.6e-14 | 33.1 |
| 1,048,576 | 4.0946 | 251.156 | 238.844 | 4.1e-15 | 61.3 |
| 4,194,304 | 14.6230 | 1235.375 | 1115.250 | 1.2e-15 | 84.5 |

Table 5. `fft_1d`, time per transform (a forward-plus-inverse pair divided by two). The GPU-build column is the cuFFT path for n ≥ 8192 and the CPU path (†) below the threshold.

| m (m x m) | GPU build, cuFFT (ms) | host, gfortran 32 threads (ms) | host, gfortran 1 thread (ms) | round-trip rel. error (GPU) | ratio 32 threads / cuFFT |
|---:|---:|---:|---:|---:|---:|
| 32 | 0.0428 | 0.090 | 0.065 | 7.8e-15 | 2.1 |
| 64 | 0.0570 | 0.185 | 0.250 | 1.3e-14 | 3.2 |
| 128 | 0.1140 | 0.305 | 1.075 | 1.3e-14 | 2.7 |
| 256 | 0.3588 | 0.755 | 4.790 | 1.4e-14 | 2.1 |
| 512 | 1.0714 | 2.945 | 22.773 | 1.3e-14 | 2.7 |
| 1,024 | 4.1765 | 6.125 | 103.000 | 3.5e-15 | 1.5 |
| 2,048 | 14.5282 | 52.625 | 461.875 | 1.3e-15 | 3.6 |
| 4,096 | 59.2365 | 132.833 | 2240.333 | 2.0e-15 | 2.2 |

Table 6. `fft_2d`, likewise; all orders shown are at or above the threshold of 1024 elements and take the cuFFT path.

![Figure 5. Time per FFT call in the GPU build and in the gfortran host builds (log–log).](figures/fft.png)

The FFT interface is stateless like `sop_apply_3d`, but an FFT performs far fewer flops per byte than a GEMM, so its device path is a transfer problem. Three features stand out.

*Fixed cost.* The smallest sizes on the device path cost 0.091 ms (n = 8192) and 0.043 ms (32×32): two transfers of a small array, a plan lookup and two launches. The thresholds `GPUFFT_MIN_N1D = 8192` and `GPUFFT_MIN_N2D = 1024` sit where this fixed cost still falls below the time a single host thread needs for the same transform (0.432 and 0.065 ms with gfortran), so the device path wins from the first size at which it is taken: 4.8 and 1.5 times against one host thread at those sizes.

*Growth with size.* Beyond the fixed-cost regime the time grows roughly with the data volume: 14.6 ms for $2^{22}$ points (64 MiB) and 59.2 ms for 4096² (256 MiB). Against a single host thread that is 76 and 38 times faster; against 32 gfortran threads, 84 and 2.2 times. The difference between the two rows is a host property: the library's 1-D transform gains nothing from OpenMP at these sizes, whereas its 2-D transform parallelizes well, so the device advantage over 32 threads stays between 2.1 and 3.6 for `fft_2d`. The round-trip error of the device path is at most 1.5e-13.

*Item S13 in numbers.* In session C the same `fft_1d` benchmark through the same library reported 1035.68 ms for $2^{22}$ points — the time of a serial CPU transform — because an undefined status made the dispatcher re-run the transform on the host. After the one-line fix the `bench_gpu` reading is 8.92 ms (38.24 ms for `fft_2d` at 4096²). No test had failed in between.

### 6.6 Device-resident circuit propagator

| N | device (ms/step) | host in GPU build (ms/step) | host, gfortran 32 threads (ms/step) | host, gfortran 1 thread (ms/step) | rel. diff device vs host | P_surv |
|---:|---:|---:|---:|---:|---:|---:|
| 64 | 0.0954 | 0.0033 | 0.1005 | 0.0067 | 8.1e-14 | 0.850351 |
| 128 | 0.0965 | 0.0080 | 0.0948 | 0.0145 | 8.4e-14 | 0.852368 |
| 256 | 0.0972 | 0.0150 | 0.0765 | 0.0325 | 1.3e-14 | 0.852565 |
| 512 | 0.0989 | 0.0315 | 0.1072 | 0.0617 | 1.3e-13 | 0.852083 |
| 1,024 | 0.1087 | 0.0633 | 0.1743 | 0.1372 | 4.9e-14 | 0.852083 |
| 2,048 | 0.1061 | 0.1270 | 0.3183 | 0.2831 | 1.5e-13 | 0.852083 |
| 4,096 | 0.1063 | 0.4442 | 0.6500 | 0.6175 | 4.8e-13 | 0.852083 |
| 8,192 | 0.1263 | 1.1959 | 1.5375 | 1.4275 | 6.6e-14 | 0.852083 |
| 16,384 | 0.1736 | 2.9719 | 4.8425 | 3.1025 | 7.2e-14 | 0.852083 |
| 65,536 | 0.1443 | 18.4315 | 17.0525 | 15.9425 | 1.3e-14 | 0.852083 |

Table 7. Complex-potential split-operator propagation, 400 steps: time per step and the device-versus-host difference.

![Figure 6. Time per propagation step (log–log).](figures/qhw.png)

The device-resident loop costs an almost constant 0.095–0.106 ms per step for $N \le 4096$: five kernel launches and two cuFFT calls at roughly 15 µs each, with no visible dependence on $N$ because the per-element work is negligible at these sizes. It is launch-bound, and it wins only when a host step costs more than this floor. The host path of the same build costs 0.0033 ms per step at N = 64 and grows roughly linearly with $N$ up to 2048 points, then faster; the cross-over lies between N = 1024 and 2048, and `QHW_GPU_MIN_N = 4096` sits a factor of two above it, where the device path is 4.2 times faster than the serial host. At N = 65536 a device step takes 0.144 ms against 18.4 ms on the serial host and 17.05 ms with 32 gfortran threads — 128 and 118 times (32 gfortran threads gain nothing over one thread for this loop: 15.94 ms per step). Device and host agree to within 4.8e-13 on the survival probability, the minimum per-step post-selection probability, the final autocorrelation and the whole autocorrelation series.

Residency is what makes this work, and the stateless FFT interface shows the counterfactual: a single `fft_1d` call of $N \le 8192$ through that interface costs about 0.09 ms (Table 5), as much as the entire device step that contains two such transforms and three further kernels.

### 6.7 Thresholds

| Public entry point | Threshold constant | Value | Measured cross-over against the single-thread host | Device speed-up at the threshold |
|---|---|---:|---|---:|
| `sop_apply_3d` | `SOP_GPU_MIN_N` | 2048 points | between 12³ = 1728 (device 0.226 against host 0.212 ms) and 16³ = 4096 | 2.9× at 16³ |
| `qhw_complex_potential_circuit` | `QHW_GPU_MIN_N` | 4096 points | between N = 1,024 and 2,048 (first size where the device is faster: 2,048) | 4.2× at N = 4,096 |
| `fft_1d` | `GPUFFT_MIN_N1D` | 8192 points | at the threshold itself: device 0.091 ms against 0.432 ms (gfortran, 1 thread) | 4.8× |
| `fft_2d` | `GPUFFT_MIN_N2D` | 1024 elements | at the smallest measured order, 32×32 = 1024 elements: device 0.043 ms against 0.065 ms (gfortran, 1 thread) | 1.5× |

Table 8. Dispatch thresholds against the measured cross-overs (logged session; host load as in Section 5).

The thresholds were chosen from session A, where the node was unloaded, so that the device path is taken only where it beats the serial host path by a clear margin; session B confirms them under a loaded host — at the first size above each threshold the device is faster than the single-thread host by the factor in the last column. They are conservative against multi-threaded hosts for `sop_apply_3d`, where the device is faster than 32 host threads from the smallest grid, and for `fft_2d`, where it wins already at 32×32; a threshold that depended on how many threads the caller's OpenMP runtime happens to use would be less predictable than one tied to the single-thread cross-over.

## 7 A catalogue of silent and misleading failures

Each item below was observed during this work. "Silent" means the program compiled, ran to completion and returned a status that gave no indication of anything wrong. The last column is the check that now detects the problem; most of them are cheaper than the debugging they replaced.

| # | Symptom | Root cause | Detecting check |
|---|---|---|---|
| S1 | A "GPU" build ran on the CPU; its timings were published as GPU timings | The compile guard tested `__NVCOMPILER__`/`__PGI__`; nvfortran 25.5 predefines only `__PGI`. The fallback shell (design P2) was active | Every benchmark and test prints the compile-time constants (`gpu_fft_available`, `gpu_acc_build`, device present) in its first line; the regression log must say "device path: OpenACC GPU" |
| S2 | `sop_apply_3d` returned an all-zero result with no error | An output-accumulation statement inside the OpenACC data region read the *host* copy of the device array, which is stale | Observer: output norm compared with the forced-host path (now `test_sop_hamiltonian`) |
| S3 | cuFFT transformed zeros | `copyin(a) copyout(a)` on the same array was compiled by nvfortran into two `present+create+copyout` operations with the copy-in flag lost | Round-trip and reference observers (`test_fft2d`); fixed with a single `copy(a)` |
| S4 | `fft_2d` correct for square matrices, wrong for rectangular ones (cuFFT path) | `cufftPlan2d(nx, ny)` takes the slowest-varying dimension first; a column-major $(n_1,n_2)$ array must be passed as `(n2, n1)` | Rectangular shapes in `test_fft2d` |
| S5 | "parameter number 1 had an illegal value", then "parameter number 8", then a segmentation fault | cuBLAS C ABI: `cublasOperation_t` is 0/1 not 111/112; `alpha`/`beta` are pointers, so declaring them by value shifted every later argument | Kernel benchmark compares every GEMM with a naive host reference (relative error ≤ 1.2e-15) |
| S6 | A GEMM ran, its result vanished | `host_data use_device` on an array not in a data region creates a temporary device copy that is discarded | `acc_is_present` check in the wrapper, returning `ERR_NOT_PRESENT` |
| S7 | Micro-benchmarks reported "0.000 ms" | The transformed array was never read afterwards; the compiler deleted the cuFFT call | Result observers in every timed loop; the earlier readings were retracted |
| S8 | Hand-written SOP kernels ran at about 1% of peak | `parallel loop collapse(3)` with an inner reduction loop was mapped to gangs only, with the inner loop as a 128-lane vector reduction | `-Minfo=accel` mapping report read as a matter of routine; roofline comparison against GEMM throughput |
| S9 | Unrolled kernels gave wrong results | A remainder loop without `seq` acquired an implicit vector reduction that corrupted private accumulators | Forced-device versus naive sequential reference (`test_sop_hamiltonian`); rewritten with in-loop bounds guards |
| S10 | A test that runs in 0.8 s serially had not finished after 22 minutes, consuming 84,000 CPU-seconds | OpenMP with 192 threads per test and 16 concurrent tests on a node already loaded to 375: barrier waits with preempted threads, $4\times10^{7}$ involuntary context switches | The test runner now defaults `OMP_NUM_THREADS` to cores ÷ concurrent suites (minimum 2) and prints it; the three server regressions then took 106 s in total (`GM_reg_status.txt`); the figures in this row are the agent's process observations, recorded in `agent_observations.json` next to the regression logs |
| S11 | `fft_2d` wrote outside its array for rectangular matrices; results looked correct for squares | Pre-existing CPU bug: the transpose-back loop bounds duplicated the transpose-forward ones | Rectangular shapes in `test_fft2d`, written to validate the cuFFT back-end |
| S12 | An "optimized" host kernel was slower (1280 ms instead of 725 ms at 128³); a dot-product form of the host kernels was 31 times slower (88,977 ms against 2,872 ms at 128³, both transcribed from the interactive session) | Four-column blocking thrashed the TLB on the strided intermediate; the dot-product order touched $X$ with a 1024-byte stride | A/B measurement with observers, both variants timed on the same input; reverted |
| S13 | The 1D FFT of $2^{22}$ points took 1035 ms in the GPU build, about what the CPU path needs, so the GPU looked useless; the circuit propagator "finished" in a fraction of a microsecond per step and disagreed with the host | The `stat` argument of the cuFFT wrappers is `intent(out)` and was assigned only on the error paths. The callers' `if (st /= GPUFFT_OK)` therefore read whatever was left in a register: `fft_1d` silently re-ran on the CPU, the propagator exited at its first step | Observers of the first end-to-end benchmark run (round-trip error; device-versus-host difference printed as $1.8\times10^{308}$); fixed by assigning the status on entry; callers pre-set a failure code; `scripts/audit_stat.py` audits all 130 status arguments; new tests assert execution (S13 was in code that had passed all 619 assertions of the regression) |
| S14 | The checksum printed by the access-pattern micro-benchmark was 0.0 for every variant | The observer summed the *host* copy of an array that exists only on the device; it had never observed anything | `update host` before the read; a zero checksum now prints a warning — an observer must itself be checked against a known non-zero value |

Two of these deserve emphasis. S13 was present in code that had passed the complete regression suite: the existing tests compared results, and on the tested sizes the undefined status happened to be zero. What exposed it was a benchmark observer on a size no test used. S14 is the complement: a timing whose observer silently observed nothing. Together they state the rule that the protocol of Section 5 is really about — *the observer must be shown to be alive on every run*, by a non-zero checksum, a round trip against a reference, or a counter.

Two further observations did not produce wrong numbers but cost time and are recorded for other agents. (i) `make lib` silently compiled zero modules and archived stale objects because the build script was invoked with a relative path after a `cd`; the script now resolves its own path first and fails if it finds no module sources. (ii) Two 16 MiB automatic arrays allocated on every call made nvfortran probe the stack on each call, about 1.1 ms at 128³ — the same order as all GEMMs together; the work arrays are now module-level and reused. A defect was also observed once under nvfortran 25.5 in which reallocating a module allocatable through an assumed-shape dummy argument left it with stale bounds; it was avoided by reallocating through the module variable and is noted here without a minimal reproducer.

The general pattern is that none of S1–S7 and S11 is caught by a compiler, by running the program, or by looking at its output once. They are caught by *differential* checks — device against forced host, library against naive reference, square against rectangular — and by making the build configuration print itself. For an autonomous agent these checks need to be in place *before* the code is written, because the agent's own confidence is not a signal: at the time of several of these failures the agent reported the result as a success.

## 8 Corrections to previously reported numbers

An earlier version of this project's benchmark note reported (i) a "100.6× speed-up" for `sop_apply_3d` on a 48³ grid (749.8 ms on the CPU against 7.65 ms on the GPU; the note's ratio does not follow from its own pair of times, which divide to 98.0) and (ii) a 1762 ms per-call cost of the library-level `fft_2d` chain that was attributed to an "interface-binding-layer" overhead of assumed-shape dummy arguments. Neither number should be used.

- The 7.65 ms figure belonged to an early hand-written kernel version and the 749.8 ms figure to a CPU run with one OpenMP thread per hardware thread. With the final code and a 32-thread baseline the comparison at 48³ is 29.0 ms against 0.50 ms (cuBLAS) and 0.92 ms (OpenACC kernels) — Table 2. The ratio is sensitive to the CPU baseline and to the GPU state, which is why the protocol of Section 5 records both.
- The 1762 ms reading was produced while the compile guard was wrong (S1), so the library chain never reached cuFFT; the hypothesis of a compiler defect in argument binding was tested by several controlled variants (contained versus module procedures, explicit-shape versus assumed-shape dummies) and is withdrawn. With the guard corrected the same library call takes 59.2 ms on the device (Table 6), and the single-thread host time of the same transform, 2240 ms, is the order of magnitude of the withdrawn reading.

## 9 Limitations

- **One GPU model, one host, one compiler.** All timings are for an A100-SXM4-40GB with nvfortran 25.5; the thresholds of P3 are calibrated on this pair and will differ elsewhere. The macro and ABI facts of Section 7 are those of nvfortran 25.5 and should be re-verified for other versions.
- **Shared node.** The logged session ran with the GPU idle but the node's cores 97% busy with other users' jobs. Its absolute times are therefore pessimistic — by a factor of about 1.8 for the device path and 1.7 for the serial host path at 128³ compared with the interactive session — and the 32-thread host timings, which suffered most from the load, make the speed-ups quoted against them upper bounds. No measurement in this paper was taken on a node that was idle in both respects with its raw log retained; obtaining one requires dedicated access, which the shared node did not offer during this work.
- **Stateless SOP API.** `sop_apply_3d` takes and returns host arrays, so each call pays two large transfers plus host-side packing; at 128³ the GEMMs are only about a quarter of the call in the logged session and about half in the unloaded one (Section 6.1). A device-resident variant would raise the throughput inside a propagation loop several-fold and is not implemented.
- **The OpenACC fallback kernels** are correct on any OpenACC GPU but are bound by L1 bandwidth (Section 6.3); they are a portability fallback, not a performance path.
- **Thread safety.** The device workspaces of `sop_apply_3d` are module-level; concurrent calls from several host threads must be serialized by the caller.
- **Transcribed session.** The interactive session (A) was transcribed by the agent from console output whose raw log was not kept; it is labelled as secondary evidence in the metrics file and used only for comparison (Table 2b) and for the Nsight trace.
- **No formal verification.** Correctness rests on differential tests against host references; floating-point differences between paths are at the $10^{-13}$ level, as reported by the tests, not at zero.

## 10 Data and code availability

- Code: `https://github.com/l1Ha/QuantumGeneralModule` (this manuscript's sources, `paper/render.py` and the figure scripts are in `paper/`; benchmarks in `benchmarks/`). The code is released under the MIT licence and the benchmark data named below under CC-BY-4.0 (`LICENSE` and `LICENSE-DATA.md` in the repository).
- Machine-readable metrics: `https://raw.githubusercontent.com/l1Ha/QuantumGeneralModule/main/benchmarks/metrics.json`; flat table `https://raw.githubusercontent.com/l1Ha/QuantumGeneralModule/main/benchmarks/results.csv`; JSON Schema `https://raw.githubusercontent.com/l1Ha/QuantumGeneralModule/main/benchmarks/metrics.schema.json`.
- Raw benchmark and regression logs: `benchmarks/results/` in the same repository, with SHA-256 fingerprints listed in the metrics file.

## AI disclosure

The GPU back-ends, benchmarks, regression changes, figures and the first draft of this manuscript were produced by an AI agent (ZCode agent harness, model GLM-5.4) under the direction of the corresponding author, who set the objectives ("iterate until nothing is left to improve; run all computation on the server and attend to hardware-utilization efficiency"), provided the compute environment, and is responsible for the content. The corresponding author had not reviewed the manuscript line by line at the time of submission; review takes place through the journal's open pull-request process. All quantitative statements are rendered from `metrics.json` and traceable to raw logs or, where labelled, to the transcribed interactive session or to the agent's record of its own observations (`agent_observations.json`). No citation in this paper was generated from memory: every journal reference was checked field by field (authors, volume, issue, pages, year) against its Crossref DOI record, and the software and standard references point to the official specifications.

## References

1. *ISO/IEC 1539-1:2010: Information technology — Programming languages — Fortran — Part 1: Base language* (2010). https://www.iso.org/standard/50559.html
2. J. W. Cooley and J. W. Tukey, An Algorithm for the Machine Calculation of Complex Fourier Series, *Mathematics of Computation* **19**(90), 297–301 (1965). doi:10.1090/S0025-5718-1965-0178586-1
3. M. Frigo and S. G. Johnson, The Design and Implementation of FFTW3, *Proceedings of the IEEE* **93**(2), 216–231 (2005). doi:10.1109/JPROC.2004.840301
4. E. Anderson, Z. Bai, C. Bischof, L. S. Blackford, J. Demmel, J. Dongarra, J. Du Croz, A. Greenbaum, S. Hammarling, A. McKenney, and D. Sorensen, *LAPACK Users' Guide*, 3rd ed. (SIAM, Philadelphia, 1999). doi:10.1137/1.9780898719604
5. M. D. Feit, J. A. Fleck, and A. Steiger, Solution of the Schrödinger Equation by a Spectral Method, *Journal of Computational Physics* **47**(3), 412–433 (1982). doi:10.1016/0021-9991(82)90091-2
6. R. Kosloff and D. Kosloff, A Fourier Method Solution for the Time Dependent Schrödinger Equation as a Tool in Molecular Dynamics, *Journal of Computational Physics* **52**(1), 35–53 (1983). doi:10.1016/0021-9991(83)90015-3
7. J. C. Light and T. Carrington, Discrete-Variable Representations and their Utilization, in *Advances in Chemical Physics*, Vol. **114**, 263–310 (2000). doi:10.1002/9780470141731.ch4
8. B. R. Johnson, The Multichannel Log-Derivative Method for Scattering Calculations, *Journal of Computational Physics* **13**(3), 445–449 (1973). doi:10.1016/0021-9991(73)90049-1
9. J. C. Tully, Molecular Dynamics with Electronic Transitions, *The Journal of Chemical Physics* **93**(2), 1061–1071 (1990). doi:10.1063/1.459170
10. R. Orús, A Practical Introduction to Tensor Networks: Matrix Product States and Projected Entangled Pair States, *Annals of Physics* **349**, 117–158 (2014). doi:10.1016/j.aop.2014.06.013
11. M. H. Beck, A. Jäckle, G. A. Worth, and H. D. Meyer, The Multiconfiguration Time-Dependent Hartree (MCTDH) Method: A Highly Efficient Algorithm for Propagating Wavepackets, *Physics Reports* **324**(1), 1–105 (2000). doi:10.1016/S0370-1573(99)00047-2
12. *The OpenACC Application Programming Interface, Version 3.3* (2022). https://openacc.org/specification
13. NVIDIA Corporation, *cuFFT: CUDA Fast Fourier Transform*. https://docs.nvidia.com/cuda/cufft/
14. NVIDIA Corporation, *cuBLAS: Basic Linear Algebra Subroutines for CUDA*. https://docs.nvidia.com/cuda/cublas/
15. *GNU Compiler Collection: GNU Fortran*. https://gcc.gnu.org/fortran/
16. Z. Zhuang, C. Yang, Y. Wang, D. H. Zhang, and B. Zhao, Quantum Mechanical Studies of Photodissociation Dynamics on Quantum Computers, *The Journal of Physical Chemistry Letters* **17**(33), 9513–9522 (2026). doi:10.1021/acs.jpclett.6c01867
17. M. A. Nielsen and I. L. Chuang, *Quantum Computation and Quantum Information*, 10th anniversary ed. (Cambridge University Press, Cambridge, 2010).
18. C. L. Lawson, R. J. Hanson, D. R. Kincaid, and F. T. Krogh, Basic Linear Algebra Subprograms for Fortran Usage, *ACM Transactions on Mathematical Software* **5**(3), 308–323 (1979). doi:10.1145/355841.355847
19. J. J. Dongarra, J. Du Croz, S. Hammarling, and I. S. Duff, A Set of Level 3 Basic Linear Algebra Subprograms, *ACM Transactions on Mathematical Software* **16**(1), 1–17 (1990). doi:10.1145/77626.79170
20. NVIDIA Corporation, *NVIDIA HPC SDK Documentation*. https://docs.nvidia.com/hpc-sdk/

