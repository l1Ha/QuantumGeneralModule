# GeneralModule: verified GPU back-ends (cuFFT, cuBLAS, OpenACC) for a zero-dependency Fortran 2008 quantum-dynamics library, and a catalogue of the silent failures they exposed

**LI Hao**<sup>1,\*</sup>, **ZCode Research Agent**<sup>2</sup>

<sup>1</sup> Southern University of Science and Technology, Shenzhen, China
<sup>2</sup> ZCode agent harness (model: GLM-5.4)
<sup>\*</sup> Corresponding author: lih_ao@outlook.com

**Keywords:** GPU offload; OpenACC; cuFFT; cuBLAS; Fortran 2008; quantum dynamics; split-operator; sum-of-products Hamiltonian; silent failure; benchmark provenance

## Abstract

GeneralModule is a Fortran 2008 library for quantum-dynamics simulation with no external dependencies. We describe how three GPU back-ends — cuFFT for one- and two-dimensional FFTs, cuBLAS for applying sum-of-products (SOP) Hamiltonians, and hand-written OpenACC kernels for a device-resident split-operator propagator — were added behind the existing APIs without changing the default gfortran build, and how every device path is compared against a forced host path inside the ordinary regression suite. Dispatch is explicit (a compile-time constant, a runtime device probe and a size threshold, with an override argument used by the tests), and in non-GPU builds the back-end modules compile to fallback shells that return an error status instead of silently doing nothing. All {{M:regression.gpu_cublas.pass_assertion_lines}} assertions pass in five build configurations, from serial gfortran to two GPU builds; an earlier GPU regression also passed while another job held the GPU at 90% utilization. Benchmarks were taken on a shared A100 node under a protocol that records the state of the GPU and the node with every timing, and are published as a machine-readable metrics file with raw logs and SHA-256 fingerprints. For a 128³ grid the cuBLAS path applies an eight-term SOP operator in {{M:sop@128.device_cublas_ms:.2f}} ms ({{M:sop@128.device_cublas_gflops:.0f}} GF/s including host–device transfers), {{M:sop@128.speedup_cublas_vs_gfortran_openmp32:.0f}} times faster than 32 OpenMP threads on the 192-core EPYC host; the individual GEMM kernels reach {{M:cublas@128.k2_tflops:.1f}}–{{M:cublas@128.k1_tflops:.1f}} TF/s, {{M:xk_min_pct:.0f}}–{{M:xk_max_pct:.0f}}% of the device's FP64 peak. The main scientific lesson is a catalogue of fourteen silent or misleading failures met on the way — a wrong predefined macro, host statements inside data regions, a data clause that drops its copy-in, argument-order conventions, a mis-mapped OpenACC loop, dead-code-eliminated benchmarks, an out-of-bounds write and an undefined status argument in pre-existing or freshly written code, and an OpenMP oversubscription pathology in which a test that needs 0.8 s serially did not finish in 22 minutes — each with the check that detects it. Two of them were found by the observers of the first end-to-end benchmark run of code that had already passed the full regression suite. Two earlier performance claims of this project are retracted as artefacts of these failures.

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

GeneralModule consists of 64 Fortran modules plus an umbrella module (`use general_module`), about 24,400 lines of Fortran source, 36 example programs and a Python package. It builds with Make, CMake or fpm under gfortran and NVIDIA's nvfortran, optionally with OpenMP. It is written in standard Fortran 2008 [@fortran2008]. Numerical kernels that predate this work — an in-house Cooley–Tukey FFT [@cooley1965fft] rather than a library such as FFTW [@frigo2005fftw], dense eigensolvers of the EISPACK/LAPACK lineage [@anderson1999lapack], propagators of the split-operator family [@feit1982spectral; @kosloff1983fourier], DVR grids [@light2000dvr], log-derivative scattering [@johnson1973logderivative], surface hopping [@tully1990fssh], tensor-train methods [@orus2014tensor] and SOP operators in the spirit of MCTDH [@beck2000mctdh] — have no external dependencies. That constraint is what rules out vendor module files or CUDA source and shapes the design of Section 3.

Five build configurations are used throughout the paper (Table 1): serial gfortran; gfortran with OpenMP; nvfortran with OpenMP (CPU only); and two GPU builds, both `nvfortran -acc=gpu -Mpreprocess -cudalib=cufft`, one additionally linking cuBLAS (`-cudalib=cublas -DGM_HAVE_CUBLAS`). The two GPU builds exist because cuBLAS should be optional: without it the SOP operator falls back to hand-written OpenACC kernels, and the difference between the two is itself a measurement (Section 6).

## 3 Design of the GPU back-ends

### 3.1 Principles

The tools are the OpenACC directive language [@openacc33] and the CUDA libraries cuFFT [@nvidiacufft] and cuBLAS [@nvidiacublas], accessed from Fortran through nvfortran; the CPU reference is gfortran [@gccfortran]. Five principles govern the integration.

**P1 — unchanged APIs.** The public entry points `fft_1d(data, isign)`, `fft_2d(mat, isign)`, `sop_apply_3d(sop, x, y[, use_gpu])` and `qhw_complex_potential_circuit(...[, use_gpu])` keep their signatures and numerical conventions; the device is an implementation choice behind them.

**P2 — fallback shells that cannot be silent.** The GPU modules (`mod_gpu_fft`, `mod_gpu_blas`) are compiled in every build. When the compile-time guard is not satisfied the module body is replaced by a shell in which `gpu_fft_available` / `gpublas_available` are `.false.` *parameters*, so the compiler folds the callers' GPU branches away, and a direct call returns a non-zero status through an optional `stat` argument or stops with a constant `error stop` code (Fortran 2008 permits only constant stop codes). Nothing returns untransformed data.

**P3 — explicit, three-level dispatch.** A GPU path is taken only if (i) the back-end was compiled in, (ii) a device is visible at run time (probed once through `acc_get_num_devices`), and (iii) the problem is large enough that the fixed cost of offload pays off. The size thresholds are named public constants: `SOP_GPU_MIN_N = 2048` grid points, `QHW_GPU_MIN_N = 4096`, `GPUFFT_MIN_N1D = 8192` and `GPUFFT_MIN_N2D = 1024` elements; Section 6.7 shows how they follow from the measured cross-overs. The optional `use_gpu` argument overrides the size test, which is what lets the tests force either path.

**P4 — forced-path differential tests in the ordinary regression.** `test_sop_hamiltonian`, `test_quantum_hardware` and `test_fft2d` call both paths explicitly and compare them (Section 4). In a non-GPU build both "paths" are the host and the comparison is trivially zero; in a GPU build it is a real device-versus-host check that runs every time the suite is executed.

**P5 — no hidden failure.** Every device call reports a status; the callers fall back to the CPU path when a library call fails, and the wrappers check preconditions (device presence of the arrays) that would otherwise produce silently discarded results (Section 7, item S6). Because a status argument with `intent(out)` is undefined on entry, the callee must assign it on the success path as well; the first version violated this and turned the status test of the callers into a coin toss (item S13). The callers now pre-set the status to a failure code, a static audit checks all 130 status arguments of the library, and the tests assert that the device path was *executed* (by counting cuFFT transforms) rather than inferring it from timing.

### 3.2 cuFFT back-end and FFT dispatch

`mod_gpu_fft` provides `gpu_fft1d_cufft` and `gpu_fft2d_cufft` through the NVHPC `cufft` Fortran module (guard macro `GM_GPUFFT_DEPS`: the dependency scanner of fpm does not understand `#if`, so the `use` statement itself is generated by the preprocessor). The compile guard is `_OPENACC && (__PGI || __NVCOMPILER__ || _NVHPC)`; with nvfortran 25.5 only `__PGI` is predefined (no trailing underscore), and `_OPENACC` is defined only under `-acc=`, which separates GPU builds from nvfortran CPU builds. Plans are cached per size and created and destroyed inside a named critical section so that concurrent calls are safe; the transform is executed inside `!$acc host_data use_device` on an array that is either already resident in a caller's data region or brought in with a single `copy` clause. Conventions match the CPU code: `isign = -1` is the unnormalized $e^{+i}$ transform (cuFFT `INVERSE`) and `isign = +1` is $e^{-i}$ followed by division by $N$ on the device.

`fft_1d` and `fft_2d` dispatch to cuFFT when the build has the back-end, a device is present, the actual argument is contiguous, and the size exceeds the threshold. The CPU `fft_2d` (column FFTs, blocked transposes, OpenMP over columns) remains the fallback. Its correctness for *non-square* matrices is guaranteed only since this work: the transpose-back step had the same loop bounds as the transpose-forward step, which is harmless for square matrices but writes outside the array for rectangular ones (Section 7, item S11).

### 3.3 A device-resident split-operator propagator for a quantum-circuit algorithm

`mod_quantum_hardware` simulates, on a state-vector, the circuit that would propagate a wave function on a quantum computer with a non-unitary complex potential, following the photodissociation algorithm of Zhuang *et al.* [@zhuang2026photodissociation] as transferred to Penning ionization: grid-state initialization, second-order split-operator propagation with a QFT kinetic phase, the dilation-ancilla construction $U_{\mathrm{dil}}|0\rangle_a|\psi\rangle = |0\rangle_a M|\psi\rangle + |1\rangle_a\sqrt{I-M^2}|\psi\rangle$ for the non-unitary step $M = e^{-\Gamma(x)\,\Delta t/2}$, and read-out of the survival probability as the product of post-selection probabilities [@nielsen2010quantum]. The classical simulator reproduces the circuit exactly (no sampling noise).

Each propagation step is a kinetic half-step (FFT, multiply by the free phase, inverse FFT), a potential and absorbing half-step, and bookkeeping (norm, absorbed probability, autocorrelation). None of these is individually worth offloading: a one-dimensional FFT of $2^{16}$ points costs microseconds of device time, far less than a host–device round trip. The GPU path therefore keeps the wave function and all precomputed phase factors in a single OpenACC data region for the whole time loop and issues three fused kernels and two cuFFT transforms per step, returning only the recorded observables at the end. The host path shares the same loop structure with OpenMP on its element-wise loops and uses a precomputed twiddle table in the FFT instead of evaluating complex exponentials in the butterfly. An earlier variant that placed each small loop in its own OpenACC region (hence one round trip per region) was four orders of magnitude slower than the host on a 128-point grid and was removed; the code carries a comment forbidding it.

### 3.4 Applying a sum-of-products Hamiltonian: host path and device path

For $H = \sum_{\alpha=1}^{M} c_\alpha\, h_\alpha^{(1)}\otimes h_\alpha^{(2)}\otimes h_\alpha^{(3)}$ acting on a tensor $X(i_1,i_2,i_3)$ with factor matrices $h_\alpha^{(k)}$ of size $n_k\times n_k$, the matrix-free application costs $2M(n_1+n_2+n_3)\,n_1n_2n_3$ flops instead of forming the $\prod_k n_k$-sized dense matrix.

**Host path.** Each of the three contractions is written as a column-wise accumulation along the contiguous first index, with $h^{(1)}$ stored transposed so that the innermost loop reads contiguous memory. An attempt to improve instruction-level parallelism with a four-column blocking was slower and was reverted after an A/B measurement (Section 7, item S12). OpenMP `collapse(2)` parallelizes the first two contractions and a `do i3` loop the third.

**Device path (cuBLAS).** Each contraction is a GEMM. With the column-major conventions of BLAS [@lawson1979blas; @dongarra1990blas3], the first contraction is a single GEMM `h1ᵀ·X` with $X$ viewed as an $n_1\times(n_2n_3)$ matrix; the second is a batched GEMM over the $n_3$ planes, `tmp1(:,:,i3)·h2ᵀ` with stride $n_1n_2$ for the matrices and 0 for the shared factor; the third is `tmp2·h3ᵀ` with `tmp2` viewed as $(n_1n_2)\times n_3$ and accumulated into the output with $\beta=1$ (or $\beta=0$ for the first term, which also removes a separate zeroing pass). The coefficient $c_\alpha$ is folded into $\alpha$. Factor matrices are packed once per call into three $(n,n,M)$ arrays and uploaded with the input; two work arrays are reused across calls.

**Device path (OpenACC fallback).** Without cuBLAS the same three contractions run as hand-written `parallel loop collapse(3)` kernels with one output element per thread, four accumulators for partial unrolling and an inner `loop seq` dot product, with `gang vector vector_length(128)` written explicitly. Section 6.3 and 6.4 show why this form is bounded well below the GEMM path.

### 3.5 A minimal cuBLAS binding layer

`mod_gpu_blas` declares `cublasDgemm` and `cublasDgemmStridedBatched` through `iso_c_binding` interfaces rather than `use`-ing NVHPC's `cublas` module files: the dependency scanner of fpm does not understand `#if` guards, and the module's handle and array dummy types could not be matched from Fortran. The binding layer is small but every one of its conventions had to be established empirically (Section 7, item S5): `cublasOperation_t` is the C enum 0/1 for N/T; `alpha` and `beta` are passed by reference; batch strides are 64-bit integers. The handle is created lazily in a named critical section and bound to the OpenACC synchronous queue's CUDA stream (`acc_get_cuda_stream`), so GEMMs keep program order with data regions and kernels without further synchronization. The wrappers take assumed-size arrays (`a(*)`), verify with `acc_is_present` that each array is in a data region, obtain device pointers inside `host_data use_device`, and return one of seven status codes. They never move data: the caller owns the data region.

## 4 Verification

{{T:regression}}

Table 1. Regression results. "Assertions" counts `[PASS]` lines printed by the test programs; a non-zero `[FAIL]` count or a missing success banner fails the run. The gfortran runs were on a 20-core workstation, the nvfortran runs on the 192-core server described in Section 5. Raw logs are in `benchmarks/results/server_regression_2026-12-26/` of the code repository.

The three GPU-related suites check the following.

- **`test_fft2d` (13 assertions).** On a CPU build: the fallback shell reports `ERR_NOT_BUILT` and leaves the data untouched. On every build: `fft_2d` agrees with a row/column `fft_1d` reference on six shapes including the rectangular 16×32, 48×80, 100×64 and 5×7 ones (relative error at most $7\times10^{-16}$), Parseval's identity for the unnormalized forward transform (max relative deviation $\le 4\times10^{-15}$), forward-plus-inverse round trip ($\le 2\times10^{-14}$), an analytic single spectral peak at the expected wave numbers, and a non-contiguous actual argument. Above that, `fft_1d` at $n = 8192$ (the dispatch threshold) must turn a single complex tone into a single spectral peak of height $n$ and satisfy Parseval's identity — a test that does not use `fft_1d` as its own reference, so a transform applied twice would fail it — and, on GPU builds, the cuFFT transform counter must increase by exactly one (the device path was taken) while a direct cuFFT call must return `GPUFFT_OK`.
- **`test_sop_hamiltonian` (7 assertions).** The matrix-free action agrees with the explicitly formed Kronecker product ($\le 1\times10^{-15}$); linearity; the forced-device and forced-host paths agree (on the GPU builds: $4\times10^{-16}$, "GPU path active = T"); forced-host and forced-device each agree with a naive sequential reference, including a non-cubic 16×16×8 grid and a term with zero coefficient.
- **`test_quantum_hardware` (7 assertions).** The dilation post-selection identity, convergence in the time step, circuit versus classical resources, agreement of the device-resident and host propagation (relative difference $1.5\times10^{-13}$ on the GPU + cuBLAS build) on the survival probability, the minimum per-step post-selection probability, the final autocorrelation and the whole autocorrelation series, proof that the device path executed (the cuFFT counter increases by exactly twice the number of steps), and a forced-device run on a small grid of 256 points that must return status 0 and agree with the host.

An earlier GPU regression — before the status fix of item S13, with 619 assertions — also passed while another job held the GPU at about 90% utilization; the final one of Table 1 ran with the GPU idle. A regression says that the device paths are correct, under contention or not; it says nothing about speed, and, as S13 shows, passing it does not mean that every path is exercised at every size. The oversubscription pathology that first prevented the nvfortran/OpenMP row from completing is item S10 of Section 7.

## 5 Measurement methodology

**Hardware and software.** One NVIDIA A100-SXM4-40GB (108 SMs, FP64 peak 9.7 TF/s, HBM2e bandwidth 1.56 TB/s) in a node with two AMD EPYC 9654 processors (192 cores in total, one thread per core, two NUMA nodes) and 755 GB of memory, driven by nvfortran 25.5 from the NVIDIA HPC SDK [@nvidianvhpc]; gfortran builds of the same source provide the CPU reference. The exact driver, compiler and processor strings are stored in the metrics file (`provenance`).

**Workloads.** (i) *SOP*: `sop_apply_3d` on $n\times n\times n$ grids with $n = 6\ldots128$, eight terms of which seven have non-zero coefficient, dense random factor matrices — the least cache-friendly case — and the flop count $2\cdot 7\cdot 3n\cdot n^3$. One call uploads the packed factors and the input, performs 21 GEMMs (or launches 21 kernels) and copies the result back. (ii) *GEMM kernels*: the three contractions of a single term, data resident on the device, minimum of six repetitions, each followed by a wait, with the result compared to a naive host reference. (iii) *FFT*: `fft_1d` for $2^{10}\ldots2^{22}$ points and `fft_2d` for orders $32\ldots2048$; the timed unit is a forward-plus-inverse pair divided by two. (iv) *Circuit propagator*: 400 split-operator steps over 60 a.u. on $2^{6}\ldots2^{16}$ points for a Gaussian wave packet in a harmonic well with a localized absorber.

**Protocol.** (a) *Result observers.* Every timed loop is followed by a use of its result — a norm, a checksum, a round-trip error, or an explicit comparison with the host path — so that the compiler cannot eliminate the work (item S7). (b) *Canary.* Before each timed section the program streams 12.8 GiB through the device and reports the time; a canary far slower than the uncontended value flags interference. (c) *Recorded state.* The session script writes, before each GPU benchmark, the GPU utilization, the number of other compute processes and the one-minute load average into `<benchmark>.state` files, and a session-level `window.state` records whether the script found a quiet window (GPU utilization ≤ 10%, no other compute process, one-minute load below a configurable limit) before starting or gave up waiting. (d) *Repetitions.* `bench_sop` and `bench_qhw` choose the number of repetitions from a warm-up call to target at least 0.5 s (host) or 0.3 s (device) per point; `bench_fft_scale` uses a fixed count that decreases with size.

**Machine-readable output.** `benchmarks/run_server_benchmarks.sh` builds four trees (GPU + cuBLAS, GPU without cuBLAS, nvfortran OpenMP, gfortran OpenMP), runs the benchmarks and stores all raw logs; `benchmarks/build_metrics.py` parses the logs — without any measurement logic — into `benchmarks/metrics.json` and a flat `benchmarks/results.csv`, copies the raw logs next to them and records their SHA-256. A JSON Schema describes the file. The present manuscript is rendered from `metrics.json` by `paper/render.py`: every number in the text and tables is a placeholder resolved against the file, and the renderer refuses to finish if a placeholder cannot be resolved.

**Sessions.** Three measurement sets exist. (A) *Interactive session, 2026-12-25*: GPU utilization 0% and no other compute process before each timed block, checked with `nvidia-smi`; the node load was not recorded. The console output was not written to disk; the agent transcribed the values into `benchmarks/results/session_2026-12-25_interactive/notes.json`, where they are flagged as secondary evidence. (B) *Logged session, 2026-12-26* (`gm_bench_20261226b`), produced by the scripts above: no other compute process was resident on the GPU during any GPU benchmark, but the node's cores were about 97% busy with other users' jobs (one-minute load 186 on 192 cores when the session started). (C) *First logged attempt* (`session_2026-12-26_first_attempt`), run while another job held the GPU and stopped after its GPU part; its numbers are not used, but its logs are the evidence for items S13 and S14. All tables come from session B; Table 2b compares B with A. The comparison is instructive. Between A and B the device time of `sop_apply_3d` at 128³ rises by a factor {{M:ratio@128.device_cublas_ms:.2f}}, from {{M:sopa@128.device_cublas_ms:.2f}} to {{M:sopraw@128.device_cublas_ms:.2f}} ms, and the serial host time by a factor {{M:ratio@128.host_serial_nvfortran_ms:.2f}}, from {{M:sopa@128.host_serial_nvfortran_ms:.0f}} to {{M:sopraw@128.host_serial_nvfortran_ms:.0f}} ms, whereas the GEMM kernels with data resident on the device are *faster* in B (Table 3; A: 62, 74 and 68 µs at n = 128). A busy host therefore slows the host side of a "device" call — factor packing, pageable transfers, launches — about as much as it slows the host path, and the device-to-host ratios move only from {{M:sopraw_speed_a@128:.0f}} to {{M:sopraw_speed_b@128:.0f}}. Absolute times in session B are conservative for both sides.

## 6 Results

### 6.1 SOP operator application

{{T:sop}}

Table 2. `sop_apply_3d` on $n\times n\times n$ grids, logged session B (`{{M:session.sop_session}}`; GPU idle, node load 186). Device times include packing and uploading the factor matrices and the input and copying the result back (the API is stateless). GF/s uses $2\cdot 7\cdot 3n\cdot n^3$ flops.

{{F:sop_time|Figure 1. Time per `sop_apply_3d` call (log–log).}}

{{F:sop_speedup|Figure 2. Speed-up of the cuBLAS device path over the host paths (log scale).}}

Three regimes are visible.

*Fixed cost.* Below about $16^3$ points the device time is a flat line between {{M:sop@6.device_cublas_ms:.2f}} and {{M:sop@16.device_cublas_ms:.2f}} ms: 21 GEMM launches and five transfers dominate. The serial nvfortran host path is faster up to $12^3$ ({{M:sop@12.host_serial_nvfortran_ms:.3f}} against {{M:sop@12.device_cublas_ms:.3f}} ms) and loses by a factor {{M:sop@16.speedup_cublas_vs_host_serial_nvfortran:.1f}} at $16^3$. The 32-thread gfortran host path costs at least {{M:sop@6.host_gfortran_openmp32_ms:.1f}} ms even at the smallest grid, so against it the device wins from the start. `SOP_GPU_MIN_N = 2048` lies between $12^3 = 1728$ and $16^3 = 4096$, i.e. at the cross-over against the serial host path.

*Limited by transfers and host-side work.* Above $32^3$ the device time grows with the data volume. At $128^3$ a call takes {{M:sop@128.device_cublas_ms:.2f}} ms for {{M:sop@128.gflop_per_call:.2f}} GFLOP, i.e. {{M:x128_gfs:.1f}} TF/s — {{M:x128_pct:.0f}}% of the FP64 peak, *transfers included*. The arithmetic itself is a minor part of this: the 21 GEMMs of the call take {{M:xk_sum128:.2f}} ms in isolation (Table 3, seven terms of three kernels), so the remaining {{M:xk_rest128:.1f}} ms is factor packing on the host, five transfers of 16.78 MB each, and launch latency under a loaded node. An Nsight Systems trace taken in session A, where the whole call took 3.11 ms, showed the host-to-device transfer at 0.72 ms and the return transfer at 0.78 ms — about half of that call — with kernels of 53.6, 64.0 and 57.6 µs per term; the transfers ran at about 23 GB/s, close to what the host link delivers for pageable memory. For the stateless API of principle P1, then, the remaining headroom is modest; inside a propagation loop a device-resident variant that kept the wave function on the GPU would remove most of the non-GEMM time.

*Against the host.* The single-column host path needs {{M:sop@128.host_serial_nvfortran_ms:.0f}} ms at $128^3$ under nvfortran and {{M:sop@128.host_gfortran_1thread_ms:.0f}} ms with one gfortran thread; 32 gfortran threads bring this to {{M:sop@128.host_gfortran_openmp32_ms:.0f}} ms (a factor {{M:x128_ompscale:.1f}} on 32 threads). The cuBLAS path is {{M:sop@128.speedup_cublas_vs_gfortran_openmp32:.0f}} times faster than the 32-thread host and {{M:sop@128.speedup_cublas_vs_host_serial_nvfortran:.0f}} times faster than the serial host path at $128^3$; since the device time grows as $n^4$ with a much smaller constant, the ratio increases with size ({{M:sop@32.speedup_cublas_vs_gfortran_openmp32:.0f}} at $32^3$, {{M:sop@64.speedup_cublas_vs_gfortran_openmp32:.0f}} at $64^3$).

*Hand-written kernels against GEMMs.* On the same operation the hand-written OpenACC kernels take {{M:sop@128.device_acc_fallback_ms:.1f}} ms at $128^3$, {{M:x128_fb_ratio:.1f}} times the GEMM path, and the gap widens with size ({{M:x16_fb_ratio:.1f}} at $16^3$): they are limited by the per-thread operand fetch analysed in Section 6.3, not by floating-point work. Their first correct version, mapped to gangs only, took 139.7 ms at $128^3$ in session A (item S8).

The device and forced-host paths of the same build agree to a relative difference of at most {{M:x_sop_max_reldiff:.1e}} over all sizes (the `rel_diff_device_vs_host` field of the metrics file).

### 6.2 The three GEMM kernels

{{T:cublas}}

Table 3. Device time (minimum of six repetitions, data resident) and throughput of the three contractions of one SOP term.

{{F:cublas_kernels|Figure 3. The three GEMM kernels of one SOP term: time and throughput against $n$.}}

At $n = 128$ the three GEMMs run at {{M:cublas@128.k1_tflops:.2f}}, {{M:cublas@128.k2_tflops:.2f}} and {{M:cublas@128.k3_tflops:.2f}} TF/s — between {{M:xk_min_pct:.0f}} and {{M:xk_max_pct:.0f}}% of the A100's 9.7 TF/s FP64 peak, launch overhead included. Session A gave 8.66, 7.26 and 7.90 TF/s for the same three kernels. Throughput falls steeply with $n$ because a GEMM on an $n^3$ grid has only $2n^4$ flops: at $n = 32$ each takes {{M:cublas@32.k1_us:.0f}}–{{M:cublas@32.k2_us:.0f}} µs, which is launch latency, and achieves only {{M:cublas@32.k2_tflops:.2f}}–{{M:cublas@32.k1_tflops:.2f}} TF/s. The batched second contraction, whose $n$ batches are $n\times n$ problems, is the slowest of the three at $n \ge 64$. All three agree with a naive host reference to a relative error of at most {{M:maxrelerr}}.

### 6.3 Why one-output-per-thread kernels are slow: an access-pattern experiment

{{T:access}}

Table 4. Six OpenACC kernels on a $64^3$ grid with one output element per thread and a serial dot product along $k$; the variants differ only in the two operand indices.

{{F:acc_access|Figure 4. Access-pattern micro-benchmark at $64^3$.}}

The hand-written SOP kernel computes, for each output point, a dot product of length $n$ and has no data reuse within a thread. Table 4 isolates the cost of operand fetch by changing only the indices of the two operands. When both operands are broadcast across the lanes of a warp (v2) the kernel takes {{M:xacc_v2:.0f}} µs and the single broadcast operand alone (v5) {{M:xacc_v5:.0f}} µs; as soon as each multiply–add needs a new 8-byte operand per lane — 256 bytes per warp per instruction — the time rises to {{M:xacc_v1:.0f}} µs (v1, the dimension-1 contraction of the SOP operator), {{M:xacc_v4:.0f}} µs for that operand alone (v4) and {{M:xacc_v3:.0f}} µs when both operands are per-lane (v3), a factor {{M:xacc_ratio:.0f}}–{{M:xacc_ratio3:.0f}}. Changing the loop mapping (v6) does not help. Such kernels are bound by L1 bandwidth; instruction-level parallelism through unrolling is irrelevant, and the right formulation is the GEMM of Section 3.4, which reuses each operand $n$ times through the cache. This experiment is what motivated replacing the hand-written kernels by cuBLAS rather than tuning them.

### 6.4 Two idle-GPU sessions compared

{{T:replication}}

Table 2b. Device and serial-host times of `sop_apply_3d` in the logged session (B) and in the transcribed interactive session (A); the latter ran on an otherwise unloaded node as far as is known, the former with the node's cores 97% busy.

### 6.5 FFT

{{T:fft1d}}

Table 5. `fft_1d`, time per transform (a forward-plus-inverse pair divided by two). The GPU-build column is the cuFFT path for n ≥ 8192 and the CPU path (†) below the threshold.

{{T:fft2d}}

Table 6. `fft_2d`, likewise; all orders shown are at or above the threshold of 1024 elements and take the cuFFT path.

{{F:fft|Figure 5. Time per FFT call in the GPU build and in the gfortran host builds (log–log).}}

The FFT interface is stateless like `sop_apply_3d`, but an FFT performs far fewer flops per byte than a GEMM, so its device path is a transfer problem. Three features stand out.

*Fixed cost.* The smallest sizes on the device path cost {{M:fft1d@8192.gpu.ms:.3f}} ms (n = 8192) and {{M:fft2d@32.gpu.ms:.3f}} ms (32×32): two transfers of a small array, a plan lookup and two launches. The thresholds `GPUFFT_MIN_N1D = 8192` and `GPUFFT_MIN_N2D = 1024` sit where this fixed cost still falls below the time a single host thread needs for the same transform ({{M:fft1d@8192.omp1.ms:.3f}} and {{M:fft2d@32.omp1.ms:.3f}} ms with gfortran), so the device path wins from the first size at which it is taken: {{M:fft1d@8192.speedup_omp1_gpu:.1f}} and {{M:fft2d@32.speedup_omp1_gpu:.1f}} times against one host thread at those sizes.

*Growth with size.* Beyond the fixed-cost regime the time grows roughly with the data volume: {{M:fft1d@4194304.gpu.ms:.1f}} ms for $2^{22}$ points (64 MiB) and {{M:fft2d@4096.gpu.ms:.1f}} ms for 4096² (256 MiB). Against a single host thread that is {{M:fft1d@4194304.speedup_omp1_gpu:.0f}} and {{M:fft2d@4096.speedup_omp1_gpu:.0f}} times faster; against 32 gfortran threads, {{M:fft1d@4194304.speedup_omp32_gpu:.0f}} and {{M:fft2d@4096.speedup_omp32_gpu:.1f}} times. The difference between the two rows is a host property: the library's 1-D transform gains nothing from OpenMP at these sizes, whereas its 2-D transform parallelizes well, so the device advantage over 32 threads stays between {{M:fft2d@32.speedup_omp32_gpu:.1f}} and {{M:fft2d@2048.speedup_omp32_gpu:.1f}} for `fft_2d`. The round-trip error of the device path is at most {{M:x_fft_max_err:.1e}}.

*Item S13 in numbers.* In session C the same `fft_1d` benchmark through the same library reported 1035.68 ms for $2^{22}$ points — the time of a serial CPU transform — because an undefined status made the dispatcher re-run the transform on the host. After the one-line fix the `bench_gpu` reading is {{M:bench_gpu.fft_1d_2pow22_ms:.2f}} ms ({{M:bench_gpu.fft_2d_4096sq_ms:.2f}} ms for `fft_2d` at 4096²). No test had failed in between.

### 6.6 Device-resident circuit propagator

{{T:qhw}}

Table 7. Complex-potential split-operator propagation, 400 steps: time per step and the device-versus-host difference.

{{F:qhw|Figure 6. Time per propagation step (log–log).}}

The device-resident loop costs an almost constant {{M:qhw@64.gpu.dev:.3f}}–{{M:qhw@4096.gpu.dev:.3f}} ms per step for $N \le 4096$: five kernel launches and two cuFFT calls at roughly 15 µs each, with no visible dependence on $N$ because the per-element work is negligible at these sizes. It is launch-bound, and it wins only when a host step costs more than this floor. The host path of the same build costs {{M:qhw@64.gpu.host:.4f}} ms per step at N = 64 and grows roughly linearly with $N$ up to 2048 points, then faster; the cross-over lies between N = 1024 and 2048, and `QHW_GPU_MIN_N = 4096` sits a factor of two above it, where the device path is {{M:qhw@4096.speedup_hostgpu_gpu:.1f}} times faster than the serial host. At N = 65536 a device step takes {{M:qhw@65536.gpu.dev:.3f}} ms against {{M:qhw@65536.gpu.host:.1f}} ms on the serial host and {{M:qhw@65536.omp.host:.2f}} ms with 32 gfortran threads — {{M:qhw@65536.speedup_hostgpu_gpu:.0f}} and {{M:qhw@65536.speedup_omp_gpu:.0f}} times (32 gfortran threads gain nothing over one thread for this loop: {{M:qhw@65536.omp1.host:.2f}} ms per step). Device and host agree to within {{M:x_qhw_max_rel:.1e}} on the survival probability, the minimum per-step post-selection probability, the final autocorrelation and the whole autocorrelation series.

Residency is what makes this work, and the stateless FFT interface shows the counterfactual: a single `fft_1d` call of $N \le 8192$ through that interface costs about 0.09 ms (Table 5), as much as the entire device step that contains two such transforms and three further kernels.

### 6.7 Thresholds

{{T:thresholds}}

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
| S5 | "parameter number 1 had an illegal value", then "parameter number 8", then a segmentation fault | cuBLAS C ABI: `cublasOperation_t` is 0/1 not 111/112; `alpha`/`beta` are pointers, so declaring them by value shifted every later argument | Kernel benchmark compares every GEMM with a naive host reference (relative error ≤ {{M:maxrelerr}}) |
| S6 | A GEMM ran, its result vanished | `host_data use_device` on an array not in a data region creates a temporary device copy that is discarded | `acc_is_present` check in the wrapper, returning `ERR_NOT_PRESENT` |
| S7 | Micro-benchmarks reported "0.000 ms" | The transformed array was never read afterwards; the compiler deleted the cuFFT call | Result observers in every timed loop; the earlier readings were retracted |
| S8 | Hand-written SOP kernels ran at about 1% of peak | `parallel loop collapse(3)` with an inner reduction loop was mapped to gangs only, with the inner loop as a 128-lane vector reduction | `-Minfo=accel` mapping report read as a matter of routine; roofline comparison against GEMM throughput |
| S9 | Unrolled kernels gave wrong results | A remainder loop without `seq` acquired an implicit vector reduction that corrupted private accumulators | Forced-device versus naive sequential reference (`test_sop_hamiltonian`); rewritten with in-loop bounds guards |
| S10 | A test that runs in 0.8 s serially had not finished after 22 minutes, consuming 84,000 CPU-seconds | OpenMP with 192 threads per test and 16 concurrent tests on a node already loaded to 375: barrier waits with preempted threads, $4\times10^{7}$ involuntary context switches | The test runner now defaults `OMP_NUM_THREADS` to cores ÷ concurrent suites (minimum 2) and prints it; the three server regressions then took 119 s in total |
| S11 | `fft_2d` wrote outside its array for rectangular matrices; results looked correct for squares | Pre-existing CPU bug: the transpose-back loop bounds duplicated the transpose-forward ones | Rectangular shapes in `test_fft2d`, written to validate the cuFFT back-end |
| S12 | An "optimized" host kernel was slower (1280 ms instead of 725 ms at 128³); another loop order was 33 times slower (89,000 ms instead of 2,700 ms) | Four-column blocking thrashed the TLB on the strided intermediate; the dot-product order touched $X$ with a 1024-byte stride | A/B measurement with observers, both variants timed on the same input; reverted |
| S13 | The 1D FFT of $2^{22}$ points took 1035 ms in the GPU build, about what the CPU path needs, so the GPU looked useless; the circuit propagator "finished" in a fraction of a microsecond per step and disagreed with the host | The `stat` argument of the cuFFT wrappers is `intent(out)` and was assigned only on the error paths. The callers' `if (st /= GPUFFT_OK)` therefore read whatever was left in a register: `fft_1d` silently re-ran on the CPU, the propagator exited at its first step | Observers of the first end-to-end benchmark run (round-trip error; device-versus-host difference printed as $1.8\times10^{308}$); fixed by assigning the status on entry; callers pre-set a failure code; `scripts/audit_stat.py` audits all 130 status arguments; new tests assert execution (S13 was in code that had passed all 619 assertions of the regression) |
| S14 | The checksum printed by the access-pattern micro-benchmark was 0.0 for every variant | The observer summed the *host* copy of an array that exists only on the device; it had never observed anything | `update host` before the read; a zero checksum now prints a warning — an observer must itself be checked against a known non-zero value |

Two of these deserve emphasis. S13 was present in code that had passed the complete regression suite: the existing tests compared results, and on the tested sizes the undefined status happened to be zero. What exposed it was a benchmark observer on a size no test used. S14 is the complement: a timing whose observer silently observed nothing. Together they state the rule that the protocol of Section 5 is really about — *the observer must be shown to be alive on every run*, by a non-zero checksum, a round trip against a reference, or a counter.

Two further observations did not produce wrong numbers but cost time and are recorded for other agents. (i) `make lib` silently compiled zero modules and archived stale objects because the build script was invoked with a relative path after a `cd`; the script now resolves its own path first and fails if it finds no module sources. (ii) Two 16 MiB automatic arrays allocated on every call made nvfortran probe the stack on each call, about 1.1 ms at 128³ — the same order as all GEMMs together; the work arrays are now module-level and reused. A defect was also observed once under nvfortran 25.5 in which reallocating a module allocatable through an assumed-shape dummy argument left it with stale bounds; it was avoided by reallocating through the module variable and is noted here without a minimal reproducer.

The general pattern is that none of S1–S7 and S11 is caught by a compiler, by running the program, or by looking at its output once. They are caught by *differential* checks — device against forced host, library against naive reference, square against rectangular — and by making the build configuration print itself. For an autonomous agent these checks need to be in place *before* the code is written, because the agent's own confidence is not a signal: at the time of several of these failures the agent reported the result as a success.

## 8 Corrections to previously reported numbers

An earlier version of this project's benchmark note reported (i) a "100.6× speed-up" for `sop_apply_3d` on a 48³ grid (749.8 ms on the CPU against 7.65 ms on the GPU) and (ii) a 1762 ms per-call cost of the library-level `fft_2d` chain that was attributed to an "interface-binding-layer" overhead of assumed-shape dummy arguments. Neither number should be used.

- The 7.65 ms figure belonged to an early hand-written kernel version and the 749.8 ms figure to a CPU run with one OpenMP thread per hardware thread. With the final code and a 32-thread baseline the comparison at 48³ is {{M:sop@48.host_gfortran_openmp32_ms:.1f}} ms against {{M:sop@48.device_cublas_ms:.2f}} ms (cuBLAS) and {{M:sop@48.device_acc_fallback_ms:.2f}} ms (OpenACC kernels) — Table 2. The ratio is sensitive to the CPU baseline and to the GPU state, which is why the protocol of Section 5 records both.
- The 1762 ms reading was produced while the compile guard was wrong (S1), so the library chain never reached cuFFT; the hypothesis of a compiler defect in argument binding was tested by several controlled variants (contained versus module procedures, explicit-shape versus assumed-shape dummies) and is withdrawn. With the guard corrected the same library call takes {{M:fft2d@4096.gpu.ms:.1f}} ms on the device (Table 6), and the single-thread host time of the same transform, {{M:fft2d@4096.omp1.ms:.0f}} ms, is the order of magnitude of the withdrawn reading.

## 9 Limitations

- **One GPU model, one host, one compiler.** All timings are for an A100-SXM4-40GB with nvfortran 25.5; the thresholds of P3 are calibrated on this pair and will differ elsewhere. The macro and ABI facts of Section 7 are those of nvfortran 25.5 and should be re-verified for other versions.
- **Shared node.** The logged session ran with the GPU idle but the node's cores 97% busy with other users' jobs. Its absolute times are therefore pessimistic — by a factor of about {{M:ratio@128.device_cublas_ms:.1f}} for the device path and {{M:ratio@128.host_serial_nvfortran_ms:.1f}} for the serial host path at 128³ compared with the interactive session — and the 32-thread host timings, which suffered most from the load, make the speed-ups quoted against them upper bounds. No measurement in this paper was taken on a node that was idle in both respects with its raw log retained; obtaining one requires dedicated access, which the shared node did not offer during this work.
- **Stateless SOP API.** `sop_apply_3d` takes and returns host arrays, so each call pays two large transfers plus host-side packing; at 128³ the GEMMs are only about a quarter of the call in the logged session and about half in the unloaded one (Section 6.1). A device-resident variant would raise the throughput inside a propagation loop several-fold and is not implemented.
- **The OpenACC fallback kernels** are correct on any OpenACC GPU but are bound by L1 bandwidth (Section 6.3); they are a portability fallback, not a performance path.
- **Thread safety.** The device workspaces of `sop_apply_3d` are module-level; concurrent calls from several host threads must be serialized by the caller.
- **Transcribed session.** The interactive session (A) was transcribed by the agent from console output whose raw log was not kept; it is labelled as secondary evidence in the metrics file and used only for comparison (Table 2b) and for the Nsight trace.
- **No formal verification.** Correctness rests on differential tests against host references; floating-point differences between paths are at the $10^{-13}$ level, as reported by the tests, not at zero.

## 10 Data and code availability

- Code: `https://github.com/l1Ha/QuantumGeneralModule` (this manuscript's sources, `paper/render.py` and the figure scripts are in `paper/`; benchmarks in `benchmarks/`).
- Machine-readable metrics: `https://raw.githubusercontent.com/l1Ha/QuantumGeneralModule/main/benchmarks/metrics.json`; flat table `https://raw.githubusercontent.com/l1Ha/QuantumGeneralModule/main/benchmarks/results.csv`; JSON Schema `https://raw.githubusercontent.com/l1Ha/QuantumGeneralModule/main/benchmarks/metrics.schema.json`.
- Raw benchmark and regression logs: `benchmarks/results/` in the same repository, with SHA-256 fingerprints listed in the metrics file.

## AI disclosure

The GPU back-ends, benchmarks, regression changes, figures and the first draft of this manuscript were produced by an AI agent (ZCode agent harness, model GLM-5.4) under the direction of the corresponding author, who set the objectives ("iterate until nothing is left to improve; run all computation on the server and attend to hardware-utilization efficiency"), provided the compute environment, and is responsible for the content. The corresponding author had not reviewed the manuscript line by line at the time of submission; review takes place through the journal's open pull-request process. All quantitative statements are rendered from `metrics.json` and traceable to raw logs or, where labelled, to the transcribed session. No citation in this paper was generated from memory: every journal reference was checked field by field (authors, volume, issue, pages, year) against its Crossref DOI record, and the software and standard references point to the official specifications.

## References
