# Post-publication record for AIR-2026-0006

`paper/paper.md` in this repository is the **version of record** of

> LI Hao, *GeneralModule: verified GPU back-ends (cuFFT, cuBLAS, OpenACC) for a zero-dependency
> Fortran 2008 quantum-dynamics library, and a catalogue of the silent failures they exposed*,
> **AIResearch** AIR-2026-0006 (published 2026-12-26),
> <https://github.com/l1Ha/AIResearch/tree/main/published/AIR-2026-0006>.

The journal's `publication_record.json` carries the SHA-256 of that file, so the manuscript is kept
unchanged even though `benchmarks/metrics.json`, from which its tables were rendered, continues to
evolve (`paper/render.py` refuses to overwrite it without `--force`). This note records what has
moved on since publication, so that no statement in the published text is silently superseded.

| Statement in the published manuscript | Status in the current repository | Where to look |
|---|---|---|
| "196 times faster than 32 OpenMP threads on the 192-core EPYC host" (128³ `sop_apply_3d`, 5.52 ms vs 1085 ms) | **Superseded as a fair comparison.** The 1085 ms host reading was taken while another user's job loaded the node to about 186 of 192 CPUs. On an idle node the same 32-thread build takes 744 ms (135×), and a 1 → 192 thread scan finds the best host configuration to be gfortran with 128 threads, 341 ms — **62×**. The device reading itself is unchanged. | `benchmarks/results/gm_cpu_scaling_20270101/`, `cpu_thread_scaling` in `metrics.json`, `benchmarks/GPU_RESULTS.md` §3.8 |
| "64 Fortran modules … 36 example programs … All 623 assertions pass" | 66 modules, 37 examples, 667 assertions (the same five build configurations). | `README.md`, `tests/run_all_tests.sh` |
| "a catalogue of fourteen silent or misleading failures" | Seventeen entries: S15 (a mis-shaped Ritz matrix on invariant-subspace exit), S16 (a device step that returned the input unchanged with `m_used = 0`), S17 (complex array reductions under OpenACC) — all met while adding the grid-Hamiltonian path below. | `benchmarks/GPU_RESULTS.md` §4 |
| Three device back-ends behind unchanged APIs | A **fourth device path**: `mod_grid_hamiltonian_3d` applies H = T₁⊗I⊗I + I⊗T₂⊗I + I⊗I⊗T₃ + V(x₁,x₂,x₃) + Σcₘ h₁⊗h₂⊗h₃ matrix-free (three cuBLAS contractions, pointwise potential, SOP terms) and propagates it with a device-resident **complex Hermitian Lanczos** (threshold `GRID3D_GPU_MIN_N = 2048`). | `src/mod_grid_hamiltonian_3d.f90`, `tests/test_grid_hamiltonian_3d.f90`, `examples/ex37_grid_hamiltonian_krylov.f90`, §14.1 of the textbook, `GPU_RESULTS.md` §3.7 |
| (The library's generic `krylov_propagate_step` propagates the real and imaginary parts in two real Krylov spaces.) | A finding rather than a correction: that split form is not strictly unitary. On a stiff, unconverged grid it drifts (128³ sinc-DVR: 2.3 % in norm after 20 steps; a deliberately unconverged test: 29 % with gfortran, 46 % with nvfortran, in 50 steps), whereas the complex Hermitian Lanczos conserves the norm to 7×10⁻¹⁵ (host) and 3.6×10⁻¹⁵ (device) under the same conditions. The generic propagator is unchanged — two real Krylov spaces cost the same as one complex one and the two agree to roundoff when the step is converged; the new module uses the complex form because norm conservation should not depend on convergence. | `test_grid_hamiltonian_3d` ("stiff grid, deliberately unconverged" assertions), `benchmarks/bench_grid3d.f90` |
| Thread-count advice ("32 threads" as the host baseline) | Thread scaling measured on the idle node: memory-bound contractions keep scaling to 128 threads under gfortran (53× over one thread) and saturate near 96 under nvfortran; pinning all 192 threads on a shared node is 30–40× slower. `benchmarks/omp_bind_probe.f90` prints the CPU set each thread may actually run on. | `README.md` ("线程数怎么选"), `GPU_RESULTS.md` §3.8 |

Nothing in the published measurements, protocols or failure analyses was found to be wrong; the
device timings, kernel throughputs and the S1–S14 catalogue stand as published. Citation of the
software and the article is given in `CITATION.cff`.
