!> \brief 复势分裂算符传播基准: qhw_complex_potential_circuit 每步耗时随网格点数的变化
!> \details 同一源码分别以 (a) gfortran [-fopenmp]、(b) nvfortran -mp、
!>          (c) nvfortran -acc=gpu -cudalib=cufft 构建后运行:
!>          每个规模各计时强制主机 (use_gpu=.false.) 与强制设备 (use_gpu=.true.);
!>          交叉点 = (a)/(b) 的主机读数 对 (c) 的设备读数, QHW_GPU_MIN_N 据此标定。
!>          物理设置与 tests/test_quantum_hardware.f90 组 5 相同 (谐振子势 + 局域吸收,
!>          高斯波包), 计算域固定 204.8 a.u., 点数 N = 2^k 即改变分辨率;
!>          传播 60 a.u. / n_steps 步。存活概率与末态自相关作为观察者,
!>          两条路径的相对差一并打印 (应 <= 1e-10 量级: 两条路径算式逐项相同)。
program bench_qhw
    use mod_constants, only: dp
    use mod_quantum_hardware, only: qhw_complex_potential_circuit
    use mod_gpu_fft, only: gpu_fft_available, gpu_fft_ready
    use bench_common, only: walltime, canary, env_first_nonempty
    implicit none

    integer, parameter :: ks(10) = [6, 7, 8, 9, 10, 11, 12, 13, 14, 16]
    integer, parameter :: n_steps = 400
    real(dp), parameter :: length = 204.8_dp, t_total = 60.0_dp, x0 = 100.0_dp
    complex(dp), allocatable :: psi0(:), c_h(:), c_d(:)
    real(dp), allocatable :: x(:), vg(:), gg(:), ar_h(:), ar_d(:)
    real(dp) :: dr, th, td, tc, t1, ps_h, ps_d, pm_h, pm_d, diff, ref
    complex(dp) :: ce_h, ce_d
    integer :: d, i, n, r, reps, sh, sd
    character(len=64) :: thr

    thr = env_first_nonempty([character(len=16) :: 'OMP_NUM_THREADS', 'OMP_THREADS'])
    write (*, '(A,L2,A,L2,A,A)') "[bench_qhw] gpu_fft_available=", gpu_fft_available, &
        "  gpu_fft_ready=", gpu_fft_ready(), "  OMP_NUM_THREADS=", trim(thr)

    do d = 1, size(ks)
        n = 2**ks(d)
        dr = length / real(n, dp)
        allocate (x(n), vg(n), gg(n), psi0(n), ar_h(n), ar_d(n))
        do i = 1, n
            x(i) = real(i - 1, dp) * dr
        end do
        vg = 0.5_dp * (x - x0)**2
        gg = 0.004_dp * exp(-0.5_dp * ((x - (x0 + 1.0_dp)) / 2.0_dp)**2)
        psi0 = exp(-((x - x0) / 3.0_dp)**2) * cmplx(cos(2.0_dp * (x - x0)), -sin(2.0_dp * (x - x0)), kind=dp)
        psi0 = psi0 / sqrt(real(sum(abs(psi0)**2), dp))

        call canary(tc)

        call qhw_complex_potential_circuit(vg, gg, psi0, dr, n_steps, t_total, c_series=c_h, &
                                           absorbed_r=ar_h, p_surv=ps_h, stat=sh, mu_a0=1.0_dp, &
                                           c_end=ce_h, p_step_min=pm_h, use_gpu=.false.)
        t1 = walltime()
        call qhw_complex_potential_circuit(vg, gg, psi0, dr, n_steps, t_total, c_series=c_h, &
                                           absorbed_r=ar_h, p_surv=ps_h, stat=sh, mu_a0=1.0_dp, &
                                           c_end=ce_h, p_step_min=pm_h, use_gpu=.false.)
        t1 = walltime() - t1
        reps = max(1, min(10, int(0.5_dp / max(t1, 1.0e-9_dp))))
        t1 = walltime()
        do r = 1, reps
            call qhw_complex_potential_circuit(vg, gg, psi0, dr, n_steps, t_total, c_series=c_h, &
                                               absorbed_r=ar_h, p_surv=ps_h, stat=sh, mu_a0=1.0_dp, &
                                               c_end=ce_h, p_step_min=pm_h, use_gpu=.false.)
        end do
        th = (walltime() - t1) / real(reps, dp)

        call qhw_complex_potential_circuit(vg, gg, psi0, dr, n_steps, t_total, c_series=c_d, &
                                           absorbed_r=ar_d, p_surv=ps_d, stat=sd, mu_a0=1.0_dp, &
                                           c_end=ce_d, p_step_min=pm_d, use_gpu=.true.)
        t1 = walltime()
        call qhw_complex_potential_circuit(vg, gg, psi0, dr, n_steps, t_total, c_series=c_d, &
                                           absorbed_r=ar_d, p_surv=ps_d, stat=sd, mu_a0=1.0_dp, &
                                           c_end=ce_d, p_step_min=pm_d, use_gpu=.true.)
        t1 = walltime() - t1
        reps = max(3, min(50, int(0.3_dp / max(t1, 1.0e-9_dp))))
        t1 = walltime()
        do r = 1, reps
            call qhw_complex_potential_circuit(vg, gg, psi0, dr, n_steps, t_total, c_series=c_d, &
                                               absorbed_r=ar_d, p_surv=ps_d, stat=sd, mu_a0=1.0_dp, &
                                               c_end=ce_d, p_step_min=pm_d, use_gpu=.true.)
        end do
        td = (walltime() - t1) / real(reps, dp)

        diff = 0.0_dp
        if (sh /= 0 .or. sd /= 0) diff = huge(diff)
        diff = max(diff, abs(ps_d - ps_h) / max(ps_h, 1.0e-300_dp))
        diff = max(diff, abs(ce_d - ce_h))
        ref = max(maxval(abs(c_h)), 1.0e-300_dp)
        diff = max(diff, maxval(abs(c_d - c_h)) / ref)
        if (.not. (diff <= 1.0e300_dp)) diff = huge(diff)
        if (sh /= 0 .or. sd /= 0) then
            write (*, '(A,I8,A,I4,A,I4,A)') "[bench_qhw] FAIL: N=", n, "  host stat=", sh, "  dev stat=", sd, &
                "  (row below is not a valid measurement)"
        end if
        write (*, '(A,I6,A,F10.4,A,F10.6,A,A,F10.4,A,F10.6,A,A,ES8.1,A,F9.7,A,F7.5,A,F7.5)') &
            "  N=", n, "  host", th * 1e3_dp, " ms =", th * 1e3_dp / real(n_steps, dp), " ms/step", &
            "  dev", td * 1e3_dp, " ms =", td * 1e3_dp / real(n_steps, dp), " ms/step", &
            "  rel diff=", diff, "  P_surv=", ps_h, "  |C(T)|=", abs(ce_h), "  P_min=", pm_h
        deallocate (x, vg, gg, psi0, ar_h, ar_d, c_h, c_d)
    end do
end program bench_qhw
