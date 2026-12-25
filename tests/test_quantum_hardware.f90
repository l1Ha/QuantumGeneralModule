!> \brief 量子计算机上的潘宁电离 (Zhuang et al., JPCL 2026, 17, 9513 算法移植) 验收
!> \details 组 1: 膨胀后选择恒等 (M = exp(-Gamma dt/2) 的态矢范数);
!>          组 2: 时间步收敛 (P_ion 随 dt -> 0 收敛, 二阶分裂算符);
!>          组 3: 与库内经典复势轨迹电离概率同量级对表;
!>          组 4: 资源量级 (qubits / ancilla / steps) 与论文口径一致;
!>          组 5: 设备驻留 GPU 路径与主机路径逐项一致 (use_gpu 覆盖开关);
!>          组 6: 设备路径确实执行 (cuFFT 变换计数 = 2 x 步数), 而不是静默回落主机;
!>          组 7: 小网格上强制设备路径返回 stat = 0 且与主机一致 (S13: intent(out) 状态码
!>                在成功路径未赋值时, 这里读到的是寄存器残值 —— 首个基准会话即由此暴露)。
program test_quantum_hardware
    use general_module
    implicit none
    integer :: n_tests = 0, n_passed = 0
    integer :: st

    call print_banner("GeneralModule: Penning Ionization on a Quantum Circuit", 68)

    ! ---------------- 组 1: 膨胀后选择恒等 ----------------
    block
        type(penning_system_t) :: sys
        type(qhw_penning_result_t) :: r1, r2
        real(dp) :: p_ref
        call init_penning_preset_he_star_ar(sys, st)
        ! 单步: P_ion 应由 Gamma(R) 在波包重叠区加权
        call qhw_penning_on_circuit(sys, 0.03_dp, 6, 1, 1.5_dp, 2.0_dp, 9.0_dp, &
                                    6.5_dp, 0.35_dp, .false., r1, st)
        p_ref = 1.0_dp - r1%p_surv
        n_tests = n_tests + 1
        if (st == 0 .and. r1%p_surv > 0.0_dp .and. r1%p_surv <= 1.0_dp .and. &
            abs(p_ref - r1%p_ion) < 1e-14_dp) then
            n_passed = n_passed + 1
            print '(A, ES10.2)', " [PASS] dilation postselection identity: p_ion(1 step) =", r1%p_ion
        else
            print '(A, ES10.2, ES10.2, I3)', " [FAIL] dilation:", r1%p_ion, r1%p_surv, st
        end if
    end block

    ! ---------------- 组 2: 时间步收敛 ----------------
    block
        type(penning_system_t) :: sys
        type(qhw_penning_result_t) :: ref, ra, rb
        real(dp) :: ea, eb
        call init_penning_preset_he_star_ar(sys, st)
        ! 穿越时间 ~ 1.5e4 a.u. (v ~ 5.8e-4 a.u., 行程 ~7 bohr)
        call qhw_penning_on_circuit(sys, 0.03_dp, 6, 96000, 2.4e4_dp, 2.0_dp, 9.0_dp, &
                                    6.5_dp, 0.35_dp, .false., ref, st)
        call qhw_penning_on_circuit(sys, 0.03_dp, 6, 6000, 2.4e4_dp, 2.0_dp, 9.0_dp, &
                                    6.5_dp, 0.35_dp, .false., ra, st)
        call qhw_penning_on_circuit(sys, 0.03_dp, 6, 12000, 2.4e4_dp, 2.0_dp, 9.0_dp, &
                                    6.5_dp, 0.35_dp, .false., rb, st)
        ea = abs(ra%p_ion - ref%p_ion)
        eb = abs(rb%p_ion - ref%p_ion)
        n_tests = n_tests + 1
        if (st == 0 .and. eb <= ea .and. eb < 5.0e-2_dp) then
            n_passed = n_passed + 1
            print '(A, ES10.2, A, ES10.2, A, ES10.2)', " [PASS] dt convergence (200 -> 400 steps):", &
                  ea, " ->", eb, "  P_ref =", ref%p_ion
        else
            print '(A, 2ES10.2)', " [FAIL] dt convergence:", ea, eb
        end if
    end block

    ! ---------------- 组 3: 与经典轨迹电离概率对表 ----------------
    block
        type(penning_system_t) :: sys
        type(penning_trajectory_result_t) :: tr
        type(qhw_penning_result_t) :: qr
        real(dp) :: p_cls
        call init_penning_preset_he_star_ar(sys, st)
        call calc_penning_trajectory_prob(sys, 0.5_dp, 0.03_dp, tr, st)
        p_cls = tr%p_ion_tot
        call qhw_penning_on_circuit(sys, 0.03_dp, 7, 48000, 2.4e4_dp, 2.0_dp, 9.5_dp, &
                                    7.0_dp, 0.45_dp, .false., qr, st)
        n_tests = n_tests + 1
        if (st == 0 .and. qr%p_ion > 0.05_dp .and. qr%p_ion < 0.999_dp .and. &
            qr%p_ion > 0.25_dp * p_cls .and. qr%p_ion < 4.0_dp * p_cls) then
            n_passed = n_passed + 1
            print '(A, ES9.2, A, ES9.2)', " [PASS] quantum vs classical P_ion:", &
                  qr%p_ion, " vs", p_cls
        else
            print '(A, 2ES10.2, I3)', " [FAIL] quantum vs classical:", qr%p_ion, p_cls, st
        end if
    end block

    ! ---------------- 组 4: 资源量级 ----------------
    block
        type(penning_system_t) :: sys
        type(qhw_penning_result_t) :: qr
        call init_penning_preset_he_star_ar(sys, st)
        call qhw_penning_on_circuit(sys, 0.03_dp, 7, 100, 1.0_dp, 2.0_dp, 9.0_dp, &
                                    6.5_dp, 0.35_dp, .true., qr, st)
        n_tests = n_tests + 1
        if (st == 0 .and. qr%n_grid == 128 .and. qr%n_qubits == 7 .and. &
            qr%n_ancilla == 2 .and. qr%n_steps == 100) then
            n_passed = n_passed + 1
            print '(A, I2, A, I2, A, I2, A, I3)', " [PASS] resources: qubits =", &
                  qr%n_qubits, "  + ancilla", qr%n_ancilla, "  grid", qr%n_grid, &
                  "  steps", qr%n_steps
        else
            print '(A, 3I4)', " [FAIL] resources:", qr%n_grid, qr%n_qubits, qr%n_ancilla
        end if
    end block

    ! ---------------- 组 5: 设备驻留路径与主机路径一致 ----------------
    block
        ! n = 4096 (达到 QHW_GPU_MIN_N): 谐振子势 + 局域宽度; 两条路径同一离散格式,
        ! 须逐项一致 (GPU 构建下比较 cuFFT 路径与主机路径; CPU 构建下 use_gpu=.true.
        ! 应优雅回退, 结果自然相同)
        integer, parameter :: ng = 4096, nsg = 120
        real(dp) :: x(ng), vg(ng), gg(ng), dr, ar_h(ng), ar_g(ng)
        complex(dp), allocatable :: psi0(:), c_h(:), c_g(:)
        complex(dp) :: ce_h, ce_g
        real(dp) :: ps_h, ps_g, pm_h, pm_g, err, ref
        integer :: i, sh, sg, cnt0, cnt1
        logical :: gpu_active

        dr = 0.05_dp
        do i = 1, ng
            x(i) = real(i - 1, dp) * dr
        end do
        vg = 0.5_dp * (x - 100.0_dp)**2
        gg = 0.004_dp * exp(-0.5_dp * ((x - 101.0_dp) / 2.0_dp)**2)
        allocate (psi0(ng))
        psi0 = exp(-((x - 100.0_dp) / 3.0_dp)**2) * cmplx(cos(2.0_dp * (x - 100.0_dp)), &
                                                          -sin(2.0_dp * (x - 100.0_dp)), kind=dp)
        psi0 = psi0 / sqrt(real(sum(abs(psi0)**2), dp))
        call qhw_complex_potential_circuit(vg, gg, psi0, dr, nsg, 60.0_dp, c_series=c_h, &
                                           absorbed_r=ar_h, p_surv=ps_h, stat=sh, mu_a0=1.0_dp, &
                                           c_end=ce_h, p_step_min=pm_h, use_gpu=.false.)
        cnt0 = gpu_fft_transform_count()
        call qhw_complex_potential_circuit(vg, gg, psi0, dr, nsg, 60.0_dp, c_series=c_g, &
                                           absorbed_r=ar_g, p_surv=ps_g, stat=sg, mu_a0=1.0_dp, &
                                           c_end=ce_g, p_step_min=pm_g, use_gpu=.true.)
        cnt1 = gpu_fft_transform_count()
        err = 0.0_dp
        if (sh /= 0 .or. sg /= 0) err = huge(err)
        err = max(err, abs(ps_g - ps_h) / max(ps_h, 1.0e-300_dp))
        err = max(err, abs(pm_g - pm_h) / max(pm_h, 1.0e-300_dp))
        err = max(err, abs(ce_g - ce_h))
        err = max(err, maxval(abs(c_g - c_h)) / max(maxval(abs(c_h)), 1.0e-300_dp))
        ref = max(maxval(abs(ar_h)), 1.0e-300_dp)
        err = max(err, maxval(abs(ar_g - ar_h)) / ref)
        if (.not. (err <= 1.0e-10_dp)) err = huge(err)     ! NaN 视为失败
        gpu_active = gpu_fft_available .and. gpu_fft_ready()
        n_tests = n_tests + 1
        if (err < 1.0e-10_dp) then
            n_passed = n_passed + 1
            print '(A, ES9.2, A, L2, A, ES9.2)', " [PASS] device-resident vs host path agree: rel diff =", err, &
                  "  (GPU path active:", gpu_active, ")  P_surv =", ps_h
        else
            print '(A, ES10.3, 2I4)', " [FAIL] device vs host path: rel diff =", err, sh, sg
        end if

        ! ---- 组 6: 设备路径确实执行 (不能靠计时推断, 用 cuFFT 变换计数直接断言) ----
        n_tests = n_tests + 1
        if (gpu_active) then
            if (sg == 0 .and. cnt1 - cnt0 == 2 * nsg) then
                n_passed = n_passed + 1
                print '(A, I4, A, I4, A)', " [PASS] device path really executed: cuFFT transforms during run =", &
                      cnt1 - cnt0, "  (expected", 2 * nsg, ")"
            else
                print '(A, I5, A, I4, A, I3)', " [FAIL] cuFFT transforms during run =", cnt1 - cnt0, &
                      "  expected", 2 * nsg, "  stat =", sg
            end if
        else
            if (cnt1 == 0) then
                n_passed = n_passed + 1
                print '(A)', " [PASS] CPU build: no cuFFT transforms counted (path check not applicable)"
            else
                print '(A, I5)', " [FAIL] CPU build reports cuFFT transforms:", cnt1
            end if
        end if
    end block

    ! ---------------- 组 7: 小网格上强制设备路径: stat = 0 且与主机一致 ----------------
    block
        integer, parameter :: ns = 256, nst = 50
        real(dp) :: xs(ns), vs(ns), gs(ns), drs, as_h(ns), as_g(ns)
        complex(dp) :: ps0(ns), ces_h, ces_g
        complex(dp), allocatable :: cs_h(:), cs_g(:)
        real(dp) :: pss_h, pss_g, pms_h, pms_g, errs, refs
        integer :: i, sts_h, sts_g

        drs = 0.8_dp
        do i = 1, ns
            xs(i) = real(i - 1, dp) * drs
        end do
        vs = 0.5_dp * (xs - 100.0_dp)**2
        gs = 0.004_dp * exp(-0.5_dp * ((xs - 101.0_dp) / 2.0_dp)**2)
        ps0 = exp(-((xs - 100.0_dp) / 3.0_dp)**2)
        ps0 = ps0 / sqrt(real(sum(abs(ps0)**2), dp))
        sts_h = -1
        sts_g = -1
        call qhw_complex_potential_circuit(vs, gs, ps0, drs, nst, 60.0_dp, c_series=cs_h, &
                                           absorbed_r=as_h, p_surv=pss_h, stat=sts_h, mu_a0=1.0_dp, &
                                           c_end=ces_h, p_step_min=pms_h, use_gpu=.false.)
        call qhw_complex_potential_circuit(vs, gs, ps0, drs, nst, 60.0_dp, c_series=cs_g, &
                                           absorbed_r=as_g, p_surv=pss_g, stat=sts_g, mu_a0=1.0_dp, &
                                           c_end=ces_g, p_step_min=pms_g, use_gpu=.true.)
        errs = 0.0_dp
        if (sts_h /= 0 .or. sts_g /= 0) errs = huge(errs)
        errs = max(errs, abs(pss_g - pss_h) / max(pss_h, 1.0e-300_dp))
        errs = max(errs, maxval(abs(cs_g - cs_h)) / max(maxval(abs(cs_h)), 1.0e-300_dp))
        refs = max(maxval(abs(as_h)), 1.0e-300_dp)
        errs = max(errs, maxval(abs(as_g - as_h)) / refs)
        if (.not. (errs <= 1.0e-10_dp)) errs = huge(errs)
        n_tests = n_tests + 1
        if (errs < 1.0e-10_dp) then
            n_passed = n_passed + 1
            print '(A, I4, A, I3, A, ES9.2)', " [PASS] forced-device at small N =", ns, "  returns stat =", sts_g, &
                  "  and matches host: rel diff =", errs
        else
            print '(A, I4, A, 2I4, A, ES10.3)', " [FAIL] forced-device at small N =", ns, "  stat =", sts_h, sts_g, &
                  "  rel diff =", errs
        end if
    end block

    print '(A, I2, A, I2, A)', "Quantum Hardware Tests: ", n_passed, " / ", n_tests, " PASSED."
    if (n_passed /= n_tests) then
        print '(A)', "FAILED: Some assertions failed!"
        stop 1
    else
        print '(A)', "SUCCESS: quantum-hardware Penning test fully PASSED (100%)."
    end if
    print '(A)', "============================================================"
end program test_quantum_hardware
