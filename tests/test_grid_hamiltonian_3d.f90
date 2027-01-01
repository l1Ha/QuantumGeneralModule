!> \brief 三维网格哈密顿量 (Kronecker 直和 + 对角势 + 和积项) 的作用与 Krylov 传播单元测试
!> \details 参照: (1) 全 Kronecker 积稠密矩阵 (作用), (2) 库的 krylov_propagate_step 作用在稠密
!!          矩阵上 (传播: 独立的 Lanczos 实现), (3) 可分离哈密顿量的解析相位 (物理).
!!          有可见设备时同样的断言在强制设备路径上再跑一遍 (设备对主机的差分 + GEMM 计数证明路径).
program test_grid_hamiltonian_3d
    use mod_constants, only: dp
    use mod_sop_hamiltonian, only: sop_apply_3d
    use mod_krylov_propagator, only: krylov_propagate_step
    use mod_linear_algebra, only: diag_symmetric_matrix
    use mod_grid_hamiltonian_3d
    use mod_gpu_fft, only: gpu_acc_build, gpu_device_present
    use mod_gpu_blas, only: gpublas_available, gpublas_gemm_count
    implicit none

    integer, parameter :: n1 = 4, n2 = 3, n3 = 2
    integer, parameter :: nt = n1 * n2 * n3
    type(grid_hamiltonian_3d_t) :: h, h_sop, h_zero, h_lev, h_stiff
    real(dp) :: hd(nt, nt)
    real(dp) :: x3(n1, n2, n3), y3(n1, n2, n3), z3(n1, n2, n3), w3(n1, n2, n3)
    real(dp) :: x1(nt), y1(nt), y1b(nt)
    complex(dp) :: psi(n1, n2, n3), psi_ref(n1, n2, n3), psi_b(n1, n2, n3), psi0(n1, n2, n3)
    complex(dp) :: phi(nt), phi_ref(nt), phi_lib(nt)
    real(dp) :: max_diff, rel_err, nrm0, nrm1, err_l, err_h, err_ref, dts, lam_dense(nt), zd(nt, nt)
    real(dp) :: stiff_drift(2)
    complex(dp) :: psi_s(12, 10, 8), psi_s0(12, 10, 8), phi_s(960)
    integer :: st_d, lib_stat, lib_mu
    real(dp) :: lib_err
    real(dp), parameter :: lam2(3) = [-0.2_dp, 0.4_dp, 0.9_dp]
    real(dp) :: evals(3), phase_re, phase_im, eval_s
    complex(dp) :: coef(3), cexp_e(3)
    integer :: i1, i2, i3, j1, j2, j3, row, col, m, k, mm, n_steps, stat, mu, mu_ref
    integer :: n_tests, n_pass, g0, g1
    logical :: on_dev
    character(len=24) :: dev_tag
    character(len=64) :: tag

    n_tests = 0
    n_pass = 0
    on_dev = gpu_acc_build .and. gpu_device_present()

    print '(A)', "=========================================================="
    print '(A)', "       GeneralModule Unit Tests: Grid Hamiltonian 3D    "
    if (on_dev) then
        print '(A)', "       device path: OpenACC GPU (forced use_gpu=.true. runs device code)"
    else
        print '(A)', "       device path: none (host only; use_gpu=.true. falls back to host)"
    end if
    ! 标签里写明 use_gpu=.true. 实际走到了哪里: 五套构建断言数相同 (CPU 构建上这些断言检验的是回落路径)
    dev_tag = merge(" [device path active]", " [fell back to host] ", on_dev)
    print '(A)', "=========================================================="

    ! --------------------------------------------------------------------------
    ! Test 1: 初始化、缺省 (H = 0) 与作用
    ! --------------------------------------------------------------------------
    n_tests = n_tests + 1
    call init_grid_hamiltonian_3d(h_zero, n1, n2, n3)
    call init_grid_hamiltonian_3d(h, n1, n2, n3, n_sop_terms=2)
    if (h_zero%initialized .and. h_zero%n1 == n1 .and. h_zero%n2 == n2 .and. h_zero%n3 == n3 .and. &
        h%n_sop_terms == 2 .and. h%sop%n_terms == 2 .and. h_zero%sop%n_terms == 1) then
        print '(A)', " [PASS] init: grid sizes, SOP term count (0 terms -> one zero-coefficient term)"
        n_pass = n_pass + 1
    else
        print '(A)', " [FAIL] init"
    end if

    call fill(x3, 1)
    call grid_h_apply_3d(h_zero, x3, y3, use_gpu=.false.)
    max_diff = maxval(abs(y3))
    n_tests = n_tests + 1
    if (max_diff == 0.0_dp) then
        print '(A)', " [PASS] H = 0 (freshly initialised): y = 0 exactly (host)"
        n_pass = n_pass + 1
    else
        print '(A,F12.3,A)', " [FAIL] H = 0 host: max|y| =", max_diff
    end if
    call grid_h_apply_3d(h_zero, x3, y3, use_gpu=.true.)
    max_diff = maxval(abs(y3))
    n_tests = n_tests + 1
    if (max_diff == 0.0_dp) then
        print '(A)', " [PASS] H = 0: y = 0 exactly (use_gpu=.true.)"
        n_pass = n_pass + 1
    else
        print '(A,F12.3,A)', " [FAIL] H = 0 forced-device: max|y| =", max_diff
    end if

    ! --------------------------------------------------------------------------
    ! 填入: 对称的一维算符 + 对角势 + 2 个和积项 (因子也取对称, H 实对称是 Krylov 传播的前提),
    !!      并构造稠密 Kronecker 参照
    ! --------------------------------------------------------------------------
    do j1 = 1, n1; do i1 = 1, n1
        h%t1(i1, j1) = 0.3_dp * cos(0.7_dp * real(i1 + j1, dp)) + merge(0.2_dp * i1, 0.0_dp, i1 == j1)
    end do; end do
    do j2 = 1, n2; do i2 = 1, n2
        h%t2(i2, j2) = -0.25_dp * sin(1.3_dp * real(i2 * j2, dp)) + merge(0.1_dp * i2, 0.0_dp, i2 == j2)
    end do; end do
    do j3 = 1, n3; do i3 = 1, n3
        h%t3(i3, j3) = 0.45_dp * cos(2.1_dp * real(i3 + j3, dp))
    end do; end do
    do i3 = 1, n3; do i2 = 1, n2; do i1 = 1, n1
        h%vpot(i1, i2, i3) = 0.1_dp * real(i1 * i2 * i3, dp) - 0.05_dp * real(i1 + 2 * i2 - i3, dp)
    end do; end do; end do
    h%has_t1 = .true.
    h%has_t2 = .true.
    h%has_t3 = .true.
    h%has_pot = .true.
    h%sop%coeffs(1) = 1.5_dp
    do j1 = 1, n1; do i1 = 1, n1
        h%sop%h1(1)%mat(i1, j1) = 0.1_dp * real(i1 + j1, dp) * merge(1.0_dp, 0.7_dp, i1 == j1)
    end do; end do
    do j2 = 1, n2; do i2 = 1, n2
        h%sop%h2(1)%mat(i2, j2) = 0.2_dp * real(i2 * j2 - 1, dp)
    end do; end do
    do j3 = 1, n3; do i3 = 1, n3
        h%sop%h3(1)%mat(i3, j3) = 0.15_dp * real(2 * i3 + 2 * j3, dp)
    end do; end do
    h%sop%coeffs(2) = -0.8_dp
    do j1 = 1, n1; do i1 = 1, n1
        h%sop%h1(2)%mat(i1, j1) = 0.05_dp * real(i1 * j1, dp)
    end do; end do
    do j2 = 1, n2; do i2 = 1, n2
        h%sop%h2(2)%mat(i2, j2) = 0.12_dp * real(i2 + j2, dp)
    end do; end do
    do j3 = 1, n3; do i3 = 1, n3
        h%sop%h3(2)%mat(i3, j3) = 0.08_dp * real(i3 * j3 - 2, dp)
    end do; end do
    call build_dense(h, hd)
    max_diff = maxval(abs(hd - transpose(hd)))
    n_tests = n_tests + 1
    if (max_diff < 1.0e-15_dp) then
        print '(A)', " [PASS] reference Hamiltonian is real symmetric (Lanczos precondition)"
        n_pass = n_pass + 1
    else
        print '(A,E12.3,A)', " [FAIL] reference H not symmetric: max asymmetry ", max_diff
    end if

    ! --------------------------------------------------------------------------
    ! Test 2-4: 作用 vs 稠密 Kronecker 参照 (主机 / 强制设备), 线性性
    ! --------------------------------------------------------------------------
    call fill(x3, 2)
    call flatten(x3, x1)
    call grid_h_apply_3d(h, x3, y3, use_gpu=.false.)
    call flatten(y3, y1)
    y1b = matmul(hd, x1)
    call report_diff("apply (t1+t2+t3+V+SOP) vs dense Kronecker (host)", y1, y1b, 1.0e-13_dp)

    call grid_h_apply_3d(h, x3, z3, use_gpu=.true.)
    call flatten(z3, y1)
    call report_diff("apply vs dense Kronecker (use_gpu=.true.)", y1, y1b, 1.0e-13_dp)
    call flatten(z3, y1)
    call flatten(y3, y1b)
    call report_diff("apply: forced-device path vs host path", y1, y1b, 5.0e-14_dp)

    call fill(z3, 5)
    call grid_h_apply_3d(h, z3, w3, use_gpu=.false.)
    x3 = x3 + z3
    call grid_h_apply_3d(h, x3, z3, use_gpu=.false.)
    z3 = z3 - y3 - w3
    n_tests = n_tests + 1
    max_diff = maxval(abs(z3))
    if (max_diff < 1.0e-14_dp) then
        print '(A)', " [PASS] linearity: H(x + y) = Hx + Hy"
        n_pass = n_pass + 1
    else
        print '(A,E12.3,A)', " [FAIL] linearity: max diff ", max_diff
    end if

    ! 单项逐一 (每个 has_* 开关单独打开): 覆盖 overwrite / accumulate 的每条分支
    do k = 1, 5
        h_sop = h
        h_sop%has_t1 = (k == 1)
        h_sop%has_t2 = (k == 2)
        h_sop%has_t3 = (k == 3)
        h_sop%has_pot = (k == 4)
        if (k == 5) then
            h_sop%has_t1 = .false.
            h_sop%has_t2 = .false.
            h_sop%has_t3 = .false.
            h_sop%has_pot = .false.
        else
            h_sop%sop%coeffs = 0.0_dp                  ! 其余项排除: 系数清零即不参与
        end if
        call build_dense(h_sop, hd)
        call fill(x3, 3 + k)
        call flatten(x3, x1)
        y1b = matmul(hd, x1)
        call grid_h_apply_3d(h_sop, x3, y3, use_gpu=.false.)
        call flatten(y3, y1)
        write (tag, '(A,I0,A)') "term ", k, " alone vs dense (host)"
        call report_diff(trim(tag), y1, y1b, 1.0e-13_dp)
        call grid_h_apply_3d(h_sop, x3, z3, use_gpu=.true.)
        call flatten(z3, y1)
        write (tag, '(A,I0,A)') "term ", k, " alone vs dense (use_gpu=.true.)"
        call report_diff(trim(tag), y1, y1b, 1.0e-13_dp)
    end do
    call build_dense(h, hd)
    call destroy_grid_hamiltonian_3d(h_sop)

    ! 只有和积项时与 sop_apply_3d 一致
    call init_grid_hamiltonian_3d(h_sop, n1, n2, n3, n_sop_terms=2)
    h_sop%sop%coeffs = h%sop%coeffs
    h_sop%sop%h1 = h%sop%h1
    h_sop%sop%h2 = h%sop%h2
    h_sop%sop%h3 = h%sop%h3
    call fill(x3, 11)
    call grid_h_apply_3d(h_sop, x3, y3, use_gpu=.false.)
    call sop_apply_3d(h_sop%sop, x3, w3)
    call flatten(y3, y1)
    call flatten(w3, y1b)
    call report_diff("SOP-only Hamiltonian equals sop_apply_3d (host)", y1, y1b, 1.0e-14_dp)
    call destroy_grid_hamiltonian_3d(h_sop)

    ! --------------------------------------------------------------------------
    ! Test 5: Krylov 传播 vs 库的 krylov_propagate_step 作用在稠密矩阵上
    ! --------------------------------------------------------------------------
    dts = 0.37_dp
    mm = 12
    call fill_c(psi, 7)
    psi0 = psi
    call flatten_c(psi0, phi)
    call krylov_propagate_step(phi, dts, 30, h_mult_dense, err_ref, mu_ref, stat)
    phi_ref = phi
    psi = psi0
    call grid_h_krylov_step_3d(h, psi, dts, 30, err_l, mu, stat, use_gpu=.false.)
    call flatten_c(psi, phi)
    call report_cdiff("Krylov step (m=30) vs library krylov_propagate_step on dense H (host)", phi, phi_ref, 1.0e-12_dp)
    n_tests = n_tests + 1
    if (stat == GRID3D_OK .and. mu == mu_ref) then
        print '(A,I0,A,I0,A)', " [PASS] status OK, m_used = ", mu, " (library: ", mu_ref, ")"
        n_pass = n_pass + 1
    else
        print '(A,I0,A,I0,A,I0,A)', " [FAIL] status / m_used: stat = ", stat, " m_used = ", mu, " library ", mu_ref
    end if

    ! 范数守恒 (精确到舍入)
    nrm0 = sqrt(sum(abs(psi0)**2))
    nrm1 = sqrt(sum(abs(psi)**2))
    n_tests = n_tests + 1
    if (abs(nrm1 - nrm0) < 1.0e-13_dp * nrm0) then
        print '(A)', " [PASS] norm conservation (host Krylov step)"
        n_pass = n_pass + 1
    else
        print '(A,E12.3,A,E12.3,A)', " [FAIL] norm: ", nrm0, " -> ", nrm1
    end if

    ! 强制设备路径: 与主机结果差分 + (cuBLAS 构建下) GEMM 计数证明路径真的执行
    psi = psi0
    g0 = gpublas_gemm_count()
    call grid_h_krylov_step_3d(h, psi, dts, 30, err_l, mu, stat, use_gpu=.true.)
    g1 = gpublas_gemm_count()
    call flatten_c(psi, phi)
    call report_cdiff("Krylov step vs library dense reference (use_gpu=.true.)", phi, phi_ref, 1.0e-12_dp)
    n_tests = n_tests + 1
    if (on_dev .and. gpublas_available) then
        if (g1 - g0 >= 30) then
            print '(A,I0,A)', " [PASS] device Krylov step executed cuBLAS: gemm calls +", g1 - g0
            n_pass = n_pass + 1
        else
            print '(A,I0,A)', " [FAIL] device path not proven: gemm calls +", g1 - g0
        end if
    else
        print '(A,I0,A)', " [PASS] cuBLAS path not applicable here (no device or no cuBLAS); gemm calls +", g1 - g0
        n_pass = n_pass + 1
    end if

    ! 多步轨迹: propagate(n) = n 次单步 = 库 n 次
    n_steps = 7
    psi = psi0
    call grid_h_krylov_propagate_3d(h, psi, dts, mm, n_steps, err_l, stat, use_gpu=.false.)
    psi_b = psi0
    do k = 1, n_steps
        call grid_h_krylov_step_3d(h, psi_b, dts, mm, stat=stat)
    end do
    call flatten_c(psi, phi)
    call flatten_c(psi_b, phi_ref)
    call report_cdiff("propagate(7 steps) equals 7 single steps (host)", phi, phi_ref, 1.0e-14_dp)
    call flatten_c(psi0, phi)
    do k = 1, n_steps
        call krylov_propagate_step(phi, dts, mm, h_mult_dense, err_ref, mu_ref, stat)
    end do
    call report_cdiff("propagate(7 steps) vs library dense reference (host)", phi, phi_ref, 1.0e-12_dp)

    ! 独立的精确参照: 稠密 H 全对角化, psi(t) = Z exp(-i lam t) Z^T psi0 (与任何 Lanczos 实现无关)
    call diag_symmetric_matrix(nt, hd, lam_dense, zd, st_d)
    n_tests = n_tests + 1
    if (st_d == 0) then
        print '(A)', " [PASS] dense diagonalisation of the reference H (exact propagator available)"
        n_pass = n_pass + 1
    else
        print '(A,I0,A)', " [FAIL] dense diagonalisation failed: stat = ", st_d
    end if
    call flatten_c(psi0, phi)
    phi_ref = matmul(zd, exp(-cmplx(0.0_dp, 7 * dts, kind=dp) * lam_dense) * matmul(transpose(zd), phi))
    psi = psi0
    call grid_h_krylov_propagate_3d(h, psi, dts, mm, 7, err_l, stat, use_gpu=.false.)
    call flatten_c(psi, phi)
    call report_cdiff("propagate(7 steps, m=12) vs EXACT dense matrix exponential (host)", phi, phi_ref, 1.0e-11_dp)
    psi = psi0
    call grid_h_krylov_propagate_3d(h, psi, dts, mm, 7, err_l, stat, use_gpu=.true.)
    call flatten_c(psi, phi)
    call report_cdiff("propagate(7 steps, m=12) vs EXACT dense matrix exponential (use_gpu=.true.)", phi, phi_ref, 1.0e-11_dp)

    psi = psi0
    call grid_h_krylov_propagate_3d(h, psi, dts, mm, n_steps, err_l, stat, use_gpu=.true.)
    call flatten_c(psi, phi)
    call flatten_c(psi0, phi_lib)
    do k = 1, n_steps
        call krylov_propagate_step(phi_lib, dts, mm, h_mult_dense, err_ref, mu_ref, stat)
    end do
    call report_cdiff("propagate(7 steps) vs library dense reference (use_gpu=.true.)", phi, phi_lib, 1.0e-12_dp)

    ! 误差估计随 m 下降, 且解收敛到同一极限
    call grid_h_krylov_step_3d(h, psi0, 2.0_dp, 4, err_l, mu, stat, use_gpu=.false.)
    call grid_h_krylov_step_3d(h, psi0, 2.0_dp, 12, err_h, mu, stat, use_gpu=.false.)
    n_tests = n_tests + 1
    if (err_h < 0.01_dp * err_l) then
        print '(A,E10.3,A,E10.3,A)', " [PASS] error estimate decreases with m: err(4) = ", err_l, "  err(12) = ", err_h
        n_pass = n_pass + 1
    else
        print '(A,E10.3,A,E10.3,A)', " [FAIL] error estimate: err(4) = ", err_l, "  err(12) = ", err_h
    end if

    ! --------------------------------------------------------------------------
    ! Test 6: 零哈密顿量 -> 恒等传播
    ! --------------------------------------------------------------------------
    psi = psi0
    call grid_h_krylov_propagate_3d(h_zero, psi, dts, mm, n_steps, err_l, stat, use_gpu=.false.)
    call flatten_c(psi, phi)
    call flatten_c(psi0, phi_ref)
    call report_cdiff("H = 0: propagation is the identity (host)", phi, phi_ref, 1.0e-15_dp)
    psi = psi0
    call grid_h_krylov_propagate_3d(h_zero, psi, dts, mm, n_steps, err_l, stat, use_gpu=.true.)
    call flatten_c(psi, phi)
    call report_cdiff("H = 0: propagation is the identity (use_gpu=.true.)" // dev_tag, phi, phi_ref, 1.0e-15_dp)

    ! --------------------------------------------------------------------------
    ! Test 7: 物理: 可分离哈密顿量的乘积本征态, 解析相位
    !!          t1 = C diag(0.3, -0.7, 1.1, 2.0) C^T (C = 4 阶 Hadamard / 2, 对称正交),
    !!          t2 = diag(-0.2, 0.4, 0.9), t3 = [[0, 0.5], [0.5, 0]];
    !!          三个乘积本征态的复叠加 -> psi(t) = sum c_k e^{-i E_k t} psi_k (不变子空间, 精确)
    ! --------------------------------------------------------------------------
    call init_grid_hamiltonian_3d(h_lev, n1, n2, n3)
    ! lam2 / lam3: t2、t3 的本征值 (t2 取基矢为本征向量, t3 的本征向量为 (1,+-1)/sqrt2)
    call hadamard_t1(h_lev%t1)
    do j2 = 1, n2; do i2 = 1, n2
        h_lev%t2(i2, j2) = merge(lam2(i2), 0.0_dp, i2 == j2)
    end do; end do
    h_lev%t3 = reshape([0.0_dp, 0.5_dp, 0.5_dp, 0.0_dp], [n3, n3])
    h_lev%has_t1 = .true.
    h_lev%has_t2 = .true.
    h_lev%has_t3 = .true.
    ! (p, q, r): t1 的本征向量编号、t2 的基矢编号、t3 的本征向量编号 (+ 为 (1,1)/sqrt2)
    evals = [0.3_dp - 0.2_dp + 0.5_dp, 2.0_dp + 0.9_dp - 0.5_dp, -0.7_dp + 0.4_dp + 0.5_dp]
    coef = cmplx([0.5_dp, -0.3_dp, 0.6_dp], [0.2_dp, 0.4_dp, -0.1_dp], kind=dp)
    coef = coef / sqrt(sum(abs(coef)**2))
    psi = 0
    do i3 = 1, n3; do i2 = 1, n2; do i1 = 1, n1
        psi(i1, i2, i3) = coef(1) * had_row(i1, 1) * merge(1.0_dp, 0.0_dp, i2 == 1) * sgn(i3, 1) &
                         + coef(2) * had_row(i1, 4) * merge(1.0_dp, 0.0_dp, i2 == 3) * sgn(i3, 2) &
                         + coef(3) * had_row(i1, 2) * merge(1.0_dp, 0.0_dp, i2 == 2) * sgn(i3, 1)
    end do; end do; end do
    psi0 = psi
    dts = 1.3_dp
    cexp_e = exp(-cmplx(0.0_dp, evals, kind=dp) * dts)
    psi_ref = 0
    do i3 = 1, n3; do i2 = 1, n2; do i1 = 1, n1
        psi_ref(i1, i2, i3) = coef(1) * cexp_e(1) * had_row(i1, 1) * merge(1.0_dp, 0.0_dp, i2 == 1) * sgn(i3, 1) &
                            + coef(2) * cexp_e(2) * had_row(i1, 4) * merge(1.0_dp, 0.0_dp, i2 == 3) * sgn(i3, 2) &
                            + coef(3) * cexp_e(3) * had_row(i1, 2) * merge(1.0_dp, 0.0_dp, i2 == 2) * sgn(i3, 1)
    end do; end do; end do
    call grid_h_krylov_step_3d(h_lev, psi, dts, 10, err_l, mu, stat, use_gpu=.false.)
    call flatten_c(psi, phi)
    call flatten_c(psi_ref, phi_ref)
    call report_cdiff("separable H, 3 product eigenstates: analytic phases (host)", phi, phi_ref, 1.0e-13_dp)
    n_tests = n_tests + 1
    if (mu == 3 .and. err_l < 1.0e-12_dp) then
        print '(A,I0,A,E10.3,A)', " [PASS] invariant subspace found: m_used = ", mu, "  err_est = ", err_l
        n_pass = n_pass + 1
    else
        print '(A,I0,A,E10.3,A)', " [FAIL] expected m_used = 3 with tiny error, got ", mu, "  err_est = ", err_l
    end if
    psi = psi0
    call grid_h_krylov_step_3d(h_lev, psi, dts, 10, err_l, mu, stat, use_gpu=.true.)
    call flatten_c(psi, phi)
    call report_cdiff("separable H, analytic phases (use_gpu=.true.)" // dev_tag, phi, phi_ref, 1.0e-13_dp)

    ! 纯相位: 单个本征态只获得一个全局相位 (实部 / 虚部分解的检验)
    coef = cmplx(1.0_dp, 0.0_dp, kind=dp)
    psi = 0
    do i3 = 1, n3; do i2 = 1, n2; do i1 = 1, n1
        psi(i1, i2, i3) = had_row(i1, 3) * merge(1.0_dp, 0.0_dp, i2 == 2) * sgn(i3, 2)
    end do; end do; end do
    psi0 = psi
    call grid_h_krylov_step_3d(h_lev, psi, 0.9_dp, 10, err_l, mu, stat, use_gpu=.false.)
    phase_re = real(sum(conjg(psi0) * psi), dp)
    phase_im = aimag(sum(conjg(psi0) * psi))
    eval_s = (1.1_dp + 0.4_dp - 0.5_dp) * 0.9_dp          ! t1 第 3 个本征值, t2 = e_2, t3 的 (-) 支
    max_diff = sqrt((phase_re - cos(eval_s))**2 + (phase_im + sin(eval_s))**2)
    n_tests = n_tests + 1
    if (max_diff < 1.0e-13_dp .and. mu == 1) then
        print '(A,F8.4,A,F8.4,A)', " [PASS] single eigenstate: <psi|psi(t)> = exp(-i E dt) (cos, sin) = ", phase_re, ",", phase_im
        n_pass = n_pass + 1
    else
        print '(A,E12.3,A,I0,A)', " [FAIL] analytic phase: diff ", max_diff, " m_used ", mu
    end if

    ! --------------------------------------------------------------------------
    ! Test 7b: 刚性哈密顿量上故意不收敛 —— 范数仍守恒 (复 Hermitian Lanczos 的幺正性与收敛无关)
    !!          12 x 10 x 8 网格, 一维算符 = 200 * 有限差分拉普拉斯 (谱宽 ~1600), 随机复初态, dt = 0.5, m = 5
    ! --------------------------------------------------------------------------
    call init_grid_hamiltonian_3d(h_stiff, 12, 10, 8)
    call fill_fd_laplacian(h_stiff%t1, 200.0_dp)
    call fill_fd_laplacian(h_stiff%t2, 150.0_dp)
    call fill_fd_laplacian(h_stiff%t3, 100.0_dp)
    h_stiff%has_t1 = .true.
    h_stiff%has_t2 = .true.
    h_stiff%has_t3 = .true.
    call fill_c(psi_s, 17)
    psi_s = psi_s / sqrt(sum(abs(psi_s)**2))
    psi_s0 = psi_s
    call grid_h_krylov_propagate_3d(h_stiff, psi_s, 0.5_dp, 5, 50, err_l, stat, use_gpu=.false.)
    stiff_drift(1) = abs(sqrt(sum(abs(psi_s)**2)) - 1.0_dp)
    n_tests = n_tests + 1
    if (err_l > 1.0_dp) then
        print '(A,ES9.2,A)', " [PASS] stiff grid, m = 5: propagation is deliberately UNCONVERGED (err_est = ", err_l, ")"
        n_pass = n_pass + 1
    else
        print '(A,ES9.2,A)', " [FAIL] expected an unconverged regime, err_est = ", err_l
    end if
    n_tests = n_tests + 1
    if (stiff_drift(1) < 1.0e-12_dp) then
        print '(A,ES9.2,A)', " [PASS] ... yet the norm is conserved over 50 steps: drift = ", stiff_drift(1), " (host)"
        n_pass = n_pass + 1
    else
        print '(A,ES9.2,A)', " [FAIL] norm drift on the stiff grid (host): ", stiff_drift(1)
    end if
    psi_s = psi_s0
    call grid_h_krylov_propagate_3d(h_stiff, psi_s, 0.5_dp, 5, 50, err_l, stat, use_gpu=.true.)
    stiff_drift(2) = abs(sqrt(sum(abs(psi_s)**2)) - 1.0_dp)
    n_tests = n_tests + 1
    if (stiff_drift(2) < 1.0e-12_dp) then
        print '(A,ES9.2,A)', " [PASS] ... yet the norm is conserved over 50 steps: drift = ", stiff_drift(2), " (use_gpu=.true." // dev_tag // ")"
        n_pass = n_pass + 1
    else
        print '(A,ES9.2,A)', " [FAIL] norm drift on the stiff grid (use_gpu=.true.): ", stiff_drift(2)
    end if
    ! 信息 (不断言): 库的通用传播器把实部 / 虚部分别放进各自的 Krylov 空间, 同一不收敛区间的范数漂移
    do k = 1, 960
        phi_s(k) = psi_s0(1 + mod(k - 1, 12), 1 + mod((k - 1) / 12, 10), 1 + (k - 1) / 120)
    end do
    do k = 1, 50
        call krylov_propagate_step(phi_s, 0.5_dp, 5, h_mult_stiff, lib_err, lib_mu, lib_stat)
    end do
    print '(A,ES9.2,A)', " [info] same unconverged regime through the library split real/imag propagator: norm drift = ", &
        abs(sqrt(sum(abs(phi_s)**2)) - 1.0_dp)
    call destroy_grid_hamiltonian_3d(h_stiff)

    ! --------------------------------------------------------------------------
    ! Test 8: 状态码
    ! --------------------------------------------------------------------------
    call grid_h_krylov_step_3d(h, psi, dts, 0, err_l, mu, stat, use_gpu=.false.)
    n_tests = n_tests + 1
    if (stat == GRID3D_ERR_KRYLOV) then
        print '(A)', " [PASS] m_krylov = 0 -> GRID3D_ERR_KRYLOV"
        n_pass = n_pass + 1
    else
        print '(A,I0,A)', " [FAIL] m_krylov = 0: stat = ", stat
    end if
    call grid_h_krylov_step_3d(h, psi, dts, 65, err_l, mu, stat, use_gpu=.false.)
    n_tests = n_tests + 1
    if (stat == GRID3D_ERR_KRYLOV) then
        print '(A)', " [PASS] m_krylov > MAX_KRYLOV -> GRID3D_ERR_KRYLOV"
        n_pass = n_pass + 1
    else
        print '(A,I0,A)', " [FAIL] m_krylov = 65: stat = ", stat
    end if
    psi = psi0
    call grid_h_krylov_step_3d(h_zero, psi, dts, 0, err_l, mu, stat, use_gpu=.true.)
    call flatten_c(psi, phi)
    call flatten_c(psi0, phi_ref)
    max_diff = maxval(abs(phi - phi_ref))
    n_tests = n_tests + 1
    if (stat == GRID3D_ERR_KRYLOV .and. max_diff == 0.0_dp) then
        print '(A)', " [PASS] invalid m: psi untouched (also on the device dispatch)"
        n_pass = n_pass + 1
    else
        print '(A,I0,A,E12.3,A)', " [FAIL] invalid m: stat = ", stat, " max diff ", max_diff
    end if
    n_steps = 0
    call grid_h_krylov_propagate_3d(h, psi, dts, mm, n_steps, err_l, stat, use_gpu=.true.)
    call flatten_c(psi, phi)
    max_diff = maxval(abs(phi - phi_ref))
    n_tests = n_tests + 1
    if (stat == GRID3D_OK .and. max_diff == 0.0_dp .and. err_l == 0.0_dp) then
        print '(A)', " [PASS] n_steps = 0: no-op, stat OK"
        n_pass = n_pass + 1
    else
        print '(A,I0,A,E12.3,A)', " [FAIL] n_steps = 0: stat = ", stat, " max diff ", max_diff
    end if

    ! --------------------------------------------------------------------------
    print '(A)', "----------------------------------------------------------"
    print '(A,I0,A,I0,A,I0)', " Total tests: ", n_tests, "  Passed: ", n_pass, " / ", n_tests
    if (n_pass == n_tests) then
        print '(A)', " ALL TESTS PASSED"
    else
        print '(A,I0,A)', " FAILURES: ", n_tests - n_pass
        stop 1
    end if
    call destroy_grid_hamiltonian_3d(h)
    call destroy_grid_hamiltonian_3d(h_zero)
    call destroy_grid_hamiltonian_3d(h_lev)

contains

    ! ---- 确定性的伪随机填充 ----
    subroutine fill(a, seed)
        real(dp), intent(out) :: a(:, :, :)
        integer, intent(in) :: seed
        integer :: i, j, k
        do k = 1, size(a, 3); do j = 1, size(a, 2); do i = 1, size(a, 1)
            a(i, j, k) = sin(0.37_dp * real(i + 11 * j + 23 * k + 7 * seed, dp)) &
                       + 0.5_dp * cos(1.7_dp * real(3 * i - 5 * j + 2 * k + seed, dp))
        end do; end do; end do
    end subroutine fill

    subroutine fill_c(a, seed)
        complex(dp), intent(out) :: a(:, :, :)
        integer, intent(in) :: seed
        integer :: i, j, k
        do k = 1, size(a, 3); do j = 1, size(a, 2); do i = 1, size(a, 1)
            a(i, j, k) = cmplx(sin(0.41_dp * real(i + 13 * j + 29 * k + seed, dp)), &
                               cos(0.23_dp * real(7 * i + 3 * j - k + seed, dp)), kind=dp)
        end do; end do; end do
    end subroutine fill_c

    ! ---- 展平 / 复原 (列主序: idx = i1 + n1*(i2-1) + n1*n2*(i3-1)) ----
    pure integer function idx(i1, i2, i3)
        integer, intent(in) :: i1, i2, i3
        idx = i1 + n1 * (i2 - 1) + n1 * n2 * (i3 - 1)
    end function idx

    subroutine flatten(a3, a1)
        real(dp), intent(in) :: a3(:, :, :)
        real(dp), intent(out) :: a1(:)
        integer :: i, j, k
        do k = 1, n3; do j = 1, n2; do i = 1, n1
            a1(idx(i, j, k)) = a3(i, j, k)
        end do; end do; end do
    end subroutine flatten

    subroutine flatten_c(a3, a1)
        complex(dp), intent(in) :: a3(:, :, :)
        complex(dp), intent(out) :: a1(:)
        integer :: i, j, k
        do k = 1, n3; do j = 1, n2; do i = 1, n1
            a1(idx(i, j, k)) = a3(i, j, k)
        end do; end do; end do
    end subroutine flatten_c

    ! ---- 稠密 Kronecker 参照 ----
    subroutine build_dense(hh, d)
        type(grid_hamiltonian_3d_t), intent(in) :: hh
        real(dp), intent(out) :: d(:, :)
        real(dp) :: val
        integer :: a, b, c, p, q, r, t
        d = 0.0_dp
        do c = 1, n3; do b = 1, n2; do a = 1, n1
            row = idx(a, b, c)
            do r = 1, n3; do q = 1, n2; do p = 1, n1
                col = idx(p, q, r)
                val = 0.0_dp
                if (hh%has_t1) val = val + hh%t1(a, p) * dlt(b, q) * dlt(c, r)
                if (hh%has_t2) val = val + dlt(a, p) * hh%t2(b, q) * dlt(c, r)
                if (hh%has_t3) val = val + dlt(a, p) * dlt(b, q) * hh%t3(c, r)
                if (hh%has_pot) val = val + dlt(a, p) * dlt(b, q) * dlt(c, r) * hh%vpot(a, b, c)
                do t = 1, hh%n_sop_terms
                    val = val + hh%sop%coeffs(t) * hh%sop%h1(t)%mat(a, p) * hh%sop%h2(t)%mat(b, q) * &
                          hh%sop%h3(t)%mat(c, r)
                end do
                d(row, col) = val
            end do; end do; end do
        end do; end do; end do
    end subroutine build_dense

    pure real(dp) function dlt(i, j)
        integer, intent(in) :: i, j
        dlt = merge(1.0_dp, 0.0_dp, i == j)
    end function dlt

    subroutine fill_fd_laplacian(t, scale)
        real(dp), intent(out) :: t(:, :)
        real(dp), intent(in) :: scale
        integer :: a, b
        do b = 1, size(t, 2); do a = 1, size(t, 1)
            t(a, b) = 0.0_dp
            if (a == b) t(a, b) = 2.0_dp * scale
            if (abs(a - b) == 1) t(a, b) = -scale
        end do; end do
    end subroutine fill_fd_laplacian

    !> 刚性哈密顿量作用 (供库的传播器做信息性对照): 三个有限差分拉普拉斯的直和
    subroutine h_mult_stiff(v_in, v_out)
        real(dp), intent(in) :: v_in(:)
        real(dp), intent(out) :: v_out(:)
        real(dp) :: t1(12, 12), t2(10, 10), t3(8, 8), x3(12, 10, 8), y3(12, 10, 8)
        integer :: a, b, c
        call fill_fd_laplacian(t1, 200.0_dp)
        call fill_fd_laplacian(t2, 150.0_dp)
        call fill_fd_laplacian(t3, 100.0_dp)
        do c = 1, 8; do b = 1, 10; do a = 1, 12
            x3(a, b, c) = v_in(a + 12 * (b - 1) + 120 * (c - 1))
        end do; end do; end do
        do c = 1, 8; do b = 1, 10; do a = 1, 12
            y3(a, b, c) = sum(t1(a, :) * x3(:, b, c)) + sum(t2(b, :) * x3(a, :, c)) + sum(t3(c, :) * x3(a, b, :))
        end do; end do; end do
        do c = 1, 8; do b = 1, 10; do a = 1, 12
            v_out(a + 12 * (b - 1) + 120 * (c - 1)) = y3(a, b, c)
        end do; end do; end do
    end subroutine h_mult_stiff

    !> 库的 krylov_propagate_step 的矩阵-向量回调: 稠密矩阵 (与被测模块完全独立的传播实现)
    subroutine h_mult_dense(v_in, v_out)
        real(dp), intent(in) :: v_in(:)
        real(dp), intent(out) :: v_out(:)
        v_out = matmul(hd, v_in)
    end subroutine h_mult_dense

    ! ---- Hadamard 本征向量 ----
    pure real(dp) function had_row(i, col)
        integer, intent(in) :: i, col
        real(dp), parameter :: hc(4, 4) = reshape([1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, &
                                                   1.0_dp, -1.0_dp, 1.0_dp, -1.0_dp, &
                                                   1.0_dp, 1.0_dp, -1.0_dp, -1.0_dp, &
                                                   1.0_dp, -1.0_dp, -1.0_dp, 1.0_dp], [4, 4])
        had_row = 0.5_dp * hc(i, col)
    end function had_row

    !> which = 1: (1, 1)/sqrt2 (t3 本征值 +0.5);  which = 2: (1, -1)/sqrt2 (本征值 -0.5)
    pure real(dp) function sgn(i, which)
        integer, intent(in) :: i, which
        sgn = merge(1.0_dp, -1.0_dp, (i == 1) .or. (which == 1)) / sqrt(2.0_dp)
    end function sgn

    subroutine hadamard_t1(t)
        real(dp), intent(out) :: t(:, :)
        real(dp), parameter :: lam(4) = [0.3_dp, -0.7_dp, 1.1_dp, 2.0_dp]
        integer :: i, j, p
        do j = 1, 4; do i = 1, 4
            t(i, j) = 0.0_dp
            do p = 1, 4
                t(i, j) = t(i, j) + had_row(i, p) * lam(p) * had_row(j, p)
            end do
        end do; end do
    end subroutine hadamard_t1

    ! ---- 断言打印 ----
    subroutine report_diff(label, a, b, tol)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: a(:), b(:)
        real(dp), intent(in) :: tol
        real(dp) :: scale
        n_tests = n_tests + 1
        scale = max(sqrt(sum(b**2)), tiny(1.0_dp))
        rel_err = sqrt(sum((a - b)**2)) / scale
        if (rel_err < tol) then
            print '(A,E10.3,A)', " [PASS] ", rel_err, "  " // label
            n_pass = n_pass + 1
        else
            print '(A,E10.3,A)', " [FAIL] ", rel_err, "  " // label // "  (tol " // trim(fmt_e(tol)) // ")"
        end if
    end subroutine report_diff

    subroutine report_cdiff(label, a, b, tol)
        character(len=*), intent(in) :: label
        complex(dp), intent(in) :: a(:), b(:)
        real(dp), intent(in) :: tol
        real(dp) :: scale
        n_tests = n_tests + 1
        scale = max(sqrt(sum(abs(b)**2)), tiny(1.0_dp))
        rel_err = sqrt(sum(abs(a - b)**2)) / scale
        if (rel_err < tol) then
            print '(A,E10.3,A)', " [PASS] ", rel_err, "  " // label
            n_pass = n_pass + 1
        else
            print '(A,E10.3,A)', " [FAIL] ", rel_err, "  " // label // "  (tol " // trim(fmt_e(tol)) // ")"
        end if
    end subroutine report_cdiff

    character(len=10) function fmt_e(v)
        real(dp), intent(in) :: v
        write (fmt_e, '(E9.2)') v
    end function fmt_e

end program test_grid_hamiltonian_3d
