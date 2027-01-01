!> \brief 示例 37: 三维网格哈密顿量的 Krylov 传播 —— 三模耦合振子的振动光谱
!> \details H = sum_i T_i (x) I (x) I + V(q1,q2,q3) + lam q1 (x) q2 (x) q3, 坐标 sinc-DVR
!!          (动能稠密、势对角、耦合是一个和积项), 全部装进一个 grid_hamiltonian_3d_t;
!!          作用只做"沿一个维度的矩阵收缩", 不构造 n^3 x n^3 稠密矩阵。
!!          1. 一维自检: 各模的 DVR 能级对 (v + 1/2) omega;
!!          2. 闭式验收 (lam = 0): 乘积基态是不变本征态, 自关联函数只获得相位
!!             e^{-i E0 t}, E0 为三个一维基态能之和 —— 幅度与相位都要到机器精度;
!!          3. 物理 (lam > 0): 位移高斯波包传播 960 步 (dt = 0.25, m = 24, 后验误差 ~1e-11),
!!             自关联函数的傅里叶变换给出振动光谱; 最低几个谱峰位置与厚重启 Lanczos
!!             (独立的本征值求解, 只共用"作用") 对照, 差异应在谱分辨率 2 pi / T 之内;
!!             能量 <psi(t)|H|psi(t)> 的漂移作为与谱分析无关的一致性观察者。
!!          设备驻留路径 (GPU 构建下自动启用, 否则主机 OpenMP); 有可见设备时最后打印
!!          两条路径同一轨迹的耗时与逐点差。
program ex37_grid_hamiltonian_krylov
    use general_module
    use mod_gpu_fft, only: gpu_acc_build, gpu_device_present
    implicit none

    integer, parameter :: n = 16, nt = 960, ne = 1500, mk = 24, nlow = 3
    real(dp), parameter :: dx = 0.40_dp, dt = 0.25_dp, emax = 6.0_dp, lam = 0.1_dp
    real(dp), parameter :: omega(3) = [1.0_dp, 1.3_dp, 0.8_dp]
    real(dp), parameter :: q0(3) = [1.0_dp, -0.8_dp, 0.7_dp]      ! 波包初始位移 (相干态; 自关联谱按 |c_k|^4 加权)

    type(grid_hamiltonian_3d_t) :: h
    real(dp) :: q(n), t1d(n, n), h1d(n, n), eval1(n), evec1(n, n), e0(3), w0(3, n)
    real(dp) :: hx(n, n, n), hy(n, n, n)                    ! Lanczos 回调的缓冲
    real(dp) :: spec(ne), ev(ne), peaks(64), evals_low(nlow), evals_high(nlow), res_max
    real(dp) :: err_l, dev_ph, dev_norm, e_true, t0, t_host, t_dev, err_max, dmax, e_now, e_start
    complex(dp) :: psi(n, n, n), psi_d(n, n, n), psi0(n, n, n), autoc(nt), ck
    integer :: i, j, k, nu, mode, ie, npk, stat, mu, max_m, n_matvec, file_unit, nptot, closest
    logical :: on_dev
    character(len=24) :: path_name

    nptot = n * n * n
    on_dev = gpu_acc_build .and. gpu_device_present()
    if (on_dev) then
        path_name = "device-resident (GPU)"
    else
        path_name = "host OpenMP"
    end if
    print '(A)', "=========================================================="
    print '(A)', "  Example 37: 3-D Grid Hamiltonian, Device-Resident Krylov  "
    print '(A)', "=========================================================="
    print '(A,I3,A,I3,A,I3,A,I6,A,I6,A,I6,A)', " grid ", n, " x ", n, " x ", n, "  (", nptot, &
        " points; a dense ", nptot, "x", nptot, " matrix is never formed)"
    print '(A,F6.3,A,I3,A,F6.2,A)', " sinc-DVR: h =", dx, " a.u., n =", n, " per mode, q in +-", &
        0.5_dp * real(n + 1, dp) * dx, " a.u."

    ! ---- 1. 一维自检: T + V_i 的 DVR 能级对 (v + 1/2) omega ----
    do i = 1, n
        q(i) = (real(i, dp) - 0.5_dp * real(n + 1, dp)) * dx
    end do
    do mode = 1, 3
        call kinetic_sinc(n, dx, t1d)
        h1d = t1d
        do i = 1, n
            h1d(i, i) = h1d(i, i) + 0.5_dp * omega(mode)**2 * q(i)**2
        end do
        call diag_symmetric_matrix(n, h1d, eval1, evec1, stat)
        if (stat /= 0) then
            print '(A)', " 1-D diagonalisation failed"
            stop 1
        end if
        e0(mode) = eval1(1)
        w0(mode, :) = evec1(:, 1)
        dev_ph = 0.0_dp
        do nu = 0, 1
            dev_ph = max(dev_ph, abs(eval1(nu + 1) - (real(nu, dp) + 0.5_dp) * omega(mode)))
        end do
        print '(A,I1,A,F6.3,A,F8.4,A,F8.4,A,ES9.2)', "   mode ", mode, ": omega =", omega(mode), &
            "   E0 =", eval1(1), "   E1 =", eval1(2), "   max|E_v - (v+1/2)omega| (v=0,1) =", dev_ph
    end do

    ! ---- 装配 H ----
    call init_grid_hamiltonian_3d(h, n, n, n, n_sop_terms=1)
    call kinetic_sinc(n, dx, h%t1)
    call kinetic_sinc(n, dx, h%t2)
    call kinetic_sinc(n, dx, h%t3)
    do k = 1, n; do j = 1, n; do i = 1, n
        h%vpot(i, j, k) = 0.5_dp * (omega(1)**2 * q(i)**2 + omega(2)**2 * q(j)**2 + omega(3)**2 * q(k)**2)
    end do; end do; end do
    h%has_t1 = .true.
    h%has_t2 = .true.
    h%has_t3 = .true.
    h%has_pot = .true.
    h%sop%coeffs(1) = 0.0_dp
    h%sop%h1(1)%mat = 0.0_dp
    h%sop%h2(1)%mat = 0.0_dp
    h%sop%h3(1)%mat = 0.0_dp
    do i = 1, n
        h%sop%h1(1)%mat(i, i) = q(i)
        h%sop%h2(1)%mat(i, i) = q(i)
        h%sop%h3(1)%mat(i, i) = q(i)
    end do

    ! ---- 2. 闭式验收: lam = 0, 乘积基态只获得全局相位 ----
    psi = 0.0_dp
    do k = 1, n; do j = 1, n; do i = 1, n
        psi(i, j, k) = cmplx(w0(1, i) * w0(2, j) * w0(3, k), 0.0_dp, kind=dp)
    end do; end do; end do
    psi0 = psi
    e_true = sum(e0)
    call grid_h_krylov_propagate_3d(h, psi, dt, mk, 40, err_l, stat, use_gpu=.false.)
    dev_ph = abs(sum(conjg(psi0) * psi) / exp(cmplx(0.0_dp, -e_true * 40.0_dp * dt, kind=dp)) - 1.0_dp)
    dev_norm = abs(sqrt(sum(abs(psi)**2)) - sqrt(sum(abs(psi0)**2)))
    print '(A,F8.4,A,I3,A,I2,A)', " lam = 0: E0 = sum of 1-D ground energies =", e_true, &
        "  (", 40, " steps, m =", mk, ")"
    print '(A,ES9.2,A,ES9.2,A,ES9.2)', "   |<psi0|psi(t)> e^{iE0t} - 1| =", dev_ph, &
        "   norm drift =", dev_norm, "   max err_est =", err_l
    if (dev_ph > 1.0e-12_dp .or. dev_norm > 1.0e-12_dp) then
        print '(A)', "   FAILED closed-form check"
        stop 1
    end if

    ! ---- 3. 物理: lam > 0, 自关联函数 -> 振动光谱 (初态: 位移高斯波包, 谱含量丰富) ----
    h%sop%coeffs(1) = lam
    do k = 1, n; do j = 1, n; do i = 1, n
        psi(i, j, k) = exp(-0.5_dp * (omega(1) * (q(i) - q0(1))**2 + omega(2) * (q(j) - q0(2))**2 + &
                                      omega(3) * (q(k) - q0(3))**2))
    end do; end do; end do
    psi0 = psi / sqrt(sum(abs(psi)**2))
    psi = psi0
    err_max = 0.0_dp
    max_m = 0
    e_start = rayleigh(psi0)
    t0 = wall_s()
    do i = 1, nt
        call grid_h_krylov_step_3d(h, psi, dt, mk, err_l, mu, stat)
        if (stat /= GRID3D_OK) then
            print '(A,I0,A,I0,A)', " propagation failed at step ", i, "  stat = ", stat
            stop 1
        end if
        autoc(i) = sum(conjg(psi0) * psi)
        err_max = max(err_max, err_l)
        max_m = max(max_m, mu)
    end do
    t_host = wall_s() - t0
    dev_norm = abs(sqrt(sum(abs(psi)**2)) - sqrt(sum(abs(psi0)**2)))
    e_now = rayleigh(psi)
    print '(A,F5.2,A,I4,A,F4.2,A,A,A)', " lam =", lam, ": ", nt, " steps of dt =", dt, " a.u. on ", &
        trim(path_name), " path"
    print '(A,F9.3,A,ES9.2,A,I2,A,ES9.2)', "   wall", t_host, " s   norm drift", dev_norm, &
        "   max m_used", max_m, "   max err_est", err_max
    print '(A,F10.6,A,F10.6,A,ES9.2)', "   <H>(0) =", e_start, "   <H>(T) =", e_now, &
        "   energy drift", e_now - e_start
    print '(A,F8.5,A)', "   |C(T)| = |<psi0|psi(T)>| =", abs(autoc(nt))

    ! 谱: Hann 窗的傅里叶变换, E 均匀网格
    do ie = 1, ne
        ev(ie) = emax * real(ie - 1, dp) / real(ne - 1, dp)
    end do
    do ie = 1, ne
        ck = (0.0_dp, 0.0_dp)
        do i = 1, nt
            ck = ck + autoc(i) * hann(i) * exp(cmplx(0.0_dp, ev(ie) * dt * real(i, dp), kind=dp))
        end do
        spec(ie) = abs(ck)**2
    end do
    spec = spec / maxval(spec)
    npk = 0
    do ie = 2, ne - 1
        if (spec(ie) > 0.02_dp .and. spec(ie) >= spec(ie - 1) .and. spec(ie) >= spec(ie + 1)) then
            if (npk > 0) then
                if (ev(ie) - peaks(npk) < 0.1_dp) cycle
            end if
            if (npk < size(peaks)) then
                npk = npk + 1
                peaks(npk) = ev(ie)
            end if
        end if
    end do
    print '(A,I0,A,A)', "   spectral peaks (", npk, " above 2% of max):", fmt_row(peaks(1:npk))
    ! 独立参照: 厚重启 Lanczos 的最低本征值 (与传播只共用"作用")
    call lanczos_extreme_eigenvalues(nptot, nlow, 60, 60, r_mult_h, evals_low, evals_high, n_matvec, res_max, &
                                     tol=1.0e-10_dp, stat=stat)
    print '(A,I0,A,ES9.2,A,I0,A)', "   thick-restart Lanczos: ", nlow, " lowest eigenvalues, worst residual ", &
        res_max, " after ", n_matvec, " matvecs"
    dmax = 0.0_dp
    do i = 1, nlow
        closest = minloc(abs(peaks(1:npk) - evals_low(i)), dim=1)
        dmax = max(dmax, abs(peaks(closest) - evals_low(i)))
        print '(A,I2,A,F9.5,A,F9.5,A,ES9.2)', "     level", i, "  eigenvalue", evals_low(i), &
            "   nearest peak", peaks(closest), "   diff", peaks(closest) - evals_low(i)
    end do
    print '(A,F7.4,A,ES9.2,A,F7.4,A)', "   spectral resolution 2 pi / T =", 2.0_dp * PI / (dt * real(nt, dp)), &
        " a.u.;  max |peak - eigenvalue| =", dmax, "  (E-grid step ", emax / real(ne - 1, dp), ")"

    ! ---- 设备对主机 (有可见设备时): 同一轨迹, 两条路径 ----
    if (on_dev) then
        psi = psi0
        t0 = wall_s()
        call grid_h_krylov_propagate_3d(h, psi, dt, mk, nt, err_l, stat, use_gpu=.false.)
        t_host = wall_s() - t0
        psi_d = psi0
        t0 = wall_s()
        call grid_h_krylov_propagate_3d(h, psi_d, dt, mk, nt, err_l, stat, use_gpu=.true.)
        t_dev = wall_s() - t0
        print '(A,I4,A,F9.3,A,F9.3,A,ES9.2)', "   same ", nt, " steps: host", t_host, " s   device-resident", &
            t_dev, " s   |dev - host|/|host| =", reldiff_c(psi_d, psi)
    end if

    ! ---- 输出 ----
    open (newunit=file_unit, file='ex37_grid_hamiltonian_krylov.dat', status='replace')
    write (file_unit, '(A)') "# t (a.u.)   Re C(t)   Im C(t)   |C(t)|"
    do i = 1, nt
        write (file_unit, '(4ES16.7)') dt * real(i, dp), real(autoc(i), dp), aimag(autoc(i)), abs(autoc(i))
    end do
    close (file_unit)
    open (newunit=file_unit, file='ex37_grid_hamiltonian_spectrum.dat', status='replace')
    write (file_unit, '(A)') "# E (a.u.)   I(E) normalised"
    do ie = 1, ne
        write (file_unit, '(2ES16.7)') ev(ie), spec(ie)
    end do
    close (file_unit)
    print '(A)', " data written: ex37_grid_hamiltonian_krylov.dat, ex37_grid_hamiltonian_spectrum.dat"
    call destroy_grid_hamiltonian_3d(h)

contains

    !> sinc-DVR (Colbert-Miller, 固定端点) 动能矩阵: T_jk = (1/2h^2) [pi^2/3 delta_jk + 2 (-1)^(j-k)/(j-k)^2]
    !! (行和为零: 常向量是零模, 动能半正定)
    subroutine kinetic_sinc(m, hgrid, t)
        integer, intent(in) :: m
        real(dp), intent(in) :: hgrid
        real(dp), intent(out) :: t(m, m)
        integer :: a, b
        do b = 1, m; do a = 1, m
            if (a == b) then
                t(a, b) = PI**2 / 6.0_dp / hgrid**2
            else
                t(a, b) = merge(1.0_dp, -1.0_dp, mod(a - b, 2) == 0) / real((a - b)**2, dp) / hgrid**2
            end if
        end do; end do
    end subroutine kinetic_sinc

    !> 厚重启 Lanczos 的回调: 扁平向量 -> 网格哈密顿量作用 (主机)
    subroutine r_mult_h(v_in, v_out)
        real(dp), intent(in) :: v_in(:)
        real(dp), intent(out) :: v_out(:)
        integer :: a, b, c
        do c = 1, n; do b = 1, n; do a = 1, n
            hx(a, b, c) = v_in(a + n * (b - 1) + n * n * (c - 1))
        end do; end do; end do
        call grid_h_apply_3d(h, hx, hy, use_gpu=.false.)
        do c = 1, n; do b = 1, n; do a = 1, n
            v_out(a + n * (b - 1) + n * n * (c - 1)) = hy(a, b, c)
        end do; end do; end do
    end subroutine r_mult_h

    !> Re <psi|H|psi> / <psi|psi>: H 实对称, 实部与虚部分别作用 (H 作用于实部不等于作用于复态)
    function rayleigh(p) result(e)
        complex(dp), intent(in) :: p(:, :, :)
        real(dp) :: e
        real(dp) :: hr(n, n, n)
        hx = real(p, dp)
        call grid_h_apply_3d(h, hx, hr, use_gpu=.false.)
        e = sum(hx * hr)
        hx = aimag(p)
        call grid_h_apply_3d(h, hx, hr, use_gpu=.false.)
        e = (e + sum(hx * hr)) / sum(abs(p)**2)
    end function rayleigh

    pure real(dp) function hann(i)
        integer, intent(in) :: i
        hann = 0.5_dp * (1.0_dp - cos(2.0_dp * PI * real(i - 1, dp) / real(nt - 1, dp)))
    end function hann

    function wall_s() result(s)
        real(dp) :: s
        integer :: cnt, rate
        call system_clock(cnt, rate)
        s = real(cnt, dp) / real(rate, dp)
    end function wall_s

    function reldiff_c(a, b) result(s)
        complex(dp), intent(in) :: a(:, :, :), b(:, :, :)
        real(dp) :: s
        s = sqrt(sum(abs(a - b)**2) / max(sum(abs(b)**2), tiny(1.0_dp)))
    end function reldiff_c

    function fmt_row(v) result(s)
        real(dp), intent(in) :: v(:)
        character(len=96) :: s
        integer :: i
        character(len=12) :: tmp
        s = ''
        do i = 1, size(v)
            write (tmp, '(F10.5)') v(i)
            s = trim(s) // tmp
        end do
    end function fmt_row

end program ex37_grid_hamiltonian_krylov
