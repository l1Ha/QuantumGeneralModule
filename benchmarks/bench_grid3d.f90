!> \brief 三维网格哈密顿量基准: H·psi 作用与设备驻留 Krylov 传播随网格规模的变化
!> \details H = T1 (x) I (x) I + I (x) T2 (x) I + I (x) I (x) T3 (sinc-DVR 动能, 稠密)
!!               + V(q1,q2,q3) (对角: 三模谐振子, omega = (1, 1.3, 0.8)) + lam q1 (x) q2 (x) q3 (和积项, M = 1)。
!!          每个规模 (n x n x n) 计时三项, 均为主机 use_gpu=.false. 对强制设备 use_gpu=.true.
!!          (非 GPU 构建设备分支退化为再跑一遍主机):
!!            apply: grid_h_apply_3d 单次作用 (无状态: 每次调用传输入/输出各一次)
!!            step : grid_h_krylov_step_3d 单步 Krylov (m = 8), 逐步计时
!!            traj : grid_h_krylov_propagate_3d 整条轨迹 (20 步; 设备路径全程驻留, 首尾各传一次)
!!          计时协议: 每个规模计时前跑金丝雀; 观察者: 设备对主机的相对差 (作用 / 单步 / 轨迹)、
!!          范数漂移、后验误差估计、校验和 (两路径的相对差不是计时推断, 而是逐点比较)。
program bench_grid3d
    use mod_constants, only: dp
    use mod_grid_hamiltonian_3d
    use mod_gpu_fft, only: gpu_acc_build, gpu_device_present
    use mod_gpu_blas, only: gpublas_available
    use bench_common, only: walltime, canary, env_first_nonempty
    implicit none

    integer, parameter :: mk = 10, ntraj = 20
    integer :: dims(7)
    type(grid_hamiltonian_3d_t) :: h
    real(dp), allocatable :: x(:, :, :), yh(:, :, :), yd(:, :, :)
    complex(dp), allocatable :: psi0(:, :, :), ph(:, :, :), pd(:, :, :)
    real(dp) :: q(128)
    real(dp), parameter :: dtk = 0.1_dp      ! Krylov 步长 (与误差估计一起解读)
    real(dp) :: t, th, td, tc, t1, gflop, diff, err_l, err_h, err_d, drift, maxerr, g1, g2, d14, d18, omega(3), lam, hh
    integer :: d, ns, n, r, reps, npts, stat, mu, i, j, k, maxn, ln
    character(len=64) :: thr
    character(len=16) :: env

    ! BENCH_GRID3D_MAXN: 最大网格边长 (缺省 128; 线程扩展测量等主机长跑场合可调小)
    dims = [16, 24, 32, 48, 64, 96, 128]
    ns = size(dims)
    call get_environment_variable("BENCH_GRID3D_MAXN", env, length=ln)
    if (ln > 0) then
        read (env, *, end=9) maxn
        ns = count(dims <= maxn)
    end if
9   continue
    omega = [1.0_dp, 1.3_dp, 0.8_dp]
    lam = 0.1_dp
    thr = env_first_nonempty([character(len=16) :: 'OMP_NUM_THREADS', 'OMP_THREADS'])
    write (*, '(A,L2,A,L2,A,L2,A,A)') "[bench_grid3d] gpu_acc_build=", gpu_acc_build, &
        "  device_present=", gpu_device_present(), "  cublas=", gpublas_available, &
        "  OMP_NUM_THREADS=", trim(thr)
    write (*, '(A)') "[bench_grid3d] builds: (a) gfortran [-fopenmp]   (b) nvfortran -mp   " // &
        "(c) nvfortran -acc=gpu [-cudalib=cublas]"

    do d = 1, ns
        n = dims(d)
        npts = n * n * n
        hh = 0.35_dp
        do j = 1, n
            q(j) = (real(j, dp) - 0.5_dp * real(n + 1, dp)) * hh
        end do
        call init_grid_hamiltonian_3d(h, n, n, n, n_sop_terms=1)
        call kinetic_sinc(n, hh, h%t1)
        call kinetic_sinc(n, hh, h%t2)
        call kinetic_sinc(n, hh, h%t3)
        do k = 1, n; do j = 1, n; do r = 1, n
            h%vpot(r, j, k) = 0.5_dp * (omega(1)**2 * q(r)**2 + omega(2)**2 * q(j)**2 + omega(3)**2 * q(k)**2)
        end do; end do; end do
        h%has_t1 = .true.
        h%has_t2 = .true.
        h%has_t3 = .true.
        h%has_pot = .true.
        h%sop%coeffs(1) = lam
        h%sop%h1(1)%mat = 0.0_dp
        h%sop%h2(1)%mat = 0.0_dp
        h%sop%h3(1)%mat = 0.0_dp
        do j = 1, n
            h%sop%h1(1)%mat(j, j) = q(j)
            h%sop%h2(1)%mat(j, j) = q(j)
            h%sop%h3(1)%mat(j, j) = q(j)
        end do
        ! 每次作用: 4 个稠密 n x n 收缩 (3 个动能 + 和积项的 3 个, 和积项按 3 计) + 逐点乘势
        gflop = 2.0_dp * real(6 * n + 3, dp) * real(npts, dp) * 1.0e-9_dp

        allocate (x(n, n, n), yh(n, n, n), yd(n, n, n))
        allocate (psi0(n, n, n), ph(n, n, n), pd(n, n, n))
        call random_number(x)
        x = x - 0.5_dp
        ! 起始波包: 位移高斯的乘积 (光滑; 随机向量的谱含量会让后验误差估计只反映刚性格点)
        do k = 1, n; do j = 1, n; do i = 1, n
            psi0(i, j, k) = exp(-0.5_dp * ((q(i) - 0.3_dp)**2 + (q(j) + 0.2_dp)**2 + (q(k) - 0.1_dp)**2))
        end do; end do; end do
        psi0 = psi0 / sqrt(sum(abs(psi0)**2))

        call canary(tc)

        ! ---- apply: 预热 -> 单次读数 -> 定重复次数 (主机 >= 0.5 s 至多 20 次; 设备 >= 0.3 s 3..500 次)
        call grid_h_apply_3d(h, x, yh, use_gpu=.false.)
        call grid_h_apply_3d(h, x, yd, use_gpu=.true.)
        diff = reldiff_r(yd, yh)
        t1 = walltime()
        call grid_h_apply_3d(h, x, yh, use_gpu=.false.)
        th = walltime() - t1
        reps = max(1, min(20, int(0.5_dp / max(th, 1.0e-9_dp))))
        t = walltime()
        do r = 1, reps
            call grid_h_apply_3d(h, x, yh, use_gpu=.false.)
        end do
        th = (walltime() - t) / real(reps, dp)
        t1 = walltime()
        call grid_h_apply_3d(h, x, yd, use_gpu=.true.)
        td = walltime() - t1
        reps = max(3, min(500, int(0.3_dp / max(td, 1.0e-9_dp))))
        t = walltime()
        do r = 1, reps
            call grid_h_apply_3d(h, x, yd, use_gpu=.true.)
        end do
        td = (walltime() - t) / real(reps, dp)
        write (*, '(A,I4,A,I9,A,F10.4,A,F8.2,A,F10.4,A,F8.2,A,ES9.2)') &
            "  n=", n, "  N=", npts, "  apply  host", th * 1e3_dp, " ms", gflop / th, " GF/s | dev", &
            td * 1e3_dp, " ms", gflop / td, " GF/s | reldiff", diff

        ! ---- step: 单步 Krylov (m = 8), 逐步计时
        ph = psi0
        pd = psi0
        call grid_h_krylov_step_3d(h, ph, dtk, mk, err_h, mu, stat, use_gpu=.false.)
        call grid_h_krylov_step_3d(h, pd, dtk, mk, err_d, mu, stat, use_gpu=.true.)
        diff = reldiff_c(pd, ph)
        t1 = walltime()
        ph = psi0
        call grid_h_krylov_step_3d(h, ph, dtk, mk, stat=stat, use_gpu=.false.)
        th = walltime() - t1
        reps = max(1, min(20, int(0.5_dp / max(th, 1.0e-9_dp))))
        t = walltime()
        do r = 1, reps
            ph = psi0
            call grid_h_krylov_step_3d(h, ph, dtk, mk, stat=stat, use_gpu=.false.)
        end do
        th = (walltime() - t) / real(reps, dp)
        t1 = walltime()
        pd = psi0
        call grid_h_krylov_step_3d(h, pd, dtk, mk, stat=stat, use_gpu=.true.)
        td = walltime() - t1
        reps = max(3, min(500, int(0.3_dp / max(td, 1.0e-9_dp))))
        t = walltime()
        do r = 1, reps
            pd = psi0
            call grid_h_krylov_step_3d(h, pd, dtk, mk, stat=stat, use_gpu=.true.)
        end do
        td = (walltime() - t) / real(reps, dp)
        write (*, '(A,I4,A,I9,A,F10.4,A,F10.4,A,ES9.2,A,I3,A,ES9.2)') &
            "  n=", n, "  N=", npts, "  krylov host", th * 1e3_dp, " ms/step | dev", td * 1e3_dp, &
            " ms/step | reldiff", diff, "  m_used", mu, "  err", err_h

        ! ---- traj: 20 步整条轨迹 (设备路径一个数据区域)
        ph = psi0
        pd = psi0
        call grid_h_krylov_propagate_3d(h, ph, dtk, mk, ntraj, err_l, stat, use_gpu=.false.)
        maxerr = err_l
        call grid_h_krylov_propagate_3d(h, pd, dtk, mk, ntraj, err_l, stat, use_gpu=.true.)
        diff = reldiff_c(pd, ph)
        drift = abs(sqrt(sum(abs(ph)**2)) - 1.0_dp)
        t1 = walltime()
        ph = psi0
        call grid_h_krylov_propagate_3d(h, ph, dtk, mk, ntraj, stat=stat, use_gpu=.false.)
        th = walltime() - t1
        reps = max(1, min(10, int(0.5_dp / max(th, 1.0e-9_dp))))
        t = walltime()
        do r = 1, reps
            ph = psi0
            call grid_h_krylov_propagate_3d(h, ph, dtk, mk, ntraj, stat=stat, use_gpu=.false.)
        end do
        th = (walltime() - t) / real(reps, dp)
        t1 = walltime()
        pd = psi0
        call grid_h_krylov_propagate_3d(h, pd, dtk, mk, ntraj, stat=stat, use_gpu=.true.)
        td = walltime() - t1
        reps = max(1, min(50, int(0.3_dp / max(td, 1.0e-9_dp))))
        t = walltime()
        do r = 1, reps
            pd = psi0
            call grid_h_krylov_propagate_3d(h, pd, dtk, mk, ntraj, stat=stat, use_gpu=.true.)
        end do
        td = (walltime() - t) / real(reps, dp)
        write (*, '(A,I4,A,I9,A,F10.3,A,I3,A,F10.3,A,I3,A,ES9.2,A,ES9.2,A,ES9.2,A,ES12.5)') &
            "  n=", n, "  N=", npts, "  traj   host", th * 1e3_dp, " ms (", ntraj, " steps) | dev", &
            td * 1e3_dp, " ms (", ntraj, " steps) | reldiff", diff, "  normdrift", drift, "  maxerr", maxerr, "  sum", sum(abs(ph))

        ! ---- 稳定性观察 (不计时): Krylov 多项式对状态本身保范, 却会扩张高频舍入噪声 ——
        ! 一个 1e-12 的白噪声扰动一步之后被放大多少倍 (m = mk 与 m = 18); 以及 m = mk 与 m = 14 两条轨迹的差
        call random_number(x)
        x = x - 0.5_dp
        x = x / sqrt(sum(x**2)) * 1.0e-12_dp
        ph = psi0 + cmplx(x, 0.0_dp, kind=dp)
        pd = psi0
        call grid_h_krylov_step_3d(h, ph, dtk, mk, stat=stat, use_gpu=.false.)
        call grid_h_krylov_step_3d(h, pd, dtk, mk, stat=stat, use_gpu=.false.)
        g1 = reldiff_c(ph, pd) / 1.0e-12_dp
        ph = psi0 + cmplx(x, 0.0_dp, kind=dp)
        pd = psi0
        call grid_h_krylov_step_3d(h, ph, dtk, 18, stat=stat, use_gpu=.false.)
        call grid_h_krylov_step_3d(h, pd, dtk, 18, stat=stat, use_gpu=.false.)
        g2 = reldiff_c(ph, pd) / 1.0e-12_dp
        ph = psi0
        call grid_h_krylov_propagate_3d(h, ph, dtk, 14, ntraj, err_l, stat, use_gpu=.false.)
        pd = psi0
        call grid_h_krylov_propagate_3d(h, pd, dtk, mk, ntraj, err_l, stat, use_gpu=.false.)
        d14 = reldiff_c(pd, ph)
        ! 两次 m = 18 的主机轨迹 (只差归约次序): 覆盖整个谱的多项式下舍入噪声不被扩张
        ph = psi0
        call grid_h_krylov_propagate_3d(h, ph, dtk, 18, ntraj, err_l, stat, use_gpu=.false.)
        pd = psi0
        call grid_h_krylov_propagate_3d(h, pd, dtk, 18, ntraj, err_l, stat, use_gpu=.true.)
        d18 = reldiff_c(pd, ph)
        write (*, '(A,I4,A,I9,A,I2,A,ES9.2,A,I2,A,ES9.2,A,I2,A,ES9.2,A,ES9.2)') &
            "  n=", n, "  N=", npts, "  stab   noise-gain m", mk, " ", g1, " | m", 18, " ", g2, &
            " | traj |m", mk, "-m14| ", d14, " | two-run m18 ", d18

        deallocate (x, yh, yd, psi0, ph, pd)
        call destroy_grid_hamiltonian_3d(h)
    end do
    write (*, '(A)') "[bench_grid3d] done"

contains

    !> sinc-DVR (Colbert-Miller, 固定端点) 动能矩阵: T_jk = (1/2h^2) [pi^2/3 delta_jk + 2 (-1)^(j-k)/(j-k)^2]
    !! (行和为零: 常向量是零模, 动能半正定)
    subroutine kinetic_sinc(n, dx, t)
        integer, intent(in) :: n
        real(dp), intent(in) :: dx
        real(dp), intent(out) :: t(n, n)
        integer :: j, k
        do k = 1, n; do j = 1, n
            if (j == k) then
                t(j, k) = PI2() / 6.0_dp / dx**2
            else
                t(j, k) = merge(1.0_dp, -1.0_dp, mod(j - k, 2) == 0) / real((j - k)**2, dp) / dx**2
            end if
        end do; end do
    end subroutine kinetic_sinc

    pure real(dp) function PI2()
        PI2 = 3.14159265358979323846_dp**2
    end function PI2

    function reldiff_r(a, b) result(s)
        real(dp), intent(in) :: a(:, :, :), b(:, :, :)
        real(dp) :: s
        s = sqrt(sum((a - b)**2) / max(sum(b**2), tiny(1.0_dp)))
    end function reldiff_r

    function reldiff_c(a, b) result(s)
        complex(dp), intent(in) :: a(:, :, :), b(:, :, :)
        real(dp) :: s
        s = sqrt(sum(abs(a - b)**2) / max(sum(abs(b)**2), tiny(1.0_dp)))
    end function reldiff_c

end program bench_grid3d
