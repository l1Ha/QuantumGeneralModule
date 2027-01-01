!> \brief Lanczos 短迭代 Krylov 传播器模块 (SIL, §14.1 路线图项实现)
!> \details 对实对称、时间无关哈密顿量 H, 以 m 步 Lanczos 全重正交三对角化
!>          构造 Krylov 子空间 K_m(H, |psi>) = span{|psi>, H|psi>, ..., H^{m-1}|psi>},
!>          在子空间内对三对角矩阵 T_m 精确求矩阵指数, 实现
!>            psi(t + dt) = exp(-i H dt) psi(t) ≈ V_m exp(-i T_m dt) e_1 ||psi||.
!>          关键性质:
!>            (1) 范数守恒到机器精度 (V_m 正交 + T_m 指数幺正);
!>            (2) 误差随 m 超指数衰减;
!>            (3) 不变子空间精确终止 —— 若初态张成 d 维不变子空间,
!>                Lanczos 在第 d 步 beta_{d+1} = 0, 传播变为严格精确
!>                (二能级 d = 2, 任意本征态 d = 1);
!>            (4) 后验误差估计 err ≈ beta_{m+1} |[exp(-i T_m dt)]_{m,1}|。
!>          复波函数按实部/虚部分别传播 (H 实对称 ⇒ 两分量独立演化)。
!>          边界: 本模块要求 H 实对称 (无磁场、无复吸收势); 复势
!>          (CAP) 情形请用切比雪夫/劈裂算符路径 (§6.7)。
!> \author LiHao
module mod_krylov_propagator
    use mod_constants, only: dp
    use mod_linear_algebra, only: diag_symmetric_matrix
    implicit none
    private

    public :: lanczos_tridiag
    public :: krylov_propagate_step
    public :: lanczos_extreme_eigenvalues
    public :: lanczos_exp_coeffs

contains

    !> \brief m 步 Lanczos 三对角化 (两遍全重正交, 数值稳定)
    !> \param[in]  n_dim    向量维度
    !> \param[in]  m_max    最大 Krylov 步数
    !> \param[in]  v_start  起始实向量 (非零)
    !> \param[in]  r_mult   实对称哈密顿量矩阵-向量乘法子程序
    !> \param[out] alpha    三对角对角元 alpha(1:m_eff)
    !> \param[out] beta     次对角元 beta(2:m_eff), beta(1) = 0;
    !>                      beta(m_eff+1) 为终止时剩余范数 (不变子空间时为 0)
    !> \param[out] v_basis  正交归一闪 Krylov 基 (n_dim, m_max), 前 m_eff 列有效
    !> \param[out] m_eff    实际有效步数 (含不变子空间精确终止)
    !> \param[out] stat     状态码 (0 正常; 1 起始向量为零)
    subroutine lanczos_tridiag(n_dim, m_max, v_start, r_mult, alpha, beta, &
                               v_basis, m_eff, stat)
        integer, intent(in) :: n_dim, m_max
        real(dp), intent(in) :: v_start(n_dim)
        interface
            subroutine r_mult(v_in, v_out)
                use mod_constants, only: dp
                real(dp), intent(in) :: v_in(:)
                real(dp), intent(out) :: v_out(:)
            end subroutine r_mult
        end interface
        real(dp), intent(out) :: alpha(m_max), beta(m_max + 1)
        real(dp), intent(out) :: v_basis(n_dim, m_max)
        integer, intent(out) :: m_eff, stat

        real(dp), allocatable :: w(:), v_prev(:)
        real(dp) :: nrm, proj, tol_break
        integer :: i, j

        stat = 0
        alpha = 0.0_dp
        beta = 0.0_dp
        v_basis = 0.0_dp

        allocate(w(n_dim), v_prev(n_dim))
        v_prev = 0.0_dp

        nrm = sqrt(dot_product(v_start, v_start))
        if (nrm <= tiny(1.0_dp)) then
            stat = 1
            m_eff = 0
            deallocate(w, v_prev)
            return
        end if
        v_basis(:, 1) = v_start / nrm
        tol_break = 1.0e-14_dp * nrm

        m_eff = m_max
        do j = 1, m_max
            call r_mult(v_basis(:, j), w)
            alpha(j) = dot_product(v_basis(:, j), w)
            w = w - alpha(j) * v_basis(:, j)
            if (j > 1) w = w - beta(j) * v_prev
            ! 两遍经典 Gram-Schmidt 全重正交 (V_m^T V_m = I 到机器精度)
            do i = 1, j
                proj = dot_product(v_basis(:, i), w)
                w = w - proj * v_basis(:, i)
            end do
            do i = 1, j
                proj = dot_product(v_basis(:, i), w)
                w = w - proj * v_basis(:, i)
            end do
            nrm = sqrt(dot_product(w, w))
            beta(j + 1) = nrm
            if (nrm <= tol_break) then
                ! 不变子空间: Krylov 空间维数耗尽, 该子空间内传播严格精确
                m_eff = j
                exit
            end if
            if (j < m_max) then
                v_basis(:, j + 1) = w / nrm
                v_prev = v_basis(:, j)
            end if
        end do

        deallocate(w, v_prev)
    end subroutine lanczos_tridiag

    !> \brief Lanczos 短迭代传播单步: psi(t+dt) = exp(-i H dt) psi(t)
    !> \param[inout] psi     复数波函数 (n_dim), 原位更新
    !> \param[in]    dt      时间步长 (a.u.)
    !> \param[in]    m_krylov Krylov 子空间最大维数 (通常 10~30; 不变子空间自动提前终止)
    !> \param[in]    r_mult  实对称哈密顿量矩阵-向量乘法子程序
    !> \param[out]   err_est 后验误差估计 beta_{m+1}|[exp(-iT dt)]_{m,1}| (可选)
    !> \param[out]   m_used  实际使用的 Krylov 维数 (可选)
    !> \param[out]   stat    状态码 (0 正常; 2 Lanczos/对角化异常)
    subroutine krylov_propagate_step(psi, dt, m_krylov, r_mult, err_est, m_used, stat)
        complex(dp), intent(inout) :: psi(:)
        real(dp), intent(in) :: dt
        integer, intent(in) :: m_krylov
        interface
            subroutine r_mult(v_in, v_out)
                use mod_constants, only: dp
                real(dp), intent(in) :: v_in(:)
                real(dp), intent(out) :: v_out(:)
            end subroutine r_mult
        end interface
        real(dp), intent(out), optional :: err_est
        integer, intent(out), optional :: m_used
        integer, intent(out) :: stat

        real(dp), allocatable :: v_re(:), v_im(:)
        complex(dp), allocatable :: part_c(:)
        real(dp) :: nrm_re, nrm_im, err_re, err_im
        integer :: n, mm, m_eff_re, m_eff_im, st_lan, st_diag

        stat = 0
        n = size(psi)
        mm = max(2, m_krylov)
        allocate(v_re(n), v_im(n), part_c(n))
        v_re = real(psi, dp)
        v_im = aimag(psi)
        nrm_re = sqrt(dot_product(v_re, v_re))
        nrm_im = sqrt(dot_product(v_im, v_im))
        err_re = 0.0_dp
        err_im = 0.0_dp
        m_eff_re = 0
        m_eff_im = 0

        ! 实部
        if (nrm_re > tiny(1.0_dp)) then
            call lanczos_apply_expm(n, mm, v_re, nrm_re, dt, r_mult, part_c, &
                                    err_re, m_eff_re, st_lan, st_diag)
            if (st_lan /= 0 .or. st_diag /= 0) stat = 2
            psi = part_c
        else
            psi = cmplx(0.0_dp, 0.0_dp, kind=dp)
        end if

        ! 虚部 (独立演化, 乘 i 后叠加)
        if (nrm_im > tiny(1.0_dp)) then
            call lanczos_apply_expm(n, mm, v_im, nrm_im, dt, r_mult, part_c, &
                                    err_im, m_eff_im, st_lan, st_diag)
            if (st_lan /= 0 .or. st_diag /= 0) stat = 2
            psi = psi + cmplx(0.0_dp, 1.0_dp, kind=dp) * part_c
        end if

        if (present(err_est)) err_est = max(err_re, err_im)
        if (present(m_used)) m_used = max(m_eff_re, m_eff_im)
        deallocate(v_re, v_im, part_c)
    end subroutine krylov_propagate_step

    !> \brief 对实向量 v 施加 exp(-i H dt): out = nrm * V_m exp(-i T_m dt) e_1
    subroutine lanczos_apply_expm(n, mm, v, nrm, dt, r_mult, out_c, err_est, m_eff, &
                                  st_lan, st_diag)
        integer, intent(in) :: n, mm
        real(dp), intent(in) :: v(n), nrm, dt
        interface
            subroutine r_mult(v_in, v_out)
                use mod_constants, only: dp
                real(dp), intent(in) :: v_in(:)
                real(dp), intent(out) :: v_out(:)
            end subroutine r_mult
        end interface
        complex(dp), intent(out) :: out_c(n)
        real(dp), intent(out) :: err_est
        integer, intent(out) :: m_eff, st_lan, st_diag

        real(dp), allocatable :: alpha(:), beta(:), v_basis(:, :), umat(:, :)
        complex(dp), allocatable :: coeff(:)
        complex(dp) :: acc
        integer :: i, j

        allocate(alpha(mm), beta(mm + 1), v_basis(n, mm))
        call lanczos_tridiag(n, mm, v, r_mult, alpha, beta, v_basis, m_eff, st_lan)
        if (st_lan /= 0) then
            out_c = cmplx(v, 0.0_dp, kind=dp)
            err_est = 0.0_dp
            st_diag = 0
            deallocate(alpha, beta, v_basis)
            return
        end if

        allocate(umat(m_eff, m_eff), coeff(m_eff))
        call lanczos_exp_coeffs(alpha, beta, m_eff, dt, umat, coeff, err_est, st_diag)
        if (st_diag /= 0) then
            out_c = cmplx(v, 0.0_dp, kind=dp)
            err_est = 0.0_dp
            deallocate(alpha, beta, v_basis, umat, coeff)
            return
        end if

        ! Krylov 系数 c = U * coeff, 则 exp(-iT dt) e_1 = c;
        ! out = nrm * V_m * c = nrm * sum_i c_i * v_basis(:, i)
        out_c = cmplx(0.0_dp, 0.0_dp, kind=dp)
        do i = 1, m_eff
            acc = cmplx(0.0_dp, 0.0_dp, kind=dp)
            do j = 1, m_eff
                acc = acc + umat(i, j) * coeff(j)
            end do
            out_c = out_c + acc * cmplx(v_basis(:, i), 0.0_dp, kind=dp)
        end do
        out_c = nrm * out_c

        deallocate(alpha, beta, v_basis, umat, coeff)
    end subroutine lanczos_apply_expm

    !> \brief 短迭代 Lanczos 的后处理: 由三对角 (alpha, beta) 求谱分解与系数
    !!          coeffs = exp(-i T_m dt) e_1 = U [e^{-i lam_j dt} U(1, j)]_j, 以及后验误差估计
    !!          beta_{m+1} * |[exp(-i T_m dt)]_{m,1}|。只涉及 m x m 小矩阵, 不触碰 Krylov 基 ——
    !!          设备驻留的传播器 (mod_grid_hamiltonian_3d) 把基留在设备上, 只调用本例程。
    !> \param[in]  alpha    三对角对角元 alpha(1:m_eff)
    !> \param[in]  beta     次对角元 beta(2:m_eff); beta(m_eff+1) 为剩余范数
    !> \param[in]  dt       时间步长
    !> \param[out] umat     T_m 的本征向量 (列), (m_eff, m_eff)
    !> \param[out] coeffs   exp(-i T_m dt) e_1 的坐标 (本征基), (m_eff)
    !> \param[out] err_est  后验误差估计
    !> \param[out] stat     0 正常; 对角化失败时非零 (coeffs/err_est 无定义)
    subroutine lanczos_exp_coeffs(alpha, beta, m_eff, dt, umat, coeffs, err_est, stat)
        real(dp), intent(in) :: alpha(:), beta(:)
        integer, intent(in) :: m_eff
        real(dp), intent(in) :: dt
        real(dp), intent(out) :: umat(m_eff, m_eff)
        complex(dp), intent(out) :: coeffs(m_eff)
        real(dp), intent(out) :: err_est
        integer, intent(out) :: stat

        real(dp), allocatable :: tri(:, :), lam(:)
        integer :: i, j

        stat = 0
        err_est = 0.0_dp
        umat = 0.0_dp
        coeffs = cmplx(0.0_dp, 0.0_dp, kind=dp)
        if (m_eff < 1) then
            stat = 1
            return
        end if
        allocate(tri(m_eff, m_eff), lam(m_eff))
        tri = 0.0_dp
        do i = 1, m_eff
            tri(i, i) = alpha(i)
            if (i < m_eff) then
                tri(i, i + 1) = beta(i + 1)
                tri(i + 1, i) = beta(i + 1)
            end if
        end do
        ! 谱分解 T_m = U diag(lam) U^T (tql2): exp(-i T dt) e_1 = U [e^{-i lam_j dt} U(1, j)]_j
        call diag_symmetric_matrix(m_eff, tri, lam, umat, stat)
        if (stat /= 0) then
            deallocate(tri, lam)
            return
        end if
        do j = 1, m_eff
            coeffs(j) = exp(cmplx(0.0_dp, -lam(j) * dt, kind=dp)) * umat(1, j)
        end do
        ! 后验误差估计: beta_{m+1} * |[exp(-iT dt)]_{m,1}|
        if (beta(m_eff + 1) <= 0.0_dp) then
            err_est = 0.0_dp
        else
            err_est = beta(m_eff + 1) * abs(sum(umat(m_eff, 1:m_eff) * coeffs(1:m_eff)))
        end if
        deallocate(tri, lam)
    end subroutine lanczos_exp_coeffs

    !> \brief 稀疏/大维实对称矩阵的 k 个极端本征值 (厚重启 Lanczos; §15.10 项)
    !> \details 每次"趟"用已验证的 lanczos_tridiag 构造 m 维 Krylov 空间并
    !>          对角化三对角 T (tql2), 取 k 个极端 Ritz 对; 重启向量取这些
    !>          Ritz 向量的**随机权重组合** (突破对称锁定), 迭代若干趟直至
    !>          Ritz 残差收敛。空间迭代收敛率为相邻本征值比 |lam_{k+1}/lam_k|,
    !>          对谱间隙大或需求精度中等的大矩阵可显著少于单趟长 Lanczos 的
    !>          矩阵-向量乘法数。
    !>          适用边界: 实对称 (含简并); 非对称情形需一般 Arnoldi (未具备,
    !>          保持记录于 §15.10)。
    !> \param[in]  n_dim 维度; k 需求解的极端本征值个数; m_max 每趟 Krylov 维数
    !> \param[in]  n_restart 最大重启趟数; tol Ritz 残差收敛容限
    !> \param[in]  r_mult 实对称 matvec
    !> \param[out] evals_low 最小 k 个本征值 (升序); evals_high 最大 k 个 (降序)
    !> \param[out] n_matvec 总 matvec 次数; res_max 达成的最差 Ritz 残差
    !> \param[out] stat 0 收敛; 1 未在趟数上限内收敛
    subroutine lanczos_extreme_eigenvalues(n_dim, k, m_max, n_restart, r_mult, &
                                           evals_low, evals_high, n_matvec, res_max, tol, stat)
        integer, intent(in) :: n_dim, k, m_max, n_restart
        interface
            subroutine r_mult(v_in, v_out)
                use mod_constants, only: dp
                real(dp), intent(in) :: v_in(:)
                real(dp), intent(out) :: v_out(:)
            end subroutine r_mult
        end interface
        real(dp), intent(out) :: evals_low(k), evals_high(k)
        integer, intent(out) :: n_matvec
        real(dp), intent(out) :: res_max
        real(dp), intent(in), optional :: tol
        integer, intent(out) :: stat

        real(dp), allocatable :: alpha(:), beta(:), v_basis(:, :)
        real(dp), allocatable :: tri(:, :), lam(:), evec(:, :)
        real(dp), allocatable :: v_start(:), w(:)
        real(dp) :: tol_v, resid, s
        integer :: pass, i, j, m_eff, st_lan, st_diag, nsel
        integer :: seed(8)
        real(dp), allocatable :: ritz_vecs(:, :)

        stat = 1
        tol_v = 1.0e-10_dp
        if (present(tol)) tol_v = tol
        n_matvec = 0

        allocate (alpha(m_max), beta(m_max + 1), v_basis(n_dim, m_max))
        allocate (tri(m_max, m_max), lam(m_max), evec(m_max, m_max))
        allocate (v_start(n_dim), w(n_dim), ritz_vecs(n_dim, m_max))

        ! 初始随机向量 (固定种子保证可复现)
        seed = [101, 203, 307, 401, 503, 607, 701, 809]
        call random_seed(size=st_lan)
        block
            integer, allocatable :: sd(:)
            allocate (sd(st_lan))
            do i = 1, st_lan
                sd(i) = seed(mod(i - 1, 8) + 1) * (i + 3)
            end do
            call random_seed(put=sd)
            deallocate (sd)
        end block
        call random_number(v_start)

        do pass = 1, n_restart
            call lanczos_tridiag(n_dim, m_max, v_start, r_mult, alpha, beta, &
                                 v_basis, m_eff, st_lan)
            n_matvec = n_matvec + m_eff
            if (st_lan /= 0) exit
            ! 三对角化 + 谱分解
            tri = 0.0_dp
            do j = 1, m_eff
                tri(j, j) = alpha(j)
                if (j < m_eff) then
                    tri(j, j + 1) = beta(j + 1)
                    tri(j + 1, j) = beta(j + 1)
                end if
            end do
            call diag_symmetric_matrix(m_eff, tri, lam, evec, st_diag)
            if (st_diag /= 0) exit

            ! 极端 Ritz 对与残差: resid_i = |beta_{m+1} * evec(m_eff, i)|
            evals_low = lam(1:k)
            do i = 1, k
                evals_high(i) = lam(m_eff - i + 1)
            end do
            res_max = 0.0_dp
            do i = 1, k
                s = abs(beta(m_eff + 1) * evec(m_eff, i))
                res_max = max(res_max, s)
                s = abs(beta(m_eff + 1) * evec(m_eff, m_eff - i + 1))
                res_max = max(res_max, s)
            end do
            if (beta(m_eff + 1) <= 1.0e-14_dp) then
                stat = 0        ! 不变子空间: 精确
                exit
            end if
            if (res_max <= tol_v) then
                stat = 0
                exit
            end if

            ! 重启向量: 极端 Ritz 向量的随机权重组合 + 小随机分量
            v_start = 0.0_dp
            do i = 1, k
                call random_number(s)
                s = 2.0_dp * s - 1.0_dp
                v_start = v_start + s * matmul(v_basis, evec(:, i))
                call random_number(s)
                s = 2.0_dp * s - 1.0_dp
                v_start = v_start + s * matmul(v_basis, evec(:, m_eff - i + 1))
            end do
            call random_number(w)
            ! 随机分量随趟数指数衰减 (1e-2 -> 1e-11): 固定的小随机分量会成为
            ! 重启的**精度地板** (Ritz 残差无法低于其相对幅度), 衰减后重启
            ! 才可能收敛到 1e-12 量级
            v_start = v_start + 1.0e-2_dp * 10.0_dp**(-real(min(pass - 1, 8), dp)) * w
            v_start = v_start / sqrt(sum(v_start**2))
        end do

        deallocate (alpha, beta, v_basis, tri, lam, evec, v_start, w, ritz_vecs)
    end subroutine lanczos_extreme_eigenvalues

end module mod_krylov_propagator
