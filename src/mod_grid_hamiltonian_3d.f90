!> \brief 三维网格哈密顿量的作用与 Krylov 传播 (设备驻留)
!> \details 形如
!>          H = T1 (x) I (x) I  +  I (x) T2 (x) I  +  I (x) I (x) T3   (一维算符的直和, 如各维动能)
!>              + V(x1, x2, x3)                                    (网格上的对角势)
!>              + sum_m c_m h1^(m) (x) h2^(m) (x) h3^(m)            (和积项, mod_sop_hamiltonian)
!>          的实对称哈密顿量。在离散变量 / Fourier 网格 / 有限基组表象里, 分子振动哈密顿量
!>          都是这种形式: 动能是各维一维矩阵的直和, 势在坐标网格上是对角的, 非可分的耦合
!>          (如 x·y·z) 是少数几个和积项。于是 H|psi> 只由"沿一个维度的矩阵收缩"和"逐点乘"
!>          组成, 复杂度 O((3 + 3 M) n^4) (n^3 个网格点), 无需构造 n^3 x n^3 稠密矩阵。
!>
!>          传播用复 Hermitian 短迭代 Lanczos:
!>            psi(t + dt) = exp(-i H dt) psi(t) ~ V_m exp(-i T_m dt) e_1 ||psi||,
!>          整个复波函数进一个 Krylov 空间 (复内积; T_m 实对称), 两遍 Gram-Schmidt 全重正交;
!>          exp(-i T_m dt) 幺正, 所以无论 m 是否收敛范数都守恒到舍入; 误差随 m 超指数衰减,
!>          后验误差估计 beta_{m+1} |[exp(-i T_m dt)]_{m,1}|, 不变子空间自动精确终止。
!>          (把实部 / 虚部分别放进各自的 Krylov 空间再拼起来的做法代价相同, 却不严格幺正:
!>          未收敛时刚性格点上范数会随步数漂移 —— 这正是 mod_krylov_propagator 的做法。)
!>          与 MCTDH 类平均场近似不同, 这是网格上的"数值精确"传播, 可作前者的参照。
!>
!>          三级显式分派 (与库内其它 GPU 路径一致): 编译期常量 gpu_acc_build、运行时设备探测、
!>          规模阈值 GRID3D_GPU_MIN_N (仅单次作用; Krylov 循环把传输摊薄, 有设备就用),
!>          以及供测试强制选择路径的 use_gpu 覆盖参数。非 GPU 构建下设备路径整段被折叠。
!>
!>          设备路径 (mod_sop_hamiltonian 的设备驻留核心 + 本模块的三个收缩): 整个 Krylov
!>          循环 —— 甚至整条轨迹 (grid_h_krylov_propagate_3d) —— 在一个数据区域内,
!>          波函数、Krylov 基与因子只在首尾各传输一次; 循环内主机只接收 Lanczos 标量。
!>          链接 cuBLAS 时每个收缩是一个 (批量) GEMM, 否则是手写 OpenACC 内核。
!>
!>          边界: H 须实对称 (无磁场、无复吸收势); 复势请走切比雪夫/分裂算符路径。
!>          Krylov 基占 m 个 n^3 双精度数组: 256^3 网格 m = 10 时约 1.3 GB 设备内存。
!>          **非线程安全**: 模块级工作区, 多线程并发调用须由调用方串行化。
!> \author LiHao
module mod_grid_hamiltonian_3d
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use mod_sop_hamiltonian, only: sop_hamiltonian_3d_t, init_sop_hamiltonian_3d, &
                                    sop_apply_host, sop_apply_dev_core, sop_apply_dev_enter, sop_apply_dev_exit
    use mod_krylov_propagator, only: lanczos_exp_coeffs
    use mod_gpu_fft, only: gpu_acc_build, gpu_device_present
    use mod_gpu_blas, only: gpublas_dgemm, gpublas_dgemm_batched, GPUBLAS_OK
    implicit none
    private

    public :: grid_hamiltonian_3d_t
    public :: init_grid_hamiltonian_3d
    public :: destroy_grid_hamiltonian_3d
    public :: grid_h_apply_3d
    public :: grid_h_krylov_step_3d
    public :: grid_h_krylov_propagate_3d
    public :: GRID3D_GPU_MIN_N
    public :: GRID3D_OK, GRID3D_ERR_NOT_INIT, GRID3D_ERR_KRYLOV, GRID3D_ERR_DIAG, GRID3D_ERR_BLAS

    !> \brief 状态码
    integer, parameter :: GRID3D_OK = 0
    integer, parameter :: GRID3D_ERR_NOT_INIT = 1         ! 未初始化 / 网格维数不符
    integer, parameter :: GRID3D_ERR_KRYLOV = 2           ! Krylov 维数超出 MAX_KRYLOV
    integer, parameter :: GRID3D_ERR_DIAG = 3             ! Krylov 小矩阵对角化失败
    integer, parameter :: GRID3D_ERR_BLAS = 4             ! 设备 BLAS 失败 (库内已回退主机重算后清除)

    !> \brief Krylov 维数上限 (基占 m 个 n^3 双精度数组)
    integer, parameter :: MAX_KRYLOV = 64

    !> \brief 单次作用 (grid_h_apply_3d) 卸载到设备所需的最小网格点数 (缺省分派;
    !!        Krylov 传播不受它限制)
    integer, parameter :: GRID3D_GPU_MIN_N = 2048

    !> \brief 三维网格哈密顿量
    !> \details t1/t2/t3 与 vpot 在 init 时总是分配 (缺省为零); 把 has_* 置 .true. 才参与作用。
    !!          和积项写在 sop 里: coeffs / h1 / h2 / h3 的第 m 项, 系数为零的项不起作用
    !!          (n_sop_terms = 0 时 sop 只含一个零系数的占位项)。
    type :: grid_hamiltonian_3d_t
        integer :: n1 = 0, n2 = 0, n3 = 0
        logical :: initialized = .false.
        logical :: has_t1 = .false., has_t2 = .false., has_t3 = .false.
        logical :: has_pot = .false.
        integer :: n_sop_terms = 0                             ! init 时分配的和积项数 (见 sop)
        real(dp), allocatable :: t1(:, :), t2(:, :), t3(:, :)   ! (n1,n1) (n2,n2) (n3,n3): 沿各维的一维算符
        real(dp), allocatable :: vpot(:,:,:)                   ! (n1,n2,n3): 对角势
        type(sop_hamiltonian_3d_t) :: sop
    end type grid_hamiltonian_3d_t

    ! ---- 工作区 (save, 按需增长、进程内复用) ----
    real(dp), allocatable, save :: d_t1t(:, :), d_t2(:, :), d_t3(:, :)   ! 打包的一维算符 (t1 存转置, 设备用)
    real(dp), allocatable, save :: d_pot(:,:,:)
    ! 设备路径: 复波函数与复 Krylov 基 (设备驻留); 实数组是 H 作用于复向量时的实部 / 虚部分解
    complex(dp), allocatable, save :: k_psi(:,:,:), k_out(:,:,:), k_w(:,:,:), k_x(:,:,:)
    real(dp), allocatable, save :: k_xr(:,:,:), k_xi(:,:,:), k_wyr(:,:,:), k_wyi(:,:,:)
    complex(dp), allocatable, save :: k_basis(:,:,:,:)                    ! (n1,n2,n3,m): Krylov 基
    complex(dp), save :: k_c(MAX_KRYLOV)                                   ! 组装系数 (设备副本随 update 走)
    real(dp), save :: k_proj_re(MAX_KRYLOV), k_proj_im(MAX_KRYLOV)         ! 重正交投影 <v_i|w> 的实部 / 虚部 (设备上算、设备上用)
    ! 主机路径: 同样的复数组
    complex(dp), allocatable, save :: h_out(:,:,:), h_w(:,:,:), h_x(:,:,:)
    real(dp), allocatable, save :: h_xr(:,:,:), h_xi(:,:,:), h_wyr(:,:,:), h_wyi(:,:,:)
    complex(dp), allocatable, save :: h_basis(:,:,:,:)
    real(dp), allocatable, save :: h_tmp(:,:,:)                           ! 主机路径累加和积项的临时数组
contains

    !> \brief 初始化: 分配并置零; 可带和积项数
    subroutine init_grid_hamiltonian_3d(h, n1, n2, n3, n_sop_terms)
        type(grid_hamiltonian_3d_t), intent(out) :: h
        integer, intent(in) :: n1, n2, n3
        integer, intent(in), optional :: n_sop_terms
        integer :: ns

        ns = 0
        if (present(n_sop_terms)) ns = n_sop_terms
        if (n1 < 1 .or. n2 < 1 .or. n3 < 1 .or. ns < 0) then
            write (*, '(A)') "init_grid_hamiltonian_3d: grid sizes must be >= 1 and n_sop_terms >= 0"
            error stop 1
        end if
        h%n1 = n1
        h%n2 = n2
        h%n3 = n3
        h%n_sop_terms = ns
        h%has_t1 = .false.
        h%has_t2 = .false.
        h%has_t3 = .false.
        h%has_pot = .false.
        allocate (h%t1(n1, n1), h%t2(n2, n2), h%t3(n3, n3), h%vpot(n1, n2, n3))
        h%t1 = 0.0_dp
        h%t2 = 0.0_dp
        h%t3 = 0.0_dp
        h%vpot = 0.0_dp
        ! 设备因子数组按项数分配: 0 项时留一个零系数项 (被跳过), 避免零长数组进数据区域
        call init_sop_hamiltonian_3d(h%sop, n1, n2, n3, max(1, ns))
        h%initialized = .true.
    end subroutine init_grid_hamiltonian_3d

    !> \brief 释放 (intent(out) 自动释放全部组件)
    subroutine destroy_grid_hamiltonian_3d(h)
        type(grid_hamiltonian_3d_t), intent(out) :: h
    end subroutine destroy_grid_hamiltonian_3d

    !> \brief 一次作用 y = H x (无状态接口: 每次调用传输入/输出各一次; x 与 y 不得别名)
    !> \param[in] use_gpu 覆盖自动选择: .true. 请求卸载 (非 GPU 构建或无可见设备时回退主机),
    !!            .false. 强制主机; 缺省时点数 >= GRID3D_GPU_MIN_N 才卸载
    subroutine grid_h_apply_3d(h, x, y, use_gpu)
        type(grid_hamiltonian_3d_t), intent(in) :: h
        real(dp), intent(in) :: x(h%n1, h%n2, h%n3)
        real(dp), intent(out) :: y(h%n1, h%n2, h%n3)
        logical, intent(in), optional :: use_gpu
        logical :: on_gpu, ok

        if (.not. h%initialized) then
            write (*, '(A)') "grid_h_apply_3d: Hamiltonian not initialized"
            error stop 1
        end if
        on_gpu = .false.
        if (gpu_acc_build) then
            if (h%n1 * h%n2 * h%n3 >= GRID3D_GPU_MIN_N) on_gpu = gpu_device_present()
        end if
        if (present(use_gpu)) then
            on_gpu = .false.
            if (use_gpu .and. gpu_acc_build) on_gpu = gpu_device_present()
        end if

        if (on_gpu) then
            call pack_operators(h)
            call sop_apply_dev_enter(h%sop, h%n1, h%n2, h%n3)
            !$acc data copyin(x, d_t1t, d_t2, d_t3, d_pot) copyout(y)
            call h_apply_dev(h, h%n1, h%n2, h%n3, x, y, ok)
            !$acc end data
            call sop_apply_dev_exit()
            ! 设备 BLAS 失败: 在主机上重算, 结果不致半成品
            if (.not. ok) call h_apply_host(h, h%n1, h%n2, h%n3, x, y)
        else
            call h_apply_host(h, h%n1, h%n2, h%n3, x, y)
        end if
    end subroutine grid_h_apply_3d
    !> \brief Krylov 传播单步: psi(t+dt) = exp(-i H dt) psi(t), 原位更新
    !> \details 复 Hermitian Lanczos: 整个复波函数进一个 Krylov 空间 (复内积), 三对角矩阵实对称,
    !!          exp(-i T_m dt) 幺正 —— 无论是否收敛, 范数都守恒到舍入. (把实部 / 虚部分别放进各自的
    !!          Krylov 空间再拼起来的做法代价相同, 却不严格幺正: 未收敛时刚性格点上范数会随步数漂移.)
    !> \param[in]    m_krylov Krylov 子空间最大维数 (常用 6~20; 不变子空间自动提前终止)
    !> \param[out]   err_est 后验误差估计 (可选)
    !> \param[out]   m_used  实际使用的 Krylov 维数 (可选)
    !> \param[out]   stat    状态码 (0 正常; 对角化失败时该步不传播, psi 停在该步起点)
    !> \param[in]    use_gpu 覆盖自动选择: .true. 请求设备驻留路径 (非 GPU 构建或无可见设备时
    !!            回退主机), .false. 强制主机; 缺省时有可见设备就用 (Krylov 循环把传输摊薄,
    !!            不设规模阈值)
    subroutine grid_h_krylov_step_3d(h, psi, dt, m_krylov, err_est, m_used, stat, use_gpu)
        type(grid_hamiltonian_3d_t), intent(in) :: h
        complex(dp), intent(inout) :: psi(h%n1, h%n2, h%n3)   ! (n1,n2,n3)
        real(dp), intent(in) :: dt
        integer, intent(in) :: m_krylov
        real(dp), intent(out), optional :: err_est
        integer, intent(out), optional :: m_used
        integer, intent(out) :: stat
        logical, intent(in), optional :: use_gpu
        integer :: mu

        call krylov_public(h, psi, dt, m_krylov, 1, err_est, mu, stat, use_gpu)
        if (present(m_used)) m_used = mu
    end subroutine grid_h_krylov_step_3d

    !> \brief 整条轨迹的 Krylov 传播 (设备路径: 整条轨迹在一个数据区域内, 波函数只在首尾传输)
    !> \param[inout] psi      波函数, 传播 n_steps 步
    !> \param[in]    dt       时间步长 (a.u.)
    !> \param[in]    m_krylov Krylov 维数
    !> \param[in]    n_steps  步数 (>= 0; 0 步为空操作)
    !> \param[out]   max_err  步内后验误差估计的最大值 (可选)
    !> \param[out]   stat     状态码 (0 正常)
    !> \param[in]    use_gpu  覆盖 (同 grid_h_krylov_step_3d)
    subroutine grid_h_krylov_propagate_3d(h, psi, dt, m_krylov, n_steps, max_err, stat, use_gpu)
        type(grid_hamiltonian_3d_t), intent(in) :: h
        complex(dp), intent(inout) :: psi(h%n1, h%n2, h%n3)   ! (n1,n2,n3)
        real(dp), intent(in) :: dt
        integer, intent(in) :: m_krylov, n_steps
        real(dp), intent(out), optional :: max_err
        integer, intent(out) :: stat
        logical, intent(in), optional :: use_gpu
        integer :: mu

        call krylov_public(h, psi, dt, m_krylov, n_steps, max_err, mu, stat, use_gpu)
    end subroutine grid_h_krylov_propagate_3d

    ! ---- 分派与两条路径 -----------------------------------------------------------

    !> \brief 两个公开 Krylov 例程的公共部分: 校验、三级分派、设备 BLAS 失败时主机重算
    subroutine krylov_public(h, psi, dt, m_krylov, n_steps, err_out, m_used, stat, use_gpu)
        type(grid_hamiltonian_3d_t), intent(in) :: h
        complex(dp), intent(inout) :: psi(h%n1, h%n2, h%n3)
        real(dp), intent(in) :: dt
        integer, intent(in) :: m_krylov, n_steps
        real(dp), intent(out), optional :: err_out
        integer, intent(out) :: m_used, stat
        logical, intent(in), optional :: use_gpu

        logical :: on_gpu
        real(dp) :: e

        stat = GRID3D_ERR_NOT_INIT          ! intent(out): 先置失败码, 全部检查通过才改写
        if (present(err_out)) err_out = 0.0_dp
        m_used = 0
        if (.not. h%initialized) return
        if (m_krylov < 1 .or. max(2, m_krylov) > MAX_KRYLOV) then
            stat = GRID3D_ERR_KRYLOV
            return
        end if
        if (n_steps < 0) then
            write (*, '(A)') "grid_h_krylov_propagate_3d: n_steps must be >= 0"
            error stop 1
        end if
        if (n_steps == 0) then
            stat = GRID3D_OK
            return
        end if
        on_gpu = .false.
        if (gpu_acc_build) on_gpu = gpu_device_present()
        if (present(use_gpu)) then
            on_gpu = .false.
            if (use_gpu .and. gpu_acc_build) on_gpu = gpu_device_present()
        end if
        if (on_gpu) then
            call krylov_device(h, psi, h%n1, h%n2, h%n3, dt, m_krylov, n_steps, e, m_used, stat)
            if (stat /= GRID3D_ERR_BLAS) then
                if (present(err_out)) err_out = e
                return
            end if
            ! 设备 BLAS 失败: psi 未动 —— 在主机上整体重算
        end if
        call krylov_host(h, psi, h%n1, h%n2, h%n3, dt, m_krylov, n_steps, e, m_used, stat)
        if (present(err_out)) err_out = e
    end subroutine krylov_public

    !> \brief 主机路径: 每步一次 Lanczos, 原位更新; 对角化失败的步不更新
    subroutine krylov_host(h, psi, n1, n2, n3, dt, m_krylov, n_steps, max_err, m_used, stat)
        type(grid_hamiltonian_3d_t), intent(in) :: h
        integer, intent(in) :: n1, n2, n3, m_krylov, n_steps
        complex(dp), intent(inout) :: psi(n1, n2, n3)
        real(dp), intent(in) :: dt
        real(dp), intent(out) :: max_err
        integer, intent(out) :: m_used, stat
        integer :: mm, step, m_eff, st_l
        real(dp) :: err_l

        mm = max(2, m_krylov)
        call ensure_hworkspace(n1, n2, n3)
        call ensure_hbasis(n1, n2, n3, mm)
        max_err = 0.0_dp
        m_used = 0
        st_l = 0
        do step = 1, n_steps
            call lanczos_host(h, n1, n2, n3, mm, dt, psi, h_out, m_eff, err_l, st_l)
            if (st_l /= 0) exit
            psi = h_out
            max_err = max(max_err, err_l)
            m_used = max(m_used, m_eff)
        end do
        stat = GRID3D_OK
        if (st_l /= 0) stat = GRID3D_ERR_DIAG
    end subroutine krylov_host

    !> \brief 设备路径: n_steps 步在一个数据区域内 (波函数、Krylov 基、因子只在首尾传输;
    !!          循环内主机只接收每步两个 Lanczos 标量)。设备 BLAS 失败时不回写 (psi 未动),
    !!          stat = GRID3D_ERR_BLAS 交调用方在主机重算; 对角化失败时已完成的步照常回写。
    subroutine krylov_device(h, psi, n1, n2, n3, dt, m_krylov, n_steps, max_err, m_used, stat)
        type(grid_hamiltonian_3d_t), intent(in) :: h
        integer, intent(in) :: n1, n2, n3, m_krylov, n_steps
        complex(dp), intent(inout) :: psi(n1, n2, n3)
        real(dp), intent(in) :: dt
        real(dp), intent(out) :: max_err
        integer, intent(out) :: m_used, stat
        integer :: mm, step, m_eff, st_l
        real(dp) :: err_l
        logical :: ok

        mm = max(2, m_krylov)
        call ensure_workspace(n1, n2, n3)
        call ensure_basis(n1, n2, n3, mm)
        call pack_operators(h)
        k_psi = psi
        max_err = 0.0_dp
        m_used = 0
        st_l = 0
        ok = .true.
        call sop_apply_dev_enter(h%sop, n1, n2, n3)
        !$acc data copy(k_psi) create(k_out, k_w, k_x, k_xr, k_xi, k_wyr, k_wyi, k_basis, k_c, k_proj_re, k_proj_im) &
        !$acc      copyin(d_t1t, d_t2, d_t3, d_pot)
        do step = 1, n_steps
            call lanczos_dev(h, n1, n2, n3, mm, dt, k_psi, k_out, m_eff, err_l, st_l, ok)
            if (.not. ok .or. st_l /= 0) exit
            call dev_copy_c(n1, n2, n3, k_out, k_psi)
            max_err = max(max_err, err_l)
            m_used = max(m_used, m_eff)
        end do
        !$acc end data
        call sop_apply_dev_exit()
        stat = GRID3D_OK
        if (.not. ok) then
            stat = GRID3D_ERR_BLAS
        else if (st_l /= 0) then
            stat = GRID3D_ERR_DIAG
        end if
        ! 对角化失败: k_psi 停在失败那一步的起点 (已完成的步照常回写); BLAS 失败: 不回写
        if (ok) psi = k_psi
    end subroutine krylov_device

    ! ---- 复 Hermitian Lanczos: 主机版与设备版逐句对应 ----------------------------------

    !> \brief 主机上的复 Lanczos: 复向量 xv -> exp(-i H dt) xv (out)。两遍 Gram-Schmidt 全重正交,
    !!          每遍投影 (数组归约) 与累减 (融合) 各一遍扫过网格, OpenMP 并行。
    !!          对角化失败: out = xv, stat = 1。
    subroutine lanczos_host(h, n1, n2, n3, mm, dt, xv, out, m_eff, err_est, stat)
        type(grid_hamiltonian_3d_t), intent(in) :: h
        integer, intent(in) :: n1, n2, n3, mm
        real(dp), intent(in) :: dt
        complex(dp), intent(in) :: xv(n1, n2, n3)
        complex(dp), intent(out) :: out(n1, n2, n3)
        integer, intent(out) :: m_eff, stat
        real(dp), intent(out) :: err_est

        real(dp) :: alpha(mm), beta(mm + 1)
        real(dp), allocatable :: umat(:, :)          ! (m_eff, m_eff): 不变子空间提前终止时小于 mm
        complex(dp) :: coeffs(mm), cvec(mm), proj(mm)
        real(dp) :: nrm, nrm2, nrmw, tol, aim
        integer :: j, i, pass

        stat = 0
        err_est = 0.0_dp
        m_eff = 0
        call host_dotc(n1, n2, n3, xv, xv, nrm2, aim)
        nrm = sqrt(max(nrm2, 0.0_dp))
        if (nrm <= tiny(1.0_dp)) then
            out = (0.0_dp, 0.0_dp)      ! 零分量: 传播后仍为零
            return
        end if
        tol = 1.0e-14_dp * nrm
        beta(1) = 0.0_dp
        call host_basis_from_c(n1, n2, n3, mm, h_basis, 1, 1.0_dp / nrm, xv)
        do j = 1, mm
            call host_basis_to_c(n1, n2, n3, mm, h_basis, j, h_x)
            call h_apply_c_host(h, n1, n2, n3, h_x, h_w)
            call host_dotc(n1, n2, n3, h_x, h_w, alpha(j), aim)      ! alpha_j = Re <v_j | H v_j>
            ! 三项递推的减法, 再两遍经典 Gram-Schmidt 全重正交 (每遍: 先全部投影, 再一遍累减)
            call host_axpy_v_c(n1, n2, n3, mm, h_basis, j, -alpha(j), 0.0_dp, h_w)
            if (j > 1) call host_axpy_v_c(n1, n2, n3, mm, h_basis, j - 1, -beta(j), 0.0_dp, h_w)
            do pass = 1, 2
                call host_proj_all_c(n1, n2, n3, mm, j, h_basis, h_w, proj)
                call host_axpy_all_c(n1, n2, n3, mm, j, h_basis, proj, h_w)
            end do
            call host_dotc(n1, n2, n3, h_w, h_w, nrm2, aim)
            nrmw = sqrt(max(nrm2, 0.0_dp))
            beta(j + 1) = nrmw
            if (nrmw <= tol) then
                ! 不变子空间: Krylov 空间维数耗尽, 该子空间内传播严格精确
                m_eff = j
                exit
            end if
            if (j < mm) call host_basis_from_c(n1, n2, n3, mm, h_basis, j + 1, 1.0_dp / nrmw, h_w)
        end do
        if (m_eff == 0) m_eff = mm

        allocate (umat(m_eff, m_eff))
        call lanczos_exp_coeffs(alpha, beta, m_eff, dt, umat, coeffs, err_est, stat)
        if (stat /= 0) then
            out = xv
            return
        end if
        ! exp(-i H dt) xv ~ nrm * V_m U [e^{-i lam dt} U(1, j)] = sum_i cvec(i) v_i,  cvec = U * coeffs
        do i = 1, m_eff
            cvec(i) = sum(umat(i, 1:m_eff) * coeffs(1:m_eff))
        end do
        call host_assemble_c(n1, n2, n3, mm, h_basis, m_eff, cvec, nrm, out)
    end subroutine lanczos_host

    !> \brief 设备上的复 Lanczos (与 lanczos_host 逐句对应): Krylov 基留在设备上,
    !!          每遍投影是一个复数组归约内核、累减是一个内核, 投影结果不回主机;
    !!          主机只接收每步两个标量 (alpha_j 与剩余范数)。ok = .false.: 设备 BLAS 失败。
    subroutine lanczos_dev(h, n1, n2, n3, mm, dt, xv, out, m_eff, err_est, stat, ok)
        type(grid_hamiltonian_3d_t), intent(in) :: h
        integer, intent(in) :: n1, n2, n3, mm
        real(dp), intent(in) :: dt
        complex(dp), intent(in) :: xv(n1, n2, n3)
        complex(dp), intent(out) :: out(n1, n2, n3)
        integer, intent(out) :: m_eff, stat
        real(dp), intent(out) :: err_est
        logical, intent(out) :: ok

        real(dp) :: alpha(mm), beta(mm + 1)
        real(dp), allocatable :: umat(:, :)          ! (m_eff, m_eff): 不变子空间提前终止时小于 mm
        complex(dp) :: coeffs(mm), cvec(mm)
        real(dp) :: nrm, nrm2, nrmw, tol, aim
        integer :: j, i, pass

        stat = 0
        err_est = 0.0_dp
        ok = .true.
        m_eff = 0
        !$acc data present(xv, out, k_w, k_x, k_xr, k_xi, k_wyr, k_wyi, k_basis, k_c, k_proj_re, k_proj_im, &
        !$acc               d_t1t, d_t2, d_t3, d_pot)
        call dev_dotc(n1, n2, n3, xv, xv, nrm2, aim)
        nrm = sqrt(max(nrm2, 0.0_dp))
        if (nrm <= tiny(1.0_dp)) then
            call dev_zero_c(n1, n2, n3, out)      ! 零分量: 传播后仍为零
        else
            tol = 1.0e-14_dp * nrm
            beta(1) = 0.0_dp
            call dev_basis_from_c(n1, n2, n3, mm, k_basis, 1, 1.0_dp / nrm, 0.0_dp, xv)
            do j = 1, mm
                call dev_basis_to_c(n1, n2, n3, mm, k_basis, j, k_x)
                call h_apply_c_dev(h, n1, n2, n3, k_x, k_w, ok)
                if (.not. ok) exit
                call dev_dotc(n1, n2, n3, k_x, k_w, alpha(j), aim)
                call dev_axpy_v_c(n1, n2, n3, mm, k_basis, j, -alpha(j), 0.0_dp, k_w)
                if (j > 1) call dev_axpy_v_c(n1, n2, n3, mm, k_basis, j - 1, -beta(j), 0.0_dp, k_w)
                do pass = 1, 2
                    call dev_zero_vec(j, k_proj_re(1:j), k_proj_im(1:j))
                    call dev_project_c(n1, n2, n3, mm, j, k_basis, k_w, k_proj_re, k_proj_im)
                    call dev_axpy_all_c(n1, n2, n3, mm, j, k_basis, k_proj_re, k_proj_im, k_w)
                end do
                call dev_dotc(n1, n2, n3, k_w, k_w, nrm2, aim)
                nrmw = sqrt(max(nrm2, 0.0_dp))
                beta(j + 1) = nrmw
                if (nrmw <= tol) then
                    m_eff = j
                    exit
                end if
                if (j < mm) call dev_basis_from_c(n1, n2, n3, mm, k_basis, j + 1, 1.0_dp / nrmw, 0.0_dp, k_w)
            end do
            if (m_eff == 0) m_eff = mm        ! 跑满 mm 步: 与主机版同 (漏掉这一行会让非终止分支以 m_eff = 0 失败)
            if (ok) then
                allocate (umat(m_eff, m_eff))
                call lanczos_exp_coeffs(alpha, beta, m_eff, dt, umat, coeffs, err_est, stat)
                if (stat /= 0) then
                    ! 对角化失败: 不传播, 起始向量原样交回, 由 stat 报告
                    call dev_copy_c(n1, n2, n3, xv, out)
                else
                    do i = 1, m_eff
                        cvec(i) = sum(umat(i, 1:m_eff) * coeffs(1:m_eff))
                    end do
                    k_c(1:m_eff) = cvec(1:m_eff)
                    !$acc update device(k_c(1:m_eff))
                    call dev_assemble_c(n1, n2, n3, mm, k_basis, m_eff, k_c, nrm, out)
                end if
            end if
        end if
        !$acc end data
    end subroutine lanczos_dev

    !> \brief 主机: y = H x (复向量: H 实对称, 实部 / 虚部分别作用)
    subroutine h_apply_c_host(h, n1, n2, n3, x, y)
        type(grid_hamiltonian_3d_t), intent(in) :: h
        integer, intent(in) :: n1, n2, n3
        complex(dp), intent(in) :: x(n1, n2, n3)
        complex(dp), intent(out) :: y(n1, n2, n3)
        integer :: i1, i2, i3
        !$omp parallel do collapse(3)
        do i3 = 1, n3
            do i2 = 1, n2
                do i1 = 1, n1
                    h_xr(i1, i2, i3) = real(x(i1, i2, i3), dp)
                    h_xi(i1, i2, i3) = aimag(x(i1, i2, i3))
                end do
            end do
        end do
        !$omp end parallel do
        call h_apply_host(h, n1, n2, n3, h_xr, h_wyr)
        call h_apply_host(h, n1, n2, n3, h_xi, h_wyi)
        !$omp parallel do collapse(3)
        do i3 = 1, n3
            do i2 = 1, n2
                do i1 = 1, n1
                    y(i1, i2, i3) = cmplx(h_wyr(i1, i2, i3), h_wyi(i1, i2, i3), kind=dp)
                end do
            end do
        end do
        !$omp end parallel do
    end subroutine h_apply_c_host

    !> \brief 设备: y = H x (复向量; 须在调用方的数据区域内)
    subroutine h_apply_c_dev(h, n1, n2, n3, x, y, ok)
        type(grid_hamiltonian_3d_t), intent(in) :: h
        integer, intent(in) :: n1, n2, n3
        complex(dp), intent(in) :: x(n1, n2, n3)
        complex(dp), intent(out) :: y(n1, n2, n3)
        logical, intent(out) :: ok
        logical :: ok1
        call dev_split_c(n1, n2, n3, x, k_xr, k_xi)
        call h_apply_dev(h, n1, n2, n3, k_xr, k_wyr, ok)
        if (ok) call h_apply_dev(h, n1, n2, n3, k_xi, k_wyi, ok1)
        if (ok) ok = ok1
        call dev_merge_c(n1, n2, n3, k_wyr, k_wyi, y)
    end subroutine h_apply_c_dev

    ! ---- 主机路径的作用 ------------------------------------------------------------

    !> \brief y = H x (主机, OpenMP 并行; 行累加形式同 mod_sop_hamiltonian 的 sop_apply_host)
    subroutine h_apply_host(h, n1, n2, n3, x, y)
        type(grid_hamiltonian_3d_t), intent(in) :: h
        integer, intent(in) :: n1, n2, n3
        real(dp), intent(in) :: x(n1, n2, n3)
        real(dp), intent(out) :: y(n1, n2, n3)
        real(dp) :: t1t(n1, n1)
        real(dp) :: hk, ck
        logical :: overwrite
        integer :: i1, i2, i3, k

        overwrite = .true.
        if (h%has_t1) then
            if (overwrite) y = 0.0_dp
            overwrite = .false.
            t1t = transpose(h%t1)                   ! 行累加要按行读: 存转置
            !$omp parallel do collapse(2) private(i1, i2, i3, k, hk)
            do i3 = 1, n3
                do i2 = 1, n2
                    do k = 1, n1
                        hk = x(k, i2, i3)
                        do i1 = 1, n1
                            y(i1, i2, i3) = y(i1, i2, i3) + t1t(k, i1) * hk
                        end do
                    end do
                end do
            end do
            !$omp end parallel do
        end if
        if (h%has_t2) then
            if (overwrite) y = 0.0_dp
            overwrite = .false.
            !$omp parallel do collapse(2) private(i1, i2, i3, k)
            do i3 = 1, n3
                do i2 = 1, n2
                    do k = 1, n2
                        do i1 = 1, n1
                            y(i1, i2, i3) = y(i1, i2, i3) + h%t2(i2, k) * x(i1, k, i3)
                        end do
                    end do
                end do
            end do
            !$omp end parallel do
        end if
        if (h%has_t3) then
            if (overwrite) y = 0.0_dp
            overwrite = .false.
            !$omp parallel do private(i1, i2, i3, k, ck)
            do i3 = 1, n3
                do k = 1, n3
                    ck = h%t3(i3, k)
                    do i2 = 1, n2
                        do i1 = 1, n1
                            y(i1, i2, i3) = y(i1, i2, i3) + ck * x(i1, i2, k)
                        end do
                    end do
                end do
            end do
            !$omp end parallel do
        end if
        if (h%has_pot) then
            if (overwrite) then
                !$omp parallel do collapse(3) private(i1, i2, i3)
                do i3 = 1, n3
                    do i2 = 1, n2
                        do i1 = 1, n1
                            y(i1, i2, i3) = h%vpot(i1, i2, i3) * x(i1, i2, i3)
                        end do
                    end do
                end do
                !$omp end parallel do
                overwrite = .false.
            else
                !$omp parallel do collapse(3) private(i1, i2, i3)
                do i3 = 1, n3
                    do i2 = 1, n2
                        do i1 = 1, n1
                            y(i1, i2, i3) = y(i1, i2, i3) + h%vpot(i1, i2, i3) * x(i1, i2, i3)
                        end do
                    end do
                end do
                !$omp end parallel do
            end if
        end if
        if (sop_active(h%sop)) then
            if (overwrite) then
                call sop_apply_host(h%sop, n1, n2, n3, x, y)      ! 自己清零后累加
                overwrite = .false.
            else
                call ensure_tmp(n1, n2, n3)
                call sop_apply_host(h%sop, n1, n2, n3, x, h_tmp)
                !$omp parallel do collapse(3) private(i1, i2, i3)
                do i3 = 1, n3
                    do i2 = 1, n2
                        do i1 = 1, n1
                            y(i1, i2, i3) = y(i1, i2, i3) + h_tmp(i1, i2, i3)
                        end do
                    end do
                end do
                !$omp end parallel do
            end if
        end if
        if (overwrite) y = 0.0_dp          ! H = 0
    end subroutine h_apply_host

    !> \brief 是否有系数非零的和积项 (主机路径据此跳过整段和积作用)
    logical function sop_active(sop) result(active)
        type(sop_hamiltonian_3d_t), intent(in) :: sop
        active = any(abs(sop%coeffs) >= 1.0e-30_dp)
    end function sop_active

    ! ---- 设备路径的作用 (须在调用方的数据区域内) --------------------------------------

    !> \brief y = H x, 调用期间无主机-设备传输 (三个一维收缩 + 逐点乘势 + 和积项)
    subroutine h_apply_dev(h, n1, n2, n3, x, y, ok)
        type(grid_hamiltonian_3d_t), intent(in) :: h
        integer, intent(in) :: n1, n2, n3
        real(dp), intent(in) :: x(n1, n2, n3)
        real(dp), intent(inout) :: y(n1, n2, n3)
        logical, intent(out) :: ok
        logical :: overwrite, sop_ok
        integer :: st

        st = GPUBLAS_OK
        overwrite = .true.
        !$acc data present(x, y, d_t1t, d_t2, d_t3, d_pot)
        if (h%has_t1) then
            call dev_contract_1(n1, n2, n3, d_t1t, x, y, overwrite, st)
            overwrite = .false.
        end if
        if (h%has_t2) then
            call dev_contract_2(n1, n2, n3, d_t2, x, y, overwrite, st)
            overwrite = .false.
        end if
        if (h%has_t3) then
            call dev_contract_3(n1, n2, n3, d_t3, x, y, overwrite, st)
            overwrite = .false.
        end if
        if (h%has_pot) then
            call dev_add_pot(n1, n2, n3, d_pot, x, y, overwrite)
            overwrite = .false.
        end if
        ! 和积项 (没有别的项时由它负责写入 / 清零)
        call sop_apply_dev_core(h%sop, n1, n2, n3, x, y, .not. overwrite, sop_ok)
        !$acc end data
        ok = (st == GPUBLAS_OK) .and. sop_ok
    end subroutine h_apply_dev

    !> \brief 沿维度 1 的收缩: y = beta*y + T1 x, a_t(k,i1) = T1(i1,k)  (单个 GEMM)
    subroutine dev_contract_1(n1, n2, n3, a_t, x, y, overwrite, stat)
        integer, intent(in) :: n1, n2, n3
        real(dp), intent(in), target :: a_t(n1, n1)
        real(dp), intent(in), target :: x(n1, n2, n3)
        real(dp), intent(inout), target :: y(n1, n2, n3)
        logical, intent(in) :: overwrite
        integer, intent(inout) :: stat
#if defined(GM_HAVE_CUBLAS)
        real(dp), target :: alpha, beta
#endif
#if !defined(GM_HAVE_CUBLAS)
        real(dp) :: acc, acc1, acc2, acc3
        integer :: i1, i2, i3, k
#endif

#if defined(GM_HAVE_CUBLAS)
        alpha = 1.0_dp
        beta = 0.0_dp
        if (.not. overwrite) beta = 1.0_dp
        call gpublas_dgemm('T', 'N', n1, n2 * n3, n1, alpha, a_t, n1, x, n1, beta, y, n1, stat)
#else
        ! 未链接 cuBLAS: 手写内核 (每线程一个输出点, 显式 gang vector, 内层串行 —— 见 mod_sop_hamiltonian)
        !$acc parallel loop collapse(3) gang vector vector_length(128) private(k, acc, acc1, acc2, acc3)
        do i3 = 1, n3
            do i2 = 1, n2
                do i1 = 1, n1
                    acc = 0.0_dp
                    acc1 = 0.0_dp
                    acc2 = 0.0_dp
                    acc3 = 0.0_dp
                    !$acc loop seq
                    do k = 1, n1, 4
                        acc = acc + a_t(k, i1) * x(k, i2, i3)
                        if (k + 1 <= n1) acc1 = acc1 + a_t(k + 1, i1) * x(k + 1, i2, i3)
                        if (k + 2 <= n1) acc2 = acc2 + a_t(k + 2, i1) * x(k + 2, i2, i3)
                        if (k + 3 <= n1) acc3 = acc3 + a_t(k + 3, i1) * x(k + 3, i2, i3)
                    end do
                    if (overwrite) then
                        y(i1, i2, i3) = ((acc + acc1) + (acc2 + acc3))
                    else
                        y(i1, i2, i3) = y(i1, i2, i3) + ((acc + acc1) + (acc2 + acc3))
                    end if
                end do
            end do
        end do
#endif
    end subroutine dev_contract_1

    !> \brief 沿维度 2 的收缩: y = beta*y + (I x T2 x I) x, a(i2,k) = T2(i2,k)  (每个 i3 平面一个 GEMM)
    subroutine dev_contract_2(n1, n2, n3, a, x, y, overwrite, stat)
        integer, intent(in) :: n1, n2, n3
        real(dp), intent(in), target :: a(n2, n2)
        real(dp), intent(in), target :: x(n1, n2, n3)
        real(dp), intent(inout), target :: y(n1, n2, n3)
        logical, intent(in) :: overwrite
        integer, intent(inout) :: stat
#if defined(GM_HAVE_CUBLAS)
        real(dp), target :: alpha, beta
#endif
#if !defined(GM_HAVE_CUBLAS)
        real(dp) :: acc
        integer :: i1, i2, i3, k
#endif

#if defined(GM_HAVE_CUBLAS)
        alpha = 1.0_dp
        beta = 0.0_dp
        if (.not. overwrite) beta = 1.0_dp
        call gpublas_dgemm_batched('N', 'T', n1, n2, n2, alpha, x, n1, int(n1 * n2, 8), a, n2, 0_8, beta, y, n1, &
                                   int(n1 * n2, 8), n3, stat)
#else
        !$acc parallel loop collapse(3) gang vector vector_length(128) private(k, acc)
        do i3 = 1, n3
            do i2 = 1, n2
                do i1 = 1, n1
                    acc = 0.0_dp
                    !$acc loop seq
                    do k = 1, n2
                        acc = acc + a(i2, k) * x(i1, k, i3)
                    end do
                    if (overwrite) then
                        y(i1, i2, i3) = acc
                    else
                        y(i1, i2, i3) = y(i1, i2, i3) + acc
                    end if
                end do
            end do
        end do
#endif
    end subroutine dev_contract_2

    !> \brief 沿维度 3 的收缩: y = beta*y + (I x I x T3) x, a(i3,k) = T3(i3,k)  (单个 GEMM)
    subroutine dev_contract_3(n1, n2, n3, a, x, y, overwrite, stat)
        integer, intent(in) :: n1, n2, n3
        real(dp), intent(in), target :: a(n3, n3)
        real(dp), intent(in), target :: x(n1, n2, n3)
        real(dp), intent(inout), target :: y(n1, n2, n3)
        logical, intent(in) :: overwrite
        integer, intent(inout) :: stat
#if defined(GM_HAVE_CUBLAS)
        real(dp), target :: alpha, beta
#endif
#if !defined(GM_HAVE_CUBLAS)
        real(dp) :: acc
        integer :: i1, i2, i3, k
#endif

#if defined(GM_HAVE_CUBLAS)
        alpha = 1.0_dp
        beta = 0.0_dp
        if (.not. overwrite) beta = 1.0_dp
        call gpublas_dgemm('N', 'T', n1 * n2, n3, n3, alpha, x, n1 * n2, a, n3, beta, y, n1 * n2, stat)
#else
        !$acc parallel loop collapse(3) gang vector vector_length(128) private(k, acc)
        do i3 = 1, n3
            do i2 = 1, n2
                do i1 = 1, n1
                    acc = 0.0_dp
                    !$acc loop seq
                    do k = 1, n3
                        acc = acc + a(i3, k) * x(i1, i2, k)
                    end do
                    if (overwrite) then
                        y(i1, i2, i3) = acc
                    else
                        y(i1, i2, i3) = y(i1, i2, i3) + acc
                    end if
                end do
            end do
        end do
#endif
    end subroutine dev_contract_3


    !> y = v * x (overwrite) 或 y = y + v * x
    subroutine dev_add_pot(n1, n2, n3, v, x, y, overwrite)
        integer, intent(in) :: n1, n2, n3
        real(dp), intent(in) :: v(n1, n2, n3), x(n1, n2, n3)
        real(dp), intent(inout) :: y(n1, n2, n3)
        logical, intent(in) :: overwrite
        integer :: i1, i2, i3
        if (overwrite) then
            !$acc parallel loop collapse(3)
            do i3 = 1, n3
                do i2 = 1, n2
                    do i1 = 1, n1
                        y(i1, i2, i3) = v(i1, i2, i3) * x(i1, i2, i3)
                    end do
                end do
            end do
        else
            !$acc parallel loop collapse(3)
            do i3 = 1, n3
                do i2 = 1, n2
                    do i1 = 1, n1
                        y(i1, i2, i3) = y(i1, i2, i3) + v(i1, i2, i3) * x(i1, i2, i3)
                    end do
                end do
            end do
        end if
    end subroutine dev_add_pot


    ! ---- 设备内核 (只在设备路径里调用; 只含 !$acc 指令) --------------------------------

    subroutine dev_copy_c(n1, n2, n3, x, y)
        integer, intent(in) :: n1, n2, n3
        complex(dp), intent(in) :: x(n1, n2, n3)
        complex(dp), intent(out) :: y(n1, n2, n3)
        integer :: i1, i2, i3
        !$acc parallel loop collapse(3)
        do i3 = 1, n3
            do i2 = 1, n2
                do i1 = 1, n1
                    y(i1, i2, i3) = x(i1, i2, i3)
                end do
            end do
        end do
    end subroutine dev_copy_c

    subroutine dev_zero_c(n1, n2, n3, x)
        integer, intent(in) :: n1, n2, n3
        complex(dp), intent(out) :: x(n1, n2, n3)
        integer :: i1, i2, i3
        !$acc parallel loop collapse(3)
        do i3 = 1, n3
            do i2 = 1, n2
                do i1 = 1, n1
                    x(i1, i2, i3) = (0.0_dp, 0.0_dp)
                end do
            end do
        end do
    end subroutine dev_zero_c

    !> xr = Re xc, xi = Im xc
    subroutine dev_split_c(n1, n2, n3, xc, xr, xi)
        integer, intent(in) :: n1, n2, n3
        complex(dp), intent(in) :: xc(n1, n2, n3)
        real(dp), intent(out) :: xr(n1, n2, n3), xi(n1, n2, n3)
        integer :: i1, i2, i3
        !$acc parallel loop collapse(3)
        do i3 = 1, n3
            do i2 = 1, n2
                do i1 = 1, n1
                    xr(i1, i2, i3) = real(xc(i1, i2, i3), dp)
                    xi(i1, i2, i3) = aimag(xc(i1, i2, i3))
                end do
            end do
        end do
    end subroutine dev_split_c

    !> yc = yr + i yi
    subroutine dev_merge_c(n1, n2, n3, yr, yi, yc)
        integer, intent(in) :: n1, n2, n3
        real(dp), intent(in) :: yr(n1, n2, n3), yi(n1, n2, n3)
        complex(dp), intent(out) :: yc(n1, n2, n3)
        integer :: i1, i2, i3
        !$acc parallel loop collapse(3)
        do i3 = 1, n3
            do i2 = 1, n2
                do i1 = 1, n1
                    yc(i1, i2, i3) = cmplx(yr(i1, i2, i3), yi(i1, i2, i3), kind=dp)
                end do
            end do
        end do
    end subroutine dev_merge_c

    !> s = sum conjg(x) y   (两个实标量归约; 结果在内核结束后回到主机)
    !!   复数组归约 (`reduction(+:proj)`, proj 为 complex) 在 nvfortran 25.5 / A100 上实测给出错误投影:
    !!   带 collapse(3) 时刚性格点算例的范数守恒失效 (漂移 0.17), 不带 collapse 时 7 步轨迹对精确解偏 0.66,
    !!   而主机路径与拆成实部 / 虚部的两个实归约全部通过 44/44 —— 所以这里一律用实归约并手工展开复数乘法。
    subroutine dev_dotc(n1, n2, n3, x, y, s_re, s_im)
        integer, intent(in) :: n1, n2, n3
        complex(dp), intent(in) :: x(n1, n2, n3), y(n1, n2, n3)
        real(dp), intent(out) :: s_re, s_im
        real(dp) :: ar, ai
        integer :: i1, i2, i3
        ar = 0.0_dp
        ai = 0.0_dp
        !$acc parallel loop collapse(3) reduction(+:ar, ai)
        do i3 = 1, n3
            do i2 = 1, n2
                do i1 = 1, n1
                    ar = ar + real(x(i1, i2, i3), dp) * real(y(i1, i2, i3), dp) + aimag(x(i1, i2, i3)) * aimag(y(i1, i2, i3))
                    ai = ai + real(x(i1, i2, i3), dp) * aimag(y(i1, i2, i3)) - aimag(x(i1, i2, i3)) * real(y(i1, i2, i3), dp)
                end do
            end do
        end do
        s_re = ar
        s_im = ai
    end subroutine dev_dotc

    !> vb(:, :, :, j) = fac * x
    subroutine dev_basis_from_c(n1, n2, n3, mm, vb, j, fac_re, fac_im, x)
        integer, intent(in) :: n1, n2, n3, mm, j
        complex(dp), intent(out) :: vb(n1, n2, n3, mm)
        real(dp), intent(in) :: fac_re, fac_im
        complex(dp), intent(in) :: x(n1, n2, n3)
        complex(dp) :: fac
        integer :: i1, i2, i3
        fac = cmplx(fac_re, fac_im, kind=dp)
        !$acc parallel loop collapse(3)
        do i3 = 1, n3
            do i2 = 1, n2
                do i1 = 1, n1
                    vb(i1, i2, i3, j) = fac * x(i1, i2, i3)
                end do
            end do
        end do
    end subroutine dev_basis_from_c

    !> y = vb(:, :, :, j)
    subroutine dev_basis_to_c(n1, n2, n3, mm, vb, j, y)
        integer, intent(in) :: n1, n2, n3, mm, j
        complex(dp), intent(in) :: vb(n1, n2, n3, mm)
        complex(dp), intent(out) :: y(n1, n2, n3)
        integer :: i1, i2, i3
        !$acc parallel loop collapse(3)
        do i3 = 1, n3
            do i2 = 1, n2
                do i1 = 1, n1
                    y(i1, i2, i3) = vb(i1, i2, i3, j)
                end do
            end do
        end do
    end subroutine dev_basis_to_c

    !> y = y + a * vb(:, :, :, j)
    subroutine dev_axpy_v_c(n1, n2, n3, mm, vb, j, a_re, a_im, y)
        integer, intent(in) :: n1, n2, n3, mm, j
        complex(dp), intent(in) :: vb(n1, n2, n3, mm)
        real(dp), intent(in) :: a_re, a_im
        complex(dp), intent(inout) :: y(n1, n2, n3)
        complex(dp) :: a
        integer :: i1, i2, i3
        a = cmplx(a_re, a_im, kind=dp)
        !$acc parallel loop collapse(3)
        do i3 = 1, n3
            do i2 = 1, n2
                do i1 = 1, n1
                    y(i1, i2, i3) = y(i1, i2, i3) + a * vb(i1, i2, i3, j)
                end do
            end do
        end do
    end subroutine dev_axpy_v_c

    !> pre(1:j) = pim(1:j) = 0 (设备上的小向量)
    subroutine dev_zero_vec(j, pre, pim)
        integer, intent(in) :: j
        real(dp), intent(out) :: pre(j), pim(j)
        integer :: i
        !$acc parallel loop
        do i = 1, j
            pre(i) = 0.0_dp
            pim(i) = 0.0_dp
        end do
    end subroutine dev_zero_vec

    !> pre/pim(1:j) += Re/Im sum_x conjg(vb(:, :, :, i)) * y   (两个实数组归约; 调用方先在设备上清零)
    subroutine dev_project_c(n1, n2, n3, mm, j, vb, y, pre, pim)
        integer, intent(in) :: n1, n2, n3, mm, j
        complex(dp), intent(in) :: vb(n1, n2, n3, mm), y(n1, n2, n3)
        real(dp), intent(inout) :: pre(mm), pim(mm)
        real(dp) :: vr, vi, yr, yi
        integer :: i1, i2, i3, i
        !$acc parallel loop collapse(3) reduction(+:pre, pim) private(i, vr, vi, yr, yi)
        do i3 = 1, n3
            do i2 = 1, n2
                do i1 = 1, n1
                    yr = real(y(i1, i2, i3), dp)
                    yi = aimag(y(i1, i2, i3))
                    do i = 1, j
                        vr = real(vb(i1, i2, i3, i), dp)
                        vi = aimag(vb(i1, i2, i3, i))
                        pre(i) = pre(i) + vr * yr + vi * yi
                        pim(i) = pim(i) + vr * yi - vi * yr
                    end do
                end do
            end do
        end do
    end subroutine dev_project_c

    !> y = y - sum_{i <= j} proj(i) * vb(:, :, :, i)   (proj 已在设备上, 不经主机)
    subroutine dev_axpy_all_c(n1, n2, n3, mm, j, vb, pre, pim, y)
        integer, intent(in) :: n1, n2, n3, mm, j
        complex(dp), intent(in) :: vb(n1, n2, n3, mm)
        real(dp), intent(in) :: pre(mm), pim(mm)
        complex(dp), intent(inout) :: y(n1, n2, n3)
        complex(dp) :: acc
        integer :: i1, i2, i3, i
        !$acc parallel loop collapse(3) private(i, acc)
        do i3 = 1, n3
            do i2 = 1, n2
                do i1 = 1, n1
                    acc = (0.0_dp, 0.0_dp)
                    do i = 1, j
                        acc = acc + cmplx(pre(i), pim(i), kind=dp) * vb(i1, i2, i3, i)
                    end do
                    y(i1, i2, i3) = y(i1, i2, i3) - acc
                end do
            end do
        end do
    end subroutine dev_axpy_all_c

    !> y = fac * sum_{i <= m} c(i) * vb(:, :, :, i)   (c 须在设备上: 调用方负责)
    subroutine dev_assemble_c(n1, n2, n3, mm, vb, m, c, fac, y)
        integer, intent(in) :: n1, n2, n3, mm, m
        complex(dp), intent(in) :: vb(n1, n2, n3, mm)
        complex(dp), intent(in) :: c(mm)
        real(dp), intent(in) :: fac
        complex(dp), intent(out) :: y(n1, n2, n3)
        complex(dp) :: acc
        integer :: i1, i2, i3, i
        !$acc parallel loop collapse(3) private(i, acc)
        do i3 = 1, n3
            do i2 = 1, n2
                do i1 = 1, n1
                    acc = (0.0_dp, 0.0_dp)
                    do i = 1, m
                        acc = acc + c(i) * vb(i1, i2, i3, i)
                    end do
                    y(i1, i2, i3) = fac * acc
                end do
            end do
        end do
    end subroutine dev_assemble_c

    ! ---- 主机内核 (只含 !$omp 指令) ---------------------------------------------------

    !> s = sum conjg(x) y
    subroutine host_dotc(n1, n2, n3, x, y, s_re, s_im)
        integer, intent(in) :: n1, n2, n3
        complex(dp), intent(in) :: x(n1, n2, n3), y(n1, n2, n3)
        real(dp), intent(out) :: s_re, s_im
        complex(dp) :: acc
        integer :: i1, i2, i3
        acc = (0.0_dp, 0.0_dp)
        !$omp parallel do collapse(2) reduction(+:acc)
        do i3 = 1, n3
            do i2 = 1, n2
                do i1 = 1, n1
                    acc = acc + conjg(x(i1, i2, i3)) * y(i1, i2, i3)
                end do
            end do
        end do
        !$omp end parallel do
        s_re = real(acc, dp)
        s_im = aimag(acc)
    end subroutine host_dotc

    !> vb(:, :, :, j) = fac * x
    subroutine host_basis_from_c(n1, n2, n3, mm, vb, j, fac, x)
        integer, intent(in) :: n1, n2, n3, mm, j
        complex(dp), intent(out) :: vb(n1, n2, n3, mm)
        real(dp), intent(in) :: fac
        complex(dp), intent(in) :: x(n1, n2, n3)
        integer :: i1, i2, i3
        !$omp parallel do collapse(3)
        do i3 = 1, n3
            do i2 = 1, n2
                do i1 = 1, n1
                    vb(i1, i2, i3, j) = fac * x(i1, i2, i3)
                end do
            end do
        end do
        !$omp end parallel do
    end subroutine host_basis_from_c

    !> y = vb(:, :, :, j)
    subroutine host_basis_to_c(n1, n2, n3, mm, vb, j, y)
        integer, intent(in) :: n1, n2, n3, mm, j
        complex(dp), intent(in) :: vb(n1, n2, n3, mm)
        complex(dp), intent(out) :: y(n1, n2, n3)
        integer :: i1, i2, i3
        !$omp parallel do collapse(3)
        do i3 = 1, n3
            do i2 = 1, n2
                do i1 = 1, n1
                    y(i1, i2, i3) = vb(i1, i2, i3, j)
                end do
            end do
        end do
        !$omp end parallel do
    end subroutine host_basis_to_c

    !> y = y + a * vb(:, :, :, j)
    subroutine host_axpy_v_c(n1, n2, n3, mm, vb, j, a_re, a_im, y)
        integer, intent(in) :: n1, n2, n3, mm, j
        complex(dp), intent(in) :: vb(n1, n2, n3, mm)
        real(dp), intent(in) :: a_re, a_im
        complex(dp), intent(inout) :: y(n1, n2, n3)
        complex(dp) :: a
        integer :: i1, i2, i3
        a = cmplx(a_re, a_im, kind=dp)
        !$omp parallel do collapse(3)
        do i3 = 1, n3
            do i2 = 1, n2
                do i1 = 1, n1
                    y(i1, i2, i3) = y(i1, i2, i3) + a * vb(i1, i2, i3, j)
                end do
            end do
        end do
        !$omp end parallel do
    end subroutine host_axpy_v_c

    !> proj(1:j) = sum_x conjg(vb(:, :, :, i)) * y   (一遍扫过网格的复数组归约)
    subroutine host_proj_all_c(n1, n2, n3, mm, j, vb, y, proj)
        integer, intent(in) :: n1, n2, n3, mm, j
        complex(dp), intent(in) :: vb(n1, n2, n3, mm), y(n1, n2, n3)
        complex(dp), intent(out) :: proj(mm)
        integer :: i1, i2, i3, i
        proj = (0.0_dp, 0.0_dp)
        !$omp parallel do collapse(2) reduction(+:proj)
        do i3 = 1, n3
            do i2 = 1, n2
                do i1 = 1, n1
                    do i = 1, j
                        proj(i) = proj(i) + conjg(vb(i1, i2, i3, i)) * y(i1, i2, i3)
                    end do
                end do
            end do
        end do
        !$omp end parallel do
    end subroutine host_proj_all_c

    !> y = y - sum_{i <= j} proj(i) * vb(:, :, :, i)   (对每个网格点一遍累减全部基向量)
    subroutine host_axpy_all_c(n1, n2, n3, mm, j, vb, proj, y)
        integer, intent(in) :: n1, n2, n3, mm, j
        complex(dp), intent(in) :: vb(n1, n2, n3, mm), proj(mm)
        complex(dp), intent(inout) :: y(n1, n2, n3)
        complex(dp) :: acc
        integer :: i1, i2, i3, i
        !$omp parallel do collapse(3) private(i, acc)
        do i3 = 1, n3
            do i2 = 1, n2
                do i1 = 1, n1
                    acc = (0.0_dp, 0.0_dp)
                    do i = 1, j
                        acc = acc + proj(i) * vb(i1, i2, i3, i)
                    end do
                    y(i1, i2, i3) = y(i1, i2, i3) - acc
                end do
            end do
        end do
        !$omp end parallel do
    end subroutine host_axpy_all_c

    !> y = fac * sum_{i <= m} c(i) * vb(:, :, :, i)
    subroutine host_assemble_c(n1, n2, n3, mm, vb, m, c, fac, y)
        integer, intent(in) :: n1, n2, n3, mm, m
        complex(dp), intent(in) :: vb(n1, n2, n3, mm)
        complex(dp), intent(in) :: c(m)
        real(dp), intent(in) :: fac
        complex(dp), intent(out) :: y(n1, n2, n3)
        complex(dp) :: acc
        integer :: i1, i2, i3, i
        !$omp parallel do collapse(3) private(i, acc)
        do i3 = 1, n3
            do i2 = 1, n2
                do i1 = 1, n1
                    acc = (0.0_dp, 0.0_dp)
                    do i = 1, m
                        acc = acc + c(i) * vb(i1, i2, i3, i)
                    end do
                    y(i1, i2, i3) = fac * acc
                end do
            end do
        end do
        !$omp end parallel do
    end subroutine host_assemble_c

    ! ---- 工作区与打包 ----------------------------------------------------------------

    !> \brief 设备工作区 (形状不同才重新分配; save 数组, 不经哑元重分配)
    subroutine ensure_workspace(n1, n2, n3)
        integer, intent(in) :: n1, n2, n3
        if (.not. allocated(k_w) .or. any(shape(k_w) /= [n1, n2, n3])) then
            if (allocated(k_w)) deallocate (k_w)
            if (allocated(k_x)) deallocate (k_x)
            if (allocated(k_psi)) deallocate (k_psi)
            if (allocated(k_out)) deallocate (k_out)
            if (allocated(k_xr)) deallocate (k_xr)
            if (allocated(k_xi)) deallocate (k_xi)
            if (allocated(k_wyr)) deallocate (k_wyr)
            if (allocated(k_wyi)) deallocate (k_wyi)
            allocate (k_w(n1, n2, n3), k_x(n1, n2, n3), k_psi(n1, n2, n3), k_out(n1, n2, n3))
            allocate (k_xr(n1, n2, n3), k_xi(n1, n2, n3), k_wyr(n1, n2, n3), k_wyi(n1, n2, n3))
        end if
    end subroutine ensure_workspace

    subroutine ensure_basis(n1, n2, n3, mm)
        integer, intent(in) :: n1, n2, n3, mm
        if (.not. allocated(k_basis) .or. any(shape(k_basis) /= [n1, n2, n3, mm])) then
            if (allocated(k_basis)) deallocate (k_basis)
            allocate (k_basis(n1, n2, n3, mm))
        end if
    end subroutine ensure_basis

    !> \brief 主机工作区
    subroutine ensure_hworkspace(n1, n2, n3)
        integer, intent(in) :: n1, n2, n3
        if (.not. allocated(h_w) .or. any(shape(h_w) /= [n1, n2, n3])) then
            if (allocated(h_w)) deallocate (h_w)
            if (allocated(h_x)) deallocate (h_x)
            if (allocated(h_out)) deallocate (h_out)
            if (allocated(h_xr)) deallocate (h_xr)
            if (allocated(h_xi)) deallocate (h_xi)
            if (allocated(h_wyr)) deallocate (h_wyr)
            if (allocated(h_wyi)) deallocate (h_wyi)
            allocate (h_w(n1, n2, n3), h_x(n1, n2, n3), h_out(n1, n2, n3))
            allocate (h_xr(n1, n2, n3), h_xi(n1, n2, n3), h_wyr(n1, n2, n3), h_wyi(n1, n2, n3))
        end if
    end subroutine ensure_hworkspace

    subroutine ensure_hbasis(n1, n2, n3, mm)
        integer, intent(in) :: n1, n2, n3, mm
        if (.not. allocated(h_basis) .or. any(shape(h_basis) /= [n1, n2, n3, mm])) then
            if (allocated(h_basis)) deallocate (h_basis)
            allocate (h_basis(n1, n2, n3, mm))
        end if
    end subroutine ensure_hbasis

    subroutine ensure_tmp(n1, n2, n3)
        integer, intent(in) :: n1, n2, n3
        if (.not. allocated(h_tmp) .or. any(shape(h_tmp) /= [n1, n2, n3])) then
            if (allocated(h_tmp)) deallocate (h_tmp)
            allocate (h_tmp(n1, n2, n3))
        end if
    end subroutine ensure_tmp

    !> \brief 打包一维算符与对角势 (主机侧, 供上传): 维度 1 的算符存转置 d_t1t(k, i1)
    subroutine pack_operators(h)
        type(grid_hamiltonian_3d_t), intent(in) :: h
        if (.not. allocated(d_t1t) .or. any(shape(d_t1t) /= [h%n1, h%n1]) .or. &
            any(shape(d_t2) /= [h%n2, h%n2]) .or. any(shape(d_t3) /= [h%n3, h%n3])) then
            if (allocated(d_t1t)) deallocate (d_t1t)
            if (allocated(d_t2)) deallocate (d_t2)
            if (allocated(d_t3)) deallocate (d_t3)
            allocate (d_t1t(h%n1, h%n1), d_t2(h%n2, h%n2), d_t3(h%n3, h%n3))
        end if
        if (.not. allocated(d_pot) .or. any(shape(d_pot) /= [h%n1, h%n2, h%n3])) then
            if (allocated(d_pot)) deallocate (d_pot)
            allocate (d_pot(h%n1, h%n2, h%n3))
        end if
        d_t1t = transpose(h%t1)
        d_t2 = h%t2
        d_t3 = h%t3
        d_pot = h%vpot
    end subroutine pack_operators

end module mod_grid_hamiltonian_3d
