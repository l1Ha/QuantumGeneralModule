!> \brief 和积哈密顿量模块 (Sum-of-Products, SOP)
!> \details 基于书中第18.1节与第18.8节规范实现高维和积算符表示与矩阵自由作用：
!>          H = sum_alpha c_alpha prod_kappa h_alpha^(kappa)
!>          避免显式构造全张量积基稠密矩阵 (N_tot = prod n_kappa)，
!>          矩阵-向量作用计算复杂度为 O(M D n^(D+1))。
!> \author LiHao
module mod_sop_hamiltonian
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use mod_gpu_fft, only: gpu_device_present, gpu_acc_build
    use mod_gpu_blas, only: gpublas_available, gpublas_dgemm, gpublas_dgemm_batched, GPUBLAS_OK
    implicit none
    private

    public :: sop_term_1d_t
    public :: sop_hamiltonian_3d_t
    public :: init_sop_hamiltonian_3d
    public :: destroy_sop_hamiltonian_3d
    public :: sop_apply_3d
    public :: SOP_GPU_MIN_N
    !> 设备驻留核心与其上下文 (供 Krylov 等反复作用的循环使用, 见 mod_grid_hamiltonian_3d)
    public :: sop_apply_host, sop_apply_dev_core, sop_apply_dev_enter, sop_apply_dev_exit

    !> \brief 卸载到设备所需的最小网格点数 (n1*n2*n3)。一次调用的固定开销约 0.17-0.24 ms
    !!        (21 次 GEMM 启动加 5 次传输), 点数再小时主机串行更快: A100 + EPYC 9654
    !!        实测 10^3 点主机 0.09 ms 对设备 0.17 ms, 12^3 点持平 (0.18 对 0.19 ms),
    !!        16^3 点设备快 3 倍 (gfortran 主机路径则从 6^3 起设备就更快);
    !!        见 benchmarks/GPU_RESULTS.md
    integer, parameter :: SOP_GPU_MIN_N = 2048

    !> 设备路径的主机侧工作区 (save, 按需增长、进程内复用): 每次调用重新分配
    !! 2 x 16 MiB 的自动数组会让 nvfortran 做栈探测/页错误, 128^3 上白花 ~1.1 ms
    !! (与全部 GEMM 同量级)。它们只提供地址供 OpenACC 关联设备内存, 主机不读写
    !! (因子打包数组除外)。**非线程安全**: 多线程并发走设备路径时须由调用方串行化。
    real(dp), allocatable, save :: dev_tmp1(:, :, :), dev_tmp2(:, :, :)
    real(dp), allocatable, save :: dev_fh1t(:, :, :), dev_fh2(:, :, :), dev_fh3(:, :, :)

    !> \brief 一维局域算符因子 (矩阵形式 n x n)
    type :: sop_term_1d_t
        real(dp), allocatable :: mat(:, :)
    end type sop_term_1d_t

    !> \brief 三维和积哈密顿量结构体 (D = 3)
    type :: sop_hamiltonian_3d_t
        integer :: n1 = 0, n2 = 0, n3 = 0     !< 各维度网格点数
        integer :: n_terms = 0                !< 和积项数 M
        real(dp), allocatable :: coeffs(:)     !< 各项系数 c_alpha
        type(sop_term_1d_t), allocatable :: h1(:) !< 维度 1 局域算符 (大小 M)
        type(sop_term_1d_t), allocatable :: h2(:) !< 维度 2 局域算符 (大小 M)
        type(sop_term_1d_t), allocatable :: h3(:) !< 维度 3 局域算符 (大小 M)
    end type sop_hamiltonian_3d_t

contains

    !> \brief 初始化 3D SOP 哈密顿量
    subroutine init_sop_hamiltonian_3d(sop, n1, n2, n3, n_terms)
        type(sop_hamiltonian_3d_t), intent(out) :: sop
        integer, intent(in)                     :: n1, n2, n3, n_terms
        integer :: m

        sop%n1 = n1; sop%n2 = n2; sop%n3 = n3
        sop%n_terms = n_terms
        allocate(sop%coeffs(n_terms))
        allocate(sop%h1(n_terms), sop%h2(n_terms), sop%h3(n_terms))
        sop%coeffs = 0.0_dp

        do m = 1, n_terms
            allocate(sop%h1(m)%mat(n1, n1))
            allocate(sop%h2(m)%mat(n2, n2))
            allocate(sop%h3(m)%mat(n3, n3))
            sop%h1(m)%mat = 0.0_dp
            sop%h2(m)%mat = 0.0_dp
            sop%h3(m)%mat = 0.0_dp
        end do
    end subroutine init_sop_hamiltonian_3d

    !> \brief 销毁并释放 3D SOP 哈密顿量
    subroutine destroy_sop_hamiltonian_3d(sop)
        type(sop_hamiltonian_3d_t), intent(inout) :: sop
        integer :: m

        if (allocated(sop%coeffs)) deallocate(sop%coeffs)
        if (allocated(sop%h1)) then
            do m = 1, sop%n_terms
                if (allocated(sop%h1(m)%mat)) deallocate(sop%h1(m)%mat)
                if (allocated(sop%h2(m)%mat)) deallocate(sop%h2(m)%mat)
                if (allocated(sop%h3(m)%mat)) deallocate(sop%h3(m)%mat)
            end do
            deallocate(sop%h1, sop%h2, sop%h3)
        end if
        sop%n1 = 0; sop%n2 = 0; sop%n3 = 0
        sop%n_terms = 0
    end subroutine destroy_sop_hamiltonian_3d

    !> \brief 矩阵自由作用: out_vec = H * in_vec
    !> \details 采用逐维张量缩并，不显式展开全 Kronecker 矩阵，每个和积项 3 个内核
    !>          (维度 1/2/3 各一)。主机与设备的最优循环嵌套不同, 分两个私有例程:
    !>          - 主机 (sop_apply_host): 行累加形式, 最内层沿连续维, 可向量化;
    !>            带双指令 OpenMP;
    !>          - 设备 (sop_apply_dev): 链接 cuBLAS 时每个缩并是一个 GEMM
    !>            (A100 实测 FP64 峰值的 ~80%); 否则手写 OpenACC 点积内核 (回退)。
    !>            整个调用一个设备驻留数据区域, in_vec 只上传一次。
    !>          规模低于 SOP_GPU_MIN_N 个点时自动走主机 (21 次内核启动加传输不划算)。
    !>
    !>          OpenACC 映射教训 (nvfortran 25.5, -Minfo=accel 实测): 内层带串行
    !>          `do k` 点积时, 编译器把 collapse(3) 的输出点循环只映射到 gang
    !>          (每个输出点一个线程块), 内层 k 循环被当成 vector(128) 归约 ——
    !>          128^3 上只有 80 GF/s (A100 FP64 峰值的 1%)。必须显式写
    !>          `gang vector` 并给内层加 `!$acc loop seq`, 才是"每线程一个输出点"。
    !>          **主机语句不要写在数据区域内读取设备端数组**: 曾经
    !>          `out_vec = out_vec + c*tmp3` 写在 `!$acc end data` 之前, 读到的是尚未
    !>          回写的主机副本 (全零), GPU 路径输出恒为零而计时看不出来。
    !> \param[in] use_gpu 覆盖自动选择: .true. 请求卸载 (非 GPU 构建或无可见设备时
    !>            回退主机), .false. 强制主机; 缺省时点数 >= SOP_GPU_MIN_N 才卸载
    subroutine sop_apply_3d(sop, in_vec, out_vec, use_gpu)
        type(sop_hamiltonian_3d_t), intent(in) :: sop
        real(dp), intent(in)                   :: in_vec(sop%n1, sop%n2, sop%n3)
        real(dp), intent(out)                  :: out_vec(sop%n1, sop%n2, sop%n3)
        logical, intent(in), optional          :: use_gpu
        logical  :: on_gpu
        integer  :: n1, n2, n3

        n1 = sop%n1
        n2 = sop%n2
        n3 = sop%n3
        on_gpu = .false.
        if (gpu_acc_build) then
            if (n1 * n2 * n3 >= SOP_GPU_MIN_N) on_gpu = gpu_device_present()
        end if
        if (present(use_gpu)) then
            on_gpu = .false.
            if (use_gpu .and. gpu_acc_build) on_gpu = gpu_device_present()
        end if

        if (on_gpu) then
            call sop_apply_dev(sop, n1, n2, n3, in_vec, out_vec)
        else
            call sop_apply_host(sop, n1, n2, n3, in_vec, out_vec)
        end if
    end subroutine sop_apply_3d

    !> \brief 主机路径: 串行或 OpenMP
    !> \details 行累加形式 `tmp(i1) = tmp(i1) + h * x(k)`, 最内层沿连续维 i1 向量化
    !!          (第 3 个内核沿 i1, i2 两维), 带双指令 OpenMP。
    !!          **不要改成"每轮多列以获取指令级并行"**: 内层 i1 循环各元素之间已经
    !!          相互独立, 延迟早已被隐藏; 实测 (EPYC 9654, 32 线程) 4 列分块版在 128^3
    !!          反而慢 1.8 倍 (gfortran 1280 ms 对 725 ms) —— 第 3 个内核若按 i2 分块、
    !!          沿 i3 取数, tmp2(i1,i2,k) 的步长是 n1*n2*8 = 128 KiB, TLB 抖动。
    !!          OpenMP 并行度: 前两个核 collapse(2) 给 n2*n3 个迭代, 第 3 个核 n3 个。
    subroutine sop_apply_host(sop, n1, n2, n3, in_vec, out_vec)
        type(sop_hamiltonian_3d_t), intent(in) :: sop
        integer, intent(in) :: n1, n2, n3
        real(dp), intent(in) :: in_vec(n1, n2, n3)
        real(dp), intent(out) :: out_vec(n1, n2, n3)
        real(dp) :: tmp1(n1, n2, n3), tmp2(n1, n2, n3)
        real(dp) :: h1t(n1, n1), h2m(n2, n2), h3m(n3, n3)
        real(dp) :: c, hk, ck
        integer :: m, i1, i2, i3, k

        out_vec = 0.0_dp
        do m = 1, sop%n_terms
            c = sop%coeffs(m)
            if (abs(c) < 1.0e-30_dp) cycle
            h1t = transpose(sop%h1(m)%mat)
            h2m = sop%h2(m)%mat
            h3m = sop%h3(m)%mat
            tmp1 = 0.0_dp
            !$omp parallel do collapse(2) private(i1, i2, i3, k, hk)
            do i3 = 1, n3
                do i2 = 1, n2
                    do k = 1, n1
                        hk = in_vec(k, i2, i3)
                        do i1 = 1, n1
                            tmp1(i1, i2, i3) = tmp1(i1, i2, i3) + h1t(k, i1) * hk
                        end do
                    end do
                end do
            end do
            !$omp end parallel do
            tmp2 = 0.0_dp
            !$omp parallel do collapse(2) private(i1, i2, i3, k)
            do i3 = 1, n3
                do i2 = 1, n2
                    do k = 1, n2
                        do i1 = 1, n1
                            tmp2(i1, i2, i3) = tmp2(i1, i2, i3) + h2m(i2, k) * tmp1(i1, k, i3)
                        end do
                    end do
                end do
            end do
            !$omp end parallel do
            !$omp parallel do private(i1, i2, i3, k, ck)
            do i3 = 1, n3
                do k = 1, n3
                    ck = c * h3m(i3, k)
                    do i2 = 1, n2
                        do i1 = 1, n1
                            out_vec(i1, i2, i3) = out_vec(i1, i2, i3) + ck * tmp2(i1, i2, k)
                        end do
                    end do
                end do
            end do
            !$omp end parallel do
        end do
    end subroutine sop_apply_host

    !> \brief 设备路径 (仅在 "GPU 构建 + 可见设备" 时被调用)
    !> \details 两个后端, 编译期选择:
    !>          - 链接了 cuBLAS (-DGM_HAVE_CUBLAS -cudalib=cublas): 每个和积项的三个缩并
    !>            就是三个矩阵乘 —— tmp1 = h1^T·X (单个 GEMM)、每个 i3 平面
    !>            tmp2(:,:,i3) = tmp1(:,:,i3)·h2^T (批量 GEMM)、
    !>            out = out + c·T·h3^T (T 即把 tmp2 看成 (n1*n2) x n3 矩阵, beta=1 累加)。
    !>            cuBLAS 的寄存器/共享内存分块让每个加载的操作数被复用几十次,
    !>            A100 实测 128^3 时达 7-9 TF/s (FP64 峰值的 ~80%);
    !>          - 未链接 cuBLAS: 手写 OpenACC 内核 (每线程一个输出点, 私有累加器沿 k
    !>            串行点积, 4 路展开)。正确但只有峰值的 ~5%: 每次乘加都要从 L1 取
    !>            一个新的 8 字节操作数 (warp 级 256 B), L1 带宽受限; 加深展开无济于事。
    !>          整个调用一个设备驻留数据区域: in_vec 与打包后的全部因子各上传一次,
    !>          out_vec 回写一次 (调用方若已把 in_vec/out_vec 放进外层数据区域,
    !>          这些传输自动省去)。调用方把反复作用包在数据区域里即无传输开销。
!>          分三段: sop_apply_dev_prepare (主机侧: 工作区与因子打包, 不触碰设备)、
    !!          sop_apply_dev_core (设备驻留核心, 调用期间无传输) 与外层数据区域。
    !!          反复作用的循环 (如 Krylov 传播) 用 sop_apply_dev_enter / _exit 把因子留在
    !!          设备上, 循环内只调用核心。
    subroutine sop_apply_dev(sop, n1, n2, n3, in_vec, out_vec)
        type(sop_hamiltonian_3d_t), intent(in) :: sop
        integer, intent(in) :: n1, n2, n3
        real(dp), intent(in) :: in_vec(n1, n2, n3)
        real(dp), intent(out) :: out_vec(n1, n2, n3)
        logical :: ok

        call sop_apply_dev_prepare(sop, n1, n2, n3)
        ! out_vec 不清零也不上传: 第一个有效项直接写入 (beta=0 / 赋值), 之后累加;
        ! 128^3 上主机清零 16 MiB 加上传要 2 ms, 与全部 GEMM 同量级
        !$acc data copyin(in_vec, dev_fh1t, dev_fh2, dev_fh3) copyout(out_vec) create(dev_tmp1, dev_tmp2)
        call sop_apply_dev_core(sop, n1, n2, n3, in_vec, out_vec, .false., ok)
        !$acc end data
        ! cuBLAS 失败 (句柄/参数/执行): 退出数据区域后在主机上重算, 结果不致半成品
        if (.not. ok) call sop_apply_host(sop, n1, n2, n3, in_vec, out_vec)
    end subroutine sop_apply_dev

    !> \brief 设备路径第一步 (主机侧): 确保工作区并打包因子, 不触碰设备
    subroutine sop_apply_dev_prepare(sop, n1, n2, n3)
        type(sop_hamiltonian_3d_t), intent(in) :: sop
        integer, intent(in) :: n1, n2, n3
        integer :: m

        ! 工作区: 形状不同才重新分配 (模块级 save 数组, 不经哑元重分配)
        if (.not. allocated(dev_tmp1) .or. any(shape(dev_tmp1) /= [n1, n2, n3])) then
            if (allocated(dev_tmp1)) deallocate (dev_tmp1)
            if (allocated(dev_tmp2)) deallocate (dev_tmp2)
            allocate (dev_tmp1(n1, n2, n3), dev_tmp2(n1, n2, n3))
        end if
        if (.not. allocated(dev_fh1t) .or. any(shape(dev_fh1t) /= [n1, n1, sop%n_terms]) .or. &
            any(shape(dev_fh2) /= [n2, n2, sop%n_terms]) .or. any(shape(dev_fh3) /= [n3, n3, sop%n_terms])) then
            if (allocated(dev_fh1t)) deallocate (dev_fh1t)
            if (allocated(dev_fh2)) deallocate (dev_fh2)
            if (allocated(dev_fh3)) deallocate (dev_fh3)
            allocate (dev_fh1t(n1, n1, sop%n_terms), dev_fh2(n2, n2, sop%n_terms), dev_fh3(n3, n3, sop%n_terms))
        end if
        ! 各项因子矩阵打包成三个数组, 整个调用只上传一次: 逐项上传时每次拷贝的
        ! 固定开销 (~10 us) 与 GEMM 本身同量级 (64^3 实测 21 次上传 ~210 us,
        ! 21 个 GEMM 合计 ~210 us)。派生类型组件数组 (sop%h1(m)%mat) 本身不会被
        ! 隐式数据子句拷贝; 维度 1 的因子存转置 dev_fh1t(k, i1, m)
        do m = 1, sop%n_terms
            dev_fh1t(:, :, m) = transpose(sop%h1(m)%mat)
            dev_fh2(:, :, m) = sop%h2(m)%mat
            dev_fh3(:, :, m) = sop%h3(m)%mat
        end do
    end subroutine sop_apply_dev_prepare

    !> \brief 进入设备驻留上下文: 打包并上传因子与工作区, 之后可反复调用 sop_apply_dev_core
    !!          而不再传输因子。必须与 sop_apply_dev_exit 成对调用 (可嵌套)。
    !!          **约束**: 上下文内不要调用会改变本模块工作区形状的其它设备路径
    !!          (其它规模或其它和积项数的 sop_apply_3d / 上下文)。
    subroutine sop_apply_dev_enter(sop, n1, n2, n3)
        type(sop_hamiltonian_3d_t), intent(in) :: sop
        integer, intent(in) :: n1, n2, n3

        call sop_apply_dev_prepare(sop, n1, n2, n3)
        !$acc enter data copyin(dev_fh1t, dev_fh2, dev_fh3) create(dev_tmp1, dev_tmp2)
    end subroutine sop_apply_dev_enter

    !> \brief 退出设备驻留上下文 (释放因子与工作区的设备副本)
    subroutine sop_apply_dev_exit()
        !$acc exit data delete(dev_tmp1, dev_tmp2, dev_fh1t, dev_fh2, dev_fh3)
    end subroutine sop_apply_dev_exit

    !> \brief 设备驻留核心: 全部和积项的作用, 调用期间无主机-设备传输
    !> \details 调用方负责数据区域: in_vec / out_vec 须在设备上, 本模块的设备工作区
    !!          (dev_tmp1, dev_tmp2, dev_fh1t..3) 须由同一调用方用 sop_apply_dev_enter
    !!          进入 (或由 sop_apply_dev 的数据区域覆盖)。
    !!          accumulate = .true.: out = out + H x (缩并 3 以 beta=1 累加进 out);
    !!          .false.: out = H x (第一个有效项以 beta=0 写入)。
    !!          ok = .false. 表示 cuBLAS 失败, out 的内容不可用 (由调用方在主机上重算)。
    subroutine sop_apply_dev_core(sop, n1, n2, n3, in_vec, out_vec, accumulate, ok)
        type(sop_hamiltonian_3d_t), intent(in) :: sop
        integer, intent(in) :: n1, n2, n3
        real(dp), intent(in) :: in_vec(n1, n2, n3)
        real(dp), intent(inout) :: out_vec(n1, n2, n3)
        logical, intent(in) :: accumulate
        logical, intent(out) :: ok
        real(dp), target :: c, one, zero, bet
        real(dp) :: acc, acc2, acc3, acc4
        logical :: failed, first
        integer :: m, i1, i2, i3, k, st

        one = 1.0_dp
        zero = 0.0_dp
        failed = .false.
        first = .not. accumulate
        !$acc data present(dev_tmp1, dev_tmp2, dev_fh1t, dev_fh2, dev_fh3)
        do m = 1, sop%n_terms
            c = sop%coeffs(m)
            if (abs(c) < 1.0e-30_dp) cycle
#if defined(GM_HAVE_CUBLAS)
            ! 1. dev_tmp1(i1, col) = sum_k h1(i1, k) * in_vec(k, col), col = (i2, i3)
            call gpublas_dgemm('T', 'N', n1, n2 * n3, n1, one, dev_fh1t(:, :, m), n1, in_vec, n1, zero, dev_tmp1, n1, st)
            ! 2. 每个 i3 平面: dev_tmp2(:, :, i3) = dev_tmp1(:, :, i3) * h2^T
            if (st == GPUBLAS_OK) call gpublas_dgemm_batched('N', 'T', n1, n2, n2, one, dev_tmp1, n1, int(n1 * n2, 8), &
                dev_fh2(:, :, m), n2, 0_8, zero, dev_tmp2, n1, int(n1 * n2, 8), n3, st)
            ! 3. out[(i1,i2), i3] = c * sum_k dev_tmp2[(i1,i2), k] * h3(i3, k) (首项) 或累加进 out
            if (first) then
                bet = zero
            else
                bet = one
            end if
            if (st == GPUBLAS_OK) call gpublas_dgemm('N', 'T', n1 * n2, n3, n3, c, dev_tmp2, n1 * n2, dev_fh3(:, :, m), n3, &
                bet, out_vec, n1 * n2, st)
            if (st /= GPUBLAS_OK) failed = .true.
#else
            ! 1. 维度 1: dev_tmp1(i1, i2, i3) = sum_k h1(i1, k) * in_vec(k, i2, i3)
            !$acc parallel loop collapse(3) gang vector vector_length(128) private(k, acc, acc2, acc3, acc4)
            do i3 = 1, n3
                do i2 = 1, n2
                    do i1 = 1, n1
                        acc = 0.0_dp
                        acc2 = 0.0_dp
                        acc3 = 0.0_dp
                        acc4 = 0.0_dp
                        !$acc loop seq
                        do k = 1, n1, 4
                            acc = acc + dev_fh1t(k, i1, m) * in_vec(k, i2, i3)
                            if (k + 1 <= n1) acc2 = acc2 + dev_fh1t(k + 1, i1, m) * in_vec(k + 1, i2, i3)
                            if (k + 2 <= n1) acc3 = acc3 + dev_fh1t(k + 2, i1, m) * in_vec(k + 2, i2, i3)
                            if (k + 3 <= n1) acc4 = acc4 + dev_fh1t(k + 3, i1, m) * in_vec(k + 3, i2, i3)
                        end do
                        dev_tmp1(i1, i2, i3) = (acc + acc2) + (acc3 + acc4)
                    end do
                end do
            end do
            !$acc end parallel loop

            ! 2. 维度 2: dev_tmp2(i1, i2, i3) = sum_k h2(i2, k) * dev_tmp1(i1, k, i3)
            !$acc parallel loop collapse(3) gang vector vector_length(128) private(k, acc, acc2, acc3, acc4)
            do i3 = 1, n3
                do i2 = 1, n2
                    do i1 = 1, n1
                        acc = 0.0_dp
                        acc2 = 0.0_dp
                        acc3 = 0.0_dp
                        acc4 = 0.0_dp
                        !$acc loop seq
                        do k = 1, n2, 4
                            acc = acc + dev_fh2(i2, k, m) * dev_tmp1(i1, k, i3)
                            if (k + 1 <= n2) acc2 = acc2 + dev_fh2(i2, k + 1, m) * dev_tmp1(i1, k + 1, i3)
                            if (k + 2 <= n2) acc3 = acc3 + dev_fh2(i2, k + 2, m) * dev_tmp1(i1, k + 2, i3)
                            if (k + 3 <= n2) acc4 = acc4 + dev_fh2(i2, k + 3, m) * dev_tmp1(i1, k + 3, i3)
                        end do
                        dev_tmp2(i1, i2, i3) = (acc + acc2) + (acc3 + acc4)
                    end do
                end do
            end do
            !$acc end parallel loop

            ! 3. 维度 3: 首项写入 out_vec, 之后累加
            !$acc parallel loop collapse(3) gang vector vector_length(128) private(k, acc, acc2, acc3, acc4)
            do i3 = 1, n3
                do i2 = 1, n2
                    do i1 = 1, n1
                        acc = 0.0_dp
                        acc2 = 0.0_dp
                        acc3 = 0.0_dp
                        acc4 = 0.0_dp
                        !$acc loop seq
                        do k = 1, n3, 4
                            acc = acc + dev_fh3(i3, k, m) * dev_tmp2(i1, i2, k)
                            if (k + 1 <= n3) acc2 = acc2 + dev_fh3(i3, k + 1, m) * dev_tmp2(i1, i2, k + 1)
                            if (k + 2 <= n3) acc3 = acc3 + dev_fh3(i3, k + 2, m) * dev_tmp2(i1, i2, k + 2)
                            if (k + 3 <= n3) acc4 = acc4 + dev_fh3(i3, k + 3, m) * dev_tmp2(i1, i2, k + 3)
                        end do
                        if (first) then
                            out_vec(i1, i2, i3) = c * ((acc + acc2) + (acc3 + acc4))
                        else
                            out_vec(i1, i2, i3) = out_vec(i1, i2, i3) + c * ((acc + acc2) + (acc3 + acc4))
                        end if
                    end do
                end do
            end do
            !$acc end parallel loop
#endif
            first = .false.
            if (failed) exit
        end do
        if (first) then
            ! 没有有效项 (系数全为零) 且不累加: out = 0, 在设备上清零 (不经主机)
            !$acc parallel loop collapse(3)
            do i3 = 1, n3
                do i2 = 1, n2
                    do i1 = 1, n1
                        out_vec(i1, i2, i3) = 0.0_dp
                    end do
                end do
            end do
        end if
        !$acc end data
        ok = .not. failed
    end subroutine sop_apply_dev_core

end module mod_sop_hamiltonian
