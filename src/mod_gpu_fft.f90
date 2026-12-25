! GPU 专有模块 (NVHPC SDK 提供) 经宏引入: fpm 的依赖扫描器不识别 #if 守卫,
! 直接写 use 会令其在 gfortran 环境报 "找不到 cufft 模块源"。
#define GM_GPUFFT_DEPS use cufft; use openacc, only: acc_get_num_devices, acc_device_nvidia
!> \brief cuFFT GPU FFT 后端 (1D / 2D; 独立小模块; 仅 "nvfortran + OpenACC" 构建含实现体)
!> \details 守卫 `_OPENACC && (__PGI || __NVCOMPILER__ || _NVHPC)` 精确对应
!>          "nvfortran 且启用 OpenACC" (GPU 构建的调用方: mod_linear_algebra 的
!>          fft_1d / fft_2d, 以及 mod_quantum_hardware 的设备驻留传播)。
!>          不满足时本模块是显式回退壳: 编译期常量 `gpu_fft_available=.false.`
!>          (调用方的 GPU 分支被编译器折叠掉), 直呼本模块的变换例程传入 stat 得
!>          GPUFFT_ERR_NOT_BUILT, 不传则 error stop —— 绝不静默返回未变换的数据。
!>
!>          宏事实 (nvfortran 25.5, A100 节点实测): 预定义的是 `__PGI` (**无**尾下划线);
!>          `__NVCOMPILER__` / `__PGI__` / `__NVFORTRAN__` 均不存在 (守卫写错时静默
!>          走回退壳); `_OPENACC=201711` 仅在 `-acc=` 下定义, 故可区分 "nvfortran
!>          CPU 构建" 与 "nvfortran GPU 构建"; gfortran (含 -fopenacc) 不满足守卫。
!>          构建要求: `nvfortran -acc=gpu -Mpreprocess ... -cudalib=cufft`。
!>
!>          约定与实现 (每条都是实测踩过的坑, 详见 benchmarks/GPU_RESULTS.md):
!>          - 数据子句必须写 `copy(x)`: nvfortran 25.5 把同一数组的
!>            `copyin(a) copyout(a)` 编译成两次 `present+create+copyout` 的 dataon,
!>            copyin 标志丢失、全程无 upload (运行时跟踪证实), 变换的是新分配的零;
!>            数组若已在调用方的外层数据区域里 (设备驻留), copy 即 present, 无传输;
!>          - 方向: 本库 `isign=-1` 为 e^{+i} (t -> omega), 对应 cuFFT INVERSE
!>            (sign=+1); `isign=+1` 对应 cuFFT FORWARD 再乘 1/N (N 为元素总数),
!>            与 CPU 路径的归一化约定一致 (在设备端做, 不多一次主机往返);
!>          - 维度次序: cufftPlan2d(nx, ny) 的 nx 是最慢变化维、ny 是连续维
!>            (C 行主序 data[nx][ny]); 列主序 data_m(n1, n2) 须传 (n2, n1),
!>            写反时方阵侥幸正确、非方阵被重新解释成另一形状 (静默错误);
!>          - 默认流: cuFFT 发往 legacy 流, OpenACC 同步队列是 cudaStreamPerThread,
!>            二者有隐式同步 (争用 GPU 上 80/80 正确), 故不需 cufftSetStream;
!>          - 单个计划 (两步 1D 跨步批计划在行向 istride=n1 上内核退化), 按尺寸缓存,
!>            计划的建立与销毁在命名临界区内 (多线程调用安全); exec 在
!>            host_data use_device 内取设备指针。
!>          - stat 是 intent(out): 进入时实参即变为未定义, **成功路径也必须赋值**。
!>            首个端到端基准会话里本模块的两个例程成功时没有写 stat, 调用方的
!!            `if (st /= GPUFFT_OK)` 读到的是寄存器残值: fft_1d 的 2^22 点变换
!!            因此静默回落 CPU (1035 ms, 看起来像"GPU 不比 CPU 快"), 量子电路传播器
!!            在 N=64 上首步即判失败提前返回 —— 全靠结果观察者 (往返误差 / 相对差) 暴露。
!!            同类静态审计 (scripts/audit_stat.py) 确认库里只有这两个例程有此问题。
!> \author LiHao
module mod_gpu_fft
    use mod_constants, only: dp
    use, intrinsic :: iso_c_binding, only: c_int
#if defined(_OPENACC) && (defined(__PGI) || defined(__NVCOMPILER__) || defined(_NVHPC))
#define GM_GPUFFT 1
    GM_GPUFFT_DEPS
#endif
    implicit none
    private

    public :: gpu_fft1d_cufft, gpu_fft2d_cufft, gpu_fft_available, gpu_fft_ready, gpu_device_present
    public :: gpu_acc_build
    public :: GPUFFT_OK, GPUFFT_ERR_NOT_BUILT, GPUFFT_ERR_NO_DEVICE, GPUFFT_ERR_PLAN, GPUFFT_ERR_EXEC
    public :: GPUFFT_MIN_N1D, GPUFFT_MIN_N2D
    public :: gpu_fft_transform_count

    !> 状态码 (与库内其它例程一致: 0 正常)
    integer, parameter :: GPUFFT_OK = 0
    integer, parameter :: GPUFFT_ERR_NOT_BUILT = 1   !< 本构建未编入 cuFFT 后端
    integer, parameter :: GPUFFT_ERR_NO_DEVICE = 2   !< 运行时无可见 NVIDIA 设备
    integer, parameter :: GPUFFT_ERR_PLAN = 3        !< cufftPlan1d/2d 失败
    integer, parameter :: GPUFFT_ERR_EXEC = 4        !< cufftExecZ2Z 失败

    !> 调度阈值 (元素个数): 单次变换自带一次主机-设备往返, 低于阈值时 CPU 更快
    !> (A100 实测交叉点, 见 benchmarks/GPU_RESULTS.md)
    integer, parameter :: GPUFFT_MIN_N1D = 8192
    integer, parameter :: GPUFFT_MIN_N2D = 1024

#if defined(GM_GPUFFT)
    !< 编译期常量: cuFFT 后端已编入 (gfortran 构建恒为 .false., 调用方分支被折叠)
    logical, parameter :: gpu_fft_available = .true.
    !< 编译期常量: 本构建为 "nvfortran + OpenACC GPU" 构建 (不依赖 cuFFT 的纯 OpenACC 核,
    !! 如 mod_sop_hamiltonian 的 sop_apply_3d, 用它决定是否可卸载)
    logical, parameter :: gpu_acc_build = .true.

    ! 计划缓存 (每个维度一个计划, 按尺寸复用; 建立与销毁在临界区内)
    integer(c_int), save :: plan1d = 0, plan2d = 0
    integer, save :: cached_n = -1, cached_n1 = -1, cached_n2 = -1
    ! 成功执行的变换计数: 让测试能断言"设备路径确实跑了" (而不是静默回落 CPU)
    integer, save :: n_transforms = 0
#else
    !< 编译期常量: cuFFT 后端未编入
    logical, parameter :: gpu_fft_available = .false.
    !< 编译期常量: 非 "nvfortran + OpenACC GPU" 构建 (OpenACC 核一律走主机)
    logical, parameter :: gpu_acc_build = .false.
#endif

contains

    !> \brief 运行时探测: 本进程可见 NVIDIA 设备 (与 cuFFT 无关; OpenACC 核的调度也用它;
    !>        非 GPU 构建恒为 .false., 首次调用后缓存)
    function gpu_device_present() result(present_dev)
        logical :: present_dev
        logical, save :: probed = .false., cached = .false.

        if (.not. probed) then
#if defined(GM_GPUFFT)
            cached = acc_get_num_devices(acc_device_nvidia) > 0
#endif
            probed = .true.
        end if
        present_dev = cached
    end function gpu_device_present

    !> \brief 运行时探测: cuFFT 后端已编入且本进程可见 NVIDIA 设备
    function gpu_fft_ready() result(ready)
        logical :: ready
        ready = gpu_device_present() .and. gpu_fft_available
    end function gpu_fft_ready

    !> \brief 本进程经 cuFFT 成功执行的变换次数 (非 GPU 构建恒为 0)。
    !!        测试用它断言公开入口确实走了设备路径: "路径是否生效"不能靠计时推断。
    function gpu_fft_transform_count() result(count)
        integer :: count
        count = 0
#if defined(GM_GPUFFT)
        count = n_transforms
#endif
    end function gpu_fft_transform_count

#if defined(GM_GPUFFT)
    !> \brief 1D 复数 FFT (cuFFT, 计划按长度缓存; 任意 n)
    !> \param[inout] data_v (n) 原位变换
    !> \param[in]    isign  -1: e^{+i} (t -> omega), 不归一化; +1: e^{-i} 并除以 n
    !> \param[out]   stat   可选; 缺省时出错即 error stop
    subroutine gpu_fft1d_cufft(data_v, n, isign, stat)
        integer, intent(in) :: n, isign
        complex(dp), intent(inout) :: data_v(n)
        integer, intent(out), optional :: stat
        integer(c_int) :: ier, dir, plan
        logical :: plan_ok

        ! intent(out): 成功路径也必须赋值 (见模块头注释)
        if (present(stat)) stat = GPUFFT_OK
        if (.not. gpu_fft_ready()) then
            call gpufft_fail(GPUFFT_ERR_NO_DEVICE, stat)
            return
        end if
        dir = merge(CUFFT_INVERSE, CUFFT_FORWARD, isign < 0)
        plan_ok = .true.
        plan = plan1d
        !$omp critical (gpufft_plan)
        if (n /= cached_n) then
            if (cached_n > 0) ier = cufftDestroy(plan1d)
            ier = cufftPlan1d(plan1d, int(n, c_int), CUFFT_Z2Z, 1)
            if (ier /= 0) then
                plan1d = 0
                cached_n = -1
                plan_ok = .false.
            else
                cached_n = n
            end if
            plan = plan1d
        end if
        !$omp end critical (gpufft_plan)
        if (.not. plan_ok) then
            call gpufft_fail(GPUFFT_ERR_PLAN, stat)
            return
        end if
        if (isign > 0) then
            call cufft_apply(plan, data_v, n, dir, real(n, dp), ier)
        else
            call cufft_apply(plan, data_v, n, dir, 1.0_dp, ier)
        end if
        if (ier /= 0) then
            call gpufft_fail(GPUFFT_ERR_EXEC, stat)
            return
        end if
    end subroutine gpu_fft1d_cufft

    !> \brief 2D 复数 FFT (cuFFT, 单个 cufftPlan2d; 任意 n1, n2)
    !> \param[inout] data_m (n1, n2) 列主序矩阵, 原位变换
    !> \param[in]    isign  -1: e^{+i} (t -> omega), 不归一化; +1: e^{-i} 并除以 (n1*n2)
    !> \param[out]   stat   可选; 缺省时出错即 error stop
    subroutine gpu_fft2d_cufft(data_m, n1, n2, isign, stat)
        integer, intent(in) :: n1, n2, isign
        complex(dp), intent(inout) :: data_m(n1, n2)
        integer, intent(out), optional :: stat
        integer(c_int) :: ier, dir, plan
        logical :: plan_ok

        ! intent(out): 成功路径也必须赋值 (见模块头注释)
        if (present(stat)) stat = GPUFFT_OK
        if (.not. gpu_fft_ready()) then
            call gpufft_fail(GPUFFT_ERR_NO_DEVICE, stat)
            return
        end if
        dir = merge(CUFFT_INVERSE, CUFFT_FORWARD, isign < 0)
        plan_ok = .true.
        plan = plan2d
        !$omp critical (gpufft_plan)
        if (n1 /= cached_n1 .or. n2 /= cached_n2) then
            if (cached_n1 > 0) ier = cufftDestroy(plan2d)
            ! cuFFT 约定: cufftPlan2d(nx, ny) 的 nx 为最慢变化维, ny 为连续维
            ! (C 行主序 data[nx][ny]); Fortran 列主序 data_m(n1, n2) 的连续维是 n1 -> 传 (n2, n1)
            ier = cufftPlan2d(plan2d, int(n2, c_int), int(n1, c_int), CUFFT_Z2Z)
            if (ier /= 0) then
                plan2d = 0
                cached_n1 = -1
                cached_n2 = -1
                plan_ok = .false.
            else
                cached_n1 = n1
                cached_n2 = n2
            end if
            plan = plan2d
        end if
        !$omp end critical (gpufft_plan)
        if (.not. plan_ok) then
            call gpufft_fail(GPUFFT_ERR_PLAN, stat)
            return
        end if
        if (isign > 0) then
            call cufft_apply(plan, data_m, n1 * n2, dir, real(n1 * n2, dp), ier)
        else
            call cufft_apply(plan, data_m, n1 * n2, dir, 1.0_dp, ier)
        end if
        if (ier /= 0) then
            call gpufft_fail(GPUFFT_ERR_EXEC, stat)
            return
        end if
    end subroutine gpu_fft2d_cufft

    !> \brief 在计划 plan 上原位执行并按 norm 归一化 (norm=1 表示不归一化)
    subroutine cufft_apply(plan, data, n, dir, norm, ier)
        integer(c_int), intent(in) :: plan, dir
        integer, intent(in) :: n
        complex(dp), intent(inout) :: data(n)
        real(dp), intent(in) :: norm
        integer(c_int), intent(out) :: ier
        integer :: i

        !$acc data copy(data)
        !$acc host_data use_device(data)
        ier = cufftExecZ2Z(plan, data, data, dir)
        !$acc end host_data
        if (ier == 0) n_transforms = n_transforms + 1
        ! 归一化在设备端完成 (数据仍在设备上, 不多一次主机往返)
        if (ier == 0 .and. norm /= 1.0_dp) then
            !$acc parallel loop
            do i = 1, n
                data(i) = data(i) / norm
            end do
            !$acc end parallel loop
        end if
        !$acc end data
    end subroutine cufft_apply

    !> \brief 上报失败: 有 stat 则写状态码返回, 否则 error stop (绝不静默)
    subroutine gpufft_fail(code, stat)
        integer, intent(in) :: code
        integer, intent(out), optional :: stat

        if (present(stat)) then
            stat = code
            return
        end if
        select case (code)
        case (GPUFFT_ERR_NO_DEVICE)
            error stop "mod_gpu_fft: no NVIDIA device visible at runtime"
        case (GPUFFT_ERR_PLAN)
            error stop "mod_gpu_fft: cufftPlan1d/2d failed"
        case default
            error stop "mod_gpu_fft: cufftExecZ2Z failed"
        end select
    end subroutine gpufft_fail

#else
    ! ------------------------------------------------------------------
    ! 回退壳: 数据原样不动, 仅报状态 (缺省 error stop, 带形状与方向诊断)
    ! ------------------------------------------------------------------
    subroutine gpu_fft1d_cufft(data_v, n, isign, stat)
        integer, intent(in) :: n, isign
        complex(dp), intent(inout) :: data_v(n)
        integer, intent(out), optional :: stat
        character(len=160) :: msg

        if (present(stat)) then
            stat = GPUFFT_ERR_NOT_BUILT
            return
        end if
        write (msg, '(A,I0,A,I0,A)') "mod_gpu_fft: cuFFT backend not compiled in; n=", size(data_v), &
            ", isign=", isign, " (needs nvfortran -acc=gpu -cudalib=cufft)"
        ! 先打印再 error stop 常量: F2008 要求 stop code 是常量表达式
        write (*, '(A)') trim(msg)
        error stop 1
    end subroutine gpu_fft1d_cufft

    subroutine gpu_fft2d_cufft(data_m, n1, n2, isign, stat)
        integer, intent(in) :: n1, n2, isign
        complex(dp), intent(inout) :: data_m(n1, n2)
        integer, intent(out), optional :: stat
        character(len=160) :: msg

        if (present(stat)) then
            stat = GPUFFT_ERR_NOT_BUILT
            return
        end if
        write (msg, '(A,I0,A,I0,A,I0,A)') "mod_gpu_fft: cuFFT backend not compiled in; shape ", &
            size(data_m, 1), " x", size(data_m, 2), ", isign=", isign, &
            " (needs nvfortran -acc=gpu -cudalib=cufft)"
        write (*, '(A)') trim(msg)
        error stop 1
    end subroutine gpu_fft2d_cufft
#endif

end module mod_gpu_fft
