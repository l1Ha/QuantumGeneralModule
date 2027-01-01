!> \brief cuBLAS 双精度 GEMM 后端 (独立小模块; 仅定义了宏 GM_HAVE_CUBLAS 的构建含实现体)
!> \details 用 iso_c_binding 的 bind(C) 直接声明 C 接口, 而**不** use NVHPC 自带的 cublas 模块:
!!          - fpm 的依赖扫描器不识别 #if 守卫, 写 use 会令其在 gfortran 环境报错;
!!          - 模块里 handle / 矩阵哑元的类型不直观 (实测 type(c_ptr)、integer(c_intptr_t)、
!!            integer(8) 等常见写法全部 "type mismatch", 无从查证)。
!!
!!          C ABI 要点 (每条都是实测踩过的坑, 详见 benchmarks/GPU_RESULTS.md):
!!          - cublasOperation_t 的取值是 0/1/2 (N/T/C) —— 不是旧版 cublas.h 的 111/112/113;
!!            写错时库打印 "** On entry to DGEMM parameter number 1 had an illegal value";
!!          - alpha / beta 是**指针** (const double *): 声明成按值传递会让其后所有参数
!!            错位一格 (报 "parameter number 8" 即 LDA 非法, 继而段错误);
!!          - 批量接口的 stride 是 64 位 (long long), 对应 c_long_long。
!!
!!          构建要求: `nvfortran -acc=gpu -DGM_HAVE_CUBLAS -cudalib=cublas` (cufft 可并列)。
!!          宏未定义时本模块是显式回退壳: 编译期常量 `gpublas_available=.false.`
!!          (调用方的 cuBLAS 分支被折叠), 直呼本模块的例程传入 stat 得
!!          GPUBLAS_ERR_NOT_BUILT, 不传则 error stop —— 绝不静默。
!!
!!          句柄惰性创建并挂在 OpenACC 同步队列的 CUDA 流上 (acc_get_cuda_stream),
!!          与数据区域/内核同流保序; 创建与设流在命名临界区内 (多线程调用安全)。
!!          调用方负责把数组放进 OpenACC 数据区域 (设备驻留): 本模块在
!!          host_data use_device 里取设备指针, 不产生任何主机-设备传输;
!!          数组不在设备上时显式报 GPUBLAS_ERR_NOT_PRESENT (否则 host_data 会建一份
!!          临时副本, 算完即弃, 结果静默丢失)。
!> \author LiHao
module mod_gpu_blas
    use mod_constants, only: dp
    use, intrinsic :: iso_c_binding, only: c_ptr, c_null_ptr, c_int, c_double, c_long_long, c_loc, c_associated
#if defined(GM_HAVE_CUBLAS)
    use openacc, only: acc_get_cuda_stream, acc_async_sync, acc_is_present
#endif
    implicit none
    private

    public :: gpublas_available, gpublas_dgemm, gpublas_dgemm_batched
    public :: GPUBLAS_OK, GPUBLAS_ERR_NOT_BUILT, GPUBLAS_ERR_NO_DEVICE, GPUBLAS_ERR_HANDLE
    public :: GPUBLAS_ERR_ARG, GPUBLAS_ERR_NOT_PRESENT, GPUBLAS_ERR_EXEC
    public :: gpublas_gemm_count

    !> 状态码 (与库内其它例程一致: 0 正常)
    integer, parameter :: GPUBLAS_OK = 0
    integer, parameter :: GPUBLAS_ERR_NOT_BUILT = 1     !< 本构建未链接 cuBLAS
    integer, parameter :: GPUBLAS_ERR_NO_DEVICE = 2     !< 运行时无可见 NVIDIA 设备
    integer, parameter :: GPUBLAS_ERR_HANDLE = 3        !< 句柄创建 / 设流失败
    integer, parameter :: GPUBLAS_ERR_ARG = 4           !< 调用参数非法 (转置标志等)
    integer, parameter :: GPUBLAS_ERR_NOT_PRESENT = 5   !< 数组不在 OpenACC 数据区域内
    integer, parameter :: GPUBLAS_ERR_EXEC = 6          !< cuBLAS 执行失败

    !> 成功执行的 GEMM 调用数 (单个与批量各计一次): 供测试断言"设备路径确实执行了",
    !! 而不是从耗时推断 (见 mod_gpu_fft 的变换计数器)
    integer, save :: n_gemm_calls = 0

#if defined(GM_HAVE_CUBLAS)
    !< 编译期常量: cuBLAS 后端已链接
    logical, parameter :: gpublas_available = .true.

    ! cublasOperation_t (cublas_v2.h): N=0, T=1 (C=2 本库不用)
    integer(c_int), parameter :: OP_N = 0_c_int, OP_T = 1_c_int

    type(c_ptr), save :: blas_handle = c_null_ptr
    logical, save :: handle_failed = .false.

    interface
        integer(c_int) function cublasCreate_v2(handle) bind(C, name='cublasCreate_v2')
            import :: c_ptr, c_int
            type(c_ptr) :: handle
        end function
        integer(c_int) function cublasDestroy_v2(handle) bind(C, name='cublasDestroy_v2')
            import :: c_ptr, c_int
            type(c_ptr), value :: handle
        end function
        integer(c_int) function cublasSetStream_v2(handle, stream) bind(C, name='cublasSetStream_v2')
            import :: c_ptr, c_int, c_long_long
            type(c_ptr), value :: handle
            integer(c_long_long), value :: stream
        end function
        !> C = alpha * op(A) * op(B) + beta * C (列主序; alpha/beta 按引用)
        integer(c_int) function cublasDgemm_v2(handle, transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc) &
            bind(C, name='cublasDgemm_v2')
            import :: c_ptr, c_int, c_double
            type(c_ptr), value :: handle, a, b, c
            integer(c_int), value :: transa, transb, m, n, k, lda, ldb, ldc
            real(c_double), intent(in) :: alpha, beta
        end function
        !> 批量版: 第 i 个 GEMM 的 A/B/C 起点分别为 a + i*stridea 等 (元素个数, 64 位)
        integer(c_int) function cublasDgemmStridedBatched(handle, transa, transb, m, n, k, alpha, a, lda, stridea, b, ldb, strideb, &
                                                           beta, c, ldc, stridec, batchcount) bind(C, name='cublasDgemmStridedBatched')
            import :: c_ptr, c_int, c_double, c_long_long
            type(c_ptr), value :: handle, a, b, c
            integer(c_int), value :: transa, transb, m, n, k, lda, ldb, ldc, batchcount
            integer(c_long_long), value :: stridea, strideb, stridec
            real(c_double), intent(in) :: alpha, beta
        end function
    end interface
#else
    !< 编译期常量: cuBLAS 后端未链接 (调用方分支被折叠)
    logical, parameter :: gpublas_available = .false.
#endif

contains

    !> 成功执行的 GEMM 调用数 (未链接 cuBLAS 的构建恒为 0)
    function gpublas_gemm_count() result(count)
        integer :: count
        count = n_gemm_calls
    end function gpublas_gemm_count

#if defined(GM_HAVE_CUBLAS)

    !> \brief C = alpha * op(A) * op(B) + beta * C, 三个数组都须在调用方的 OpenACC 数据区域内
    !> \param[in] transa, transb 'N' 或 'T'
    !> \param[in] m, n, k GEMM 维数; lda/ldb/ldc 为前导维 (与 BLAS 约定一致)
    !> \param[in] a, b, c 连续数组, 任意秩 (假定尺寸哑元: 任意维实参按元素序列结合;
    !!            本库传 2D/3D 整数组, 按列主序元素序列使用)
    !> \param[out] stat 可选; 缺省时出错即 error stop
    subroutine gpublas_dgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc, stat)
        character(len=1), intent(in) :: transa, transb
        integer, intent(in) :: m, n, k, lda, ldb, ldc
        real(dp), intent(in), target :: alpha, beta
        real(dp), intent(in), target :: a(*), b(*)
        real(dp), intent(inout), target :: c(*)
        integer, intent(out), optional :: stat
        integer(c_int) :: st, ta, tb

        ta = op_code(transa)
        tb = op_code(transb)
        if (ta < 0 .or. tb < 0) then
            call gpublas_fail(GPUBLAS_ERR_ARG, stat)
            return
        end if
        st = gpublas_ensure_handle()
        if (st /= 0_c_int) then
            call gpublas_fail(GPUBLAS_ERR_HANDLE, stat)
            return
        end if
        if (.not. (acc_is_present(a) .and. acc_is_present(b) .and. acc_is_present(c))) then
            call gpublas_fail(GPUBLAS_ERR_NOT_PRESENT, stat)
            return
        end if
        !$acc host_data use_device(a, b, c)
        st = cublasDgemm_v2(blas_handle, ta, tb, int(m, c_int), int(n, c_int), int(k, c_int), alpha, c_loc(a), int(lda, c_int), &
                            c_loc(b), int(ldb, c_int), beta, c_loc(c), int(ldc, c_int))
        !$acc end host_data
        if (st /= 0_c_int) then
            call gpublas_fail(GPUBLAS_ERR_EXEC, stat)
            return
        end if
        n_gemm_calls = n_gemm_calls + 1
        if (present(stat)) stat = GPUBLAS_OK
    end subroutine gpublas_dgemm

    !> \brief 批量版 GEMM (nb 个独立 GEMM, 第 i 个的 A/B/C 起点 = 基址 + i * stride, 元素个数)
    subroutine gpublas_dgemm_batched(transa, transb, m, n, k, alpha, a, lda, sa, b, ldb, sb, beta, c, ldc, sc, nb, stat)
        character(len=1), intent(in) :: transa, transb
        integer, intent(in) :: m, n, k, lda, ldb, ldc, nb
        integer(kind=8), intent(in) :: sa, sb, sc
        real(dp), intent(in), target :: alpha, beta
        real(dp), intent(in), target :: a(*), b(*)
        real(dp), intent(inout), target :: c(*)
        integer, intent(out), optional :: stat
        integer(c_int) :: st, ta, tb

        ta = op_code(transa)
        tb = op_code(transb)
        if (ta < 0 .or. tb < 0) then
            call gpublas_fail(GPUBLAS_ERR_ARG, stat)
            return
        end if
        st = gpublas_ensure_handle()
        if (st /= 0_c_int) then
            call gpublas_fail(GPUBLAS_ERR_HANDLE, stat)
            return
        end if
        if (nb < 1) then
            if (present(stat)) stat = GPUBLAS_OK
            return
        end if
        if (.not. (acc_is_present(a) .and. acc_is_present(b) .and. acc_is_present(c))) then
            call gpublas_fail(GPUBLAS_ERR_NOT_PRESENT, stat)
            return
        end if
        !$acc host_data use_device(a, b, c)
        st = cublasDgemmStridedBatched(blas_handle, ta, tb, int(m, c_int), int(n, c_int), int(k, c_int), alpha, c_loc(a), int(lda, c_int), &
                                       int(sa, c_long_long), c_loc(b), int(ldb, c_int), int(sb, c_long_long), beta, c_loc(c), int(ldc, c_int), &
                                       int(sc, c_long_long), int(nb, c_int))
        !$acc end host_data
        if (st /= 0_c_int) then
            call gpublas_fail(GPUBLAS_ERR_EXEC, stat)
            return
        end if
        n_gemm_calls = n_gemm_calls + 1
        if (present(stat)) stat = GPUBLAS_OK
    end subroutine gpublas_dgemm_batched

    !> \brief 'N'/'T' -> 0/1; 其它字符得 -1
    integer(c_int) function op_code(t)
        character(len=1), intent(in) :: t
        select case (t)
        case ('N', 'n')
            op_code = OP_N
        case ('T', 't')
            op_code = OP_T
        case default
            op_code = -1_c_int
        end select
    end function op_code

    !> \brief 惰性创建句柄并挂到 OpenACC 同步队列的 CUDA 流上 (失败后不再重试)
    integer(c_int) function gpublas_ensure_handle() result(st)
        integer(c_int) :: st2
        integer(c_long_long) :: strm

        st = 0_c_int
        if (c_associated(blas_handle)) return
        if (handle_failed) then
            st = -1_c_int
            return
        end if
        !$omp critical (gpublas_handle)
        if (.not. c_associated(blas_handle) .and. .not. handle_failed) then
            st = cublasCreate_v2(blas_handle)
            if (st /= 0_c_int) then
                blas_handle = c_null_ptr
                handle_failed = .true.
            else
                strm = int(acc_get_cuda_stream(acc_async_sync), c_long_long)
                st2 = cublasSetStream_v2(blas_handle, strm)
                if (st2 /= 0_c_int) then
                    st2 = cublasDestroy_v2(blas_handle)
                    blas_handle = c_null_ptr
                    handle_failed = .true.
                    st = -1_c_int
                end if
            end if
        end if
        !$omp end critical (gpublas_handle)
    end function gpublas_ensure_handle

    !> \brief 上报失败: 有 stat 则写状态码返回, 否则 error stop (绝不静默)
    subroutine gpublas_fail(code, stat)
        integer, intent(in) :: code
        integer, intent(out), optional :: stat
        character(len=64) :: msg

        if (present(stat)) then
            stat = code
            return
        end if
        select case (code)
        case (GPUBLAS_ERR_HANDLE)
            msg = "handle creation / stream setup failed"
        case (GPUBLAS_ERR_ARG)
            msg = "invalid argument (transpose flag must be N or T)"
        case (GPUBLAS_ERR_NOT_PRESENT)
            msg = "array not present on device (needs an OpenACC data region)"
        case default
            msg = "cuBLAS execution failed"
        end select
        ! 先打印再 error stop 常量: F2008 要求 stop code 是常量表达式
        write (*, '(A,A)') "mod_gpu_blas: ", trim(msg)
        error stop 1
    end subroutine gpublas_fail

#else

    ! ------------------------------------------------------------------
    ! 回退壳: 什么都不做, 仅报状态 (缺省 error stop)
    ! ------------------------------------------------------------------
    subroutine gpublas_dgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc, stat)
        character(len=1), intent(in) :: transa, transb
        integer, intent(in) :: m, n, k, lda, ldb, ldc
        real(dp), intent(in), target :: alpha, beta
        real(dp), intent(in), target :: a(*), b(*)
        real(dp), intent(inout), target :: c(*)
        integer, intent(out), optional :: stat

        if (present(stat)) then
            stat = GPUBLAS_ERR_NOT_BUILT
            return
        end if
        write (*, '(A)') "mod_gpu_blas: cuBLAS backend not linked (needs -DGM_HAVE_CUBLAS -cudalib=cublas)"
        error stop 1
    end subroutine gpublas_dgemm

    subroutine gpublas_dgemm_batched(transa, transb, m, n, k, alpha, a, lda, sa, b, ldb, sb, beta, c, ldc, sc, nb, stat)
        character(len=1), intent(in) :: transa, transb
        integer, intent(in) :: m, n, k, lda, ldb, ldc, nb
        integer(kind=8), intent(in) :: sa, sb, sc
        real(dp), intent(in), target :: alpha, beta
        real(dp), intent(in), target :: a(*), b(*)
        real(dp), intent(inout), target :: c(*)
        integer, intent(out), optional :: stat

        if (present(stat)) then
            stat = GPUBLAS_ERR_NOT_BUILT
            return
        end if
        write (*, '(A)') "mod_gpu_blas: cuBLAS backend not linked (needs -DGM_HAVE_CUBLAS -cudalib=cublas)"
        error stop 1
    end subroutine gpublas_dgemm_batched

#endif

end module mod_gpu_blas
