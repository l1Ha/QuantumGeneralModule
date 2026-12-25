!> \brief 2D FFT 单元测试 (fft_2d 对照 fft_1d 逐轴参考; 同时覆盖 GPU 后端路径)
!> \details CPU 构建走串行/OpenMP 路径, nvfortran + OpenACC + cuFFT 构建走
!>          mod_gpu_fft 后端 —— 两种构建跑同一组断言。形状覆盖方阵/长方、
!>          2 的幂/非 2 的幂/素数: cuFFT 的 cufftPlan2d 维度次序写反时只有方阵
!>          侥幸正确, 非方阵会被重新解释成另一形状; CPU 路径的转置还原曾在
!>          非方阵上越界写内存 (方阵时对称无事)。
!>
!>          数组在程序开头一次分配到最大形状, 各用例以切片传参, 全程不重分配:
!>          nvfortran 25.5 下 "可分配数组传给假定形哑元后再经哑元重分配" 会使
!>          宿主内的 size/整体数组表达式停留在旧形状 (见 benchmarks/GPU_RESULTS.md)。
program test_fft2d
    use mod_constants, only: dp
    use mod_linear_algebra, only: fft_1d, fft_2d
    use mod_gpu_fft, only: gpu_fft2d_cufft, gpu_fft_available, gpu_fft_ready, gpu_fft_transform_count, &
                           GPUFFT_OK, GPUFFT_ERR_NOT_BUILT, GPUFFT_ERR_NO_DEVICE, GPUFFT_MIN_N1D
    implicit none

    integer, parameter :: nd = 6, nmax = 256
    integer, parameter :: dims(2, nd) = reshape( &
                           [16, 32, 32, 32, 48, 80, 100, 64, 256, 256, 5, 7], [2, nd])
    real(dp), parameter :: tol = 1.0e-12_dp
    complex(dp), allocatable :: a(:, :), orig(:, :), ref(:, :), probe(:, :)
    complex(dp) :: probe0(8, 12)
    real(dp), allocatable :: ur(:, :), ui(:, :)
    real(dp) :: err, worst, lhs, rhs, peak, resid
    integer :: d, i, j, st, n1, n2, n_tests, n_pass, k1, k2
    integer :: seed_arr(8) = [3, 1, 4, 1, 5, 9, 2, 6]
    character(len=40) :: label

    n_tests = 0
    n_pass = 0

    print '(A)', "=========================================================="
    print '(A)', "       GeneralModule Unit Tests: 2D FFT                  "
    if (gpu_fft_available) then
        if (gpu_fft_ready()) then
            print '(A)', "       backend: cuFFT (nvfortran + OpenACC, NVIDIA device visible)"
        else
            print '(A)', "       backend: CPU fallback (cuFFT compiled in, no NVIDIA device)"
        end if
    else
        print '(A)', "       backend: CPU (serial/OpenMP)"
    end if
    print '(A)', "=========================================================="
    call random_seed(put=seed_arr)
    allocate (a(nmax, nmax), orig(nmax, nmax), ref(nmax, nmax), probe(8, 12))
    allocate (ur(2 * nmax, 2 * nmax), ui(2 * nmax, 2 * nmax))

    ! --------------------------------------------------------------------------
    ! Test 1: 后端状态自洽 (回退壳必须显式报错, 不得静默返回未变换数据)
    ! --------------------------------------------------------------------------
    n_tests = n_tests + 1
    probe = cmplx(0.25_dp, -0.5_dp, kind=dp)
    probe0 = probe
    call gpu_fft2d_cufft(probe, 8, 12, -1, st)
    if (.not. gpu_fft_available) then
        if ((.not. gpu_fft_ready()) .and. st == GPUFFT_ERR_NOT_BUILT .and. &
            all(abs(probe - probe0) <= 0.0_dp)) then
            print '(A)', " [PASS] CPU build: gpu_fft_ready=F, direct call reports ERR_NOT_BUILT, data untouched"
            n_pass = n_pass + 1
        else
            print '(A,I3,A,L2)', " [FAIL] CPU build status inconsistent: st=", st, " ready=", gpu_fft_ready()
        end if
    else if (gpu_fft_ready()) then
        if (st == GPUFFT_OK) then
            print '(A)', " [PASS] GPU build: direct cuFFT call returns GPUFFT_OK"
            n_pass = n_pass + 1
        else
            print '(A,I3)', " [FAIL] GPU build: direct cuFFT call failed, st=", st
        end if
    else
        if (st == GPUFFT_ERR_NO_DEVICE .and. all(abs(probe - probe0) <= 0.0_dp)) then
            print '(A)', " [PASS] GPU build without device: reports ERR_NO_DEVICE, data untouched"
            n_pass = n_pass + 1
        else
            print '(A,I3)', " [FAIL] GPU build without device: st=", st
        end if
    end if

    ! --------------------------------------------------------------------------
    ! Test 2..7: 各形状前向变换对照 fft_1d 逐轴参考 (同约定 e^{+i}, 不归一化)
    ! --------------------------------------------------------------------------
    worst = 0.0_dp
    do d = 1, nd
        n1 = dims(1, d)
        n2 = dims(2, d)
        call fill_random(n1, n2, a(1:n1, 1:n2), orig(1:n1, 1:n2), ref(1:n1, 1:n2))
        call ref2d(ref(1:n1, 1:n2), -1)
        call fft_2d(a(1:n1, 1:n2), -1)
        err = rel_err(a(1:n1, 1:n2), ref(1:n1, 1:n2))
        if (.not. (err <= worst)) worst = err
        n_tests = n_tests + 1
        write (label, '(A,I4,A,I4)') "forward vs fft_1d reference, ", n1, " x", n2
        if (err < tol) then
            print '(A,A,A,ES10.3)', " [PASS] ", trim(label), " : rel err = ", err
            n_pass = n_pass + 1
        else
            print '(A,A,A,ES10.3)', " [FAIL] ", trim(label), " : rel err = ", err
        end if
    end do

    ! --------------------------------------------------------------------------
    ! Test 8: Parseval —— 不依赖 fft_1d 的独立判据
    !         sum |F(k)|^2 = (n1*n2) * sum |x(j)|^2
    ! --------------------------------------------------------------------------
    n_tests = n_tests + 1
    worst = 0.0_dp
    do d = 1, nd
        n1 = dims(1, d)
        n2 = dims(2, d)
        call fill_random(n1, n2, a(1:n1, 1:n2), orig(1:n1, 1:n2), ref(1:n1, 1:n2))
        lhs = real(n1 * n2, dp) * sum(abs(orig(1:n1, 1:n2))**2)
        call fft_2d(a(1:n1, 1:n2), -1)
        rhs = sum(abs(a(1:n1, 1:n2))**2)
        err = abs(rhs - lhs) / lhs
        if (.not. (err <= worst)) worst = err
    end do
    if (worst < tol) then
        print '(A,ES10.3)', " [PASS] Parseval (forward, unnormalized) over all shapes : max rel dev = ", worst
        n_pass = n_pass + 1
    else
        print '(A,ES10.3)', " [FAIL] Parseval violated : max rel dev = ", worst
    end if

    ! --------------------------------------------------------------------------
    ! Test 9: 往返 fft_2d(-1) -> fft_2d(+1) 复原输入 (归一化因子 1/(n1*n2))
    ! --------------------------------------------------------------------------
    n_tests = n_tests + 1
    worst = 0.0_dp
    do d = 1, nd
        n1 = dims(1, d)
        n2 = dims(2, d)
        call fill_random(n1, n2, a(1:n1, 1:n2), orig(1:n1, 1:n2), ref(1:n1, 1:n2))
        call fft_2d(a(1:n1, 1:n2), -1)
        call fft_2d(a(1:n1, 1:n2), +1)
        err = rel_err(a(1:n1, 1:n2), orig(1:n1, 1:n2))
        if (.not. (err <= worst)) worst = err
    end do
    if (worst < tol) then
        print '(A,ES10.3)', " [PASS] roundtrip forward+inverse over all shapes : max rel err = ", worst
        n_pass = n_pass + 1
    else
        print '(A,ES10.3)', " [FAIL] roundtrip failed : max rel err = ", worst
    end if

    ! --------------------------------------------------------------------------
    ! Test 10: 解析判据 —— 单复正弦只有一个谱峰 (长方矩阵, 直接检验维度次序)
    ! --------------------------------------------------------------------------
    n_tests = n_tests + 1
    n1 = 48
    n2 = 80
    k1 = 5
    k2 = 9
    ! 库约定 isign=-1 为 e^{+i} (X(k) = sum_n x(n) e^{+2 pi i n k / N}), 故相位取负的
    ! 复正弦 x = exp(-i 2 pi (k1 i / n1 + k2 j / n2)) 的谱峰落在 (k1+1, k2+1)
    do j = 1, n2
        do i = 1, n1
            a(i, j) = exp(cmplx(0.0_dp, -6.283185307179586_dp * (k1 * (i - 1) / real(n1, dp) + &
                                                                 k2 * (j - 1) / real(n2, dp)), dp))
        end do
    end do
    call fft_2d(a(1:n1, 1:n2), -1)
    peak = abs(a(k1 + 1, k2 + 1))
    resid = 0.0_dp
    do j = 1, n2
        do i = 1, n1
            if (i /= k1 + 1 .or. j /= k2 + 1) resid = resid + abs(a(i, j))**2
        end do
    end do
    resid = sqrt(resid) / real(n1 * n2, dp)
    if (abs(peak - real(n1 * n2, dp)) < tol * real(n1 * n2, dp) .and. resid < tol) then
        print '(A,ES10.3)', " [PASS] analytic single spectral peak at (k1+1, k2+1), leakage = ", resid
        n_pass = n_pass + 1
    else
        print '(A,ES14.6,A,ES10.3)', " [FAIL] analytic peak = ", peak, "  expected N = ", real(n1 * n2, dp)
    end if

    ! --------------------------------------------------------------------------
    ! Test 11: 非连续实参 (跨步切片) —— GPU 分支须让位于 CPU 路径且结果正确
    ! --------------------------------------------------------------------------
    n_tests = n_tests + 1
    n1 = 24
    n2 = 40
    call random_number(ur(1:2 * n1, 1:n2))
    call random_number(ui(1:2 * n1, 1:n2))
    orig(1:2 * n1, 1:n2) = cmplx(ur(1:2 * n1, 1:n2), ui(1:2 * n1, 1:n2), kind=dp)
    a(1:n1, 1:n2) = orig(1:2 * n1:2, 1:n2)
    ref(1:n1, 1:n2) = a(1:n1, 1:n2)
    call ref2d(ref(1:n1, 1:n2), -1)
    call fft_2d(orig(1:2 * n1:2, 1:n2), -1)
    err = rel_err(orig(1:2 * n1:2, 1:n2), ref(1:n1, 1:n2))
    if (.not. (err < tol)) err = huge(err)     ! NaN 视为失败
    if (err < tol) then
        print '(A,ES10.3)', " [PASS] strided (non-contiguous) actual argument handled : rel err = ", err
        n_pass = n_pass + 1
    else
        print '(A,ES10.3)', " [FAIL] strided actual argument : rel err = ", err
    end if

    ! --------------------------------------------------------------------------
    ! Test 12/13: 大尺寸 fft_1d (>= GPUFFT_MIN_N1D, GPU 构建走 cuFFT 路径) 的解析判据:
    !             单复正弦只有一个谱峰、Parseval 成立。两步判据都不依赖 fft_1d 自身,
    !             "GPU 变换后又被 CPU 变换一次" (状态码残值导致的静默重复) 会在此现形。
    ! --------------------------------------------------------------------------
    block
        integer, parameter :: nl = max(GPUFFT_MIN_N1D, 8192)
        complex(dp) :: xl(nl), fl(nl), rest(nl)
        real(dp) :: pk, rs, lh, rh, e1
        xl = [(exp(cmplx(0.0_dp, -6.283185307179586_dp * 37.0_dp * real(i - 1, dp) / real(nl, dp), dp)), i = 1, nl)]
        fl = xl
        call fft_1d(fl, -1)
        pk = abs(fl(38))
        ! 泄漏 = 去掉谱峰后的范数。不要写成 sqrt(sum - pk^2): 两个 ~n^2 的大数相减会因舍入
        ! 得到微小的负数, sqrt 给出 NaN (nvfortran 下即如此, gfortran 下碰巧为非负)。
        rest = fl
        rest(38) = cmplx(0.0_dp, 0.0_dp, kind=dp)
        rs = sqrt(sum(abs(rest)**2)) / real(nl, dp)
        lh = real(nl, dp) * sum(abs(xl)**2)
        rh = sum(abs(fl)**2)
        e1 = abs(pk - real(nl, dp)) / real(nl, dp)
        n_tests = n_tests + 1
        if (e1 < tol .and. rs < tol .and. abs(rh - lh) / lh < tol) then
            print '(A, I6, A, ES10.3, A, ES10.3)', " [PASS] large fft_1d single tone + Parseval, n =", nl, &
                  " : peak dev = ", e1, "  leakage = ", rs
            n_pass = n_pass + 1
        else
            print '(A, I6, A, ES10.3, A, ES10.3, A, ES10.3)', " [FAIL] large fft_1d, n =", nl, " : peak dev = ", e1, &
                  "  leakage = ", rs, "  Parseval dev = ", abs(rh - lh) / lh
        end if
    end block
    n_tests = n_tests + 1
    if (gpu_fft_available .and. gpu_fft_ready()) then
        block
            integer :: c0, c1, nn
            complex(dp) :: zl(max(GPUFFT_MIN_N1D, 8192))
            nn = size(zl)
            zl = cmplx(0.1_dp, 0.0_dp, kind=dp)
            c0 = gpu_fft_transform_count()
            call fft_1d(zl, -1)
            c1 = gpu_fft_transform_count()
            if (c1 - c0 == 1) then
                print '(A, I6)', " [PASS] fft_1d above threshold dispatches to cuFFT (transform counted), n =", nn
                n_pass = n_pass + 1
            else
                print '(A, I6, A, I4)', " [FAIL] fft_1d above threshold did not use cuFFT, n =", nn, "  transforms =", c1 - c0
            end if
        end block
    else
        print '(A)', " [PASS] CPU build: large fft_1d handled by the CPU path (dispatch check not applicable)"
        n_pass = n_pass + 1
    end if

    print '(A)', "=========================================================="
    print '(A, I2, A, I2, A)', "  2D FFT Tests: ", n_pass, " / ", n_tests, " passed."
    print '(A)', "=========================================================="

    if (n_pass /= n_tests) error stop "Test failures detected in test_fft2d."

contains

    !> \brief 填充确定性伪随机复矩阵 x, 并复制到 o 与 r (三者形状相同)
    subroutine fill_random(m, n, x, o, r)
        integer, intent(in) :: m, n
        complex(dp), intent(out) :: x(:, :), o(:, :), r(:, :)
        real(dp) :: xr(m, n), xi(m, n)
        call random_number(xr)
        call random_number(xi)
        x = cmplx(xr - 0.5_dp, xi - 0.5_dp, kind=dp)
        o = x
        r = x
    end subroutine fill_random

    !> \brief 参考 2D FFT: 库 fft_1d 先作用列 (连续维) 再经转置作用行
    subroutine ref2d(x, isign)
        complex(dp), intent(inout) :: x(:, :)
        integer, intent(in) :: isign
        complex(dp), allocatable :: xt(:, :), w(:)
        integer :: k, p, q
        p = size(x, 1)
        q = size(x, 2)
        allocate (w(max(p, q)))
        do k = 1, q
            w(1:p) = x(:, k)
            call fft_1d(w(1:p), isign)
            x(:, k) = w(1:p)
        end do
        allocate (xt(q, p))
        xt = transpose(x)
        do k = 1, p
            w(1:q) = xt(:, k)
            call fft_1d(w(1:q), isign)
            xt(:, k) = w(1:q)
        end do
        x = transpose(xt)
    end subroutine ref2d

    !> \brief 相对范数误差 (NaN 安全: 调用方一律用 "not (err <= worst)" 取大)
    function rel_err(x, y) result(e)
        complex(dp), intent(in) :: x(:, :), y(:, :)
        real(dp) :: e
        e = sqrt(sum(abs(x - y)**2) / sum(abs(y)**2))
    end function rel_err

end program test_fft2d
