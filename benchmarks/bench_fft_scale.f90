!> \brief FFT 规模扫描基准: fft_1d / fft_2d 每次调用耗时随规模的变化
!> \details 同一源码分别用 gfortran / nvfortran (CPU) 与 nvfortran -acc=gpu -cudalib=cufft
!>          构建后运行, 两份输出逐行对照即得 cuFFT 路径的加速比与交叉点
!>          (调度阈值 GPUFFT_MIN_N1D / GPUFFT_MIN_N2D 据此标定)。
!>          计时用 "正变换+逆变换" 往返对: 结果不溢出, 且往返误差作为观察者
!>          防止调用被消除; 每行前跑金丝雀反映 GPU 争用程度。
program bench_fft_scale
    use mod_constants, only: dp
    use mod_linear_algebra, only: fft_1d, fft_2d
    use mod_gpu_fft, only: gpu_fft_available, gpu_fft_ready, GPUFFT_MIN_N1D, GPUFFT_MIN_N2D
    use bench_common, only: walltime, canary
    implicit none

    integer, parameter :: e1(9) = [10, 12, 13, 14, 15, 16, 18, 20, 22]
    integer, parameter :: s2(7) = [32, 64, 128, 256, 512, 1024, 2048]
    complex(dp), allocatable :: cv(:), c0(:), cm(:, :), m0(:, :)
    real(dp), allocatable :: rr(:, :), ri(:, :), r1(:), i1(:)
    real(dp) :: t, tc, err
    integer :: k, n, r, reps, m

    write (*, '(A,L2,A,L2,A,I6,A,I6)') "[bench] gpu_fft_available=", gpu_fft_available, &
        "  gpu_fft_ready=", gpu_fft_ready(), "  thresholds n1d>=", GPUFFT_MIN_N1D, &
        "  n2d>=", GPUFFT_MIN_N2D
    call canary(tc)

    write (*, '(A)') "---- fft_1d: ms per call (roundtrip pair / 2) ----"
    allocate (c0(2**22), r1(2**22), i1(2**22))
    call random_number(r1)
    call random_number(i1)
    c0 = cmplx(r1, i1, kind=dp)
    deallocate (r1, i1)
    do k = 1, size(e1)
        n = 2**e1(k)
        allocate (cv(n))
        cv = c0(1:n)
        reps = max(2, min(200, 2**24 / n))
        call fft_1d(cv, -1)
        call fft_1d(cv, +1)
        call canary(tc)
        t = walltime()
        do r = 1, reps
            call fft_1d(cv, -1)
            call fft_1d(cv, +1)
        end do
        t = (walltime() - t) / real(2 * reps, dp)
        err = sqrt(sum(abs(cv - c0(1:n))**2) / sum(abs(c0(1:n))**2))
        write (*, '(A,I9,A,I4,A,F12.5,A,A,ES9.2,A,F9.3)') "  n=", n, "  reps=", reps, &
            "  t=", t * 1e3_dp, " ms", "  roundtrip=", err, "  canary", tc * 1e3_dp
        deallocate (cv)
    end do
    deallocate (c0)

    write (*, '(A)') "---- fft_2d: ms per call (roundtrip pair / 2) ----"
    do k = 1, size(s2)
        m = s2(k)
        allocate (cm(m, m), m0(m, m), rr(m, m), ri(m, m))
        call random_number(rr)
        call random_number(ri)
        m0 = cmplx(rr, ri, kind=dp)
        deallocate (rr, ri)
        cm = m0
        reps = max(2, min(100, 2**24 / (m * m)))
        call fft_2d(cm, -1)
        call fft_2d(cm, +1)
        call canary(tc)
        t = walltime()
        do r = 1, reps
            call fft_2d(cm, -1)
            call fft_2d(cm, +1)
        end do
        t = (walltime() - t) / real(2 * reps, dp)
        err = sqrt(sum(abs(cm - m0)**2) / sum(abs(m0)**2))
        write (*, '(A,I5,A,I3,A,F12.5,A,A,ES9.2,A,F9.3)') "  m=", m, "  reps=", reps, &
            "  t=", t * 1e3_dp, " ms", "  roundtrip=", err, "  canary", tc * 1e3_dp
        deallocate (cm, m0)
    end do

    ! 额外一行: 4096^2 (256 MiB), 与 bench_gpu 的数字对照
    m = 4096
    allocate (cm(m, m), m0(m, m), rr(m, m), ri(m, m))
    call random_number(rr)
    call random_number(ri)
    m0 = cmplx(rr, ri, kind=dp)
    deallocate (rr, ri)
    cm = m0
    call fft_2d(cm, -1)
    call fft_2d(cm, +1)
    call canary(tc)
    t = walltime()
    do r = 1, 3
        call fft_2d(cm, -1)
        call fft_2d(cm, +1)
    end do
    t = (walltime() - t) / 6.0_dp
    err = sqrt(sum(abs(cm - m0)**2) / sum(abs(m0)**2))
    write (*, '(A,I5,A,I3,A,F12.5,A,A,ES9.2,A,F9.3)') "  m=", m, "  reps=", 3, &
        "  t=", t * 1e3_dp, " ms", "  roundtrip=", err, "  canary", tc * 1e3_dp
    deallocate (cm, m0)

end program bench_fft_scale
