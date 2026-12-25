!> \brief cuBLAS 内核级基准: SOP 三个缩并 GEMM 在 n^3 网格上的耗时、吞吐与正确性
!> \details 经 mod_gpu_blas 的包装例程调用 (同时覆盖包装层本身)。每个规模做三步:
!!          K1  tmp1(:, col) = h1t^T · x(:, col)            单个 GEMM, col = (i2, i3)
!!          K2  每个 i3 平面 tmp2(:,:,i3) = tmp1(:,:,i3)·h2^T   批量 GEMM (n 批)
!!          K3  out = out + c · T·h3^T (T 即 tmp2 的 (n*n) x n 视图) beta=1 累加
!!          数据常驻设备, 每步前后各一次等待; 取 6 次中的最小值; 结果对照主机朴素
!!          参考给出相对误差 (观察者)。仅 "GPU + cuBLAS" 构建有意义。
program bench_cublas_kernels
    use mod_constants, only: dp
    use mod_gpu_blas
    use bench_common, only: walltime
    implicit none

    integer :: sizes(5)
    integer :: isz, n, rep, st, i, j, k, ii
    real(dp), allocatable :: h1t(:, :), h2(:, :), h3(:, :), x(:, :, :), t1(:, :, :), t2(:, :, :), o(:, :, :), o0(:, :, :)
    real(dp), allocatable :: r1(:, :, :), r2(:, :, :), ref(:, :, :), rr(:)
    real(dp) :: chk(3), tk(3), best(3), gflop, al, be, zero, half, t0

    sizes = [32, 48, 64, 96, 128]
    al = 1.0_dp; be = 1.0_dp; zero = 0.0_dp; half = 0.5_dp
    if (.not. gpublas_available) then
        write (*, '(A)') "[bench_cublas_kernels] cuBLAS backend not linked; nothing to do."
        return
    end if
    write (*, '(A)') "[bench_cublas_kernels] K1 = single GEMM, K2 = batched GEMM (n batches), K3 = accumulate GEMM; min of 6"
    write (*, '(A)') "     n      K1_us   K1_TF/s     K2_us   K2_TF/s     K3_us   K3_TF/s   relerr_K1  relerr_K2  relerr_K3"
    do isz = 1, size(sizes)
        n = sizes(isz)
        allocate (h1t(n, n), h2(n, n), h3(n, n), x(n, n, n), t1(n, n, n), t2(n, n, n), o(n, n, n), o0(n, n, n))
        allocate (r1(n, n, n), r2(n, n, n), ref(n, n, n), rr(n * n * n))
        call random_number(rr); x = reshape(rr, [n, n, n])
        call random_number(rr); h1t = reshape(rr(1:n * n), [n, n])
        call random_number(rr); h2 = reshape(rr(1:n * n), [n, n])
        call random_number(rr); h3 = reshape(rr(1:n * n), [n, n])
        call random_number(rr); o = reshape(rr, [n, n, n])
        o0 = o
        gflop = 2.0_dp * real(n, dp)**4 * 1.0e-9_dp
        best = huge(best)
        st = GPUBLAS_OK

        !$acc enter data copyin(h1t, h2, h3, x, o) create(t1, t2)
        do rep = 1, 7
            !$acc wait
            t0 = walltime()
            call gpublas_dgemm('T', 'N', n, n * n, n, al, h1t, n, x, n, zero, t1, n, st)
            !$acc wait
            tk(1) = walltime() - t0
            t0 = walltime()
            if (st == GPUBLAS_OK) call gpublas_dgemm_batched('N', 'T', n, n, n, al, t1, n, int(n * n, 8), &
                h2, n, 0_8, zero, t2, n, int(n * n, 8), n, st)
            !$acc wait
            tk(2) = walltime() - t0
            t0 = walltime()
            if (st == GPUBLAS_OK) call gpublas_dgemm('N', 'T', n * n, n, n, half, t2, n * n, h3, n, be, o, n * n, st)
            !$acc wait
            tk(3) = walltime() - t0
            if (rep > 1) best = min(best, tk)
            if (st /= GPUBLAS_OK) exit
        end do
        !$acc update host(t1, t2, o)
        !$acc wait
        !$acc exit data delete(h1t, h2, h3, x, o, t1, t2)

        ! 主机朴素参考
        r1 = 0.0_dp; r2 = 0.0_dp
        do j = 1, n
            do k = 1, n
                do ii = 1, n
                    r1(ii, j, :) = r1(ii, j, :) + h1t(k, ii) * x(k, j, :)
                end do
            end do
        end do
        do i = 1, n
            do k = 1, n
                do j = 1, n
                    do ii = 1, n
                        r2(ii, j, i) = r2(ii, j, i) + h2(j, k) * r1(ii, k, i)
                    end do
                end do
            end do
        end do
        ref = 0.0_dp
        do i = 1, n
            do k = 1, n
                ref(:, :, i) = ref(:, :, i) + h3(i, k) * r2(:, :, k)
            end do
        end do
        chk(1) = maxval(abs(t1 - r1)) / maxval(abs(r1))
        chk(2) = maxval(abs(t2 - r2)) / maxval(abs(r2))
        ref = o0 + 3.5_dp * ref          ! 6 次调用, alpha = 0.5, beta = 1
        chk(3) = maxval(abs(o - ref)) / maxval(abs(ref))
        if (st /= GPUBLAS_OK) then
            write (*, '(A,I4,A,I0)') "  n=", n, "  cuBLAS failure status ", st
        else
            write (*, '(A,I5,3(A,F9.1,A,F9.3),A,ES9.2,A,ES9.2,A,ES9.2)') "  n=", n, &
                "  ", best(1) * 1e6_dp, " ", gflop / best(1) / 1000.0_dp, &
                "  ", best(2) * 1e6_dp, " ", gflop / best(2) / 1000.0_dp, &
                "  ", best(3) * 1e6_dp, " ", gflop / best(3) / 1000.0_dp, &
                "  ", chk(1), "  ", chk(2), "  ", chk(3)
        end if
        deallocate (h1t, h2, h3, x, t1, t2, o, o0, r1, r2, ref, rr)
    end do
    write (*, '(A)') "[bench_cublas_kernels] done"
end program bench_cublas_kernels
