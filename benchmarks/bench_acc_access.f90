!> \brief OpenACC 点积内核的访存模式拆解 (诊断 "每线程一个输出点" 的内核为何只有峰值的 ~5%)
!> \details n^3 网格, 每线程一个输出点, 沿 k 串行点积 (gang vector collapse(3), 内层 seq)。
!!          六个变体只改两个操作数的下标, 其余完全相同:
!!            v1  a(k,i1) * x(k,i2,i3)   —— sop 维度 1 缩并的原形态
!!            v2  a(k,i2) * x(k,i2,i3)   —— 两个操作数对相邻线程都是广播
!!            v3  a(k,i1) * x(k,i1,i3)   —— 两个操作数对相邻线程都取相邻地址
!!            v4  仅 a(k,i1)              v5  仅 x(k,i2,i3)
!!            v6  v1 的循环, 但 (i3,i2) collapse 成 gang、i1 单独作 vector 维
!!          A100 实测 (64^3): v5 20 us, v2 33 us, v1 170 us, v4 157 us, v3 301 us ——
!!          每次乘加都要从 L1 取一个新的 8 字节操作数 (warp 级 256 B) 的变体慢 5-15 倍,
!!          即 L1 带宽受限; 这类内核没有数据复用, 应交给 GEMM (cuBLAS) 而不是手写。
!!          每个变体 20 遍取平均, 输出校验和作为观察者 (取设备副本: 读宿主副本恒为初值 0)。
program bench_acc_access
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use bench_common, only: walltime
    implicit none
    integer :: n, r, v, i1, i2, i3, k
    real(dp), allocatable :: a(:, :), x(:, :, :), o(:, :, :)
    real(dp), allocatable :: rr(:)
    real(dp) :: acc, t
    character(len=54) :: label(6)

    n = 64
    allocate (a(n, n), x(n, n, n), o(n, n, n), rr(n * n * n))
    call random_number(rr); a = reshape(rr(1:n * n), [n, n])
    call random_number(rr); x = reshape(rr, [n, n, n])
    o = 0.0_dp
    label(1) = "v1  a(k,i1)*x(k,i2,i3)   (sop dim-1 contraction)"
    label(2) = "v2  a(k,i2)*x(k,i2,i3)   (both operands broadcast)  "
    label(3) = "v3  a(k,i1)*x(k,i1,i3)   (both operands per-lane)   "
    label(4) = "v4  a(k,i1) only                                     "
    label(5) = "v5  x(k,i2,i3) only (broadcast)                       "
    label(6) = "v6  v1 with gang collapse(2) + separate vector dim    "
    write (*, '(A,I3,A)') "[bench_acc_access] n^3 grid, n = ", n, "; us per call (mean of 20)"
    !$acc enter data copyin(a, x, o)
    !$acc wait
    do v = 1, 6
        t = walltime()
        do r = 1, 20
            select case (v)
            case (1)
                !$acc parallel loop collapse(3) gang vector vector_length(128) private(k, acc)
                do i3 = 1, n
                    do i2 = 1, n
                        do i1 = 1, n
                            acc = 0.0_dp
                            !$acc loop seq
                            do k = 1, n
                                acc = acc + a(k, i1) * x(k, i2, i3)
                            end do
                            o(i1, i2, i3) = acc
                        end do
                    end do
                end do
                !$acc end parallel loop
            case (2)
                !$acc parallel loop collapse(3) gang vector vector_length(128) private(k, acc)
                do i3 = 1, n
                    do i2 = 1, n
                        do i1 = 1, n
                            acc = 0.0_dp
                            !$acc loop seq
                            do k = 1, n
                                acc = acc + a(k, i2) * x(k, i2, i3)
                            end do
                            o(i1, i2, i3) = acc
                        end do
                    end do
                end do
                !$acc end parallel loop
            case (3)
                !$acc parallel loop collapse(3) gang vector vector_length(128) private(k, acc)
                do i3 = 1, n
                    do i2 = 1, n
                        do i1 = 1, n
                            acc = 0.0_dp
                            !$acc loop seq
                            do k = 1, n
                                acc = acc + a(k, i1) * x(k, i1, i3)
                            end do
                            o(i1, i2, i3) = acc
                        end do
                    end do
                end do
                !$acc end parallel loop
            case (4)
                !$acc parallel loop collapse(3) gang vector vector_length(128) private(k, acc)
                do i3 = 1, n
                    do i2 = 1, n
                        do i1 = 1, n
                            acc = 0.0_dp
                            !$acc loop seq
                            do k = 1, n
                                acc = acc + a(k, i1)
                            end do
                            o(i1, i2, i3) = acc
                        end do
                    end do
                end do
                !$acc end parallel loop
            case (5)
                !$acc parallel loop collapse(3) gang vector vector_length(128) private(k, acc)
                do i3 = 1, n
                    do i2 = 1, n
                        do i1 = 1, n
                            acc = 0.0_dp
                            !$acc loop seq
                            do k = 1, n
                                acc = acc + x(k, i2, i3)
                            end do
                            o(i1, i2, i3) = acc
                        end do
                    end do
                end do
                !$acc end parallel loop
            case (6)
                !$acc parallel loop collapse(2) gang private(i1, k, acc)
                do i3 = 1, n
                    do i2 = 1, n
                        !$acc loop vector
                        do i1 = 1, n
                            acc = 0.0_dp
                            !$acc loop seq
                            do k = 1, n
                                acc = acc + a(k, i1) * x(k, i2, i3)
                            end do
                            o(i1, i2, i3) = acc
                        end do
                    end do
                end do
                !$acc end parallel loop
            end select
        end do
        !$acc wait
        t = (walltime() - t) / 20.0_dp
        !$acc update host(o)
        ! 观察者: 校验和必须取设备副本 (读宿主副本永远是初值 0 —— 首个会话即如此), 且必须非零
        if (sum(o) == 0.0_dp) write (*, '(A)') "[observer] WARNING: sum(o) = 0, observer invalid"
        write (*, '(A,A,A,F8.1,A,ES14.6)') "  ", trim(label(v)), ":", t * 1e6_dp, " us   sum(o) = ", sum(o)
        call flush(6)
    end do
    !$acc exit data delete(a, x, o)
    write (*, '(A)') "[bench_acc_access] done"
end program bench_acc_access
