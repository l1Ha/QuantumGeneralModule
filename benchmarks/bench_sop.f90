!> \brief SOP 矩阵-向量作用基准: sop_apply_3d 每次调用耗时随网格规模的变化
!> \details 同一源码分别以下列方式构建后运行, 输出逐行对照:
!>            (a) gfortran [-fopenmp]                 (CPU)
!>            (b) nvfortran -mp                       (CPU; 服务器多核参考)
!>            (c) nvfortran -acc=gpu -cudalib=cufft   (GPU)
!>          每个规模各计时两条路径: 强制主机 (use_gpu=.false.; CPU 构建里即 OpenMP) 与
!>          强制设备 (use_gpu=.true.; 非 GPU 构建退化为再跑一遍主机, 两者相等)。
!>          交叉点 = (a)/(b) 的主机读数 对 (c) 的设备读数; SOP_GPU_MIN_N 据此标定。
!>          因子矩阵取稠密随机 (对缓存最不利的情形), M = 8 项 (含一个零系数项)。
!>          计时协议: 每个规模计时前跑金丝雀; 结果校验和与两条路径的相对差作为观察者。
program bench_sop
    use mod_constants, only: dp
    use mod_sop_hamiltonian
    use mod_gpu_fft, only: gpu_acc_build, gpu_device_present
    use bench_common, only: walltime, canary, env_first_nonempty
    implicit none

    integer, parameter :: mt = 8, ns = 13
    integer :: dims(3, ns)
    type(sop_hamiltonian_3d_t) :: sop
    real(dp), allocatable :: vin(:, :, :), vo_h(:, :, :), vo_d(:, :, :)
    real(dp) :: t, th, td, tc, gflop, t1, diff
    integer :: d, m, n1, n2, n3, r, reps, npts
    character(len=64) :: thr

    dims = reshape([6, 6, 6, 8, 8, 8, 10, 10, 10, 12, 12, 12, 16, 16, 16, &
                    24, 24, 24, 32, 32, 32, 40, 40, 40, 48, 48, 48, 64, 64, 64, &
                    80, 80, 80, 96, 96, 96, 128, 128, 128], [3, ns])
    thr = env_first_nonempty([character(len=16) :: 'OMP_NUM_THREADS', 'OMP_THREADS'])
    write (*, '(A,L2,A,L2,A,A)') "[bench_sop] gpu_acc_build=", gpu_acc_build, &
        "  device_present=", gpu_device_present(), "  OMP_NUM_THREADS=", trim(thr)
    write (*, '(A)') "[bench_sop] builds: (a) gfortran [-fopenmp]   (b) nvfortran -mp   " // &
        "(c) nvfortran -acc=gpu -cudalib=cufft"

    do d = 1, ns
        n1 = dims(1, d)
        n2 = dims(2, d)
        n3 = dims(3, d)
        npts = n1 * n2 * n3
        allocate (vin(n1, n2, n3), vo_h(n1, n2, n3), vo_d(n1, n2, n3))
        call random_number(vin)
        call init_sop_hamiltonian_3d(sop, n1, n2, n3, mt)
        do m = 1, mt
            sop%coeffs(m) = 1.0_dp / real(m, dp)
            call random_number(sop%h1(m)%mat)
            call random_number(sop%h2(m)%mat)
            call random_number(sop%h3(m)%mat)
        end do
        sop%coeffs(4) = 0.0_dp
        gflop = 2.0_dp * real(mt - 1, dp) * real(n1 + n2 + n3, dp) * real(npts, dp) * 1.0e-9_dp

        call canary(tc)

        ! 强制主机: 一次预热并据其耗时定重复次数 (目标 >= 0.5 s, 上限 20 次)
        call sop_apply_3d(sop, vin, vo_h, use_gpu=.false.)
        t1 = walltime()
        call sop_apply_3d(sop, vin, vo_h, use_gpu=.false.)
        t1 = walltime() - t1
        reps = max(1, min(20, int(0.5_dp / max(t1, 1.0e-9_dp))))
        t = walltime()
        do r = 1, reps
            call sop_apply_3d(sop, vin, vo_h, use_gpu=.false.)
        end do
        th = (walltime() - t) / real(reps, dp)

        ! 强制设备: 目标 >= 0.3 s, 3..500 次
        call sop_apply_3d(sop, vin, vo_d, use_gpu=.true.)
        t1 = walltime()
        call sop_apply_3d(sop, vin, vo_d, use_gpu=.true.)
        t1 = walltime() - t1
        reps = max(3, min(500, int(0.3_dp / max(t1, 1.0e-9_dp))))
        t = walltime()
        do r = 1, reps
            call sop_apply_3d(sop, vin, vo_d, use_gpu=.true.)
        end do
        td = (walltime() - t) / real(reps, dp)

        diff = sqrt(sum((vo_d - vo_h)**2) / sum(vo_h**2))
        write (*, '(A,I4,A,I4,A,I4,A,I9,A,F10.4,A,F8.2,A,F10.4,A,F8.2,A,ES9.2,A,ES13.6)') &
            "  ", n1, "x", n2, "x", n3, "  N=", npts, &
            "  host", th * 1e3_dp, " ms", gflop / th, " GF/s  dev", td * 1e3_dp, " ms", &
            gflop / td, " GF/s  |dev-host|/|host|=", diff, "  sum(host)=", sum(vo_h)
        deallocate (vin, vo_h, vo_d)
        call destroy_sop_hamiltonian_3d(sop)
    end do
end program bench_sop
