!> \brief GPU/OpenACC 热核基准: sop_apply_3d (3D 和积作用) 与 fft_1d / fft_2d
!> \details 计时对比 CPU (gfortran [+OpenMP]) 与 GPU (nvfortran -acc=gpu -cudalib=cufft)。
!>          fft_2d 在 GPU 构建走 mod_gpu_fft 的 cuFFT 后端, 其余走 CPU/OpenMP 路径。
!>
!>          计时协议 (共享 GPU 上的有效读数, 教训见 benchmarks/GPU_RESULTS.md):
!>          1. 结果观察者: 每个计时循环之后读取结果数组并打印 (校验和/往返误差),
!>             防止编译器把无人读取的调用整段消除;
!>          2. 金丝雀: 每个核计时前跑一遍设备驻留带宽流 (64 MiB x 200 遍, 无主机传输),
!>             其耗时反映 GPU 此刻被其它进程争用的程度 —— 计算受限核的读数
!>             须结合金丝雀解读 (PCIe 受限的 fft_2d 基本不受影响);
!>          3. fft 类计时用 "正变换+逆变换" 往返对, 既防溢出又顺带校验正确性。
!>          用法: 编译运行; 输出各核平均耗时与金丝雀读数。
program bench_gpu
    use mod_constants, only: dp
    use mod_linear_algebra, only: fft_1d, fft_2d
    use mod_gpu_fft, only: gpu_fft_available, gpu_fft_ready
    use mod_sop_hamiltonian
    use bench_common, only: walltime, canary
    implicit none

    integer, parameter :: n3d = 48, n_terms = 8, n_fft = 2**22, reps = 5
    type(sop_hamiltonian_3d_t) :: sop
    real(dp), allocatable :: vin(:, :, :), vout(:, :, :)
    complex(dp), allocatable :: cv(:), cv2(:, :), cv20(:, :)
    real(dp), allocatable :: cv0(:), rr2(:, :), ri2(:, :)
    real(dp) :: t1, t_sop, t_fft, t_fft2, t_can
    integer :: m, k, r

    write (*, '(A,L2,A,L2)') "[bench] gpu_fft_available=", gpu_fft_available, &
        "  gpu_fft_ready=", gpu_fft_ready()

    allocate (vin(n3d, n3d, n3d), vout(n3d, n3d, n3d))
    call random_number(vin)
    call init_sop_hamiltonian_3d(sop, n3d, n3d, n3d, n_terms)
    do m = 1, n_terms
        sop%coeffs(m) = 1.0_dp / real(m, dp)
        do k = 1, n3d
            sop%h1(m)%mat(k, k) = 2.0_dp + real(m, dp) * 0.1_dp
            sop%h2(m)%mat(k, k) = 2.0_dp + real(m, dp) * 0.1_dp
            sop%h3(m)%mat(k, k) = 2.0_dp + real(m, dp) * 0.1_dp
            if (k < n3d) then
                sop%h1(m)%mat(k, k + 1) = -0.5_dp
                sop%h1(m)%mat(k + 1, k) = -0.5_dp
                sop%h2(m)%mat(k, k + 1) = -0.5_dp
                sop%h2(m)%mat(k + 1, k) = -0.5_dp
                sop%h3(m)%mat(k, k + 1) = -0.5_dp
                sop%h3(m)%mat(k + 1, k) = -0.5_dp
            end if
        end do
    end do
    ! 预热 + 计时
    call sop_apply_3d(sop, vin, vout)
    call canary(t_can)
    t1 = walltime()
    do r = 1, reps
        call sop_apply_3d(sop, vin, vout)
    end do
    t_sop = (walltime() - t1) / real(reps, dp)

    allocate (cv(n_fft), cv0(n_fft))
    call random_number(cv0)
    cv = cmplx(cv0, 0.0_dp, kind=dp)
    call fft_1d(cv, -1)
    call fft_1d(cv, +1)
    call canary(t_can)
    t1 = walltime()
    do r = 1, reps
        call fft_1d(cv, -1)
        call fft_1d(cv, +1)
    end do
    t_fft = (walltime() - t1) / real(2 * reps, dp)

    write (*, '(A, I4, A, I2, A, F10.4, A)') "SOP 3D n=", n3d, " M=", n_terms, &
          "  t=", t_sop * 1e3_dp, " ms"
    ! fft_2d: 4096x4096 双精度复矩阵 (256 MiB)
    allocate (cv2(4096, 4096), cv20(4096, 4096), rr2(4096, 4096), ri2(4096, 4096))
    call random_number(rr2)
    call random_number(ri2)
    cv20 = cmplx(2.0_dp * rr2 - 1.0_dp, 2.0_dp * ri2 - 1.0_dp, kind=dp)
    deallocate (rr2, ri2)
    cv2 = cv20
    call fft_2d(cv2, -1)
    call fft_2d(cv2, +1)
    call canary(t_can)
    t1 = walltime()
    do r = 1, 3
        call fft_2d(cv2, -1)
        call fft_2d(cv2, +1)
    end do
    t_fft2 = (walltime() - t1) / 6.0_dp

    write (*, '(A, I9, A, F10.4, A)') "FFT n=", n_fft, "  t=", t_fft * 1e3_dp, " ms"
    write (*, '(A, A, F10.4, A)') "FFT2D 4096^2", "  t=", t_fft2 * 1e3_dp, " ms"

    ! ---- 观察者: 结果必须被读取 (校验和/往返误差), 计时读数方为有效 ----
    write (*, '(A, ES13.6)') "[observe] SOP   sum(vout)        = ", sum(vout)
    write (*, '(A, ES13.6)') "[observe] FFT1D roundtrip rel err= ", &
        sqrt(sum(abs(cv - cmplx(cv0, 0.0_dp, kind=dp))**2) / sum(cv0**2))
    write (*, '(A, ES13.6)') "[observe] FFT2D roundtrip rel err= ", &
        sqrt(sum(abs(cv2 - cv20)**2) / sum(abs(cv20)**2))
    deallocate (vin, vout, cv, cv0, cv2, cv20)

end program bench_gpu
