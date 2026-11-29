!> \brief cuFFT 2D GPU FFT (独立小模块)
!> \details **为什么独立成模块**：同一段 cuFFT 代码在最小独立模块里实测
!>          18 ms/次（4096²），而在大 TU（mod_linear_algebra，700+ 行、
!>          30 余个子程序、多处 OpenMP 双指令）内实测 1458–1774 ms（80×+
!>          病态，见 benchmarks/GPU_RESULTS.md 二分记录）；managed 内存
!>          也不能救大 TU（仍 1149 ms），且拖慢显式数据区域的核（SOP
!>          7.65→278 ms）。独立小 TU 是被 A100 实测证明的绕过路径。
!>          显形哑元（调用方须传连续数组，Fortran 直接地址结合）；
!>          计划按尺寸缓存；exec 在 host_data use_device 内取设备指针；
!>          cuFFT Z2Z 无归一化，逆变换在此乘 1/(n1·n2) 与 CPU 约定一致。
!>          仅在 nvfortran 下有实现体（__NVCOMPILER__/__PGI__ 宏守卫；
!>          注意 nvfortran **不定义** __NVFORTRAN__），gfortran 构建为空壳。
!> \author LiHao
module mod_gpu_fft
    use mod_constants, only: dp
    use, intrinsic :: iso_c_binding, only: c_int
    implicit none
    private

    public :: gpu_fft2d_cufft

    integer(c_int), save :: plan1 = 0
    integer, save :: cached_n1 = -1, cached_n2 = -1

contains

    !> \brief 批量 2D FFT (cuFFT, 设备驻留): 单个 cufftPlan2d,
    !>        exec 在 host_data use_device 内; isign>0 时乘 1/(n1*n2)
    subroutine gpu_fft2d_cufft(data_m, n1, n2, isign)
        integer, intent(in) :: n1, n2, isign
        complex(dp), intent(inout) :: data_m(n1, n2)
        integer(c_int) :: ier, dir
#if defined(__NVCOMPILER__) || defined(__PGI__)
        dir = merge(CUFFT_FORWARD, CUFFT_INVERSE, isign < 0)
        if (n1 /= cached_n1 .or. n2 /= cached_n2) then
            if (cached_n1 > 0) ier = cufftDestroy(plan1)
            ier = cufftPlan2d(plan1, int(n1, c_int), int(n2, c_int), CUFFT_Z2Z)
            cached_n1 = n1
            cached_n2 = n2
        end if
        !$acc data copyin(data_m) copyout(data_m)
        !$acc host_data use_device(data_m)
        ier = cufftExecZ2Z(plan1, data_m, data_m, dir)
        !$acc end host_data
        !$acc end data
        if (isign > 0) data_m = data_m / real(n1 * n2, dp)
#endif
    end subroutine gpu_fft2d_cufft

end module mod_gpu_fft
