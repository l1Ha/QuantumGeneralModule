!> \brief 基准程序公共设施: 墙钟计时与 GPU 争用金丝雀
!> \details 供 benchmarks/bench_gpu.f90、bench_fft_scale.f90、bench_sop.f90、
!>          bench_qhw.f90 共用 (与主程序一起编译: `FC ... benchmarks/bench_common.f90
!>          benchmarks/<prog>.f90 src/libgeneral_module.a`)。计时协议见各程序头注释。
module bench_common
    use mod_constants, only: dp
    implicit none
    private
    public :: walltime, canary, env_first_nonempty

contains

    !> \brief 墙钟时间 (秒)
    function walltime() result(t)
        real(dp) :: t
        integer :: cnt, rate
        call system_clock(cnt, rate)
        t = real(cnt, dp) / real(rate, dp)
    end function walltime

    !> \brief 取环境变量列表里第一个非空者 (都未设置则返回 'unset')
    function env_first_nonempty(names) result(val)
        character(len=*), intent(in) :: names(:)
        character(len=64) :: val
        character(len=64) :: tmp
        integer :: i, ln
        val = 'unset'
        do i = 1, size(names)
            call get_environment_variable(trim(names(i)), tmp, length=ln)
            if (ln > 0 .and. trim(tmp) /= '') then
                val = trim(tmp)
                return
            end if
        end do
    end function env_first_nonempty

    !> \brief 金丝雀: 设备驻留 (GPU 构建) 或 OpenMP 主机带宽流, 64 MiB 复数组 x 200 遍
    !>        (读写共 12.8 GiB)。其耗时反映 GPU 此刻被其它进程争用的程度 ——
    !>        计算受限核的读数须结合金丝雀解读; 每个核计时前调用一次并打印。
    subroutine canary(t)
        real(dp), intent(out) :: t
        complex(dp), allocatable, save :: ck(:, :)
        integer :: rr, i, j
        real(dp) :: t0

        if (.not. allocated(ck)) then
            allocate (ck(2048, 2048))
            ck = (1.0_dp, 0.0_dp)
            !$acc enter data copyin(ck)
        end if
        !$acc wait
        t0 = walltime()
        !$acc data present(ck)
        do rr = 1, 200
            !$omp parallel do collapse(2)
            !$acc parallel loop collapse(2)
            do j = 1, 2048
                do i = 1, 2048
                    ck(i, j) = ck(i, j) * (0.999999_dp, 0.0_dp)
                end do
            end do
            !$acc end parallel loop
            !$omp end parallel do
        end do
        !$acc wait
        t = walltime() - t0
        !$acc end data
        write (*, '(A, F10.3, A)') "[canary] 12.8 GiB stream: ", t * 1e3_dp, " ms"
    end subroutine canary

end module bench_common
