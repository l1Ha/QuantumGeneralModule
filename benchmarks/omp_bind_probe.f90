!> \brief OpenMP 线程放置探针: 打开一个 OpenMP 并行区, 打印每个线程实际允许运行的 CPU 集合
!>        (POSIX sched_getaffinity), 用来核对 OMP_PLACES / OMP_PROC_BIND 是否真的生效。
!>        环境变量设了不等于运行时照做了 —— 以本探针的输出为准。
!>        只依赖 iso_c_binding 与 sched_getaffinity, 不依赖 OpenMP 5 的 place 查询接口;
!>        非 OpenMP 构建下也能编译 (此时只有一个线程)。
!> 用法: OMP_NUM_THREADS=32 OMP_PLACES=cores OMP_PROC_BIND=close ./omp_bind_probe
program omp_bind_probe
    use, intrinsic :: iso_c_binding, only: c_int, c_long, c_size_t, c_loc, c_ptr
    !$ use omp_lib
    implicit none
    interface
        function c_sched_getaffinity(pid, len, mask) bind(C, name='sched_getaffinity')
            import :: c_int, c_size_t, c_ptr
            integer(c_int) :: c_sched_getaffinity
            integer(c_int), value :: pid
            integer(c_size_t), value :: len
            type(c_ptr), value :: mask
        end function
        function c_sysconf(name) bind(C, name='sysconf')
            import :: c_int, c_long
            integer(c_long) :: c_sysconf
            integer(c_int), value :: name
        end function
    end interface
    integer, parameter :: NWORDS = 16          ! 16 x 64 bit = Linux CPU_SETSIZE (1024)
    integer(c_long), target :: mask(NWORDS)
    integer :: rc, first, last, count, nthreads, ncpu_all, nrestr, cmin, cmax, fmin, fmax, lmin, lmax
    integer :: tid
    integer :: results(4, 4096)
    logical :: openmp_build

    openmp_build = .false.
    !$ openmp_build = .true.
    nthreads = 1
    !$ nthreads = omp_get_max_threads()
    if (nthreads > size(results, 2)) nthreads = size(results, 2)
    write (*, '(A,I0)') '[omp_bind_probe] max_threads=', nthreads

    ! 参照 = 在线 CPU 数 (sysconf _SC_NPROCESSORS_ONLN, Linux = 84)。不能用"并行区之前主线程的
    ! 集合": 设了 OMP_PROC_BIND 时运行时在初始化阶段就已把主线程绑到第一个 place。
    ncpu_all = int(c_sysconf(84_c_int))
    mask = 0_c_long
    rc = c_sched_getaffinity(0_c_int, int(bytes_size(mask), c_size_t), c_loc(mask))
    call scan(mask, first, last, count)
    write (*, '(A,I0,A,I0,A,I0,A,I0,A,I0)') '[omp_bind_probe] cpus_online=', ncpu_all, &
        '  main thread before parallel region: cpus_allowed=', count, ' first=', first, ' last=', last, ' rc=', rc

    results = 0
    ! (不用 block 构造: nvfortran 25.5 不支持 parallel 作用域内的 block)
    tid = 0
    !$omp parallel default(shared) private(mask, rc, first, last, count, tid)
    tid = 0
    !$ tid = omp_get_thread_num()
    if (tid < size(results, 2)) then
        mask = 0_c_long
        rc = c_sched_getaffinity(0_c_int, int(bytes_size(mask), c_size_t), c_loc(mask))
        call scan(mask, first, last, count)
        results(1, tid + 1) = rc
        results(2, tid + 1) = count
        results(3, tid + 1) = first
        results(4, tid + 1) = last
    end if
    !$omp end parallel

    nrestr = 0; cmin = huge(1); cmax = 0; fmin = huge(1); fmax = -1; lmin = huge(1); lmax = -1
    do count = 1, nthreads
        rc = results(1, count)
        if (rc /= 0) then
            write (*, '(A,I0,A,I0)') '[omp_bind_probe] thread ', count - 1, ': sched_getaffinity failed, rc=', rc
            cycle
        end if
        first = results(3, count); last = results(4, count)
        ! 被限制 = 该线程的允许集合小于在线 CPU 数 (进程若被 cpuset 限制, 以主线程那一行为准)
        if (results(2, count) < ncpu_all) nrestr = nrestr + 1
        cmin = min(cmin, results(2, count)); cmax = max(cmax, results(2, count))
        fmin = min(fmin, first); fmax = max(fmax, first)
        lmin = min(lmin, last);  lmax = max(lmax, last)
        if (count <= 4 .or. count == nthreads) then
            write (*, '(A,I0,A,I0,A,I0,A,I0)') '[omp_bind_probe] thread=', count - 1, &
                '  cpus_allowed=', results(2, count), '  first=', first, '  last=', last
        end if
    end do
    write (*, '(A,I0,A,I0,A,I0)') '[omp_bind_probe] threads=', nthreads, &
        '  restricted=', nrestr, '  cpus_allowed_per_thread=', cmin
    write (*, '(A,I0,A,I0,A,I0,A,I0)') '[omp_bind_probe] first_cpu_range=', fmin, '..', fmax, &
        '  last_cpu_range=', lmin, '..', lmax
    if (.not. openmp_build) write (*, '(A)') '[omp_bind_probe] note: built without OpenMP'
    write (*, '(A)') '[omp_bind_probe] done'

contains
    pure function bytes_size(arr) result(n)
        integer(c_long), intent(in) :: arr(:)
        integer :: n
        n = storage_size(arr) / 8 * size(arr)
    end function bytes_size

    !> CPU 集合里置位的个数、最小与最大编号 (x86-64 little-endian: 字内第 b 位 = cpu 64*w+b)
    pure subroutine scan(m, first, last, count)
        integer(c_long), intent(in) :: m(:)
        integer, intent(out) :: first, last, count
        integer :: w, b, cpu
        first = -1; last = -1; count = 0
        do w = 1, size(m)
            do b = 0, 63
                if (iand(m(w), shiftl(1_c_long, b)) /= 0_c_long) then
                    cpu = 64 * (w - 1) + b
                    count = count + 1
                    if (first < 0) first = cpu
                    last = cpu
                end if
            end do
        end do
    end subroutine scan
end program omp_bind_probe
