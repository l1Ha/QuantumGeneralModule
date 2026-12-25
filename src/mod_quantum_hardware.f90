!> \brief 量子计算机上的潘宁电离动力学 (参考 Zhuang et al., JPCL 2026, 17, 9513)
!> \details 将 Zikun Zhuang, Chengdong Yang, Yuchen Wang, Dong H. Zhang,
!>          Bin Zhao 的光解离量子算法四步工作流移植到潘宁电离:
!>          1) 二进制网格态初始化 (N=2^nq 点, 坐标寄存器 nq qubits);
!>          2) 二阶分裂算符传播 (DVR 势相位 + QFT 动能相位);
!>          3) 非幺正复光学势 e^{-Gamma(R) dt/2} 经**膨胀(dilation)** ancilla:
!>             U_dil |0>_a |psi> = |0>_a (M|psi>) + |1>_a (sqrt(I-M^2)|psi>),
!>             测 |0>_a 投影到 M|psi>, 概率 p0 = ||M psi||^2
!>             (论文 eq. (6)-(8); 本库的 Gamma(R) 就是物理吸收,
!>              与光解离把 CAP 当人为边界不同 —— 后选择失败率即电离率);
!>          4) 读出: 存活概率 p_surv = prod p0, P_ion = 1 - p_surv;
!>             可选 Hadamard test 自相关 C(t) = <psi0|psi(t)> (论文 eq. 10).
!>          态矢模拟器精确复现该电路 (无采样噪声), 用于可行性验收:
!>          与库内经典复势传播/轨迹电离概率对表 (`mod_penning_...`)。
!>          资源: nq + 1 (膨胀) (+1 若取 C(t)) qubits, 深度 ~ 2 * n_steps * (QFT + 相位 + 旋转)。
!>
!>          GPU 路径 (nvfortran + OpenACC + cuFFT 构建): 整个时间循环放在一个设备驻留
!>          数据区域里, 每步 3 个融合内核 (势相位+上步重归一 / 动量相位 / 势相位+衰减
!>          +归约) 加 2 次 cuFFT, 全程只有首尾各一次传输。网格点数低于 QHW_GPU_MIN_N
!>          时自动走主机 (每步约 5 次内核启动, 小网格上主机更快)。相因子按步预计算,
!>          主机路径的三个逐点循环带 OpenMP 指令 (GPU 构建里为注释), FFT 用预计算
!>          旋转因子表,
!>          两条路径共用; 重归一化并入下一步的首个内核 (省一次遍历)。
!>          **不要**把每个小循环或 FFT 的每个蝶形阶段各自写成 OpenACC 区域:
!>          没有外层数据区域时每个区域都自带一次往返传输, 128 点网格上比主机慢 4 个量级。
!> \author LiHao
module mod_quantum_hardware
    use mod_constants, only: dp, PI, AU2EV
    use mod_gpu_fft, only: gpu_fft_available, gpu_fft_ready, gpu_fft1d_cufft, GPUFFT_OK, GPUFFT_ERR_EXEC
    use mod_penning_associative_ionization, only: penning_system_t, &
        eval_penning_potentials
    implicit none
    private

    public :: qhw_penning_result_t
    public :: qhw_penning_on_circuit
    public :: qhw_complex_potential_circuit
    public :: QHW_GPU_MIN_N

    !> \brief 设备驻留传播的最小网格点数: 每步约 5 次内核启动, 点数低于此值时主机更快
    !>        (A100 实测交叉点, 见 benchmarks/GPU_RESULTS.md)
    integer, parameter :: QHW_GPU_MIN_N = 4096

    !> \brief 量子电路模拟结果 (潘宁电离)
    type, public :: qhw_penning_result_t
        real(dp) :: p_ion          !< 电离概率 = 1 - 存活概率
        real(dp) :: p_surv         !< 存活概率 (全步后选择连乘)
        real(dp) :: p_step_min     !< 单步最小后选择概率 (诊断)
        integer  :: n_grid         !< 网格点数 N = 2^nq
        integer  :: n_qubits       !< 坐标寄存器 qubit 数 nq
        integer  :: n_ancilla      !< ancilla 数 (膨胀 1; 含 Hadamard 测试 2)
        integer  :: n_steps        !< 传播步数
        real(dp) :: dt_au          !< 时间步 (a.u.)
        real(dp) :: e_coll_ev      !< 碰撞能 (eV)
    end type qhw_penning_result_t

contains

    !> \brief 在态矢模拟器上执行论文四步工作流 (潘宁电离)
    !> \param[in] sys 潘宁体系 (势能与宽度参数)
    !> \param[in] e_coll_ev 碰撞能 (eV)
    !> \param[in] nq 坐标寄存器 qubit 数 (N = 2^nq 点; 建议 5-8)
    !> \param[in] n_steps 总时间步数 (dt = t_total / n_steps)
    !> \param[in] t_total_eff 有效传播时长 (a.u.; 应覆盖穿越吸收区)
    !> \param[in] r_min, r_max 网格区间 (Angstrom)
    !> \param[in] r0_ang, sig_ang 入射波包中心与宽度 (Angstrom)
    !> \param[in] use_hadamard 是否同时模拟 Hadamard test 自相关 (资源 +1 ancilla)
    subroutine qhw_penning_on_circuit(sys, e_coll_ev, nq, n_steps, t_total_eff, &
                                      r_min, r_max, r0_ang, sig_ang, use_hadamard, &
                                      res, stat)
        type(penning_system_t), intent(in) :: sys
        real(dp), intent(in) :: e_coll_ev, t_total_eff, r_min, r_max, r0_ang, sig_ang
        integer, intent(in) :: nq, n_steps
        logical, intent(in), optional :: use_hadamard
        type(qhw_penning_result_t), intent(out) :: res
        integer, intent(out) :: stat

        complex(dp), allocatable :: psi0(:)
        real(dp), allocatable :: r_g(:), v_star_ev(:), v_plus_ev(:), gam_ev(:)
        real(dp), allocatable :: v_au(:), gam_au(:)
        complex(dp) :: cend
        real(dp) :: dr, k0, rg
        integer :: n, i, nq_eff
        logical :: had

        stat = 0
        had = .false.
        if (present(use_hadamard)) had = use_hadamard
        nq_eff = nq
        n = 2**nq_eff
        res%n_grid = n
        res%n_qubits = nq_eff
        res%n_ancilla = 1 + merge(1, 0, had)
        res%n_steps = n_steps
        res%e_coll_ev = e_coll_ev
        res%dt_au = t_total_eff / real(max(n_steps, 1), dp)
        res%p_ion = 0.0_dp
        res%p_surv = 0.0_dp
        res%p_step_min = 0.0_dp

        allocate (psi0(n))
        allocate (r_g(n), v_star_ev(n), v_plus_ev(n), gam_ev(n))
        allocate (v_au(n), gam_au(n))

        dr = (r_max - r_min) / real(n - 1, dp)
        do i = 1, n
            rg = r_min + real(i - 1, dp) * dr
            call eval_penning_potentials(sys, rg, v_star_ev(i), v_plus_ev(i), gam_ev(i))
            v_au(i) = v_star_ev(i) / AU2EV
            gam_au(i) = gam_ev(i) / AU2EV
        end do
        k0 = sqrt(2.0_dp * sys%mu_au * e_coll_ev / AU2EV)   ! 1/bohr, 向 R 减小方向

        ! ---- 1) 态初始化: 二进制网格编码的高斯波包 ----
        psi0 = cmplx(0.0_dp, 0.0_dp, kind=dp)
        do i = 1, n
            rg = r_min + real(i - 1, dp) * dr
            psi0(i) = exp(-((rg - r0_ang) / sig_ang)**2) &
                      * cmplx(cos(k0 * rg / 0.5291772109_dp), -sin(k0 * rg / 0.5291772109_dp), kind=dp)
        end do
        psi0 = psi0 / sqrt(real(sum(abs(psi0)**2), dp))

        ! ---- 2) 分裂算符传播 + 3) 膨胀后选择 + 4) 读出 (通用复势电路) ----
        call qhw_complex_potential_circuit(v_au, gam_au, psi0, dr * 0.5291772109_dp, n_steps, &
                                           t_total_eff, p_surv=res%p_surv, stat=stat, &
                                           mu_a0=sys%mu_au, c_end=cend, p_step_min=res%p_step_min)
        res%p_ion = 1.0_dp - res%p_surv
        ! Hadamard test 端点 (可选): C(t_end) = <psi0|psi> (态矢模拟给出期望值)
        if (had) write (*, '(A, 2F10.6)') "  [qhw] C(Te) = ", real(cend, dp), aimag(cend)

        deallocate (psi0, r_g, v_star_ev, v_plus_ev, gam_ev, v_au, gam_au)
    end subroutine qhw_penning_on_circuit

    !> \brief 通用复势量子电路 (泛化核): 任意 V(R) - i*Gamma(R)/2 的
    !>        分裂算符 + 膨胀后选择传播, 输出 C(t) 自相关序列与存活概率。
    !>        潘宁电离 (qhw_penning_on_circuit) 与光解离 (sigma(E)) 均为其特例。
    !> \param[in] v_au(n) 实势能 (a.u.), gam_au(n) 衰减宽度 Gamma (a.u.)
    !> \param[in] psi0(n) 初态 (已归一)
    !> \param[in] dr_a0 网格间距 (Bohr, 仅动能谱用)
    !> \param[in] n_steps, t_total_eff 步数与总时长 (dt = t_total_eff / n_steps)
    !> \param[out] c_series(n_steps) C(s*dt) = <psi0|psi_damped(s)>: **未重归一**的
    !>             衰减波包自相关 (Hadamard test 读出的期望值; 谱公式
    !>             Re integral e^{iEt} C(t) dt 需要的正是它, 重归一会抹掉衰减);
    !>             未请求时不分配
    !> \param[out] absorbed_r(n) 各格点累计被吸收概率 (1-amp^2)|psi|^2 逐步求和
    !> \param[out] p_surv 存活概率 = prod_s ||M psi_s||^2
    !> \param[in] mu_a0 约化质量 (a.u.), 缺省 1
    !> \param[out] c_end 归一化末态自相关 <psi0|psi_renorm(T)>
    !> \param[out] p_step_min 单步后选择概率的最小值 (诊断)
    !> \param[in] use_gpu 覆盖自动选择: .true. 请求设备驻留 (后端不可用则回退主机),
    !>             .false. 强制主机; 缺省时网格点数 >= QHW_GPU_MIN_N 且后端可用才上设备
    subroutine qhw_complex_potential_circuit(v_au, gam_au, psi0, dr_a0, n_steps, t_total_eff, &
                                             c_series, absorbed_r, p_surv, stat, mu_a0, &
                                             c_end, p_step_min, use_gpu)
        real(dp), intent(in) :: v_au(:), gam_au(:), dr_a0
        complex(dp), intent(in) :: psi0(:)
        integer, intent(in) :: n_steps
        real(dp), intent(in) :: t_total_eff
        real(dp), intent(in), optional :: mu_a0
        complex(dp), allocatable, intent(out), optional :: c_series(:)
        real(dp), intent(out), optional :: absorbed_r(:)
        real(dp), intent(out), optional :: p_surv
        integer, intent(out) :: stat
        complex(dp), intent(out), optional :: c_end
        real(dp), intent(out), optional :: p_step_min
        logical, intent(in), optional :: use_gpu

        complex(dp), allocatable :: psi(:), spec(:), phv(:), phk(:)
        real(dp), allocatable :: amp(:), abs_loc(:)
        real(dp) :: dt, nrm2, surv, mu_eff, rnorm, gk, c_re, c_im, pmin, p_step, inv_n
        integer :: n, i, s, st
        logical :: on_gpu, failed

        stat = 0
        n = size(psi0)
        surv = 1.0_dp
        pmin = 1.0_dp
        mu_eff = 1.0_dp
        if (present(mu_a0)) mu_eff = mu_a0
        dt = t_total_eff / real(max(n_steps, 1), dp)
        inv_n = 1.0_dp / real(n, dp)     ! 逆变换 (两条路径均不带 1/N) 的归一化因子

        ! ---- 预计算 (与步数无关的) 相因子与衰减振幅 ----
        ! 动能谱 (FBR): k_j = 2 pi (j-1-N/2) / (N dR); M = exp(-Gamma dt/2) -> 振幅 sqrt(exp(-Gamma dt))
        allocate (psi(n), spec(n), phv(n), phk(n), amp(n), abs_loc(n))
        abs_loc = 0.0_dp
        do i = 1, n
            if (i <= n / 2) then
                gk = 2.0_dp * PI * real(i - 1, dp) / (real(n, dp) * dr_a0)
            else
                gk = 2.0_dp * PI * real(i - 1 - n, dp) / (real(n, dp) * dr_a0)
            end if
            gk = gk**2 / (2.0_dp * mu_eff)
            phv(i) = cmplx(cos(0.5_dp * v_au(i) * dt), -sin(0.5_dp * v_au(i) * dt), kind=dp)
            phk(i) = cmplx(cos(gk * dt), -sin(gk * dt), kind=dp)
            amp(i) = sqrt(exp(-gam_au(i) * dt))
        end do
        psi = psi0
        if (present(c_series)) then
            if (allocated(c_series)) deallocate (c_series)
            allocate (c_series(max(n_steps, 1)))
            c_series = cmplx(0.0_dp, 0.0_dp, kind=dp)
        end if

        ! ---- 设备 / 主机选择 ----
        ! gpu_fft_available 是编译期常量, 非 GPU 构建本段被折叠
        on_gpu = .false.
        if (gpu_fft_available) then
            on_gpu = (n >= QHW_GPU_MIN_N)
            if (on_gpu) on_gpu = gpu_fft_ready()
        end if
        if (present(use_gpu)) then
            if (use_gpu) then
                on_gpu = gpu_fft_available .and. gpu_fft_ready()
            else
                on_gpu = .false.
            end if
        end if
        if (on_gpu) then
            ! cuFFT 正变换带 1/N: 在动量相位里乘回, 使两条路径的算式逐项相同
            phk = phk / inv_n
        end if

        ! ---- 传播: 每步 e^{-iV dt/2} e^{-iT dt} e^{-iV dt/2} 再乘膨胀振幅 M ----
        ! 上一步的重归一化因子 rnorm 并入本步首个内核
        rnorm = 1.0_dp
        failed = .false.
        !$acc data copyin(psi0, phv, phk, amp) copy(psi, spec, abs_loc) if(on_gpu)
        do s = 1, max(n_steps, 1)
            !$omp parallel do if(.not. on_gpu)
            !$acc parallel loop if(on_gpu)
            do i = 1, n
                spec(i) = psi(i) * phv(i) * rnorm
            end do
            !$acc end parallel loop
            if (on_gpu) then
                st = GPUFFT_ERR_EXEC                       ! intent(out): 预置失败码, 成功时被改写
                call gpu_fft1d_cufft(spec, n, +1, st)      ! e^{-i}, 带 1/N
                if (st /= GPUFFT_OK) then
                    failed = .true.
                    exit
                end if
            else
                call fft_complex(spec)                    ! e^{-i}, 不归一化
            end if
            !$omp parallel do if(.not. on_gpu)
            !$acc parallel loop if(on_gpu)
            do i = 1, n
                spec(i) = spec(i) * phk(i)
            end do
            !$acc end parallel loop
            if (on_gpu) then
                st = GPUFFT_ERR_EXEC                       ! intent(out): 预置失败码, 成功时被改写
                call gpu_fft1d_cufft(spec, n, -1, st)      ! e^{+i}, 不归一化
                if (st /= GPUFFT_OK) then
                    failed = .true.
                    exit
                end if
            else
                call fft_complex(spec, inverse=.true.)     ! e^{+i}, 不归一化
            end if
            ! 势相位 (含 1/N) + 吸收坐标分布 (PIES) + 膨胀振幅 + 归约 (范数与自相关)
            nrm2 = 0.0_dp
            c_re = 0.0_dp
            c_im = 0.0_dp
            !$omp parallel do reduction(+:nrm2, c_re, c_im) if(.not. on_gpu)
            !$acc parallel loop reduction(+:nrm2, c_re, c_im) if(on_gpu)
            do i = 1, n
                psi(i) = spec(i) * phv(i) * inv_n
                abs_loc(i) = abs_loc(i) + (1.0_dp - amp(i)**2) * abs(psi(i))**2
                psi(i) = psi(i) * amp(i)
                nrm2 = nrm2 + abs(psi(i))**2
                c_re = c_re + real(conjg(psi0(i)) * psi(i), dp)
                c_im = c_im + aimag(conjg(psi0(i)) * psi(i))
            end do
            !$acc end parallel loop
            if (nrm2 > 1.0e-300_dp) then
                p_step = nrm2
                rnorm = 1.0_dp / sqrt(nrm2)
            else
                p_step = 1.0e-300_dp
                rnorm = 0.0_dp
            end if
            surv = surv * p_step
            pmin = min(pmin, p_step)
            if (present(c_series)) c_series(s) = cmplx(c_re, c_im, kind=dp)
        end do
        !$acc end data

        if (failed) then
            stat = st
            return
        end if
        if (present(c_end)) c_end = cmplx(c_re, c_im, kind=dp) * rnorm
        if (present(p_step_min)) p_step_min = pmin
        if (present(p_surv)) p_surv = surv
        if (present(absorbed_r)) absorbed_r(1:n) = abs_loc(1:n)
        deallocate (psi, spec, phv, phk, amp, abs_loc)
    end subroutine qhw_complex_potential_circuit

    !> \brief 复数基 2 FFT (迭代 Cooley-Tukey: 比特反序 + 蝶形, 长度 2^n;
    !>        不归一化; 缺省 e^{-i}, inverse=.true. 为 e^{+i}) —— 仅主机路径使用
    !> \details 旋转因子在进入蝶形前一次算好 (n/2 个): 最初版本把 cos/sin 写在
    !>          最内层循环里, N=65536 时每次变换 50 万次三角函数调用, 耗时高出一个量级。
    subroutine fft_complex(v, inverse)
        complex(dp), intent(inout) :: v(:)
        logical, intent(in), optional :: inverse
        complex(dp), allocatable :: wtab(:)
        complex(dp) :: t, w
        real(dp) :: sgn, ang
        integer :: n, i, j, len, half, k, m, step

        n = size(v)
        if (n <= 1) return
        sgn = -1.0_dp
        if (present(inverse)) then
            if (inverse) sgn = 1.0_dp
        end if
        ! 比特反序
        j = 0
        do i = 2, n
            m = n / 2
            do while (j >= m .and. m >= 1)
                j = j - m
                m = m / 2
            end do
            j = j + m
            if (i < j + 1) then
                t = v(i)
                v(i) = v(j + 1)
                v(j + 1) = t
            end if
        end do
        ! 旋转因子表 wtab(j+1) = exp(sgn * 2 pi i * j / n), j = 0 .. n/2-1
        allocate (wtab(n / 2))
        do k = 0, n / 2 - 1
            ang = sgn * 2.0_dp * PI * real(k, dp) / real(n, dp)
            wtab(k + 1) = cmplx(cos(ang), sin(ang), kind=dp)
        end do
        ! 蝶形: len = 2, 4, ..., n; 第 len 级的第 k 个因子是 wtab(k * n/len + 1)
        len = 2
        do while (len <= n)
            half = len / 2
            step = n / len
            do k = 0, half - 1
                w = wtab(k * step + 1)
                do i = k + 1, n, len
                    t = w * v(i + half)
                    v(i + half) = v(i) - t
                    v(i) = v(i) + t
                end do
            end do
            len = len * 2
        end do
    end subroutine fft_complex

end module mod_quantum_hardware
