program test_fdm_transfers
    use GaugeInterface
    use FuzzyDM, only: TFuzzyDM
    use DMDR_ETHOS, only: TDMDR_ETHOS
    implicit none
    type(EvolutionVars) :: ev
    class(TDarkMatterModel), allocatable :: test_dm
    real, target :: values(Transfer_max)
    real(dl) :: y(7)

    if (Transfer_fdm /= 16 .or. Transfer_Newt_vel_fdm /= 17) error stop 'transfer indices'
    ev%OutputTransfer => values
    ev%is_standard_cdm = .false.
    ev%vc_ix = 5
    ev%dm_ix = 6
    y = 999._dl
    y(5) = -0.75_dl
    y(6) = -3._dl
    call check(0., 0.)
    allocate(TDMDR_ETHOS :: test_dm)
    call check(0., 0.)
    deallocate(test_dm)
    allocate(TFuzzyDM :: test_dm)
    call check(-3., 2.)
    y(5) = 0._dl
    call check(-3., -1.)
    y(5) = -0.25_dl
    call check(-3., 0.)
    ev%is_standard_cdm = .true.
    call check(0., 0.)
    ev%is_standard_cdm = .false.
    ev%vc_ix = 0
    call check(0., 0.)
    call check_initial_and_sources()
    print *, 'FDM transfer checks passed'
contains
    subroutine check_initial_and_sources()
        type(CAMBdata) :: bg
        type(TFuzzyDM) :: ax
        real(dl) :: seed(7), dy(7), drho, dq, f
        integer :: j
        bg%CP%H0 = 100._dl
        bg%CP%omch2 = 0.125_dl
        bg%grhocrit = 8._dl
        bg%grhog = 1.e-4_dl
        bg%grhornomass = 0._dl
        ax%m_axion = 1.e-22_dl
        call ax%Init(bg)
        if (.not. ax%is_standard_cdm) error stop 'zero fraction'
        do j = 1,4
            f = merge(0.25_dl, 1._dl, j <= 2)
            ax%f_axion = merge(f, 0._dl, mod(j,2) == 1)
            ax%omega_axion_h2 = merge(0._dl, f*bg%CP%omch2, mod(j,2) == 1)
            call ax%Init(bg)
            if (ax%is_standard_cdm .or. ax%a_osc <= 0) error stop 'inactive axion'
            seed = 99._dl
            seed(ix_clxc) = 0.125_dl
            call ax%PerturbationInitial(seed, ax%a_osc/2, 1._dl, 0.1_dl, 6, 7, 5)
            if (any(seed(5:7) /= 0)) error stop 'frozen state'
            call ax%PerturbationInitial(seed, 2*ax%a_osc, 1._dl, 0.1_dl, 6, 7, 5)
            if (seed(6) /= 0.125_dl .or. seed(5) /= 0) error stop 'adiabatic normalization'
            seed(5) = -0.25_dl
            seed(6) = 0.625_dl
            dy = 0
            ! grhocrit * omch2 / (a*h^2) = 2, including the FDM fraction.
            call ax%PerturbedStressEnergy(drho, dq, 0.5_dl, 0._dl, 0._dl, 3._dl, 2._dl, &
                1._dl, 0.1_dl, seed, dy, 6, 7, 5)
            if (drho /= f .or. dq /= -0.5_dl*f) error stop 'inconsistent replacement weight'
        end do
    end subroutine check_initial_and_sources

    subroutine check(delta, vel)
        real, intent(in) :: delta, vel
        values = 77.
        call OutputFDMTransfers(ev, test_dm, y, 2._dl, 0.25_dl, 0.5_dl)
        if (any(values(:15) /= 77.)) error stop 'legacy slot changed'
        if (values(16) /= delta .or. values(17) /= vel) error stop 'FDM transfer mismatch'
    end subroutine check
end program test_fdm_transfers
