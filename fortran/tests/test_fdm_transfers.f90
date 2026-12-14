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
    print *, 'FDM transfer checks passed'
contains
    subroutine check(delta, vel)
        real, intent(in) :: delta, vel
        values = 77.
        call OutputFDMTransfers(ev, test_dm, y, 2._dl, 0.25_dl, 0.5_dl)
        if (any(values(:15) /= 77.)) error stop 'legacy slot changed'
        if (values(16) /= delta .or. values(17) /= vel) error stop 'FDM transfer mismatch'
    end subroutine check
end program test_fdm_transfers
