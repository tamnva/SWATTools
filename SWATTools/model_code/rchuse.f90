module swat_rchuse_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, hydrology_data, indices_data, sediment_data, topology_data
  implicit none
  private
  public :: rchuse
contains

  subroutine rchuse

    !> @brief This subroutine removes water from reach for consumptive water use
    !!
    !! @param[in] topology_data%inum1
    !!     reach number
    !! @param[in] indices_data%i_mo
    !!     month of simulation
    !! @param[in,out] hydrology_data%rtwtr
    !!     water leaving reach on day (units: m^3 H2O)
    !! @param[in,out] sediment_data%sedrch
    !!     sediment transported out of reach on day (units: metric tons)
    !! @param[in] hydrology_data%wurch(:,:)
    !!     average daily water removal from the reach for the month (units: 10^4 m^3/day)
    !! @par Local definitions
    !! - jrch: HRU number
    !! - wtrin: water outflow from reach prior to subtracting irrigation diversions (units: m^3 H2O)
    !!


    ! Local variables
    integer(int64) :: jrch, ii
    real(real64) :: wtrin, step_use

    jrch = topology_data%inum1

    wtrin = hydrology_data%rtwtr

    hydrology_data%rtwtr = hydrology_data%rtwtr - hydrology_data%wurch(indices_data%i_mo, jrch) * 10000.
    if (hydrology_data%rtwtr < 0.) hydrology_data%rtwtr = 0.

    if (control_data%ievent > 0) then
      if (control_data%nstep > 0) step_use = hydrology_data%wurch(indices_data%i_mo, jrch) * 10000. &
        / dfloat(control_data%nstep)
      do ii = 1, control_data%nstep
        hydrology_data%hrtwtr(ii) = hydrology_data%hrtwtr(ii) - step_use
        if (hydrology_data%hrtwtr(ii) < 0.) hydrology_data%hrtwtr(ii) = 0.
      end do
    end if

    if (wtrin /= hydrology_data%rtwtr .and. wtrin > 0.01) then
      sediment_data%sedrch = sediment_data%sedrch * hydrology_data%rtwtr / wtrin

      sediment_data%rch_san = sediment_data%rch_san * hydrology_data%rtwtr / wtrin
      sediment_data%rch_sil = sediment_data%rch_sil * hydrology_data%rtwtr / wtrin
      sediment_data%rch_cla = sediment_data%rch_cla * hydrology_data%rtwtr / wtrin
      sediment_data%rch_sag = sediment_data%rch_sag * hydrology_data%rtwtr / wtrin
      sediment_data%rch_lag = sediment_data%rch_lag * hydrology_data%rtwtr / wtrin
      sediment_data%rch_gra = sediment_data%rch_gra * hydrology_data%rtwtr / wtrin

      if (sediment_data%sedrch  < 1.e-6) then
        sediment_data%sedrch = 0.
        sediment_data%rch_san = 0.
        sediment_data%rch_sil = 0.
        sediment_data%rch_cla = 0.
        sediment_data%rch_sag = 0.
        sediment_data%rch_lag = 0.
        sediment_data%rch_gra = 0.
      end if

      if (control_data%ievent > 0) then
        do ii = 1, control_data%nstep
          sediment_data%hsedyld(ii) = sediment_data%hsedyld(ii) * hydrology_data%rtwtr / wtrin
          if (hydrology_data%hrtwtr(ii) == 0.) sediment_data%hsedyld(ii) = 0.
        end do
      end if
    end if

    return
  end subroutine rchuse
end module swat_rchuse_kernel
