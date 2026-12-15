module swat_rtbact_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_temparms_kernel, only: temparms
  use swat_theta_kernel, only: theta
  use parm, only: bacteria_data, control_data, hydrology_data, topology_data, weather_data
  implicit none
  private
  public :: rtbact
contains

  subroutine rtbact

    !> @brief This subroutine routes bacteria through the stream network
    !!
    !! @param[in] hydrology_data%hrchwtr(:)
    !!     water stored in reach at beginning of hour (units: m^3 H2O)
    !! @param[in] hydrology_data%hhvaroute(2,:,:)
    !!     water flowing into reach on day (units: m^3 H2O)
    !! @param[in] hydrology_data%hhvaroute(18,:,:)
    !!     persistent bacteria (units: # cfu/100ml)
    !! @param[in] hydrology_data%hhvaroute(19,:,:)
    !!     less persistent bacteria (units: # cfu/100ml)
    !! @param[in] control_data%ievent
    !!     rainfall/runoff code 0 daily rainfall/curve number technique 1 sub-daily
    !!     rainfall/Green&Ampt/hourly routing 3 sub-daily rainfall/Green&Ampt/hourly routing
    !! @param[in] topology_data%inum1
    !!     reach number
    !! @param[in] topology_data%inum2
    !!     inflow hydrograph storage location number
    !! @param[in,out] bacteria_data%rch_bactlp(:)
    !!     less persistent bacteria stored in reach (units: # cfu/100ml)
    !! @param[in,out] bacteria_data%rch_bactp(:)
    !!     persistent bacteria stored in reach (units: # cfu/100ml)
    !! @param[in] hydrology_data%rchwtr
    !!     water stored in reach at beginning of day (units: m^3 H2O)
    !! @param[in] hydrology_data%rnum1
    !!     fraction of overland flow
    !! @param[in] bacteria_data%thbact
    !!     temperature adjustment factor for bacteria die-off/growth
    !! @param[in] weather_data%tmpav(:)
    !!     average air temperature on current day (units: deg C)
    !! @param[in] hydrology_data%varoute(2,:)
    !!     water flowing into reach on day (units: m^3 H2O)
    !! @param[in] hydrology_data%varoute(18,:)
    !!     persistent bacteria (units: # cfu/100ml)
    !! @param[in] hydrology_data%varoute(19,:)
    !!     less persistent bacteria (units: # cfu/100ml)
    !! @param[in] bacteria_data%wdlprch
    !!     Die-off factor for less persistent bacteria in streams (units: 1/day)
    !! @param[in] bacteria_data%wdprch
    !!     Die-off factor for persistent bacteria in streams (units: 1/day)
    !! @param[out] bacteria_data%hbactlp(:)
    !!     less persistent bacteria in reach/outflow during hour (units: # cfu/100mL)
    !! @param[out] bacteria_data%hbactp(:)
    !!     persistent bacteria in reach/outflow during hour (units: # cfu/100mL)
    !! @par Local definitions
    !! - ii: counter
    !! - initlp: bacteria concentration in reach at beginning of hour (less persistent) (units: #
    !! - initlp: cfu/100mL)
    !! - initp: bacteria concentration in reach at beginning of hour (persistent) (units: #
    !! - initp: cfu/100mL)
    !! - jrch: reach number
    !! - netwtr: net amount of water in reach during time step (units: m^3 H2O)
    !! - tday: routing time for the reach (units: day)
    !! - totbactlp: mass less persistent bacteria (units: 10^4 cfu)
    !! - totbactp: mass persistent bacteria (units: 10^4 cfu)
    !! - weather_data%wtmp: temperature of water in reach (units: deg C)
    !! @par Called routines
    !! - Intrinsic: Exp, Max
    !! - SWAT: Theta
    !!

    implicit none

    ! Local variables
    integer(int64) :: ii, jrch
    real(real64) :: totbactp, totbactlp, netwtr, initlp, initp
    real(real64) :: tday

    jrch = topology_data%inum1

    ! Calculate temperature in stream
    ! Stefan and Preudhomme. 1993.  Stream temperature estimation
    ! From air temperature.  Water Res. Bull. p. 27-45
    ! SWAT manual equation 2.3.13
    call temparms()
    if (weather_data%wtmp <= 0.) weather_data%wtmp = 0.1

    ! Skipping hourly bacteria route for now  04/16/07 nubs
    if (control_data%ievent > 0) then  ! Hourly mass balance
      initlp = 0.
      initp = 0.
      initlp = bacteria_data%rch_bactlp(jrch)
      initp = bacteria_data%rch_bactp(jrch)
      do ii = 1, control_data%nstep
        ! Total bacteria mass in reach
        totbactp = 0.
        totbactlp = 0.
        totbactp = hydrology_data%hhvaroute(18, topology_data%inum2, ii) * hydrology_data%hhvaroute(2, topology_data%inum2, ii) * &
          (1. - hydrology_data%rnum1) + initp * hydrology_data%hrchwtr(ii)
        totbactlp = hydrology_data%hhvaroute(19, topology_data%inum2, ii) * hydrology_data%hhvaroute(2, topology_data%inum2, ii) * &
          (1. - hydrology_data%rnum1) + initlp * hydrology_data%hrchwtr(ii)

        ! Compute bacteria die-off
        totbactp = totbactp * exp(-theta(bacteria_data%wdprch / 24., bacteria_data%thbact, weather_data%wtmp))
        totbactp = max(0., totbactp)
        totbactlp = totbactlp * exp(-theta(bacteria_data%wdlprch / 24., bacteria_data%thbact, weather_data%wtmp))
        totbactlp = max(0., totbactlp)

        ! New concentration
        netwtr = 0.
        netwtr = hydrology_data%hhvaroute(2, topology_data%inum2, ii) * (1. - hydrology_data%rnum1) + hydrology_data%hrchwtr(ii)
        if (netwtr >= 1.) then
          bacteria_data%hbactp(ii) = totbactp / netwtr
          bacteria_data%hbactlp(ii) = totbactlp / netwtr
        end if
        initlp = 0.
        initp = 0.
        initp = bacteria_data%hbactp(ii)
        initlp = bacteria_data%hbactlp(ii)
      end do
      if (totbactp < 1.e-6) totbactp = 0.0
      if (totbactlp < 1.e-6) totbactlp = 0.0
      if (netwtr >= 1.) then
        bacteria_data%rch_bactp(jrch) = bacteria_data%hbactp(control_data%nstep)
        bacteria_data%rch_bactlp(jrch) = bacteria_data%hbactlp(control_data%nstep)
      else
        bacteria_data%rch_bactp(jrch) = 0.
        bacteria_data%rch_bactlp(jrch) = 0.
      end if

    else

      ! Daily mass balance
      ! Total bacteria mass in reach

      totbactp = 0.
      totbactlp = 0.
      totbactp = hydrology_data%varoute(18, topology_data%inum2) * hydrology_data%varoute(2, topology_data%inum2) * (1. - hydrology_data%rnum1) &
        + bacteria_data%rch_bactp(jrch) * hydrology_data%rchwtr
      totbactlp = hydrology_data%varoute(19, topology_data%inum2) * hydrology_data%varoute(2, topology_data%inum2) * &
        (1. - hydrology_data%rnum1) + bacteria_data%rch_bactlp(jrch) * hydrology_data%rchwtr

      ! Compute bacteria die-off
      ! Calculate flow duration
      tday = hydrology_data%rttime / 24.0
      if (tday > 1.0) tday = 1.0
      totbactp = totbactp * exp(-theta(bacteria_data%wdprch, bacteria_data%thbact, weather_data%wtmp)*tday)
      totbactp = max(0., totbactp)
      totbactlp = totbactlp * exp(-theta(bacteria_data%wdlprch, bacteria_data%thbact, weather_data%wtmp)*tday)
      totbactlp = max(0., totbactlp)

      ! New concentration
      netwtr = 0.
      netwtr = hydrology_data%varoute(2, topology_data%inum2) * (1. - hydrology_data%rnum1) + hydrology_data%rchwtr

      ! !! change made by CS while running region 4; date 2 jan 2006
      if (totbactp < 1.e-6) totbactp = 0.0
      if (totbactlp < 1.e-6) totbactlp = 0.0
      if (netwtr >= 1.) then
        bacteria_data%rch_bactp(jrch) = totbactp / netwtr
        bacteria_data%rch_bactlp(jrch) = totbactlp / netwtr
      else
        bacteria_data%rch_bactp(jrch) = 0.
        bacteria_data%rch_bactlp(jrch) = 0.
      end if
    end if

    return
  end subroutine rtbact
end module swat_rtbact_kernel
