module swat_resbact_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_temparms_kernel, only: temparms
  use swat_theta_kernel, only: theta
  use parm, only: bacteria_data, hydrology_data, topology_data, water_state_data, weather_data
  implicit none
  private
  public :: resbact
contains

  subroutine resbact

    !> @brief This subroutine models bacteria in reservoirs
    !!
    !! @param[in] topology_data%inum1
    !!     reservoir number
    !! @param[in] topology_data%inum2
    !!     inflow hydrograph storage location number
    !! @param[in,out] bacteria_data%res_bactlp(:)
    !!     less persistent bacteria stored in reservoir (units: # cfu/100ml)
    !! @param[in,out] bacteria_data%res_bactp(:)
    !!     persistent bacteria stored in reservoir (units: # cfu/100ml)
    !! @param[in] water_state_data%reswtr
    !!     initial reservoir volume (units: m^3 H2O)
    !! @param[in] bacteria_data%thbact
    !!     temperature adjustment factor for bacteria die-off/growth
    !! @param[in] weather_data%tmpav(:)
    !!     average air temperature on current day (units: deg C)
    !! @param[in] hydrology_data%varoute(2,:)
    !!     water flowing into reservoir on day (units: m^3 H2O)
    !! @param[in] hydrology_data%varoute(18,:)
    !!     persistent bacteria (units: # cfu/100ml)
    !! @param[in] hydrology_data%varoute(19,:)
    !!     less persistent bacteria (units: # cfu/100ml)
    !! @param[in] bacteria_data%wdlpres
    !!     Die-off factor for less persistent bacteria in reservoirs (units: 1/day)
    !! @param[in] bacteria_data%wdpres
    !!     Die-off factor for persistent bacteria in reservoirs (units: 1/day)
    !! @par Local definitions
    !! - jres: reservoir number
    !! - netwtr: net amount of water in reservoir during time step (units: m^3 H2O)
    !! - totbactlp: mass less persistent bacteria (units: 10^4 cfu)
    !! - totbactp: mass persistent bacteria (units: 10^4 cfu)
    !! - weather_data%wtmp: temperature of water in reach (units: deg C)
    !! @par Called routines
    !! - Intrinsic: Exp, Max
    !! - SWAT: Theta
    !!

    implicit none

    ! Local variables
    integer(int64) :: jres
    real(real64) :: totbactp, totbactlp, netwtr

    jres = topology_data%inum1

    ! Calculate temperature in stream
    ! Stefan and Preudhomme. 1993.  Stream temperature estimation
    ! From air temperature.  Water Res. Bull. p. 27-45
    ! SWAT manual equation 2.3.13
    call temparms()
    if (weather_data%wtmp <= 0.) weather_data%wtmp = 0.1

    ! Daily mass balance
    ! Total bacteria mass in reservoir
    totbactp = 0.
    totbactlp = 0.
    totbactp = hydrology_data%varoute(18, topology_data%inum2) * hydrology_data%varoute(2, topology_data%inum2) &
      + bacteria_data%res_bactp(jres) * water_state_data%reswtr
    totbactlp = hydrology_data%varoute(19, topology_data%inum2) * hydrology_data%varoute(2, topology_data%inum2) &
      + bacteria_data%res_bactlp(jres) * water_state_data%reswtr

    ! Compute bacteria die-off
    totbactp = totbactp * exp(-theta(bacteria_data%wdpres, bacteria_data%thbact, weather_data%wtmp))
    totbactp = max(0., totbactp)
    totbactlp = totbactlp * exp(-theta(bacteria_data%wdlpres, bacteria_data%thbact, weather_data%wtmp))
    totbactlp = max(0., totbactlp)

    ! New concentration
    netwtr = 0.
    netwtr = hydrology_data%varoute(2, topology_data%inum2) + water_state_data%reswtr
    if (netwtr >= 1.) then
      bacteria_data%res_bactp(jres) = totbactp / netwtr
      bacteria_data%res_bactlp(jres) = totbactlp / netwtr
    else
      bacteria_data%res_bactp(jres) = 0.
      bacteria_data%res_bactlp(jres) = 0.
    end if

    return
  end subroutine resbact
end module swat_resbact_kernel
