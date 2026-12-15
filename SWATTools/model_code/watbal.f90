module swat_watbal_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, hydrology_data, indices_data, septic_data, water_flux_data, &
    & water_state_data, weather_data
  implicit none
  private
  public :: watbal
contains

  subroutine watbal

    !> @brief This subroutine computes the daily water balance for each HRU
    !!
    !! @details
    !! Changes in storage should equal water losses from the system
    !! Write statements can be uncommented for model debugging
    !! This subroutine will give errors for HRUs receiving irrigation water
    !! From reaches or reservoirs
    !! @param[in] weather_data%aird(:)
    !!     amount of water applied to HRU on current day (units: mm H2O)
    !! @param[in] water_state_data%bsprev
    !!     surface runoff lagged from prior day (units: mm H2O)
    !! @param[in] water_state_data%bss(1,:)
    !!     amount of lateral flow lagged (units: mm H2O)
    !! @param[in] water_state_data%bssprev
    !!     lateral flow lagged from prior day of simulation (units: mm H2O)
    !! @param[in] indices_data%curyr
    !!     current year of simulation
    !! @param[in] water_state_data%deepst(:)
    !!     depth of water in deep aquifer (units: mm H2O)
    !! @param[in] water_state_data%deepstp
    !!     depth of water in deep aquifer in HRU (units: mm H2O)
    !! @param[in] water_flux_data%ep_day
    !!     actual amount of transpiration that occurs on day in HRU (units: mm H2O)
    !! @param[in] water_flux_data%es_day
    !!     actual amount of evaporation (from soil) that occurs on day in HRU (units: mm H2O)
    !! @param[in] water_flux_data%etday
    !!     actual amount of evapotranspiration that occurs on day in HRU (units: mm H2O)
    !! @param[in] water_flux_data%gw_q(:)
    !!     groundwater contribution to streamflow from HRU on current day (units: mm H2O)
    !! @param[in] water_flux_data%gwseep
    !!     amount of water recharging deep aquifer on current day (units: mm H2O)
    !! @param[in] control_data%iida
    !!     current day of simulation (units: julian date)
    !! @param[in] water_flux_data%inflpcp
    !!     amount of precipitation that infiltrates into soil (enters soil) (units: mm H2O)
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] water_flux_data%latq(:)
    !!     amount of water in lateral flow in HRU for the day (units: mm H2O)
    !! @param[in] weather_data%precipday
    !!     precipitation for the day in HRU (units: mm H2O)
    !! @param[in] water_flux_data%qday
    !!     surface runoff loading to main channel for day in HRU (includes effects of transmission
    !!     losses) (units: mm H2O)
    !! @param[in] water_flux_data%qtile
    !!     drainage tile flow for day in HRU (units: mm H2O)
    !! @param[in] water_flux_data%rchrg(:)
    !!     amount of water recharging both aquifers on current day in HRU (units: mm H2O)
    !! @param[in] water_flux_data%revapday
    !!     amount of water moving from the shallow aquifer into the soil profile or being taken up
    !!     by plant roots in the shallow aquifer (units: mm H2O)
    !! @param[in] septic_data%sepbtm(:)
    !!     seepage leaving the bottom of the soil profile on day in HRU (units: mm H2O)
    !! @param[in] water_state_data%shallst(:)
    !!     depth of water in shallow aquifer (units: mm H2O)
    !! @param[in] water_state_data%shallstp
    !!     depth of water in shallow aquifer in HRU on previous day (units: mm H2O)
    !! @param[in] water_state_data%sno_hru(:)
    !!     amount of water stored as snow (units: mm H2O)
    !! @param[in] water_flux_data%snoev
    !!     amount of water in snow lost through sublimation on current day in HRU (units: mm H2O)
    !! @param[in] water_flux_data%snofall
    !!     amount of precipitation falling as freezing rain/snow on day in HRU (units: mm H2O)
    !! @param[in] water_flux_data%snomlt
    !!     amount of water in snow melt for the day in HRU (units: mm H2O)
    !! @param[in] water_state_data%snoprev
    !!     amount of water stored as snow on previous day (units: mm H2O)
    !! @param[in] water_state_data%sol_sw(:)
    !!     amount of water stored in soil profile on any given day (units: mm H2O)
    !! @param[in] water_flux_data%subp(:)
    !!     precipitation for the day in HRU (units: mm H2O)
    !! @param[in] water_state_data%surf_bs(1,:)
    !!     amount of surface runoff lagged over one day (units: mm H2O)
    !! @param[in] water_state_data%swprev
    !!     amount of water stored in soil profile in the HRU on the previous day (units: mm H2O)
    !! @param[in] water_flux_data%tloss
    !!     amount of water removed from surface runoff (units: mm H2O)
    !! @param[in] hydrology_data%twlpnd
    !!     water lost through seepage from ponds on day in HRU (units: mm H2O)
    !! @param[in] hydrology_data%twlwet
    !!     water lost through seepage from wetlands on day in HRU (units: mm H2O)
    !! @par Local definitions
    !! - dstor: change in storage (snow, soil, shallow and deep aquifers) (units: mm H2O)
    !! - h2oloss: net movement of water out of system (units: mm H2O)
    !! - j: HRU number
    !! @par Called routines
    !! - Intrinsic: Abs
    !!


    ! Local variables
    integer(int64) :: j
    real(real64) :: dstor, h2oloss

    j = indices_data%ihru

    dstor = 0.
    h2oloss = 0.

    if (control_data%ievent == 0) then
      dstor = water_state_data%sno_hru(j) - water_state_data%snoprev + water_state_data%sol_sw(j) - water_state_data%swprev + &
        water_state_data%shallst(j) - water_state_data%shallstp + water_state_data%deepst(j) - water_state_data%deepstp + &
        water_state_data%surf_bs(1, j) - water_state_data%bsprev + water_state_data%bss(1, j) - water_state_data%bssprev
    else
      dstor = water_state_data%sno_hru(j) - water_state_data%snoprev + water_state_data%sol_sw(j) - water_state_data%swprev + &
        water_state_data%shallst(j) - water_state_data%shallstp + water_state_data%deepst(j) - water_state_data%deepstp + &
        hydrology_data%hhsurf_bs(1, j, control_data%nstep) - water_state_data%bsprev + water_state_data%bss(1, j) - water_state_data%bssprev
    end if

    ! Subtraction of snoev term in h2oloss variable removed
    ! This term is already included in the variable:
    ! Water_flux_data%etday = ep_day + es_day + canev
    ! Es_day includes the value of the variable snoev (see etact.f routine)
    !$$$$$$       h2oloss = subp(j) - qday - latq(j) - etday - gw_q(j) -            &
    !$$$$$$      &          revapday + twlpnd(j) + twlwet(j) + aird(j) + rchrg(j) - qtile &
    !$$$$$$      &          - sepbtm(j)
    h2oloss = water_flux_data%subp(j) - water_flux_data%qday - water_flux_data%latq(j) - water_flux_data%qtile - water_flux_data%etday - water_flux_data%gw_q(j) &
      + weather_data%aird(j) - water_flux_data%revapday + water_flux_data%rchrg(j) - septic_data%sepbtm(j) - water_flux_data%tloss

    !$$$$$$       write (17,100) iida, sno_hru(j), sol_sw(j), shallst(j), deepst(j),&
    !$$$$$$      &                precipday, snofall, snomlt, snoev, inflpcp, qday, &
    !$$$$$$      &                sepbtm(j), latq(j), es_day, ep_day, rchrg(j),     &
    !$$$$$$      &                gw_q(j), revapday, gwseep, tloss
    !$$$$$$
    !$$$$$$       write (17,100) iida, dstor, h2oloss

    !$$$$$$  100  format (i4, 20f8.3)
    101 format (' Water Balance Problem - Subbassin', i6,' Day/Year', 2i4, &
      f10.5,' mm')
    return
  end subroutine watbal
end module swat_watbal_kernel
