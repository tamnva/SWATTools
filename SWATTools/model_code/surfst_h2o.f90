module swat_surfst_h2o_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use parm, only: conservation_data, control_data, hydrology_data, indices_data, water_flux_data, &
    & water_state_data
  implicit none
  private
  public :: surfst_h2o
contains

  subroutine surfst_h2o

    !> @brief This subroutine determines the net surface runoff reaching the Main channel on a given day. The net amount of water reaching The main channel can include water in surface runoff from the Previous day and will exclude surface runoff generated on the Current day which takes longer than one day to reach the main Channel
    !!
    !! @param[in] hydrology_data%brt(:)
    !!     fraction of surface runoff that takes one day or less to reach the subbasin outlet
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in,out] water_state_data%surf_bs(1,:)
    !!     amount of surface runoff lagged over one day (units: mm H2O)
    !! @param[in] water_flux_data%surfq(:)
    !!     surface runoff generated in HRU on the current day (units: mm H2O)
    !! @param[in,out] water_flux_data%hhqday(:)
    !!     surface runoff generated in HRU on the current hour at current day (units: mm H2O)
    !! @param[out] water_state_data%bsprev
    !!     surface runoff lagged from prior day (units: mm H2O)
    !! @param[out] water_flux_data%qday
    !!     surface runoff loading to main channel from HRU on current day (units: mm H2O)
    !! @par Local definitions
    !! - j: HRU number
    !! @par Called routines
    !! - Intrinsic: Max
    !!

    ! Local variables
    integer(int64) :: k

    integer(int64) :: j

    j = indices_data%ihru

    if (control_data%ievent == 0) then

      water_state_data%bsprev = water_state_data%surf_bs(1, j)
      water_state_data%surf_bs(1, j) = max(1.e-6, water_state_data%surf_bs(1, j) + water_flux_data%surfq(j))
      water_flux_data%qday = water_state_data%surf_bs(1, j) * hydrology_data%brt(j)
      water_state_data%surf_bs(1, j) = water_state_data%surf_bs(1, j) - water_flux_data%qday

    else
      ! Subdaily runoff lag (applies only to runoff from pervious surface)
      water_state_data%bsprev = hydrology_data%hhsurf_bs(1, j, control_data%nstep)  ! Lag from previous day J.Jeong 4/06/2009

      do k=1, control_data%nstep

        ! Left-over (previous timestep) + inflow (current  timestep)
        hydrology_data%hhsurf_bs(1, j, k) = max(0., water_state_data%bsprev + water_flux_data%hhqday(k))

        ! New estimation of runoff and sediment reaching the main channel
        water_flux_data%hhqday(k) = hydrology_data%hhsurf_bs(1, j, k) * hydrology_data%brt(j)
        hydrology_data%hhsurf_bs(1, j, k) = hydrology_data%hhsurf_bs(1, j, k) - water_flux_data%hhqday(k)

        ! Lagged at the end of time step
        water_state_data%bsprev = hydrology_data%hhsurf_bs(1, j, k)
      end do

      ! Daily total yield from the HRU
      water_flux_data%qday = sum(water_flux_data%hhqday) + sum(conservation_data%ubnrunoff)
    end if

    return
  end subroutine surfst_h2o
end module swat_surfst_h2o_kernel
