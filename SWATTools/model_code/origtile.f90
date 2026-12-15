module swat_origtile_kernel
use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: hydrology_data, indices_data, soil_data, water_flux_data, water_state_data
  implicit none
  private
  public :: origtile
contains

  subroutine origtile(d)

    !> @brief This subroutine computes tile drainage using basic tile equations developed by Saleh et al.(2005)
    !!
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[out] water_flux_data%qtile
    !!     drainage tile flow in soil profile for the day (units: mm H2O)
    !! @param[out] water_state_data%sol_sw(:)
    !!     amount of water stored in the soil profile on current day (units: mm H2O)
    !! @param[out] water_state_data%sw_excess
    !!     amount of water in excess of field capacity stored in soil layer on the current day
    !!     (units: mm H2O)
    !! @par Local definitions
    !! - j: HRU number
    !! @par Called routines
    !! - Intrinsic:
    !! - SWAT:
    !!

    ! Input variables
    real(real64), intent(in) :: d

    ! Local variables
    real(real64) :: dmod_m, xyz

    integer(int64) :: j
    j = indices_data%ihru

    ! Compute tile flow using the original tile equations

    dmod_m = water_state_data%wt_shall - d

    if (water_state_data%sol_sw(j) > soil_data%sol_sumfc(j)) then
      water_state_data%sw_excess = (dmod_m / water_state_data%wt_shall) * (water_state_data%sol_sw(j) - &
        soil_data%sol_sumfc(j))
      water_flux_data%qtile = water_state_data%sw_excess * (1. - exp(-24. / hydrology_data%tdrain(j)))
      if (water_flux_data%qtile > 30.) then
        xyz = 0.
      end if
      water_flux_data%qtile = dmin1(water_flux_data%qtile, hydrology_data%drain_co_bsn)
    else
      water_flux_data%qtile = 0.
    end if

    return
  end subroutine origtile
end module swat_origtile_kernel
