module swat_dailycn_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, hydrology_data, indices_data, soil_data, water_state_data
  implicit none
  private
  public :: dailycn
contains

  subroutine dailycn

    !> @brief Calculates curve number for the day in the HRU
    !!
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] water_state_data%sci(:)
    !!     retention coefficient for cn method based on plant ET
    !! @param[in] water_state_data%smx(:)
    !!     retention coefficient for cn method based on soil moisture
    !! @param[in] water_state_data%sol_sw(:)
    !!     amount of water stored in soil profile on any given day (units: mm H2O)
    !! @param[in] soil_data%sol_tmp(2,:)
    !!     daily average temperature of second soil layer (units: deg C)
    !! @param[in] hydrology_data%wrt(1,:)
    !!     1st shape parameter for calculation of water retention
    !! @param[in] hydrology_data%wrt(2,:)
    !!     2nd shape parameter for calculation of water retention
    !! @param[out] hydrology_data%cnday(:)
    !!     curve number for current day, HRU and at current soil moisture
    !! @par Local definitions
    !! - control_data%icn: CN method flag: (for testing alternative methods) 0 use traditional SWAT
    !! - control_data%icn: method which bases CN on soil moisture 1 use alternative method which
    !! - control_data%icn: bases CN on plant ET Daniel 1/2012 2 use tradtional SWAT method which
    !! - control_data%icn: bases CN on soil moisture but rention is adjusted for mildly-sloped
    !! - control_data%icn: tiled-drained watersheds Daniel 1/2012
    !! - j: HRU number
    !! - r2: retention parameter in CN equation
    !! - xx: variable used to store intermediate calculation result
    !! @par Called routines
    !! - Intrinsic: Exp
    !!


    ! Local variables
    integer(int64) :: j

    real(real64) :: xx, r2

    j = indices_data%ihru

    xx = 0.
    r2 = 0.
    xx = hydrology_data%wrt(1, j) - hydrology_data%wrt(2, j) * water_state_data%sol_sw(j)
    if (xx < -20.) xx = -20.
    if (xx > 20.) xx = 20.

    if (control_data%icn <= 0) then
      ! Traditional CN method (function of soil water)
      if ((water_state_data%sol_sw(j) + exp(xx)) > 0.001) then
        r2 = water_state_data%smx(j) * (1. - water_state_data%sol_sw(j)/(water_state_data%sol_sw(j)+exp(xx)))
      end if
    else
      ! Alternative CN method (function of plant ET)
      r2 = dmax1(3., water_state_data%sci(j))
    end if

    if (soil_data%sol_tmp(2, j) <= 0.) r2 = water_state_data%smx(j) * (1. - exp(- hydrology_data%cn_froz * r2))
    r2 = dmax1(3., r2)

    hydrology_data%cnday(j) = 25400. / (r2 + 254.)
    soil_data%sol_cnsw(j) = water_state_data%sol_sw(j)

    return
  end subroutine dailycn
end module swat_dailycn_kernel
