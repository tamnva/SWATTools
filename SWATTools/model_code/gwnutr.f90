module swat_gwnutr_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use parm, only: indices_data, phosphorus_data, water_flux_data
  implicit none
  private
  public :: gwnutr
contains

  subroutine gwnutr

    !> @brief This subroutine calculates the nitrate and soluble phosphorus loading
    !!
    !! @details
    !! Contributed by groundwater flow
    !! @param[in] water_flux_data%gw_q(:)
    !!     groundwater contribution to streamflow from HRU on current day (units: mm H2O)
    !! @param[in] phosphorus_data%gwminp(:)
    !!     soluble P concentration in groundwater loading to reach (units: mg P/L)
    !! @param[in] nitrogen_data%gwno3(:)
    !!     nitrate-N concentration in groundwater loading to reach (units: mg N/L)
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[out] phosphorus_data%minpgw(:)
    !!     soluble P loading to reach in groundwater (units: kg P/ha)
    !! @param[out] nitrogen_data%no3gw(:)
    !!     nitrate loading to reach in groundwater (units: kg N/ha)
    !! @par Local definitions
    !! - j: HRU number
    !!


    ! Local variables
    integer(int64) :: j

    j = indices_data%ihru

    phosphorus_data%minpgw(j) = phosphorus_data%gwminp(j) * water_flux_data%gw_q(j) / 100.

    return
  end subroutine gwnutr
end module swat_gwnutr_kernel
