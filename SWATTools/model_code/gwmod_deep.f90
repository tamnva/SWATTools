module swat_gwmod_deep_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: hydrology_data, indices_data, water_flux_data, water_state_data
  implicit none
  private
  public :: gwmod_deep
contains

  subroutine gwmod_deep

    !> @brief This subroutine estimates groundwater contribution to Streamflow
    !!
    !! @param[in] hydrology_data%alpha_bfe_d(:)
    !!     Exp(-alpha_bf_d(:))
    !! @param[in,out] water_state_data%deepst(:)
    !!     depth of water in deep aquifer (units: mm H2O)
    !! @param[out] water_flux_data%gw_qdeep(:)
    !!     groundwater contribution to streamflow from deep aquifer from HRU on current day (units:
    !!     mm H2O)
    !! @param[out] water_flux_data%gwseep
    !!     amount of water recharging deep aquifer on current day in HRU (units: mm H2O)
    !! @param[out] water_state_data%shallst(:)
    !!     depth of water in shallow aquifer (units: mm H2O)
    !! @par Local definitions
    !! - j: HRU number
    !! - rchrg1: amount of water entering deep aquifer on previous day (units: mm H2O)
    !! @par Called routines
    !! - Intrinsic: Max
    !!
    !!  Revap is subtracted and rchrg is delayed (johnson, 1977)


    ! Local variables
    integer(int64) :: j
    real(real64) :: rchrg1

    j = indices_data%ihru

    rchrg1 = water_flux_data%gwseep

    ! Compute groundwater contribution to streamflow for day (deep aquifer)
    water_flux_data%gw_qdeep(j) = water_flux_data%gw_qdeep(j) * hydrology_data%alpha_bfe_d(j) + water_flux_data%gwseep * &
      (1. - hydrology_data%alpha_bfe_d(j))

    ! Remove ground water flow from deep aquifer storage
    water_state_data%deepst(j) = water_state_data%deepst(j) - water_flux_data%gw_qdeep(j)

    return
  end subroutine gwmod_deep
end module swat_gwmod_deep_kernel
