module swat_watuse_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: hydrology_data, indices_data, topology_data, water_flux_data, water_state_data
  implicit none
  private
  public :: watuse
contains

  subroutine watuse

    !> @brief This subroutine removes water from appropriate source (pond,
    !!
    !! @details
    !! Shallow aquifer, and/or deep aquifer) for consumptive water use
    !! @param[in,out] water_state_data%deepst(:)
    !!     depth of water in deep aquifer (units: mm H2O)
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in,out] water_state_data%pnd_vol(:)
    !!     volume of water in pond (units: m^3 H2O)
    !! @param[in,out] water_state_data%shallst(:)
    !!     depth of water in shallow aquifer (units: mm H2O)
    !! @param[in] hydrology_data%wudeep(:,:)
    !!     average daily water removal from the deep aquifer for the month for the HRU within the
    !!     subbasin (units: 10^4 m^3/day)
    !! @param[in] hydrology_data%wupnd(:,:)
    !!     average daily water removal from the pond for the month for the HRU within the subbasin
    !!     (units: 10^4 m^3/day)
    !! @param[in] hydrology_data%wushal(:,:)
    !!     average daily water removal from the shallow aquifer for the month for the HRU within the
    !!     subbasin (units: 10^4 m^3/day)
    !! @par Local definitions
    !! - cnv: conversion factor (mm/ha => m^3)
    !! - j: HRU number
    !!

    ! Local variables
    real(real64) :: sub_ha

    integer(int64) :: j
    real(real64) :: cnv

    j = indices_data%ihru

    cnv = 0.
    sub_ha = topology_data%da_ha * topology_data%sub_fr(topology_data%hru_sub(j))
    cnv = sub_ha * 10.

    water_state_data%pnd_vol(j) = water_state_data%pnd_vol(j) - hydrology_data%wupnd(indices_data%i_mo, j) * 10000.
    if (water_state_data%pnd_vol(j) < 0.) water_state_data%pnd_vol(j) = 0.

    water_flux_data%rchrg_src(j) = 0.
    if (hydrology_data%wushal(indices_data%i_mo, j) < 0.) then
      water_flux_data%rchrg_src(j) = -1. * hydrology_data%wushal(indices_data%i_mo, j) * 10000. / cnv
    else
      water_state_data%shallst(j) = water_state_data%shallst(j) - hydrology_data%wushal(indices_data%i_mo, j) * 10000. / cnv
      if (water_state_data%shallst(j) < 0.) water_state_data%shallst(j) = 0.
    end if

    water_state_data%deepst(j) = water_state_data%deepst(j) - hydrology_data%wudeep(indices_data%i_mo, j) * 10000. / cnv
    if (water_state_data%deepst(j) < 0.) water_state_data%deepst(j) = 0.

    return
  end subroutine watuse
end module swat_watuse_kernel
