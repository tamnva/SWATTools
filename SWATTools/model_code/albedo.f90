!> @file swat_albedo_kernel.f90
!! @brief Calculates daily ground albedo for a Hydrological Response Unit (HRU).
!!
!! @details
!! This module contains the albedo calculation routine used in SWAT.
!! Daily ground albedo is calculated based on soil surface residue,
!! leaf area index, soil moisture albedo, and snow cover.
!!
!! The calculation follows equations 2.2.13–2.2.16 of the SWAT theoretical
!! documentation.
!!
!! @author SWAT rev. 692 team & Tam Nguyen
!! @date 2026-12-03

module swat_albedo_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: indices_data, plant_data, soil_data, water_state_data, weather_data
  implicit none
  private
  public :: albedo
contains

  subroutine albedo

    !> @brief This subroutine calculates albedo in the HRU for the day
    !!
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] plant_data%laiday(:)
    !!     leaf area index (units: m**2/m**2)
    !! @param[in] water_state_data%sno_hru(:)
    !!     amount of water in snow in HRU on current day (units: mm H2O)
    !! @param[in] soil_data%sol_alb(:)
    !!     albedo when soil is moist
    !! @param[in] soil_data%sol_cov(:)
    !!     amount of residue on soil surface (units: kg/ha)
    !! @param[out] weather_data%albday
    !!     albedo of ground for day
    !! @par Local definitions
    !! - cej: constant
    !! - eaj: soil cover index
    !! - j: HRU number
    !! @par Called routines
    !! - Intrinsic: Exp
    !!


    ! Local variables
    integer(int64) :: j
    real(real64) :: cej, eaj

    j = indices_data%ihru

    ! Calculate albedo
    cej = -5.e-5
    eaj = 0.
    eaj = exp(cej * (soil_data%sol_cov(j) + .1))  ! Equation 2.2.16 in SWAT manual

    if (water_state_data%sno_hru(j) <= .5) then
      ! Equation 2.2.14 in SWAT manual
      weather_data%albday = soil_data%sol_alb(j)

      ! Equation 2.2.15 in SWAT manual
      if (plant_data%laiday(j) > 0.) weather_data%albday = .23 * (1. - eaj) + soil_data%sol_alb(j) * eaj
    else
      ! Equation 2.2.13 in SWAT manual
      weather_data%albday = 0.8
    end if

    return
  end subroutine albedo
end module swat_albedo_kernel
