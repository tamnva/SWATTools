module swat_plantmod_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use swat_grow_kernel, only: grow
  use swat_swu_kernel, only: swu
  use parm, only: indices_data, plant_data, soil_data
  implicit none
  private
  public :: plantmod
contains

  subroutine plantmod

    !> @brief This subroutine predicts daily potential growth of total plant
    !!
    !! @details
    !! Biomass and roots and calculates leaf area index. Incorporates
    !! Residue for tillage functions and decays residue on ground
    !! Surface. Adjusts daily dry matter based on water stress.
    !! @param[in] plant_data%bio_ms(:)
    !!     land cover/crop biomass (dry weight) (units: kg/ha)
    !! @param[in] plant_data%igro(:)
    !!     land cover status code: 0 no land cover currently growing 1 land cover growing
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in,out] plant_data%phubase(:)
    !!     base zero total heat units (used when no land cover is growing) (units: heat units)
    !! @param[in] plant_data%phutot(:)
    !!     total potential heat units for year (used when no crop is growing) (units: heat units)
    !! @param[in] plant_data%sol_rsd(:,:)
    !!     amount of organic matter in the soil layer classified as residue (units: kg/ha)
    !! @param[in] weather_data%tmpav(:)
    !!     average temperature for the day in HRU (units: deg C)
    !! @param[out] soil_data%sol_cov(:)
    !!     amount of residue on soil surface (units: kg/ha)
    !! @par Local definitions
    !! - j: HRU number
    !! @par Called routines
    !! - Intrinsic: Max
    !! - SWAT: operatn, swu, grow
    !!


    ! Local variables
    integer(int64) :: j

    j = indices_data%ihru

    !$$$$$$       !! update base zero total heat units
    !$$$$$$       if (tmpav(j) > 0. .and. phutot(hru_sub(j)) > 0.01) then
    !$$$$$$          phubase(j) = phubase(j) + tmpav(j) / phutot(hru_sub(j))
    !$$$$$$       end if

    ! Calculate residue on soil surface for current day
    soil_data%sol_cov(j) = .8 * plant_data%bio_ms(j) + plant_data%sol_rsd(1, j)
    soil_data%sol_cov(j) = max(soil_data%sol_cov(j), 0.)

    ! Perform management operations

    ! Compute plant water use and water stress
    ! Compute actual plant transpiration
    if (plant_data%igro(j) == 1) call swu()

    if (plant_data%igro(j) == 1) call grow()
    ! * strsw(j), strstmp(j), strsn(j), strsp(j)
    return
  end subroutine plantmod
end module swat_plantmod_kernel
