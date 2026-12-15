module swat_crackvol_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: hydrology_data, indices_data, soil_data, water_state_data, watershed_data
  implicit none
  private
  public :: crackvol
contains

  subroutine crackvol

    !> @brief This surboutine computes total crack volume for the soil profile and Modifies surface runoff to account for crack flow
    !!
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] soil_data%sol_fc(:,:)
    !!     amount of water available to plants in soil layer at field capacity (fc - wp) (units: mm
    !!     H2O)
    !! @param[in] soil_data%sol_nly(:)
    !!     number of soil layers in HRU
    !! @param[in] water_state_data%sol_st(:,:)
    !!     amount of water stored in the soil layer on any given day (less wp water) (units: mm H2O)
    !! @param[in] soil_data%sol_sumfc(:)
    !!     amount of water held in soil profile at field capacity (units: mm H2O)
    !! @param[in] water_state_data%sol_sw(:)
    !!     amount of water stored in soil profile on any given day (units: mm H2O)
    !! @param[in] soil_data%crdep(:,:)
    !!     maximum or potential crack volume (units: mm)
    !! @param[in,out] water_state_data%volcr(:,:)
    !!     crack volume for soil layer (units: mm)
    !! @param[in] hydrology_data%volcrmin
    !!     minimum crack volume allowed in any soil layer (units: mm)
    !! @param[out] watershed_data%voltot
    !!     total volume of cracks expressed as depth per unit area (units: mm)
    !! @par Local definitions
    !! - crlag: lag factor for day
    !! - crlagdry: lag in crack development when soil is dry
    !! - crlagwet: lag in crack development when soil is wet
    !! - j: HRU number
    !! - l: counter
    !! - volcrnew: crack volume for soil layer based on new moisture conditions (units: mm)
    !!


    ! Local variables
    integer(int64) :: l, j
    real(real64) :: volcrnew, crlag, crlagdry = .99, crlagwet = 0.

    j = indices_data%ihru
    watershed_data%voltot = 0.

    ! Calculate volume of cracks in soil
    do l = 1, soil_data%sol_nly(j)
      volcrnew = 0.
      crlag = 0.
      volcrnew = soil_data%crdep(l, j) * (soil_data%sol_fc(l, j) - water_state_data%sol_st(l, j)) / &
        (soil_data%sol_fc(l, j))
      if (water_state_data%sol_sw(j) < .90 * soil_data%sol_sumfc(j)) then
        if (volcrnew > water_state_data%volcr(l, j)) then
          crlag = crlagdry
        else
          crlag = crlagwet
        end if
      else
        crlag = crlagwet
      end if
      water_state_data%volcr(l, j) = crlag * water_state_data%volcr(l, j) + (1. - crlag) * volcrnew
      if (water_state_data%volcr(l, j) < 0.) water_state_data%volcr(l, j) = 0.
      watershed_data%voltot = watershed_data%voltot + water_state_data%volcr(l, j) + hydrology_data%volcrmin
    end do

    return
  end subroutine crackvol
end module swat_crackvol_kernel
