module swat_percmacro_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: hydrology_data, indices_data, septic_data, soil_data, water_flux_data, &
    & water_state_data, watershed_data
  implicit none
  private
  public :: percmacro
contains

  subroutine percmacro

    !> @brief This surboutine computes percolation by crack flow
    !!
    !! @param[in] water_flux_data%inflpcp
    !!     amount of precipitation that infiltrates into soil (enters soil) (units: mm H2O)
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] soil_data%sol_fc(:,:)
    !!     amount of water available to plants in soil layer at field capacity (fc-wp) (units: mm
    !!     H2O)
    !! @param[in] soil_data%sol_nly(:)
    !!     numer of layers in soil profile
    !! @param[in] water_state_data%sol_st(:,:)
    !!     amount of water stored in the soil layer on any given day (less wilting point water)
    !!     (units: mm H2O)
    !! @param[in] soil_data%sol_z(:,:)
    !!     depth to bottom of soil layer (units: mm)
    !! @param[in] water_state_data%volcr(:,:)
    !!     crack volume for soil layer (units: mm)
    !! @param[in] hydrology_data%volcrmin
    !!     minimum soil volume in profile (units: mm)
    !! @param[in] watershed_data%voltot
    !!     total volume of cracks expressed as depth per unit area (units: mm)
    !! @param[out] hydrology_data%crk
    !!     percolation due to crack flow (units: mm H2O)
    !! @param[out] septic_data%sepbtm(:)
    !!     percolation from bottom of soil profile for the day in HRU (units: mm H2O)
    !! @param[out] soil_data%sol_prk(:,:)
    !!     percolation storage array (units: mm H2O)
    !! @par Local definitions
    !! - j: HRU number
    !! - ly: counter (soil layer)
    !! - septic_data%sepcrk: water entering cracks in soil (units: mm H2O)
    !! - xx: water deficiency in soil layer (units: mm H2O)
    !! @par Called routines
    !! - Intrinsic: Min
    !!


    ! Local variables
    integer(int64) :: j, ly
    real(real64) :: crklch = 0.5, xx

    j = indices_data%ihru

    septic_data%sepcrk = 0.
    septic_data%sepcrk = min(watershed_data%voltot, water_flux_data%inflpcp)
    septic_data%sepcrktot = septic_data%sepcrk
    if (septic_data%sepcrk > 1.e-4) then
      do ly = soil_data%sol_nly(j), 1, -1
        hydrology_data%crk = 0.
        xx = 0.
        if (ly == soil_data%sol_nly(j)) then
          hydrology_data%crk = crklch * (water_state_data%volcr(ly, j) / (soil_data%sol_z(ly, j) - soil_data%sol_z(ly-1, j)) &
            * watershed_data%voltot - hydrology_data%volcrmin)
          if (hydrology_data%crk < septic_data%sepcrk) then
            septic_data%sepcrk = septic_data%sepcrk - hydrology_data%crk
            septic_data%sepbtm(j) = septic_data%sepbtm(j) + hydrology_data%crk
            soil_data%sol_prk(ly, j) = soil_data%sol_prk(ly, j) + hydrology_data%crk
          else
            septic_data%sepbtm(j) = septic_data%sepbtm(j) + septic_data%sepcrk
            soil_data%sol_prk(ly, j) = soil_data%sol_prk(ly, j) + septic_data%sepcrk
            septic_data%sepcrk = 0.
          end if
        end if
        xx = soil_data%sol_fc(ly, j) - water_state_data%sol_st(ly, j)
        if (xx > 0.) then
          hydrology_data%crk = min(septic_data%sepcrk, xx)
          water_state_data%sol_st(ly, j) = water_state_data%sol_st(ly, j) + hydrology_data%crk
          septic_data%sepcrk = septic_data%sepcrk - hydrology_data%crk
          if (ly /= 1) soil_data%sol_prk(ly-1, j) = soil_data%sol_prk(ly-1, j) + hydrology_data%crk
        end if
        if (septic_data%sepcrk < 1.e-6) exit
      end do

      ! If soil layers filled and there is still water attributed to
      ! Crack flow, it is assumed to percolate out of bottom of profile
      if (septic_data%sepcrk > 1.e-4) then
        septic_data%sepbtm(j) = septic_data%sepbtm(j) + septic_data%sepcrk
        soil_data%sol_prk(soil_data%sol_nly(j), j) = soil_data%sol_prk(soil_data%sol_nly(j), j) + septic_data%sepcrk
      end if
    end if

    return
  end subroutine percmacro
end module swat_percmacro_kernel
