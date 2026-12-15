module swat_cfactor_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, indices_data, plant_data, sediment_data, soil_data
  implicit none
  private
  public :: cfactor
contains

  subroutine cfactor

    !> @brief This subroutine predicts daily soil loss caused by water erosion
    !!
    !! @details
    !! Using the modified universal soil loss equation
    !! hydrology_data%cklsp(:) |
    !! c |
    !! @param[in] plant_data%cvm(:)
    !!     natural log of USLE_C (the minimum value of the USLE C factor for the land cover)
    !! @param[in] topology_data%hru_km(:)
    !!     area of HRU in square kilometers (units: km**2)
    !! @param[in] management_data%icr(:)
    !!     sequence number of crop grown within a year
    !! @param[in] plant_data%idplt(:,:,:)
    !!     land cover code from crop.dat
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] iwave
    !!     flag to differentiate calculation of HRU and subbasin sediment calculation iwave = 0 for
    !!     HRU iwave = subbasin # for subbasin
    !! @param[in] management_data%nro(:)
    !!     sequence number of year in rotation
    !! @param[in] hydrology_data%peakr
    !!     peak runoff rate (units: m^3/s)
    !! @param[in] plant_data%rsd_covco
    !!     residue cover factor for computing fraction of cover
    !! @param[in] water_state_data%sno_hru(:)
    !!     amount of water in snow in HRU on current day (units: mm H2O)
    !! @param[in] soil_data%sol_cov(:)
    !!     amount of residue on soil surface (units: kg/ha)
    !! @param[in] topology_data%sub_km(:)
    !!     area of subbasin in square kilometers (units: km^2)
    !! @param[in] water_flux_data%sub_qd(:)
    !!     surface runoff loading from subbasin for day (units: mm H2O)
    !! @param[in] water_flux_data%surfq(:)
    !!     surface runoff for the day in HRU (units: mm H2O)
    !! @param[in] sediment_data%usle_ei
    !!     USLE rainfall erosion index (units: 100(ft-tn in)/(acre-hr))
    !! @param[in] sediment_data%usle_mult(:)
    !!     product of USLE K,P,LS,exp(rock) hydrology_data%wcklsp(:) |
    !! @param[out] sediment_data%sedyld(:)
    !!     daily soil loss caused by water erosion (units: metric tons)
    !! @param[out] sediment_data%usle
    !!     daily soil loss predicted with USLE equation (units: metric tons/ha)
    !! @par Local definitions
    !! - j: HRU number
    !! - bio_frcov: fraction of cover by biomass - adjusted for canopy height
    !! - grcov_fr: fraction of cover by biomass as function of lai
    !! - rsd_frcov: fraction of cover by residue
    !! @par Called routines
    !! - Intrinsic: Exp
    !!

    ! Local variables
    real(real64) :: grcov_fr

    integer(int64) :: j
    real(real64) :: c, bio_frcov, rsd_frcov

    j = indices_data%ihru

    ! Initialize variables
    c = 0.

    ! HRU sediment calculations
    if (control_data%icfac == 0) then
      if (plant_data%idplt(j) > 0) then
        c = exp((-.2231 - plant_data%cvm(plant_data%idplt(j))) * &
          exp(-.00115 * soil_data%sol_cov(j)) + plant_data%cvm(plant_data%idplt(j)))
      else
        if (soil_data%sol_cov(j) > 1.e-4) then
          c = exp(-.2231 * exp(-.00115 * soil_data%sol_cov(j)))
        else
          c = .8
        end if
      end if
    else
      rsd_frcov = exp(-plant_data%rsd_covco * soil_data%sol_cov(j))
      grcov_fr = plant_data%laiday(j) / (plant_data%laiday(j) + &
        exp(1.748 - 1.748*plant_data%laiday(j)))
      bio_frcov = 1. - grcov_fr * exp(-.01*plant_data%cht(j))
      c = dmax1(1.e-10, rsd_frcov*bio_frcov)
    end if

    sediment_data%usle_cfac(indices_data%ihru) = c

    return
  end subroutine cfactor
end module swat_cfactor_kernel
