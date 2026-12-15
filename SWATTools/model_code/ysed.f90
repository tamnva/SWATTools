module swat_ysed_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, hydrology_data, indices_data, sediment_data, topology_data, &
    & water_flux_data, water_state_data
  implicit none
  private
  public :: ysed
contains

  subroutine ysed(iwave)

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


    ! Input variables
    integer(int64), intent (in) :: iwave

    ! Local variables
    integer(int64) :: j
    real(real64) :: c

    j = indices_data%ihru

    ! Initialize variables
    c = 0.
    hydrology_data%cklsp(j) = 0.

    if (iwave > 0) then
      ! Subbasin sediment calculations
      hydrology_data%cklsp(j) = hydrology_data%wcklsp(iwave)
    else
      ! HRU sediment calculations
      hydrology_data%cklsp(j) = sediment_data%usle_cfac(j) * sediment_data%usle_mult(j)
    end if

    ! Compute sediment yield with musle
    if (iwave > 0) then
      ! Subbasin sediment calculations
      sediment_data%sedyld(j) = (water_flux_data%sub_qd(iwave) * hydrology_data%peakr * 1000. * topology_data%sub_km(iwave)) &
        ** .56 * hydrology_data%cklsp(j)
    else
      ! HRU sediment calculations
      sediment_data%sedyld(j) = (water_flux_data%surfq(j) * hydrology_data%peakr * 1000. * topology_data%hru_km(j)) ** .56 &
        * hydrology_data%cklsp(j)
    end if

    if (control_data%isproj == 2) then
      sediment_data%sedyld(j) = sediment_data%sedyld(j) * hydrology_data%dr_sub(j)
    end if

    if (sediment_data%sedyld(j) < 0.) sediment_data%sedyld(j) = 0.

    ! Adjust sediment yield for protection of snow cover
    if (water_state_data%sno_hru(j) > 0.) then
      if (sediment_data%sedyld(j) < 1.e-6) sediment_data%sedyld(j) = 0.0
    else if (water_state_data%sno_hru(j) > 100.) then
      sediment_data%sedyld(j) = 0.
    else
      sediment_data%sedyld(j) = sediment_data%sedyld(j) / exp(water_state_data%sno_hru(j) * 3. / 25.4)
    end if

    ! Particle size distribution of sediment yield
    sediment_data%sanyld(j) = sediment_data%sedyld(j) * sediment_data%det_san(j)  ! Sand yield
    sediment_data%silyld(j) = sediment_data%sedyld(j) * sediment_data%det_sil(j)  ! Silt yield
    sediment_data%clayld(j) = sediment_data%sedyld(j) * sediment_data%det_cla(j)  ! Clay yield
    sediment_data%sagyld(j) = sediment_data%sedyld(j) * sediment_data%det_sag(j)  ! Small Aggregate yield
    sediment_data%lagyld(j) = sediment_data%sedyld(j) * sediment_data%det_lag(j)  ! Large Aggregate yield

    ! Compute erosion with usle (written to output for comparison)
    sediment_data%usle = 1.292 * sediment_data%usle_ei * hydrology_data%cklsp(j) / 11.8

    return
  end subroutine ysed
end module swat_ysed_kernel
