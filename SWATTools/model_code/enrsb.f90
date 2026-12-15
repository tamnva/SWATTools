module swat_enrsb_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: indices_data, sediment_data, topology_data, water_flux_data
  implicit none
  private
  public :: enrsb
contains

  subroutine enrsb(iwave)

    !> @brief This subroutine calculates the enrichment ratio for nutrient and Pesticide transport with runoff
    !!
    !! @details
    !! cy |
    !! @param[in] topology_data%da_ha
    !!     area of watershed in hectares (units: ha)
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] iwave
    !!     flag to differentiate calculation of HRU and subbasin sediment calculation iwave = 0 for
    !!     HRU iwave = subbasin # for subbasin
    !! @param[in] sediment_data%sedyld(:)
    !!     daily soil loss caused by water erosion in HRU (units: metric tons)
    !! @param[in] topology_data%sub_fr(:)
    !!     fraction of watershed area in subbasin
    !! @param[in] water_flux_data%sub_surfq(:)
    !!     surface runoff generated on day in subbasin (units: nn H2O)
    !! @param[in] water_flux_data%surfq(:)
    !!     surface runoff generated on day in HRU (units: mm H2O)
    !! @param[out] sediment_data%enratio
    !!     enrichment ratio
    !! @par Local definitions
    !! - j: HRU number
    !!


    ! Input variables
    integer(int64), intent (in) :: iwave

    ! Local variables
    integer(int64) :: j
    real(real64) :: cy

    j = indices_data%ihru

    if (sediment_data%sedyld(j) < 1.e-4) then
      sediment_data%sedyld(j) = 0.0
      sediment_data%sanyld(j) = 0.0
      sediment_data%silyld(j) = 0.0
      sediment_data%clayld(j) = 0.0
      sediment_data%sagyld(j) = 0.0
      sediment_data%lagyld(j) = 0.0
    end if

    ! CREAMS method for calculating enrichment ratio
    cy = 0.
    if (iwave > 0) then
      ! Subbasin sediment calculations
      cy = .1 * sediment_data%sedyld(j) / (topology_data%da_ha * topology_data%sub_fr(iwave) * water_flux_data%sub_surfq(iwave) &
        + 1.e-6)
    else
      ! HRU sediment calculations
      cy = .1 * sediment_data%sedyld(j) / (topology_data%hru_ha(j) * water_flux_data%surfq(j) + 1.e-6)
    end if

    if (cy > 1.e-6) then
      sediment_data%enratio = .78 * cy ** (-.2468)
    else
      sediment_data%enratio = 0.
    end if

    if (sediment_data%enratio > 3.5) sediment_data%enratio = 3.5

    return
  end subroutine enrsb
end module swat_enrsb_kernel
