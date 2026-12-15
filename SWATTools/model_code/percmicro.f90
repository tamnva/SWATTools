module swat_percmicro_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: hydrology_data, indices_data, septic_data, soil_data, water_flux_data, &
    & water_state_data
  implicit none
  private
  public :: percmicro
contains

  subroutine percmicro(ly1)

    !> @brief This subroutine computes percolation and lateral subsurface flow
    !!
    !! @details
    !! From a soil layer when field capacity is exceeded
    !! @param[in] hydrology_data%hru_slp(:)
    !!     average slope steepness (units: m/m)
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] management_data%iwatable
    !!     high water table code: 0 no high water table 1 high water table
    !! @param[in] hydrology_data%ldrain(:)
    !!     soil layer where drainage tile is located
    !! @param[in] soil_data%slsoil(:)
    !!     slope length for lateral subsurface flow (units: m)
    !! @param[in] soil_data%sol_fc(:,:)
    !!     amount of water available to plants in soil layer at field capacity (fc - wp water)
    !!     (units: mm H2O)
    !! @param[in] soil_data%sol_hk(:,:)
    !!     beta coefficient to calculate hydraulic conductivity
    !! @param[in] soil_data%sol_k(:,:)
    !!     saturated hydraulic conductivity of soil layer (units: mm/hr)
    !! @param[in] soil_data%sol_nly(:)
    !!     number of soil layers in HRU
    !! @param[in] water_state_data%sol_st(:,:)
    !!     amount of water stored in the soil layer on any given day (units: mm H2O)
    !! @param[in] soil_data%sol_sumfc(:)
    !!     amount of water held in the soil profile at field capacity (units: mm H2O)
    !! @param[in] water_state_data%sol_sw(:)
    !!     amount of water stored in the soil profile on any given day (units: mm H2O)
    !! @param[in] soil_data%sol_tmp(:,:)
    !!     daily average temperature of soil layer (units: deg C)
    !! @param[in] soil_data%sol_ul(:,:)
    !!     amount of water held in the soil layer at saturation (sat - wp water) (units: mm H2O)
    !! @param[in] soil_data%sol_z(:,:)
    !!     depth to bottom of soil layer (units: mm)
    !! @param[in] water_state_data%sw_excess
    !!     amount of water in soil that exceeds field capacity (gravity drained water) (units: mm
    !!     H2O)
    !! @param[in] hydrology_data%tdrain(:)
    !!     time to drain soil to field capacity (units: hrs)
    !! @param[out] water_flux_data%latlyr
    !!     lateral subsurface flow in layer (units: mm H2O)
    !! @param[out] hydrology_data%lyrtile
    !!     drainage tile flow in layer for day in HRU (units: mm H2O)
    !! @param[out] septic_data%sepday
    !!     percolation from soil layer (units: mm H2O)
    !! @par Local definitions
    !! - adjf: adjustment factor for lateral flow
    !! - dg: depth of soil layer (units: mm)
    !! - ho: variable to hold intermediate calculation result
    !! - j: HRU number
    !! - ly1: soil layer number
    !! - ratio: ratio of seepage to (latq + sepday)
    !! - yy: depth to top of soil layer (units: mm)
    !! @par Called routines
    !! - Intrinsic: Exp
    !!

    ! Input variables
    integer(int64), intent (in) :: ly1

    ! Local variables
    real(real64) :: xx

    integer(int64) :: j
    real(real64) :: adjf, yy, dg, ho, ratio, sol_k_sep

    j = indices_data%ihru

    adjf = 1.

    ! If temperature of layer is 0 degrees C or below
    ! There is no water flow
    if (soil_data%sol_tmp(ly1, j) <= 0.) then
      septic_data%sepday = 0.
      return
    end if

    ! COMPUTE LATERAL FLOW USING HILLSLOPE STORAGE METHOD
    if (ly1 == 1) then
      yy = 0.
    else
      yy = 0.
      yy = soil_data%sol_z(ly1-1, j)
    end if

    dg = 0.
    ho = 0.
    water_flux_data%latlyr = 0.
    dg = soil_data%sol_z(ly1, j) - yy
    if (soil_data%sol_ul(ly1, j) - soil_data%sol_fc(ly1, j)==0.) then
      ho=0.
    else
      ho = 2. * water_state_data%sw_excess / ((soil_data%sol_ul(ly1, j) - soil_data%sol_fc(ly1, j)) /  dg)
    end if
    water_flux_data%latlyr = adjf * ho * soil_data%sol_k(ly1, j) * hydrology_data%hru_slp(j) / soil_data%slsoil(j) &
      * .024

    if (water_flux_data%latlyr < 0.) water_flux_data%latlyr = 0.
    if (water_flux_data%latlyr > water_state_data%sw_excess) water_flux_data%latlyr = water_state_data%sw_excess

    soil_data%sol_hk(ly1, j) = (soil_data%sol_ul(ly1, j) - soil_data%sol_fc(ly1, j)) / soil_data%sol_k(ly1, j)

    ! Septic changes 1/28/09
    if (ly1 == septic_data%i_sep(j)) then
      if (septic_data%isep_opt(j) == 1) then  ! Active system
        sol_k_sep = soil_data%sol_k(ly1, j)* &
          (water_state_data%sol_st(ly1, j) - soil_data%sol_fc(ly1, j))/ &
          (soil_data%sol_ul(ly1, j) - soil_data%sol_fc(ly1, j))
        sol_k_sep = max(1.e-6, sol_k_sep)
        sol_k_sep = min(soil_data%sol_k(ly1, j), sol_k_sep)

        soil_data%sol_hk(ly1, j) = (soil_data%sol_ul(ly1, j) - soil_data%sol_fc(ly1, j)) &
          / sol_k_sep

      else if (septic_data%isep_opt(j) == 2) then  ! Failing system
        soil_data%sol_hk(ly1, j) = 1.e10
      end if
    end if
    ! Septic changes 1/28/09

    soil_data%sol_hk(ly1, j) = max(2., soil_data%sol_hk(ly1, j))

    ! Compute seepage to the next layer
    septic_data%sepday = 0.
    septic_data%sepday = water_state_data%sw_excess * (1. - exp(-24. / soil_data%sol_hk(ly1, j)))

    ! Limit maximum seepage from biozone layer below potential perc amount
    if (ly1 == septic_data%i_sep(j).and.septic_data%isep_opt(j)==1) then
      septic_data%sepday = min(septic_data%sepday, sol_k_sep *24.)
      septic_data%bz_perc(j) = septic_data%sepday
    end if

    ! Restrict seepage if next layer is saturated
    if (ly1 == soil_data%sol_nly(j)) then
      xx = (hydrology_data%dep_imp(j) - soil_data%sol_z(ly1, j)) / 1000.
      if (xx < 1.e-4) then
        septic_data%sepday = 0.
      else
        septic_data%sepday = septic_data%sepday * xx / (xx + exp(8.833 - 2.598 * xx))
      end if
    end if

    ! Check mass balance
    if (septic_data%sepday + water_flux_data%latlyr > water_state_data%sw_excess) then
      ratio = septic_data%sepday / (water_flux_data%latlyr + septic_data%sepday)
      septic_data%sepday = 0.
      water_flux_data%latlyr = 0.
      septic_data%sepday = water_state_data%sw_excess * ratio
      water_flux_data%latlyr = water_state_data%sw_excess * (1. - ratio)
    end if
    if (septic_data%sepday + hydrology_data%lyrtile > water_state_data%sw_excess) then
      septic_data%sepday = 0.
      septic_data%sepday = water_state_data%sw_excess - hydrology_data%lyrtile
    end if

    return
  end subroutine percmicro
end module swat_percmicro_kernel
