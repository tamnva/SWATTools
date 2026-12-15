module swat_subwq_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_temparms_kernel, only: temparms
  use parm, only: carbon_data, indices_data, nitrogen_data, sediment_data, topology_data, &
    & water_flux_data, water_quality_data, weather_data
  implicit none
  private
  public :: subwq
contains

  subroutine subwq

    !> @brief This subroutine computes HRU loadings of chlorophyll-a, CBOD,
    !!
    !! @details
    !! And dissolved oxygen to the main channel
    !! @param[in] sediment_data%enratio
    !!     enrichment ratio calculated for day in HRU
    !! @param[in] topology_data%hru_km(:)
    !!     area of HRU in square kilometers (units: km^2)
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] water_flux_data%qtile
    !!     drainage tile flow in soil layer for the day (units: mm H2O)
    !! @param[in] nitrogen_data%sedorgn(:)
    !!     amount of organic nitrogen in surface runoff in HRU for the day (units: kg N/ha)
    !! @param[in] phosphorus_data%sedorgp(:)
    !!     amount of organic phosphorus in surface runoff in HRU for the day (units: kg P/ha)
    !! @param[in] sediment_data%sedyld(:)
    !!     daily soil loss caused by water erosion in HRU (units: metric tons)
    !! @param[in] carbon_data%sol_cbn(:,:)
    !!     percent organic carbon in soil layer (units: %)
    !! @param[in] water_flux_data%surfq(:)
    !!     surface runoff generated on day in HRU (units: mm H2O)
    !! @param[in] nitrogen_data%surqno3(:)
    !!     amount of NO3-N in surface runoff in HRU for the day (units: kg N/ha)
    !! @param[in] phosphorus_data%surqsolp(:)
    !!     amount of soluble phosphorus in surface runoff in HRU for the day (units: kg P/ha)
    !! @param[in] hydrology_data%t_ov(:)
    !!     time for flow from farthest point in subbasin to enter a channel (units: hr)
    !! @param[in] weather_data%tmpav(:)
    !!     average air temperature on current day in HRU (units: deg C)
    !! @param[out] water_quality_data%cbodu(:)
    !!     carbonaceous biological oxygen demand of surface runoff on current day in HRU (units:
    !!     mg/L)
    !! @param[out] water_quality_data%chl_a(:)
    !!     chlorophyll-a concentration in water yield on current day in HRU (units: microgram/L)
    !! @param[out] water_quality_data%doxq(:)
    !!     dissolved oxygen concentration in the surface runoff on current day in HRU (units: mg/L)
    !! @param[out] water_quality_data%soxy
    !!     dissolved oxygen saturation concentration (units: mg/L)
    !! @par Local definitions
    !! - flow_cms: rate of flow to main channel generated on day in HRU (units: m^3/s H2O)
    !! - j: HRU number
    !! - org_c: organic carbon content of surface runoff on day in HRU (units: kg)
    !! - qtot: total loadings to main channel generated on day in HRU (units: mm H2O)
    !! - tn: kilomoles of nitrogen in nutrient loading to main channel (units: kmoles N)
    !! - tn_tp: atomic ratio of N to P in surface runoff (units: mol N/mol P)
    !! - tp: kilomoles of phosphorus in nutrient loading to main channel (units: kmoles P)
    !! - weather_data%wtmp: temperature of surface runoff (units: deg K)
    !! - ww: variable to hold intermediate calculation result
    !! - xx: variable to hold intermediate calculation result
    !! - yy: variable to hold intermediate calculation result
    !! - zz: variable to hold intermediate calculation result
    !! @par Called routines
    !! - Intrinsic: Exp
    !!


    ! Local variables
    integer(int64) :: j
    real(real64), parameter :: min_normal_exponent = log(tiny(1.0_real64))
    real(real64) :: tp, org_c, ww, xx, yy, zz, oxygen_exponent

    j = indices_data%ihru

    ! Calculcate water temperature
    ! Stefan and Preudhomme. 1993.  Stream temperature estimation
    ! From air temperature.  Water Res. Bull. p. 27-45
    ! SWAT manual 2.3.13
    call temparms()
    if (weather_data%wtmp <= 0.1) weather_data%wtmp = 0.1
    weather_data%wtmp = weather_data%wtmp + 273.15  ! Deg C to deg K

    if (water_flux_data%qdr(j) > 1.e-4) then
      tp = 100. * (nitrogen_data%sedorgn(j) + nitrogen_data%surqno3(j)) / water_flux_data%qdr(j)  ! 100*kg/ha/mm = ppm
      water_quality_data%chl_a(j) = water_quality_data%chla_subco * tp

      ! Calculate organic carbon loading to main channel
      org_c = 0.
      org_c = (carbon_data%sol_cbn(1, j) / 100.) * sediment_data%enratio * sediment_data%sedyld(j) * 1000.

      ! Add by zhang
      ! ========================
      if (carbon_data%cswat == 2) then
        org_c = carbon_data%sedc_d(j)*topology_data%hru_ha(j)
      end if
      ! Add by zhang
      ! ========================

      ! Calculate carbonaceous biological oxygen demand (CBOD)
      water_quality_data%cbodu(j) = water_quality_data%cbodu(j) + 2.7 * org_c / (water_flux_data%qdr(j) * topology_data%hru_km(j))  ! Jaehak 2016

      ! Calculate dissolved oxygen saturation concentration
      ! QUAL2E equation III-29
      ww = -139.34410 + (1.575701e05 / weather_data%wtmp)
      xx = 6.642308e07 / (weather_data%wtmp**2)
      yy = 1.243800e10 / (weather_data%wtmp**3)
      zz = 8.621949e11 / (weather_data%wtmp**4)
      water_quality_data%soxy = exp(ww - xx + yy - zz)
      if (water_quality_data%soxy < 0.) water_quality_data%soxy = 0.

      ! Calculate actual dissolved oxygen concentration
      oxygen_exponent = -0.1 * water_quality_data%cbodu(j)
      ! (changed by codex) Treat attenuation below the normal real64 range
      ! as zero rather than evaluating a subnormal exponential.
      if (oxygen_exponent <= min_normal_exponent) then
        water_quality_data%doxq(j) = 0.0_real64
      else
        water_quality_data%doxq(j) = water_quality_data%soxy * exp(oxygen_exponent)
      end if
      if (water_quality_data%doxq(j) < 0.0) water_quality_data%doxq(j) = 0.0
      if (water_quality_data%doxq(j) > water_quality_data%soxy) water_quality_data%doxq(j) = water_quality_data%soxy
    else
      water_quality_data%chl_a(j) = 0.
      water_quality_data%cbodu(j) = 0.
      water_quality_data%doxq(j) = 0.
    end if

    return
  end subroutine subwq
end module swat_subwq_kernel
