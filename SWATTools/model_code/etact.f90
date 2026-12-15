module swat_etact_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, hydrology_data, indices_data, nitrogen_data, plant_data, soil_data, &
    & topology_data, water_flux_data, water_state_data, weather_data
  implicit none
  private
  public :: etact
contains

  subroutine etact

    !> @brief This subroutine calculates potential plant transpiration for Priestley-
    !!
    !! @details
    !! Taylor and Hargreaves ET methods, and potential and actual soil
    !! Evaporation. NO3 movement into surface soil layer due to evaporation
    !! Is also calculated.
    !! cej |
    !! @param[in] water_state_data%canstor(:)
    !!     amount of water held in canopy storage (units: mm H2O)
    !! @param[in] weather_data%elevb(:,:)
    !!     elevation at center of band in subbasin (units: m)
    !! @param[in] weather_data%elevb_fr(:,:)
    !!     fraction of subbasin area within elevation band
    !! @param[in,out] water_flux_data%ep_max
    !!     maximum amount of transpiration (plant et) that can occur on current day in HRU (units:
    !!     mm H2O)
    !! @param[in] hydrology_data%esco(:)
    !!     soil evaporation compensation factor
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] control_data%ipet
    !!     code for potential ET method 0 Priestley-Taylor method 1 Penman/Monteith method 2
    !!     Hargreaves method
    !! @param[in] plant_data%laiday(:)
    !!     leaf area index (units: m**2/m**2)
    !! @param[in] water_flux_data%pet_day
    !!     potential evapotranspiration on current day in HRU (units: mm H2O)
    !! @param[in] water_state_data%pot_vol(:)
    !!     current volume of water stored in the depression/impounded area (units: m**3 H2O)
    !! @param[in,out] water_state_data%sno_hru(:)
    !!     amount of water in snow in HRU on current day (units: mm H2O)
    !! @param[in,out] water_state_data%snoeb(:,:)
    !!     snow water content in elevation band on current day (units: mm H2O)
    !! @param[in] soil_data%sol_cov(:)
    !!     amount of residue on soil surface (units: kg/ha)
    !! @param[in] soil_data%sol_fc(:,:)
    !!     amount of water available to plants in soil layer at field capacity (fc - wp water)
    !!     (units: mm H2O)
    !! @param[in] soil_data%sol_nly(:)
    !!     number of soil layers in profile
    !! @param[in] nitrogen_data%sol_no3(:,:)
    !!     amount of nitrogen stored in the nitrate pool (units: kg N/ha)
    !! @param[in,out] water_state_data%sol_st(:,:)
    !!     amount of water stored in the soil layer on current day (units: mm H2O)
    !! @param[in] soil_data%sol_z(:,:)
    !!     depth to bottom of soil layer (units: mm)
    !! @param[in] weather_data%tavband(:,:)
    !!     average temperature for the day in band in HRU (units: deg C)
    !! @param[in] weather_data%tmpav(:)
    !!     average air temperature on current day for HRU (units: deg C)
    !! @param[out] water_flux_data%canev
    !!     amount of water evaporated from canopy storage (units: mm H2O)
    !! @param[out] water_flux_data%es_day
    !!     actual amount of evaporation (soil et) that occurs on day in HRU (units: mm H2O)
    !! @param[out] nitrogen_data%sno3up
    !!     amount of nitrate moving upward in the soil profile in watershed (units: kg N/ha)
    !! @param[out] water_flux_data%snoev
    !!     amount of water in snow lost through sublimation on current day (units: mm H2O)
    !! @param[out] water_state_data%sol_sw(:)
    !!     amount of water stored in the soil profile on current day (units: mm H2O)
    !! @par Local definitions
    !! - dep: soil depth from which evaporation will occur in current soil layer (units: mm)
    !! - eaj: weighting factor to adjust PET for impact of plant cover effnup |
    !! - eos1: variable to hold intermediate calculation result
    !! - eosl: maximum amount of evaporation that can occur from soil profile (units: mm H2O)
    !! - es_max: maximum amount of evaporation (soil et) that can occur on current day in HRU
    !! - es_max: (units: mm H2O)
    !! - esd: maximum soil depth from which evaporation is allowed to occur (units: mm)
    !! - esleft: potenial soil evap that is still available etco | evz | evzp | (units: mm H2O)
    !! - ib: counter
    !! - j: HRU number
    !! - ly: counter
    !! - no3up: amount of nitrate moving upward in profile (units: kg N/ha)
    !! - pet: amount of PET remaining after water stored in canopy is evaporated (units: mm H2O)
    !! - sev: amount of evaporation from soil layer (units: mm H2O)
    !! - sumsnoeb: amount of snow in elevation bands whose air temperature is greater than 0 degrees
    !! - sumsnoeb: C (units: mm H2O)
    !! - xx: variable to hold intermediate calculation result
    !! @par Called routines
    !! - Intrinsic: Exp, Min, Max
    !! - SWAT: Exp
    !!


    ! Local variables
    integer(int64) :: j, ib, ly
    ! Real*8, parameter :: esd = 500., etco = 0.80, effnup = 0.1
    real(real64) :: esd, etco, effnup
    real(real64) :: no3up, es_max, eos1, xx, cej, eaj, pet, esleft
    real(real64) :: sumsnoeb, evzp, eosl, dep, evz, sev

    j = indices_data%ihru
    pet = water_flux_data%pet_day
    ! Added statements for test of real statement above
    esd = 500.
    etco = 0.80
    effnup = 0.1

    ! Evaporate canopy storage first
    ! Canopy storage is calculated by the model only if the Green & Ampt
    ! Method is used to calculate surface runoff. The curve number methods
    ! Take canopy effects into account in the equations. For either of the
    ! CN methods, canstor will always equal zero.
    pet = pet - water_state_data%canstor(j)
    if (pet < 0.) then
      water_state_data%canstor(j) = -pet
      water_flux_data%canev = water_flux_data%pet_day
      pet = 0.
      water_flux_data%ep_max = 0.
      es_max = 0.
    else
      water_flux_data%canev = water_state_data%canstor(j)
      water_state_data%canstor(j) = 0.
    end if

    if (pet > 1.0e-6) then

      ! Compute potential plant evap for methods other that Penman-Monteith
      if (control_data%ipet /= 1) then
        if (plant_data%laiday(j) <= 3.0) then
          water_flux_data%ep_max = plant_data%laiday(j) * pet / 3.
        else
          water_flux_data%ep_max = pet
        end if
        if (water_flux_data%ep_max < 0.) water_flux_data%ep_max = 0.
      end if

      ! Compute potential soil evaporation
      cej = -5.e-5
      eaj = 0.
      es_max = 0.
      eos1 = 0.
      if (water_state_data%sno_hru(j) >= 0.5) then
        eaj = 0.5
      else
        eaj = exp(cej * (soil_data%sol_cov(j)+ 0.1))
      end if
      es_max = pet * eaj
      eos1 = pet / (es_max + water_flux_data%ep_max + 1.e-10)
      eos1 = es_max * eos1
      es_max = min(es_max, eos1)
      es_max = max(es_max, 0.)

      ! Make sure maximum plant and soil ET doesn't exceed potential ET
      ! Es_max = pet_day - ep_max
      if (pet < es_max + water_flux_data%ep_max) then
        es_max = pet * es_max / (es_max + water_flux_data%ep_max)
        water_flux_data%ep_max = pet * water_flux_data%ep_max / (es_max + water_flux_data%ep_max)
      end if
      if (pet < es_max + water_flux_data%ep_max) then
        es_max = pet - water_flux_data%ep_max - 1.0e-6
      end if

      ! Initialize soil evaporation variables
      esleft = es_max

      ! Compute sublimation
      if (weather_data%elevb_fr(1, topology_data%hru_sub(j)) <= 0.) then
        ! Compute sublimation without elevation bands
        if (weather_data%tmpav(j) > 0.) then
          if (water_state_data%sno_hru(j) >= esleft) then
            ! Take all soil evap from snow cover
            water_state_data%sno_hru(j) = water_state_data%sno_hru(j) - esleft
            water_flux_data%snoev = water_flux_data%snoev + esleft
            esleft = 0.
          else
            ! Take all soil evap from snow cover then start taking from soil
            esleft = esleft - water_state_data%sno_hru(j)
            water_flux_data%snoev = water_flux_data%snoev + water_state_data%sno_hru(j)
            water_state_data%sno_hru(j) = 0.
          end if
        end if
      else
        ! Elevation bands
        sumsnoeb = 0.
        ! Calculate air temp in elevation bands and sum snow
        ! For elevation bands with temp > 0 deg C
        do ib = 1, 10
          if (weather_data%elevb_fr(ib, topology_data%hru_sub(j)) <= 0.) exit
          if (weather_data%tavband(ib, j) > 0.) then
            sumsnoeb = sumsnoeb + &
              water_state_data%snoeb(ib, j) * weather_data%elevb_fr(ib, topology_data%hru_sub(j))
          end if
        end do

        ! Compute sublimation from elevation bands
        if (sumsnoeb >= esleft .and. sumsnoeb > 0.01) then
          do ib = 1, 10
            if (weather_data%elevb_fr(ib, topology_data%hru_sub(j)) <= 0.) exit
            if (weather_data%tavband(ib, j) > 0.) then
              water_flux_data%snoev = water_flux_data%snoev + water_state_data%snoeb(ib, j) * (esleft / sumsnoeb) * &
                weather_data%elevb_fr(ib, topology_data%hru_sub(j))
              water_state_data%snoeb(ib, j) = water_state_data%snoeb(ib, j) - water_state_data%snoeb(ib, j) * (esleft / &
                sumsnoeb)
            end if
          end do
        else
          do ib = 1, 10
            if (weather_data%elevb_fr(ib, topology_data%hru_sub(j)) <= 0.) exit
            if (weather_data%tavband(ib, j) > 0.) then
              water_flux_data%snoev = water_flux_data%snoev + water_state_data%snoeb(ib, j) * weather_data%elevb_fr(ib, topology_data%hru_sub(j))
              water_state_data%snoeb(ib, j) = 0.
            end if
          end do
        end if
        esleft = esleft - water_flux_data%snoev
        water_state_data%sno_hru(j) = water_state_data%sno_hru(j) - water_flux_data%snoev
      end if

      ! Take soil evap from each soil layer
      evzp = 0.
      eosl = esleft
      do ly = 1, soil_data%sol_nly(j)
        ! No evaporation is taken from layers below the evaporation depth.
        sev = 0.

        ! Depth exceeds max depth for soil evap (esd)
        dep = 0.
        if (ly == 1) then
          dep = soil_data%sol_z(1, j)
        else
          dep = soil_data%sol_z(ly-1, j)
        end if

        if (dep < esd) then
          ! Calculate evaporation from soil layer
          evz = 0.
          sev = 0.
          xx = 0.
          evz = eosl * soil_data%sol_z(ly, j) / (soil_data%sol_z(ly, j) + exp(2.374 - &
            .00713 * soil_data%sol_z(ly, j)))
          sev = evz - evzp * hydrology_data%esco(j)
          evzp = evz
          if (water_state_data%sol_st(ly, j) < soil_data%sol_fc(ly, j)) then
            xx =  2.5 * (water_state_data%sol_st(ly, j) - soil_data%sol_fc(ly, j)) / soil_data%sol_fc(ly, j)
            sev = sev * exp(xx)
          end if
          sev = min(sev, water_state_data%sol_st(ly, j) * etco)

          if (sev < 0.) sev = 0.
          if (sev > esleft) sev = esleft

          ! Adjust soil storage, potential evap
          if (water_state_data%sol_st(ly, j) > sev) then
            esleft = esleft - sev
            water_state_data%sol_st(ly, j) = max(1.e-6, water_state_data%sol_st(ly, j) - sev)
          else
            esleft = esleft - water_state_data%sol_st(ly, j)
            water_state_data%sol_st(ly, j) = 0.
          end if
        end if

        ! Compute no3 flux from layer 2 to 1 by soil evaporation
        if (ly == 2) then
          no3up = 0.
          no3up = effnup * sev * nitrogen_data%sol_no3(2, j) / (water_state_data%sol_st(2, j) + 1.e-6)
          no3up = min(no3up, nitrogen_data%sol_no3(2, j))
          nitrogen_data%sno3up = nitrogen_data%sno3up + no3up * topology_data%hru_dafr(j)
          nitrogen_data%sol_no3(2, j) = nitrogen_data%sol_no3(2, j) - no3up
          nitrogen_data%sol_no3(1, j) = nitrogen_data%sol_no3(1, j) + no3up
        end if

      end do

      ! Update total soil water content
      water_state_data%sol_sw(j) = 0.
      do ly = 1, soil_data%sol_nly(j)
        water_state_data%sol_sw(j) = water_state_data%sol_sw(j) + water_state_data%sol_st(ly, j)
      end do

      ! Calculate actual amount of evaporation from soil
      water_flux_data%es_day = es_max - esleft
      if (water_flux_data%es_day < 0.) water_flux_data%es_day = 0.

    end if

    return
  end subroutine etact
end module swat_etact_kernel
