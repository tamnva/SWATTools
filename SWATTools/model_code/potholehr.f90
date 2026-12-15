module swat_potholehr_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, hydrology_data, indices_data, nitrogen_data, output_data, &
    & phosphorus_data, plant_data, sediment_data, soil_data, topology_data, water_flux_data, &
    & water_state_data, weather_data
  implicit none
  private
  public :: potholehr
contains

  subroutine potholehr()

    !> @brief This subroutine simulates depressional areas that do not drain to the Stream network (potholes) and impounded areas such as rice paddies at sub-daily time step
    !!
    !! @param[in] indices_data%curyr
    !!     current year of simulation
    !! @param[in] water_flux_data%evlai
    !!     leaf area index at which no evaporation occurs from the water surface. This variable is
    !!     used in ponded HRUs (eg rice) where evaporation from the water surface is restricted by
    !!     the plant canopy cover. Evaporation from the water surface equals potential ET when LAI =
    !!     0 an decreases linearly to O when LAI = EVLAI
    !! @param[in] topology_data%hru_dafr(:)
    !!     fraction of watershed area in HRU
    !! @param[in] topology_data%hru_ha(:)
    !!     area of HRU in hectares (units: ha)
    !! @param[in] hydrology_data%hru_slp(:)
    !!     average slope steepness (units: m/m)
    !! @param[in] control_data%iida
    !!     day being simulated (current julian date) (units: julian date)
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] ipot(:)
    !!     number of HRU (in subbasin) that is ponding water--the HRU that the surface runoff from
    !!     current HRU drains into. This variable is used only for rice paddys or closed
    !!     depressional areas
    !! @param[in] management_data%imp_trig(:,:,:)
    !!     release/impound action code: 0 begin impounding water 1 release impounded water
    !! @param[in] irelease(:,:,:)
    !!     date of impound/release operation (units: julian date)
    !! @param[in] plant_data%laiday(:)
    !!     leaf area index
    !! @param[in] management_data%nrelease(:)
    !!     sequence number of impound/release operation within the year
    !! @param[in] management_data%nro(:)
    !!     sequence number of year in rotation
    !! @param[in] control_data%nyskip
    !!     number of years to skip output summarization/printing
    !! @param[in] water_flux_data%pet_day
    !!     potential evapotranspiration on current day in HRU (units: mm H2O)
    !! @param[in] hydrology_data%pot_fr(:)
    !!     fraction of HRU area that drains into pothole (units: km2/km2)
    !! @param[in,out] nitrogen_data%pot_no3(:)
    !!     amount of nitrate in pothole water body (units: kg N)
    !! @param[in] nitrogen_data%pot_no3l(:)
    !!     nitrate decay rate in impounded area (units: 1/day)
    !! @param[in] sediment_data%pot_nsed(:)
    !!     normal sediment concentration in impounded water (needed only if current HRU is IPOT)
    !!     (units: mg/L)
    !! @param[in,out] sediment_data%pot_sed(:)
    !!     amount of sediment in pothole water body (units: metric tons)
    !! @param[in] water_flux_data%pot_tile(:)
    !!     average daily outflow to main channel from tile flow if drainage tiles are installed in
    !!     pothole (needed only if current HRU is IPOT) (units: m3/d)
    !! @param[in,out] water_state_data%pot_vol(:)
    !!     current volume of water stored in the depression/impounded area (units: m**3 H2O)
    !! @param[in] water_state_data%pot_volx(:)
    !!     maximum volume of water stored in the depression/impounded area (units: m**3 H2O)
    !! @param[in,out] water_flux_data%qday
    !!     surface runoff loading to main channel from HRU for day (units: mm H2O)
    !! @param[in] weather_data%rainsub(:,:)
    !!     precipitation for the time step during the day in HRU (units: mm H2O)
    !! @param[in] sediment_data%sed_stl(:)
    !!     fraction of sediment remaining suspended in impoundment after settling for one day
    !!     (units: kg/kg)
    !! @param[in,out] sediment_data%sedyld(:)
    !!     daily soil loss caused by water erosion in HRU (units: metric tons)
    !! @param[in] soil_data%sol_k(:,:)
    !!     saturated hydraulic conductivity of soil layer (units: mm/hr)
    !! @param[in] soil_data%sol_nly(:)
    !!     number of layers in soil profile
    !! @param[in] soil_data%sol_por(:,:)
    !!     total porosity of soil layer expressed as a fraction of the total volume
    !! @param[in,out] water_state_data%sol_st(:,:)
    !!     amount of water stored in the soil layer on any given day (units: mm H2O)
    !! @param[in] soil_data%sol_sumfc(:)
    !!     amount of water held in the soil profile at field capacity (units: mm H2O)
    !! @param[in,out] water_state_data%sol_sw(:)
    !!     amount of water stored in soil profile on current day (units: mm H2O)
    !! @param[in] soil_data%sol_z(:,:)
    !!     depth to bottom of soil layer (units: mm)
    !! @param[in,out] water_flux_data%spadyev
    !!     average annual amount of water removed from potholes by evaporation in watershed (units:
    !!     mm H2O)
    !! @param[in,out] water_flux_data%spadyo
    !!     average annual amount of water released to main channel from potholes in watershed
    !!     (units: mm H2O)
    !! @param[in,out] water_flux_data%spadyrfv
    !!     average annual amount of precipitation on potholes in watershed (units: mm H2O)
    !! @param[in,out] water_flux_data%spadysp
    !!     average annual amount of water removed from potholes by seepage in watershed (units: mm
    !!     H2O)
    !! @param[in] water_flux_data%subp(:)
    !!     precipitation for the day in HRU (units: mm H2O)
    !! @param[in,out] nitrogen_data%surqno3(:)
    !!     amount of NO3-N in surface runoff in HRU for the day (units: kg N/ha)
    !! @param[out] phosphorus_data%pot_solp(:)
    !!     soluble P loss rate in the pothole (.01 - 0.5) (units: 1/d)
    !! @param[out] nitrogen_data%pot_orgn(:)
    !!     amount of organic N in pothole water body (units: kg N)
    !! @param[out] phosphorus_data%pot_orgp(:)
    !!     amount of organic P in pothole water body (units: kg N)
    !! @param[out] phosphorus_data%pot_mpa(:)
    !!     amount of active mineral pool P in pothole water body (units: kg N)
    !! @param[out] phosphorus_data%pot_mps(:)
    !!     amount of stable mineral pool P in pothole water body (units: kg N)
    !! @param[out] water_flux_data%potevmm
    !!     volume of water evaporated from pothole expressed as depth over HRU (units: mm H2O)
    !! @param[out] water_flux_data%potflwi(:)
    !!     water entering pothole on day (units: m^3 H2O)
    !! @param[out] water_flux_data%potflwo
    !!     discharge from pothole expressed as depth over HRU (units: mm H2O)
    !! @param[out] water_flux_data%potpcpmm
    !!     precipitation falling on pothole water body expressed as depth over HRU (units: mm H2O)
    !! @param[out] hydrology_data%potsa(:)
    !!     surface area of impounded water body (units: ha)
    !! @param[out] sediment_data%potsedi(:)
    !!     sediment entering pothole on day (units: metric tons)
    !! @param[out] sediment_data%potsedo
    !!     sediment leaving pothole on day (units: metric tons)
    !! @param[out] water_flux_data%potsepmm
    !!     seepage from pothole expressed as depth over HRU (units: mm H2O)
    !! @par Local definitions
    !! - cnv: conversion factor (mm/ha => m^3)
    !! - dg: depth of soil layer (units: mm)
    !! - excess: amount of water moving into soil that exceeds storage of layer (units: mm H2O)
    !! - j: HRU number
    !! - ly: counter (soil layers)
    !! - no3loss: amount of nitrate lost from water body (units: kg N)
    !! - pi: pi
    !! - potev: evaporation from impouned water body (units: m^3 H2O)
    !! - potmm: volume of water in pothole expressed as depth over HRU (units: mm H2O)
    !! - potpcp: precipitation falling on water body (units: m^3 H2O)
    !! - potsep: seepage from impounded water body (units: m^3 H2O)
    !! - sedloss: amount of sediment lost from water body (units: metric tons)
    !! - sedsetl: amount of sediment settling out of water during day (units: metric tons)
    !! - spillo: amount of water released to main channel from impounded water body due to
    !! - spillo: spill-over (units: m^3 H2O)
    !! - stmax: maximum water storage in soil layer (units: mm H2O)
    !! - sumo: sum of all releases from water body on current day (units: m^3 H2O)
    !! - tileo: amount of water released to the main channel from the water body by drainage tiles
    !! - tileo: (units: m^3 H2O)
    !! - yy: fraction of maximum seepage allowed to occur
    !! @par Called routines
    !! - Intrinsic: abs, Min, Max
    !!

    ! Local variables
    real(real64) :: drcla, drsil, drtot, pot_depth, potmpao, potmpso, potno3o, potorgno, potorgpo
    real(real64) :: potsolpo, qin, tileo

    real(real64), parameter :: pi = 3.1416
    integer(int64) :: j, ly, k
    real(real64) :: potsep, sumo, potev, cnv, potpcp, spillo, no3in
    real(real64) :: sedloss, no3loss, yy, dg, excess, stmax
    real(real64) :: sanloss, silloss, claloss, sagloss, lagloss, xx
    real(real64) :: potmm, minpsloss, minpaloss, solploss, orgnloss, orgploss, rto
    j = indices_data%ihru

    ! Initialize variables
    potev = 0.
    spillo = 0.
    potpcp = 0.
    potsep = 0.
    sumo = 0.
    water_flux_data%potpcpmm = 0.
    water_flux_data%potevmm = 0.
    water_flux_data%potsepmm = 0.
    water_flux_data%potflwo = 0.
    spillo = 0.
    sediment_data%potsedo = 0.
    sediment_data%potsano = 0.
    sediment_data%potsilo = 0.
    sediment_data%potclao = 0.
    sediment_data%potsago = 0.
    sediment_data%potlago = 0.
    potno3o = 0.
    potsolpo = 0.
    potorgno = 0.
    potorgpo = 0.
    potmpso = 0.
    potmpao = 0.
    sedloss = 0.
    no3loss = 0.
    solploss = 0.
    orgnloss = 0.
    orgploss = 0.
    minpsloss = 0.
    minpaloss = 0.

    no3in = nitrogen_data%surqno3(j) + nitrogen_data%latno3(j)  ! + gwno3(j) - don't include groundwater no3

    ! Conversion factors
    cnv = 0.
    cnv = 10. * topology_data%hru_ha(j)
    rto = 1.

    ! Iterate for time step calculation using 1hr rainfall values, hhsubp(mhru,24)
    do k=1, control_data%nstep
      qin = water_flux_data%hhqday(k) + (water_flux_data%latq(j) + water_flux_data%gw_q(j)) / control_data%nstep  ! Inflow = water yield (surf+lat+gw)
      ! When water is impounding

      ! Compute surface area assuming a cone shape (m^2)
      hydrology_data%potsa(j) = pi * (3. * water_state_data%pot_vol(j) / (pi * hydrology_data%hru_slp(j)))**.6666
      hydrology_data%potsa(j) = hydrology_data%potsa(j) / 10000.  ! Convert to ha
      if (hydrology_data%potsa(j) <= 0.000001) then
        hydrology_data%potsa(j) = 0.001
      end if
      if (hydrology_data%potsa(j) > topology_data%hru_ha(j)) then
        hydrology_data%potsa(j) = topology_data%hru_ha(j)
      end if

      ! Update volume of water in pothole
      ! Pot_fr is now the fraction of the hru draining into the pothole
      ! The remainder (1-pot_fr) goes directly to runoff
      water_state_data%pot_vol(j) = water_state_data%pot_vol(j) + qin * hydrology_data%pot_fr(j) * cnv
      water_flux_data%potflwi(j) = qin * hydrology_data%pot_fr(j) * cnv
      water_flux_data%hhqday(k) = water_flux_data%hhqday(k) * (1. - hydrology_data%pot_fr(j))
      water_flux_data%latq(j) = water_flux_data%latq(j) * (1. - 1. / control_data%nstep * hydrology_data%pot_fr(j))
      water_flux_data%gw_q(j) = water_flux_data%gw_q(j) * (1. - 1. / control_data%nstep * hydrology_data%pot_fr(j))

      ! Update sediment in pothole
      sediment_data%pot_sed(j) = sediment_data%pot_sed(j) + sediment_data%hhsedy(j, k) * &
        abs(hydrology_data%pot_fr(j))
      sediment_data%potsedi(j) = sediment_data%potsedi(j) + sediment_data%hhsedy(j, k) * &  ! Incoming sediment cumulative for the day, tons
        abs(hydrology_data%pot_fr(j))

      sediment_data%pot_san(j) = sediment_data%pot_san(j) + sediment_data%sanyld(j) / control_data%nstep * hydrology_data%pot_fr(j)
      sediment_data%potsani(j) = sediment_data%pot_san(j)
      sediment_data%pot_sil(j) = sediment_data%pot_sil(j) + sediment_data%silyld(j) / control_data%nstep * hydrology_data%pot_fr(j)
      sediment_data%potsili(j) = sediment_data%pot_sil(j)
      sediment_data%pot_cla(j) = sediment_data%pot_cla(j) + sediment_data%clayld(j) / control_data%nstep * hydrology_data%pot_fr(j)
      sediment_data%potclai(j) = sediment_data%pot_cla(j)
      sediment_data%pot_sag(j) = sediment_data%pot_sag(j) + sediment_data%sagyld(j) / control_data%nstep * hydrology_data%pot_fr(j)
      sediment_data%potsagi(j) = sediment_data%pot_sag(j)
      sediment_data%pot_lag(j) = sediment_data%pot_lag(j) + sediment_data%lagyld(j) / control_data%nstep * hydrology_data%pot_fr(j)
      sediment_data%potlagi(j) = sediment_data%pot_lag(j)

      yy = 1. - hydrology_data%pot_fr(j)
      xx = 1. - 1. / control_data%nstep * hydrology_data%pot_fr(j)
      sediment_data%hhsedy(j, k) = sediment_data%hhsedy(j, k) * yy
      sediment_data%sanyld(j) = sediment_data%sanyld(j) * xx
      sediment_data%silyld(j) = sediment_data%silyld(j) * xx
      sediment_data%clayld(j) = sediment_data%clayld(j) * xx
      sediment_data%sagyld(j) = sediment_data%sagyld(j) * xx
      sediment_data%lagyld(j) = sediment_data%lagyld(j) * xx

      ! Update forms of N and P in pothole
      xx = hydrology_data%pot_fr(j) * topology_data%hru_ha(j) / control_data%nstep
      nitrogen_data%pot_no3(j) = nitrogen_data%pot_no3(j) + no3in * xx
      phosphorus_data%pot_solp(j) = phosphorus_data%pot_solp(j) + phosphorus_data%surqsolp(j) * xx
      nitrogen_data%pot_orgn(j) = nitrogen_data%pot_orgn(j) + nitrogen_data%sedorgn(j) * xx
      phosphorus_data%pot_orgp(j) = phosphorus_data%pot_orgp(j) + phosphorus_data%sedorgp(j) * xx
      phosphorus_data%pot_mps(j) = phosphorus_data%pot_mps(j) + phosphorus_data%sedminps(j) * xx
      phosphorus_data%pot_mpa(j) = phosphorus_data%pot_mpa(j) + phosphorus_data%sedminpa(j) * xx
      ! Track incoming loads
      sediment_data%pot_sedin(j)= sediment_data%hhsedy(j, k) * hydrology_data%pot_fr(j)  ! Incoming sediment during this time step, tons
      nitrogen_data%pot_no3i(j) = nitrogen_data%pot_no3i(j) + no3in * xx
      phosphorus_data%pot_solpi(j) = phosphorus_data%pot_solpi(j) + phosphorus_data%surqsolp(j) * xx
      nitrogen_data%pot_orgni(j) = nitrogen_data%pot_orgni(j) + nitrogen_data%sedorgn(j) * xx
      phosphorus_data%pot_orgpi(j) = phosphorus_data%pot_orgpi(j) + phosphorus_data%sedorgp(j) * xx
      phosphorus_data%pot_mpsi(j) = phosphorus_data%pot_mpsi(j) + phosphorus_data%sedminps(j) * xx
      phosphorus_data%pot_mpai(j) = phosphorus_data%pot_mpai(j) + phosphorus_data%sedminpa(j) * xx

      ! Update forms of N and P in surface runoff
      yy = 1. - hydrology_data%pot_fr(j) / control_data%nstep
      nitrogen_data%surqno3(j) = nitrogen_data%surqno3(j) * yy
      nitrogen_data%latno3(j) = nitrogen_data%latno3(j) * yy
      phosphorus_data%surqsolp(j) = phosphorus_data%surqsolp(j) * yy
      nitrogen_data%sedorgn(j) = nitrogen_data%sedorgn(j) * yy
      phosphorus_data%sedorgp(j) = phosphorus_data%sedorgp(j) * yy
      phosphorus_data%sedminps(j) = phosphorus_data%sedminps(j) * yy
      phosphorus_data%sedminpa(j) = phosphorus_data%sedminpa (j) * yy

      ! If overflow, then send the overflow to the HRU surface flow
      if (water_state_data%pot_vol(j) > water_state_data%pot_volx(j)) then
        water_flux_data%hhqday(k) = water_flux_data%hhqday(k) + (water_state_data%pot_vol(j)- water_state_data%pot_volx(j)) / cnv
        spillo = water_state_data%pot_vol(j)- water_state_data%pot_volx(j)
        water_state_data%pot_vol(j) = water_state_data%pot_volx(j)
        xx = spillo / (spillo + water_state_data%pot_volx(j))
        sediment_data%potsedo = sediment_data%potsedo + sediment_data%pot_sed(j) * xx
        sediment_data%potsano = sediment_data%potsano + sediment_data%pot_san(j) * xx
        sediment_data%potsilo = sediment_data%potsilo + sediment_data%pot_sil(j) * xx
        sediment_data%potclao = sediment_data%potclao + sediment_data%pot_cla(j) * xx
        sediment_data%potsago = sediment_data%potsago + sediment_data%pot_sag(j) * xx
        sediment_data%potlago = sediment_data%potlago + sediment_data%pot_lag(j) * xx
        potno3o = potno3o + nitrogen_data%pot_no3(j) * xx
        potsolpo = potsolpo + phosphorus_data%pot_solp(j) * xx
        potorgno = potorgno + nitrogen_data%pot_orgn(j) * xx
        potorgpo = potorgpo + phosphorus_data%pot_orgp(j) * xx
        potmpso = potmpso + phosphorus_data%pot_mps(j) * xx
        potmpao = potmpao + phosphorus_data%pot_mpa(j) * xx

        sediment_data%pot_sed(j) = sediment_data%pot_sed(j) - sediment_data%potsedo
        sediment_data%pot_san(j) = sediment_data%pot_san(j) - sediment_data%potsano
        sediment_data%pot_sil(j) = sediment_data%pot_sil(j) - sediment_data%potsilo
        sediment_data%pot_cla(j) = sediment_data%pot_cla(j) - sediment_data%potclao
        sediment_data%pot_sag(j) = sediment_data%pot_sag(j) - sediment_data%potsago
        sediment_data%pot_lag(j) = sediment_data%pot_lag(j) - sediment_data%potlago

        nitrogen_data%pot_no3(j) = nitrogen_data%pot_no3(j) - potno3o
        phosphorus_data%pot_solp(j) = phosphorus_data%pot_solp(j) - potsolpo
        nitrogen_data%pot_orgn(j) = nitrogen_data%pot_orgn(j) - potorgno
        phosphorus_data%pot_orgp(j) = phosphorus_data%pot_orgp(j) - potorgpo
        phosphorus_data%pot_mps(j) = phosphorus_data%pot_mps(j) - potmpso
        phosphorus_data%pot_mpa(j) = phosphorus_data%pot_mpa(j) - potmpao

        sediment_data%hhsedy(j, k) = sediment_data%hhsedy(j, k) + sediment_data%potsedo
        sediment_data%sanyld(j) = sediment_data%sanyld(j) + sediment_data%potsano
        sediment_data%silyld(j) = sediment_data%silyld(j) + sediment_data%potsilo
        sediment_data%clayld(j) = sediment_data%clayld(j) + sediment_data%potclao
        sediment_data%pot_sag(j) = sediment_data%sagyld(j) + sediment_data%potsago
        sediment_data%lagyld(j) = sediment_data%lagyld(j) + sediment_data%potlago

        nitrogen_data%surqno3(j) = nitrogen_data%surqno3(j) + potno3o / cnv
        phosphorus_data%surqsolp(j) = phosphorus_data%surqsolp(j) + potsolpo / cnv
        nitrogen_data%sedorgn(j) = nitrogen_data%sedorgn(j) + potorgno / cnv
        phosphorus_data%sedorgp(j) = phosphorus_data%sedorgp(j) + potorgpo / cnv
        phosphorus_data%sedminps(j) = phosphorus_data%sedminps(j) + potmpso / cnv
        phosphorus_data%sedminpa(j) = phosphorus_data%sedminpa(j) + potmpao / cnv
      end if  ! If overflow

      ! If no overflow, compute settling and losses, surface inlet tile
      ! Flow, evap, seepage, and redistribute soil water
      if (water_state_data%pot_vol(j) > 1.e-6) then
        ! Compute settling -clay and silt based on fall velocity (v=411*d2) d=mm, v=m/hr
        pot_depth = water_state_data%pot_vol(j) / hydrology_data%potsa(j) / 10.  ! M3/ha/10 = mm
        if (pot_depth > 10./control_data%nstep) then  ! Assume clay v(fall)= 10 mm/d = 10 / nstep mm/dt
          drcla = 1. - .5 * 10. / control_data%nstep / pot_depth
        else
          drcla = .5 * pot_depth / (10. / control_data%nstep)
        end if
        sediment_data%pot_cla(j) = drcla * sediment_data%pot_cla(j)

        if (pot_depth > 1000./control_data%nstep) then  ! Assume silt v(fall)= 1000 mm/d = 1000/nstep mm/dt
          drsil = 1. - .5 * (1000. / control_data%nstep) / pot_depth
        else
          drsil = .5 * pot_depth / (1000. / control_data%nstep)
        end if
        sediment_data%pot_sil(j) = drsil * sediment_data%pot_sil(j)
        ! Assume complete settlling of all other sizes (dr = 0)
        sediment_data%pot_san(j) = 0.
        sediment_data%pot_sag(j) = 0.
        sediment_data%pot_lag(j) = 0.

        ! Compute total delivery ratio for pot_sed
        drtot = (sediment_data%pot_cla(j) + sediment_data%pot_sil(j) + sediment_data%pot_san(j) + sediment_data%pot_sag(j) + &
          sediment_data%pot_lag(j)) / (sediment_data%potclai(j) + sediment_data%potsili(j) + sediment_data%potsani(j) + &
          sediment_data%potsagi(j) + sediment_data%potlagi(j))
        sediment_data%pot_sed(j) = drtot * sediment_data%pot_sed(j)

        ! Compute organic settling assuming an enrichment ratio of 3 on clay (0.75)
        ! Delivery of organics is 0.75*dr(clay)- assuming dr on all non-clay = 1
        nitrogen_data%pot_orgn(j) = .75 * drcla * nitrogen_data%pot_orgn(j)
        phosphorus_data%pot_orgp(j) = .75 * drcla * phosphorus_data%pot_orgp(j)
        phosphorus_data%pot_mps(j) = .75 * drcla * phosphorus_data%pot_mps(j)
        phosphorus_data%pot_mpa(j) = .75 * drcla * phosphorus_data%pot_mpa(j)

        nitrogen_data%pot_no3(j) = nitrogen_data%pot_no3(j) * (1. - nitrogen_data%pot_no3l(j) / control_data%nstep)
        phosphorus_data%pot_solp(j) = phosphorus_data%pot_solp(j) * (1. - nitrogen_data%pot_no3l(j) / control_data%nstep)

        ! Limit seepage into soil if profile is near field capacity
        yy = 0.
        if (water_state_data%sol_sw(j) / soil_data%sol_sumfc(j) < .5) then
          yy = 1.
        else if (water_state_data%sol_sw(j) / soil_data%sol_sumfc(j) < 1.) then
          yy = 1. - water_state_data%sol_sw(j) / soil_data%sol_sumfc(j)
        end if

        ! Calculate seepage into soil
        potsep = yy * soil_data%sol_k(1, j) * hydrology_data%potsa(j) * 240./control_data%nstep
        potsep = min(potsep, water_state_data%pot_vol(j))
        water_state_data%pot_vol(j) = water_state_data%pot_vol(j) - potsep
        water_flux_data%pot_seep(j)= water_flux_data%pot_seep(j)+ potsep

        water_state_data%sol_st(1, j) = water_state_data%sol_st(1, j) + potsep / topology_data%hru_ha(j) / 10.

        ! Redistribute water so that no layer exceeds maximum storage
        do ly = 1, soil_data%sol_nly(j)
          dg = 0.
          stmax = 0.
          excess = 0.
          if (ly == 1) then
            dg = soil_data%sol_z(ly, j)
          else
            dg = soil_data%sol_z(ly, j) - soil_data%sol_z(ly-1, j)
          end if
          stmax = soil_data%sol_por(ly, j) * dg
          if (water_state_data%sol_st(ly, j) <= stmax) exit
          excess = water_state_data%sol_st(ly, j) - stmax
          water_state_data%sol_st(ly, j) = stmax
          if (ly + 1 <= soil_data%sol_nly(j)) then
            water_state_data%sol_st(ly+1, j) = water_state_data%sol_st(ly+1, j) + excess
          end if
        end do

        ! Recompute total soil water
        water_state_data%sol_sw(j) = 0.
        do ly = 1, soil_data%sol_nly(j)
          water_state_data%sol_sw(j) = water_state_data%sol_sw(j) + water_state_data%sol_st(ly, j)
        end do

        ! Compute evaporation from water surface  NUBZ - I moved this before the if(pot_vol
        if (plant_data%laiday(j) < water_flux_data%evlai) then
          potev = (1. - plant_data%laiday(j) / water_flux_data%evlai) * water_flux_data%pet_day * water_flux_data%evpot(j)/ control_data%nstep
          potev = 10. * potev * hydrology_data%potsa(j)  ! Units mm => m^3
          potev = min(potev, water_state_data%pot_vol(j))
          water_state_data%pot_vol(j) = water_state_data%pot_vol(j) - potev

          water_flux_data%pot_evap(j)= water_flux_data%pot_evap(j) + potev
        end if

        if (output_data%iprint==3) then
          write (125, 2000)indices_data%i, j, indices_data%curyr, k, water_state_data%pot_vol(j), hydrology_data%potsa(j), spillo, potsep, &
            potev, water_state_data%sol_sw(j), water_flux_data%potpcpmm, water_flux_data%potflwi(j) / cnv, &
            sediment_data%potsedi(j) / topology_data%hru_ha(j), water_flux_data%potflwo, sediment_data%potsedo / topology_data%hru_ha(j)
        end if

        if (water_state_data%pot_vol(j) > 1.e-6) then
          ! Compute flow from surface inlet tile
          tileo = min(water_flux_data%pot_tile(j)/control_data%nstep, water_state_data%pot_vol(j))
          sumo = sumo + tileo
          water_flux_data%tile_out(j) = water_flux_data%tile_out(j) + tileo
          sedloss = sediment_data%pot_sed(j) * tileo / water_state_data%pot_vol(j)
          sedloss = min(sedloss, sediment_data%pot_sed(j))

          sediment_data%pot_sed(j) = sediment_data%pot_sed(j) - sedloss
          sediment_data%potsedo = sediment_data%potsedo + sedloss
          sediment_data%hhsedy(j, k) = sediment_data%hhsedy(j, k) + sedloss
          no3loss = nitrogen_data%pot_no3(j) *  tileo / water_state_data%pot_vol(j)
          no3loss = min(no3loss, nitrogen_data%pot_no3(j))
          nitrogen_data%pot_no3(j) = nitrogen_data%pot_no3(j) - no3loss
          nitrogen_data%surqno3(j) = nitrogen_data%surqno3(j) + no3loss / topology_data%hru_ha(j)

          solploss = phosphorus_data%pot_solp(j) *  tileo / water_state_data%pot_vol(j)
          solploss = min(solploss, phosphorus_data%pot_solp(j))
          phosphorus_data%pot_solp(j) = phosphorus_data%pot_solp(j) - solploss
          phosphorus_data%surqsolp(j) = phosphorus_data%surqsolp(j) + solploss / topology_data%hru_ha(j)
          orgnloss = nitrogen_data%pot_orgn(j) *  tileo / water_state_data%pot_vol(j)
          orgnloss = min(orgnloss, nitrogen_data%pot_orgn(j))
          nitrogen_data%pot_orgn(j) = nitrogen_data%pot_orgn(j) - orgnloss
          nitrogen_data%sedorgn(j) = nitrogen_data%sedorgn(j) + orgnloss / topology_data%hru_ha(j)
          orgploss = phosphorus_data%pot_orgp(j) *  tileo / water_state_data%pot_vol(j)
          orgploss = min(orgploss, phosphorus_data%pot_orgp(j))
          phosphorus_data%pot_orgp(j) = phosphorus_data%pot_orgp(j) - orgploss
          phosphorus_data%sedorgp(j) = phosphorus_data%sedorgp(j) + orgploss / topology_data%hru_ha(j)

          minpsloss = phosphorus_data%pot_mps(j) *  tileo / water_state_data%pot_vol(j)
          minpsloss = min(minpsloss, phosphorus_data%pot_mps(j))
          phosphorus_data%pot_mps(j) = phosphorus_data%pot_mps(j) - minpsloss
          phosphorus_data%sedminps(j) = phosphorus_data%sedminps(j) + minpsloss / topology_data%hru_ha(j)

          minpaloss = phosphorus_data%pot_mpa(j) *  tileo / water_state_data%pot_vol(j)
          minpaloss = min(minpaloss, phosphorus_data%pot_mpa(j))
          phosphorus_data%pot_mpa(j) = phosphorus_data%pot_mpa(j) - minpaloss
          phosphorus_data%sedminpa(j) = phosphorus_data%sedminpa(j) + minpaloss / topology_data%hru_ha(j)

          sanloss = sediment_data%pot_san(j) *  tileo / water_state_data%pot_vol(j)
          sediment_data%pot_san(j) = sediment_data%pot_san(j) - sanloss
          sediment_data%potsano = sediment_data%potsano + sanloss
          sediment_data%sanyld(j) = sediment_data%sanyld(j) + sanloss

          silloss = sediment_data%pot_sil(j) *  tileo / water_state_data%pot_vol(j)
          sediment_data%pot_sil(j) = sediment_data%pot_sil(j) - silloss

          sediment_data%potsilo = sediment_data%potsilo + silloss
          sediment_data%silyld(j) = sediment_data%silyld(j) + silloss

          claloss = sediment_data%pot_cla(j) *  tileo / water_state_data%pot_vol(j)
          sediment_data%pot_cla(j) = sediment_data%pot_cla(j) - claloss
          sediment_data%potclao = sediment_data%potclao + claloss
          sediment_data%clayld(j) = sediment_data%clayld(j) + claloss

          sagloss = sediment_data%pot_sag(j) *  tileo / water_state_data%pot_vol(j)
          sediment_data%pot_sag(j) = sediment_data%pot_sag(j) - sagloss
          sediment_data%potsago = sediment_data%potsago + sagloss
          sediment_data%sagyld(j) = sediment_data%sagyld(j) + sagloss

          lagloss = sediment_data%pot_lag(j) *  tileo / water_state_data%pot_vol(j)
          sediment_data%pot_lag(j) = sediment_data%pot_lag(j) - lagloss
          sediment_data%potlago = sediment_data%potlago + lagloss
          sediment_data%lagyld(j) = sediment_data%lagyld(j) + lagloss
          ! Track loadings removed via tile flow
          sediment_data%tile_sedo(j)= sediment_data%tile_sedo(j)+ sedloss
          nitrogen_data%tile_no3o(j)= nitrogen_data%tile_no3o(j)+ no3loss
          phosphorus_data%tile_solpo(j)= phosphorus_data%tile_solpo(j)+ solploss
          nitrogen_data%tile_orgno(j)= nitrogen_data%tile_orgno(j)+ orgnloss
          phosphorus_data%tile_orgpo(j)= phosphorus_data%tile_orgpo(j)+ orgploss
          phosphorus_data%tile_minpso(j)= phosphorus_data%tile_minpso(j)+ minpsloss
          phosphorus_data%tile_minpao(j)= phosphorus_data%tile_minpao(j)+ minpaloss

          if (water_state_data%pot_vol(j) > 0. .and. hydrology_data%potsa(j) > 0.0) then
            water_flux_data%potpcpmm = weather_data%rainsub(j, k)
            water_flux_data%potevmm = potev / hydrology_data%potsa(j) / 10.
            water_flux_data%potsepmm = potsep / hydrology_data%potsa(j) / 10.
            water_flux_data%potflwo = sumo / hydrology_data%potsa(j) / 10.
          end if

          water_state_data%pot_vol(j) = water_state_data%pot_vol(j) - tileo
          water_flux_data%hhqday(k) = water_flux_data%hhqday(k) + tileo / cnv
        end if
      end if
    end do

    ! Summary calculations
    if (indices_data%curyr > control_data%nyskip) then
      potmm = 0.
      if (water_state_data%pot_vol(j) > 0. .and. hydrology_data%potsa(j) > 0.0) then
        potmm = water_state_data%pot_vol(j) / hydrology_data%potsa(j) / 10.

      end if
      water_flux_data%spadyo = water_flux_data%spadyo + water_flux_data%potflwo * topology_data%hru_dafr(j)
      water_flux_data%spadyev = water_flux_data%spadyev + water_flux_data%potevmm * topology_data%hru_dafr(j)
      water_flux_data%spadysp = water_flux_data%spadysp + water_flux_data%potsepmm * topology_data%hru_dafr(j)
      water_flux_data%spadyrfv = water_flux_data%spadyrfv + water_flux_data%potpcpmm * topology_data%hru_dafr(j)

    end if

    return
    1000 format (1x, i4, 2x, 9(f8.2, 2x))
    2000 format (4i4, 11f10.2)
  end subroutine potholehr
end module swat_potholehr_kernel
