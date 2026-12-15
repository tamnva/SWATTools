module swat_virtual_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_distrib_bmps_kernel, only: distributed_bmps
  use swat_hruday_kernel, only: hruday
  use swat_impndday_kernel, only: impndday
  use swat_subday_kernel, only: subday
  use swat_tair_kernel, only: tair
  use swat_temparms_kernel, only: temparms
  use parm, only: bacteria_data, carbon_data, conservation_data, control_data, hydrology_data, &
    & indices_data, management_data, nitrogen_data, output_data, pesticide_data, phosphorus_data, &
    & salinity_data, sediment_data, septic_data, soil_data, topology_data, water_flux_data, &
    & water_quality_data, water_state_data, weather_data
  implicit none
  private
  public :: virtual
contains

  subroutine virtual

    !> @brief This subroutine summarizes data for subbasins with multiple HRUs and Prints the daily output.hru file
    !!
    !! @param[in] bacteria_data%bactrolp
    !!     less persistent bacteria transported to main channel with surface runoff (units: #
    !!     cfu/m^2)
    !! @param[in] bacteria_data%bactrop
    !!     persistent bacteria transported to main channel with surface runoff (units: # cfu/m^2)
    !! @param[in] bacteria_data%bactsedlp
    !!     less persistent bacteria transported with sediment in surface runoff (units: # cfu/m^2)
    !! @param[in] bacteria_data%bactsedp
    !!     persistent bacteria transported with sediment in surface runoff (units: # cfu/m^2)
    !! @param[in] water_quality_data%cbodu(:)
    !!     carbonaceous biological oxygen demand of surface runoff on current day in HRU (units:
    !!     mg/L)
    !! @param[in] water_quality_data%chl_a(:)
    !!     chlorophyll-a concentration in runoff on current day in HRU hydrology_data%cklsp(:) |
    !!     (units: microgram/L)
    !! @param[in] indices_data%curyr
    !!     current year of simulation
    !! @param[in] topology_data%da_ha
    !!     area of watershed in hectares (units: ha)
    !! @param[in] water_quality_data%doxq(:)
    !!     dissolved oxygen concentration in the surface runoff on current day in HRU (units: mg/L)
    !! @param[in] water_flux_data%etday
    !!     actual amount of evapotranspiration that occurs on day in HRU (units: mm H2O)
    !! @param[in] water_flux_data%gw_q(:)
    !!     groundwater contribution to streamflow from HRU on current day (units: mm H2O)
    !! @param[in] water_flux_data%hhqday(:)
    !!     surface runoff for the hour in HRU (units: mm H2O)
    !! @param[in] topology_data%hru_fr(:)
    !!     fraction of watershed area in HRU
    !! @param[in] topology_data%hru_fr(:)
    !!     fraction of subbasin area in HRU
    !! @param[in] topology_data%hru_ha(:)
    !!     area of HRU in hectares (units: ha)
    !! @param[in] control_data%ievent
    !!     rainfall/runoff code 0 daily rainfall/curve number technique 1 sub-daily
    !!     rainfall/Green&Ampt/hourly routing 3 sub-daily rainfall/Green&Ampt/hourly routing
    !! @param[in] topology_data%ihout
    !!     hydrograph storage location number for subbasin
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] topology_data%inum1
    !!     subbasin number
    !! @param[in] output_data%iprint
    !!     print code: 0 monthly 1 daily 2 annually
    !! @param[in] pesticide_data%irtpest
    !!     the sequence number of the pesticide type in NPNO(:) which is to be routed through the
    !!     watershed
    !! @param[in] nitrogen_data%latno3(:)
    !!     amount of NO3-N in lateral flow in HRU for the day (units: kg N/ha)
    !! @param[in] phosphorus_data%minpgw(:)
    !!     soluble P loading to reach in groundwater (units: kg P/ha)
    !! @param[in] mp
    !!     maximum number of pesticides used in watershed
    !! @param[in] topology_data%mvaro
    !!     max number of variables routed through the reach
    !! @param[in] nitrogen_data%no3gw(:)
    !!     nitrate loading to reach in groundwater (units: kg N/ha)
    !! @param[in] control_data%nyskip
    !!     number of years to skip output summarization and printing
    !! @param[in] hydrology_data%peakr
    !!     peak runoff rate (units: m^3/s)
    !! @param[in] water_flux_data%pet_day
    !!     potential evapotranspiration for day in HRU (units: mm H2O)
    !! @param[in] weather_data%precipday
    !!     amount of water reaching soil surface (units: mm H2O)
    !! @param[in] water_flux_data%qday
    !!     surface runoff loading to main channel for day in HRU (units: mm H2O)
    !! @param[in] water_flux_data%qdfr
    !!     fraction of water yield that is surface runoff
    !! @param[in] water_flux_data%qdr(:)
    !!     total amount of water entering main channel from HRU for the day (units: mm H2O)
    !! @param[in] pesticide_data%hrupstd(:,1,:)
    !!     amount of pesticide type in surface runoff contribution to stream from HRU on day (in
    !!     solution) (units: mg pst)
    !! @param[in] pesticide_data%hrupstd(:,2,:)
    !!     amount of pesticide type in surface runoff contribution to stream from HRU on day (sorbed
    !!     to sediment) (units: mg pst)
    !! @param[in] phosphorus_data%sedminpa(:)
    !!     amount of active mineral phosphorus sorbed to sediment in surface runoff in HRU for day
    !!     (units: kg P/ha)
    !! @param[in] phosphorus_data%sedminps(:)
    !!     amount of stable mineral phosphorus sorbed to sediment in surface runoff in HRU for day
    !!     (units: kg P/ha)
    !! @param[in] nitrogen_data%sedorgn(:)
    !!     amount of organic nitrogen in surface runoff in HRU for the day (units: kg N/ha)
    !! @param[in] phosphorus_data%sedorgp(:)
    !!     amount of organic phosphorus in surface runoff in HRU for the day (units: kg P/ha)
    !! @param[in] sediment_data%sedyld(:)
    !!     daily soil loss caused by water erosion (units: metric tons)
    !! @param[in] septic_data%sepbtm(:)
    !!     seepage leaving the bottom of the soil profile on day in HRU (units: mm H2O)
    !! @param[in] water_flux_data%snomlt
    !!     amount of water in snow melt for the day in HRU (units: mm H2O)
    !! @param[in] phosphorus_data%sol_actp(:,:)
    !!     amount of phosphorus stored in the active mineral phosphorus pool (units: kg P/ha)
    !! @param[in] nitrogen_data%sol_aorgn(1,:)
    !!     amount of nitrogen stored in the active organic (humic) nitrogen pool in first soil layer
    !!     of HRU (units: kg N/ha)
    !! @param[in] soil_data%sol_bd(1,:)
    !!     bulk density of top soil layer in HRU (units: Mg/m^3)
    !! @param[in] nitrogen_data%sol_fon(1,:)
    !!     amount of nitrogen stored in the fresh organic (residue) pool in first soil layer of HRU
    !!     (units: kg N/ha)
    !! @param[in] phosphorus_data%sol_fop(1,:)
    !!     amount of phosphorus stored in the fresh organic (residue) pool in first soil layer of
    !!     HRU (units: kg P/ha)
    !! @param[in] nitrogen_data%sol_orgn(1,:)
    !!     amount of nitrogen stored in the stable organic N pool in first soil layer of HRU (units:
    !!     kg N/ha)
    !! @param[in] phosphorus_data%sol_orgp(1,:)
    !!     amount of phosphorus stored in the organic P pool in first soil layer of HRU (units: kg
    !!     P/ha)
    !! @param[in] pesticide_data%sol_pst(:,:,1)
    !!     amount of pesticide in first soil layer in HRU (units: kg/ha)
    !! @param[in] phosphorus_data%sol_stap(1,:)
    !!     amount of phosphorus in the soil layer stored in the stable mineral phosphorus pool
    !!     (units: kg P/ha)
    !! @param[in] water_state_data%sol_sw(:)
    !!     amount of water in soil profile in HRU (units: mm H2O)
    !! @param[in] water_quality_data%soxy
    !!     saturation dissolved oxygen concentration (units: mg/L)
    !! @param[in] topology_data%sub_fr(:)
    !!     fraction of watershed area in subbasin
    !! @param[in] water_flux_data%subp(:)
    !!     precipitation for the day in HRU (units: mm H2O)
    !! @param[in] water_flux_data%surfq(:)
    !!     amount of water in surface runoff generated on day in HRU (units: mm H2O)
    !! @param[in] nitrogen_data%surqno3(:)
    !!     amount of NO3-N in surface runoff in HRU for the day (units: kg N/ha)
    !! @param[in] phosphorus_data%surqsolp(:)
    !!     amount of soluble phosphorus in surface runoff in HRU for the day (units: kg P/ha)
    !! @param[in] water_flux_data%tloss
    !!     amount of water removed from surface runoff via transmission losses on day in HRU (units:
    !!     mm H2O)
    !! @param[in] weather_data%tmpav(:)
    !!     average air temperature on current day in HRU (units: deg C)
    !! @param[out] weather_data%aird(:)
    !!     amount of water applied to HRU on current day (units: mm H2O)
    !! @param[out] management_data%deepirr(:)
    !!     amount of water removed from deep aquifer for irrigation (units: mm H2O)
    !! @param[out] hydrology_data%ovrlnd(:)
    !!     amount of overland flow onto HRU on day (units: mm H2O)
    !! @param[out] water_flux_data%potflwi(:)
    !!     water entering pothole on day (units: m^3 H2O)
    !! @param[out] sediment_data%potsedi(:)
    !!     sediment entering pothole on day (units: metric tons)
    !! @param[out] management_data%shallirr(:)
    !!     amount of water removed from shallow aquifer for irrigation (units: mm H2O)
    !! @param[out] hydrology_data%shyd(1,:)
    !!     water (units: m^3 H2O)
    !! @param[out] hydrology_data%shyd(2,:)
    !!     sediment or suspended solid load (units: metric tons)
    !! @param[out] hydrology_data%shyd(3,:)
    !!     organic nitrogen (units: kg N)
    !! @param[out] hydrology_data%shyd(4,:)
    !!     organic phosphorus (units: kg P)
    !! @param[out] hydrology_data%shyd(5,:)
    !!     nitrate (units: kg N)
    !! @param[out] hydrology_data%shyd(6,:)
    !!     soluble phosphorus (units: kg P)
    !! @param[out] hydrology_data%shyd(7,:)
    !!     soluble pesticides (units: kg P)
    !! @param[out] hydrology_data%shyd(8,:)
    !!     sorbed pesticides (units: kg P)
    !! @param[out] soil_data%sub_bd(:)
    !!     average bulk density for top 10 mm of soil in subbasin (units: Mg/m^3)
    !! @param[out] nitrogen_data%sub_gwno3(:)
    !!     nitrate loading in groundwater from subbasin (units: kg N/ha)
    !! @param[out] sub_gwminp(:)
    !!     soluble P loading in groundwater from subbasin (units: kg N/ha)
    !! @param[out] phosphorus_data%sub_minp(:)
    !!     amount of phosphorus stored in all mineral pools sorbed to sediment (units: kg P/ha)
    !! @param[out] output_data%submono(1,:)
    !!     precipitation in subbasin for month (units: mm H2O)
    !! @param[out] output_data%submono(2,:)
    !!     snow melt in subbasin for month (units: mm H2O)
    !! @param[out] output_data%submono(3,:)
    !!     surface runoff loading in subbasin for month (units: mm H2O)
    !! @param[out] output_data%submono(4,:)
    !!     water yield from subbasin for month (units: mm H2O)
    !! @param[out] output_data%submono(5,:)
    !!     potential evapotranspiration in subbasin for month (units: mm H2O)
    !! @param[out] output_data%submono(6,:)
    !!     actual evapotranspiration in subbasin for month (units: mm H2O)
    !! @param[out] output_data%submono(7,:)
    !!     sediment yield from subbasin for month (units: metric tons/ha)
    !! @param[out] output_data%submono(8,:)
    !!     organic N loading from subbasin for month (units: kg N/ha)
    !! @param[out] output_data%submono(9,:)
    !!     organic P loading from subbasin for month (units: kg P/ha)
    !! @param[out] output_data%submono(10,:)
    !!     NO3 loading from surface runoff in subbasin for month (units: kg N/ha)
    !! @param[out] output_data%submono(11,:)
    !!     soluble P loading from subbasin for month (units: kg P/ha)
    !! @param[out] output_data%submono(12,:)
    !!     groundwater loading from subbasin for month (units: mm H2O)
    !! @param[out] output_data%submono(13,:)
    !!     percolation out of soil profile in subbasin for month (units: mm H2O)
    !! @param[out] output_data%submono(14,:)
    !!     loading to reach of mineral P attached to sediment from subbasin for month (units: kg
    !!     P/ha)
    !! @param[out] bacteria_data%sub_bactlp(:)
    !!     less persistent bacteria in surface runoff for day in subbasin (units: # cfu/m^2)
    !! @param[out] bacteria_data%sub_bactp(:)
    !!     persistent bacteria in surface runoff for day in subbasin (units: # cfu/m^2)
    !! @param[out] water_quality_data%sub_cbod(:)
    !!     carbonaceous biological oxygen demand on day for subbasin (units: kg O2)
    !! @param[out] water_quality_data%sub_chl(:)
    !!     chlorophyll-a in water yield on day in subbasin (units: kg chl-a)
    !! @param[out] water_quality_data%sub_dox(:)
    !!     dissolved oxygen loading on day for subbasin (units: kg O2)
    !! @param[out] water_flux_data%sub_etday(:)
    !!     actual evapotranspiration on day in subbasin (units: mm H2O)
    !! @param[out] water_flux_data%sub_gwq(:)
    !!     groundwater flow on day in subbasin (units: mm H2O)
    !! @param[out] sediment_data%sub_hhsedy(:,:)
    !!     sediment yield for the time step in subbasin (units: metric tons)
    !! @param[out] weather_data%sub_hhwtmp(:,:)
    !!     water temperature for the time step in subbasin (units: deg C)
    !! @param[out] nitrogen_data%sub_latno3(:)
    !!     NO3-N in lateral flow on day in subbasin (units: kg N/ha)
    !! @param[out] nitrogen_data%sub_no3(:)
    !!     NO3-N in surface runoff on day in subbasin (units: kg N/ha)
    !! @param[out] nitrogen_data%sub_orgn(:)
    !!     total organic N in first soil layer of subbasin (units: kg N/ha)
    !! @param[out] phosphorus_data%sub_orgp(:)
    !!     total organic P in first soil layer of subbasin (units: kg P/ha)
    !! @param[out] weather_data%sub_pet(:)
    !!     potential evapotranspiration for day in subbasin (units: mm H2O)
    !! @param[out] weather_data%sub_precip(:)
    !!     effective precipitation for the day in subbasin (units: mm H2O)
    !! @param[out] pesticide_data%sub_pst(:,:)
    !!     amount of pesticide type in forest soil layer in subbasin (units: kg pst/ha)
    !! @param[out] water_flux_data%sub_qd(:)
    !!     surface runoff loading to main channel on day in subbasin (units: mm H2O)
    !! @param[out] sediment_data%sub_sedpa(:)
    !!     amount of active mineral P attached to sediment removed in surface runoff on day in
    !!     subbasin (units: kg P/ha)
    !! @param[out] sediment_data%sub_sedps(:)
    !!     amount of stable mineral P attached to sediment removed in surface runoff on day in
    !!     subbasin (units: kg P/ha)
    !! @param[out] sediment_data%sub_sedy(:)
    !!     sediment yield for the day in subbasin (units: metric tons)
    !! @param[out] water_flux_data%sub_sep(:)
    !!     seepage from bottom of soil profile on day in subbasin (units: mm H2O)
    !! @param[out] water_state_data%sub_snom(:)
    !!     snow melt on day in subbasin (units: mm H2O)
    !! @param[out] phosphorus_data%sub_solp(:)
    !!     soluble P in surface runoff on day in subbasin (units: kg P/ha)
    !! @param[out] pesticide_data%sub_solpst(:)
    !!     pesticide in solution in surface runoff on day in subbasin (units: mg pst)
    !! @param[out] pesticide_data%sub_sorpst(:)
    !!     pesticide sorbed to sediment in surface runoff on day in subbasin (units: mg pst)
    !! @param[out] water_flux_data%sub_subp(:)
    !!     precipitation for day in subbasin (units: mm H2O)
    !! @param[out] soil_data%sub_sumfc(:)
    !!     amount of water in soil at field capacity in subbasin (units: mm H2O)
    !! @param[out] water_flux_data%sub_surfq(:)
    !!     surface runoff generated on day in subbasin (units: mm H2O)
    !! @param[out] water_state_data%sub_sw(:)
    !!     amount of water in soil in subbasin (units: mm H2O)
    !! @param[out] water_flux_data%sub_tran(:)
    !!     transmission losses for day in subbasin (units: mm H2O)
    !! @param[out] conservation_data%sub_ubnrunoff(:,:)
    !!     surface runoff from urban impervious cover in subbasin (units: mm H2O)
    !! @param[out] sediment_data%sub_ubntss(:,:)
    !!     TSS loading from urban impervious cover in subbasin (units: metric tons)
    !! @param[out] water_flux_data%sub_wyld(:)
    !!     water yield on day in subbasin (units: mm H2O)
    !! @param[out] nitrogen_data%sub_yorgn(:)
    !!     organic N in surface runoff on day in subbasin (units: kg N/ha)
    !! @param[out] phosphorus_data%sub_yorgp(:)
    !!     organic P in surface runoff on day in subbasin (units: kg P/ha)
    !! @param[out] conservation_data%ubnrunoff(:)
    !!     surface runoff from urban impervious cover (units: mm H2O)
    !! @param[out] sediment_data%ubntss(:)
    !!     TSS loading from urban impervious cover (units: metric tons)
    !! @param[out] hydrology_data%varoute(1,:)
    !!     temperature (units: deg C)
    !! @param[out] hydrology_data%varoute(2,:)
    !!     water (units: m^3 H2O)
    !! @param[out] hydrology_data%varoute(3,:)
    !!     sediment or suspended solid load (units: metric tons)
    !! @param[out] hydrology_data%varoute(4,:)
    !!     organic nitrogen (units: kg N)
    !! @param[out] hydrology_data%varoute(5,:)
    !!     organic phosphorus (units: kg P)
    !! @param[out] hydrology_data%varoute(6,:)
    !!     nitrate (units: kg N)
    !! @param[out] hydrology_data%varoute(7,:)
    !!     mineral phosphorus (units: kg P)
    !! @param[out] hydrology_data%varoute(11,:)
    !!     pesticide in solution (units: mg pst)
    !! @param[out] hydrology_data%varoute(12,:)
    !!     pesticide sorbed to sediment (units: mg pst)
    !! @param[out] hydrology_data%varoute(13,:)
    !!     chlorophyll-a (units: kg)
    !! @param[out] hydrology_data%varoute(16,:)
    !!     carbonaceous biological oxygen demand (units: kg)
    !! @param[out] hydrology_data%varoute(17,:)
    !!     dissolved oxygen (units: kg)
    !! @param[out] hydrology_data%varoute(18,:)
    !!     persistent bacteria (units: # cfu/100ml)
    !! @param[out] hydrology_data%varoute(19,:)
    !!     less persistent bacteria hydrology_data%wcklsp(:) | (units: # cfu/100ml)
    !! @par Local definitions
    !! - cnv: conversion factor (mm/ha => m^3)
    !! - baseflw: difference in total loading and surface runoff loading (units: mm H2O)
    !! - ii: counter
    !! - j: HRU number
    !! - kk: counter
    !! - sb: subbasin number
    !! - sub_ha: area of subbasin in hectares (units: ha)
    !! - sub_hwyld(:): water yield from subbasin during hour (units: mm H2O)
    !! - weather_data%wtmp: temperature of water (units: deg C)
    !! @par Called routines
    !! - SWAT: hruday, impndday, subday
    !! - SWAT: alph, pkq, ysed, enrsb, pesty, orgn, psed
    !! - SWAT: Tair
    !!

    ! Local variables
    integer(int64) :: ib
    real(real64) :: ratio

    integer(int64) :: j, sb, kk, ii
    real(real64) :: cnv, sub_ha, baseflw, bf_fr, hr, precip_total
    real(real64) :: sub_hwyld(control_data%nstep), hqd(4*control_data%nstep), hsd(4*control_data%nstep), &
      hqdtst(control_data%nstep)  ! Hqd, hsd locally defined. J.Jeong 4/26/2009

    j = indices_data%ihru
    sb = topology_data%inum1
    cnv = topology_data%hru_ha(j) * 10.

    ! Write daily HRU output
    if ((output_data%iprint==1.or.output_data%iprint==3) .and. indices_data%curyr > control_data%nyskip) call hruday()
    if ((output_data%iprint==1.or.output_data%iprint==3) .and. indices_data%curyr > control_data%nyskip) call impndday()

    ! Sum HRU results for subbasin
    if (sb > 0) then
      ! Subbasin averages: water
      water_flux_data%sub_subp(sb) = water_flux_data%sub_subp(sb) + water_flux_data%subp(j) * topology_data%hru_fr(j)
      water_state_data%sub_snom(sb) = water_state_data%sub_snom(sb) + water_flux_data%snomlt * topology_data%hru_fr(j)
      weather_data%sub_pet(sb) = weather_data%sub_pet(sb) + water_flux_data%pet_day * topology_data%hru_fr(j)
      water_flux_data%sub_etday(sb) = water_flux_data%sub_etday(sb) + water_flux_data%etday * topology_data%hru_fr(j)
      soil_data%sub_sumfc(sb) = soil_data%sub_sumfc(sb) + soil_data%sol_sumfc(j) * topology_data%hru_fr(j)
      water_state_data%sub_sw(sb) = water_state_data%sub_sw(sb) + water_state_data%sol_sw(j) * topology_data%hru_fr(j)
      water_flux_data%sub_sep(sb) = water_flux_data%sub_sep(sb) + septic_data%sepbtm(j) * topology_data%hru_fr(j)
      water_flux_data%sub_qd(sb) = water_flux_data%sub_qd(sb) + water_flux_data%qday * topology_data%hru_fr(j)
      water_flux_data%sub_gwq(sb) = water_flux_data%sub_gwq(sb) + water_flux_data%gw_q(j) * topology_data%hru_fr(j)
      water_flux_data%sub_gwq_d(sb) = water_flux_data%sub_gwq_d(sb) + water_flux_data%gw_qdeep(j) * topology_data%hru_fr(j)
      water_flux_data%sub_wyld(sb) = water_flux_data%sub_wyld(sb) + water_flux_data%qdr(j) * topology_data%hru_fr(j)
      water_flux_data%sub_latq(sb) = water_flux_data%sub_latq(sb) + water_flux_data%latq(j) * topology_data%hru_fr(j)
      water_flux_data%sub_subp_dt(sb, :) = water_flux_data%sub_subp_dt(sb, :) + weather_data%rainsub(j, :) * topology_data%hru_fr(j)  ! Urban modeling by J.Jeong

      ! Subbasin averages: sub-daily water for URBAN MODELING
      if (control_data%ievent>0) then
        do ii = 1, control_data%nstep  ! Step Oct. 18, 2007

          if (conservation_data%bmpdrain(j)==1) then
            ! Urban HRUs where runoff drains to bmps
            conservation_data%sub_ubnrunoff(sb, ii) = conservation_data%sub_ubnrunoff(sb, ii) &
              + (water_flux_data%hhqday(ii) + conservation_data%ubnrunoff(ii)) * topology_data%hru_fr(j)  ! J.Jeong
            if (conservation_data%sub_ubnrunoff(sb, ii) < 1.e-20) conservation_data%sub_ubnrunoff(sb, ii) = 0.
            sediment_data%sub_ubntss(sb, ii) = sediment_data%sub_ubntss(sb, ii) &
              + (sediment_data%hhsedy(j, ii) + sediment_data%ubntss(ii)) * topology_data%hru_fr(j)  ! J.Jeong
            if (sediment_data%sub_ubntss(sb, ii) < 1.e-20) sediment_data%sub_ubntss(sb, ii) = 0.
          else
            ! Urban/non-urban HRUs that do not make runoff to BMPs
            water_flux_data%sub_hhqd(sb, ii) = water_flux_data%sub_hhqd(sb, ii) &
              + (water_flux_data%hhqday(ii) + conservation_data%ubnrunoff(ii)) * topology_data%hru_fr(j)
            if (water_flux_data%sub_hhqd(sb, ii) < 1.e-20) water_flux_data%sub_hhqd(sb, ii) = 0.
            sediment_data%sub_hhsedy(sb, ii) = sediment_data%sub_hhsedy(sb, ii) &
              + (sediment_data%hhsedy(j, ii) + sediment_data%ubntss(ii)) * topology_data%hru_fr(j)
            if (sediment_data%sub_hhsedy(sb, ii) < 1.e-20) sediment_data%sub_hhsedy(sb, ii) = 0.
          end if
          ! Air temperature
          hr = ii * control_data%idt / 60.
          weather_data%sub_atmp(sb, ii) = weather_data%sub_atmp(sb, ii) + tair(hr, j) * topology_data%hru_fr(j)
        end do
      end if

      ! Subbasin averages: sediment
      sediment_data%sub_sedy(sb) = sediment_data%sub_sedy(sb) + sediment_data%sedyld(j)
      sediment_data%sub_dsan(sb) = sediment_data%sub_dsan(sb) + sediment_data%sanyld(j)
      sediment_data%sub_dsil(sb) = sediment_data%sub_dsil(sb) + sediment_data%silyld(j)
      sediment_data%sub_dcla(sb) = sediment_data%sub_dcla(sb) + sediment_data%clayld(j)
      sediment_data%sub_dsag(sb) = sediment_data%sub_dsag(sb) + sediment_data%sagyld(j)
      sediment_data%sub_dlag(sb) = sediment_data%sub_dlag(sb) + sediment_data%lagyld(j)

      nitrogen_data%surqno3(j) = max(1.d-12, nitrogen_data%surqno3(j))
      nitrogen_data%latno3(j) = max(1.d-12, nitrogen_data%latno3(j))
      nitrogen_data%no3gw(j) = max(1.d-12, nitrogen_data%no3gw(j))
      phosphorus_data%surqsolp(j) = max(1.d-12, phosphorus_data%surqsolp(j))
      phosphorus_data%minpgw(j) = max(1.d-12, phosphorus_data%minpgw(j))
      nitrogen_data%sedorgn(j) = max(1.d-12, nitrogen_data%sedorgn(j))
      phosphorus_data%sedorgp(j) = max(1.d-12, phosphorus_data%sedorgp(j))
      phosphorus_data%sedminpa(j) = max(1.d-12, phosphorus_data%sedminpa(j))
      phosphorus_data%sedminps(j) = max(1.d-12, phosphorus_data%sedminps(j))

      ! Subbasin average:  salt Srini
      do ii = 1, 10
        if (salinity_data%bmp_salt(j) > 0) then
          management_data%iops = salinity_data%bmp_salt(j)  ! Kg = ppm*m^3/1000.
          salinity_data%sub_salt(ii, sb) = salinity_data%sub_salt(ii, sb) + salinity_data%sub_saltmo(sb, indices_data%i_mo) * &
            (salinity_data%sro_salt(management_data%iops, j, ii) * water_flux_data%qday + &
            salinity_data%slt_salt(management_data%iops, j, ii) * water_flux_data%latq(j) + &
            salinity_data%gw_salt(management_data%iops, j, ii) * water_flux_data%gw_q(j) + &
            salinity_data%tile_salt(management_data%iops, j, ii) * water_flux_data%qtile) * topology_data%hru_fr(j) / 1000.
        end if
      end do

      ! Subbasin averages: nutrients
      if (nitrogen_data%latno3(j) < 1.e-6) nitrogen_data%latno3(j) = 0.0
      nitrogen_data%sub_no3(sb) = nitrogen_data%sub_no3(sb) + nitrogen_data%surqno3(j) * topology_data%hru_fr(j)
      nitrogen_data%sub_latno3(sb) = nitrogen_data%sub_latno3(sb) + nitrogen_data%latno3(j) * topology_data%hru_fr(j)
      nitrogen_data%sub_tileno3(sb) = nitrogen_data%sub_tileno3(sb) + nitrogen_data%tileno3(j) * topology_data%hru_fr(j)
      phosphorus_data%sub_tilep(sb) = phosphorus_data%sub_tilep(sb) + phosphorus_data%tilep(j) * topology_data%hru_fr(j)
      water_flux_data%sub_tileq(sb) = water_flux_data%sub_tileq(sb) + water_flux_data%qtile * topology_data%hru_fr(j)  ! Jane f
      water_flux_data%sub_vaptile(sb) = water_flux_data%sub_vaptile(sb) + water_flux_data%vap_tile * topology_data%hru_fr(j)  ! Jane f
      nitrogen_data%sub_gwno3(sb) = nitrogen_data%sub_gwno3(sb) + nitrogen_data%no3gw(j) * topology_data%hru_fr(j)
      phosphorus_data%sub_solp(sb) = phosphorus_data%sub_solp(sb) + phosphorus_data%surqsolp(j) * topology_data%hru_fr(j)
      phosphorus_data%sub_gwsolp(sb) = phosphorus_data%sub_gwsolp(sb) + phosphorus_data%minpgw(j) * topology_data%hru_fr(j)
      nitrogen_data%sub_yorgn(sb) = nitrogen_data%sub_yorgn(sb) + nitrogen_data%sedorgn(j) * topology_data%hru_fr(j)
      phosphorus_data%sub_yorgp(sb) = phosphorus_data%sub_yorgp(sb) + phosphorus_data%sedorgp(j) * topology_data%hru_fr(j)
      sediment_data%sub_sedpa(sb) = sediment_data%sub_sedpa(sb) + phosphorus_data%sedminpa(j) * topology_data%hru_fr(j)
      sediment_data%sub_sedps(sb) = sediment_data%sub_sedps(sb) + phosphorus_data%sedminps(j) * topology_data%hru_fr(j)

      ! Subbasin averages: pesticides
      if (pesticide_data%irtpest > 0) then
        pesticide_data%sub_solpst(sb) = pesticide_data%sub_solpst(sb) + pesticide_data%hrupstd(pesticide_data%irtpest, 1, j) + &
          pesticide_data%hrupstd(pesticide_data%irtpest, 4, j)
        pesticide_data%sub_sorpst(sb) = pesticide_data%sub_sorpst(sb) + pesticide_data%hrupstd(pesticide_data%irtpest, 2, j)
      end if

      ! Subbasin averages: bacteria
      bacteria_data%sub_bactp(sb) = bacteria_data%sub_bactp(sb) + (bacteria_data%bactrop + bacteria_data%bactsedp) &
        * topology_data%hru_fr(j)
      bacteria_data%sub_bactlp(sb) = bacteria_data%sub_bactlp(sb) + (bacteria_data%bactrolp + bacteria_data%bactsedlp) &
        * topology_data%hru_fr(j)

      ! Subbasin averages: water quality indicators
      water_quality_data%sub_chl(sb) = water_quality_data%sub_chl(sb) + water_quality_data%chl_a(j) * (water_flux_data%qdr(j) * water_flux_data%qdfr * cnv) &
        * 1.e-6

      water_quality_data%sub_cbod(sb) = water_quality_data%sub_cbod(sb) + water_quality_data%cbodu(j) * (water_flux_data%qdr(j) * water_flux_data%qdfr * cnv) &
        * 1.e-3
      water_quality_data%sub_dox(sb) = water_quality_data%sub_dox(sb) + (water_quality_data%doxq(j) * (water_flux_data%qdr(j) * water_flux_data%qdfr * cnv) + &
        water_quality_data%soxy * (water_flux_data%qdr(j) * (1. - water_flux_data%qdfr) * cnv)) * 1.e-3
      ! Subbasin averages: water temperature
      ! Stefan and Preudhomme. 1993.  Stream temperature estimation
      ! From air temperature.  Water Res. Bull. p. 27-45
      call temparms()
      weather_data%sub_wtmp(sb) = weather_data%sub_wtmp(sb) + weather_data%wtmp * water_flux_data%qdr(j) * topology_data%hru_fr(j)

      ! Subbasin averages used in subbasin sediment calculations
      hydrology_data%wcklsp(sb) = hydrology_data%wcklsp(sb) + hydrology_data%cklsp(j) * topology_data%hru_fr(j)
      weather_data%sub_precip(sb) = weather_data%sub_precip(sb) + weather_data%precipday * topology_data%hru_fr(j)
      water_flux_data%sub_surfq(sb) = water_flux_data%sub_surfq(sb) + water_flux_data%surfq(j) * topology_data%hru_fr(j)
      water_flux_data%sub_tran(sb) = water_flux_data%sub_tran(sb) + water_flux_data%tloss * topology_data%hru_fr(j)
      soil_data%sub_bd(sb) = soil_data%sub_bd(sb) + soil_data%sol_bd(1, j) * topology_data%hru_fr(j)
      if (carbon_data%cswat == 0) then
        nitrogen_data%sub_orgn(sb) = nitrogen_data%sub_orgn(sb) + (nitrogen_data%sol_orgn(1, j) + &
          nitrogen_data%sol_aorgn(1, j) + nitrogen_data%sol_fon(1, j)) * topology_data%hru_fr(j)
      end if
      if (carbon_data%cswat == 1) then
        nitrogen_data%sub_orgn(sb) = nitrogen_data%sub_orgn(sb) + (carbon_data%sol_n(1, j) + nitrogen_data%sol_fon(1, j) + &
          carbon_data%sol_mn(1, j)) * topology_data%hru_fr(j)
      end if
      ! Add by zhang
      ! ======================
      if (carbon_data%cswat == 2) then
        nitrogen_data%sub_orgn(sb) = nitrogen_data%sub_orgn(sb) + (carbon_data%sol_lmn(1, j) + carbon_data%sol_lsn(1, j) + &
          carbon_data%sol_hpn(1, j)+carbon_data%sol_hsn(1, j)+carbon_data%sol_bmn(1, j)) * topology_data%hru_dafr(j)
      end if
      ! Add by zhang
      ! ======================
    end if
    ! End subbasin summarization calculations

    ! Perform subbasin level operations after processing last HRU in subbasin
    if (indices_data%iihru == topology_data%hrutot(sb)) then
      sub_ha = 0.
      sub_ha = topology_data%da_ha * topology_data%sub_fr(sb)

      ! Calculate subbasin average values for weighted parameters
      if (hydrology_data%subfr_nowtr(sb) > 1.e-6) then
        water_state_data%sub_snom(sb) = water_state_data%sub_snom(sb) / hydrology_data%subfr_nowtr(sb)
        soil_data%sub_sumfc(sb) = soil_data%sub_sumfc(sb) / hydrology_data%subfr_nowtr(sb)
        water_state_data%sub_sw(sb) = water_state_data%sub_sw(sb) / hydrology_data%subfr_nowtr(sb)
        water_flux_data%sub_sep(sb) = water_flux_data%sub_sep(sb) / hydrology_data%subfr_nowtr(sb)
        water_flux_data%sub_qd(sb) = water_flux_data%sub_qd(sb) / hydrology_data%subfr_nowtr(sb)
        water_flux_data%sub_gwq(sb) = water_flux_data%sub_gwq(sb) / hydrology_data%subfr_nowtr(sb)
        water_flux_data%sub_gwq_d(sb) = water_flux_data%sub_gwq_d(sb) / hydrology_data%subfr_nowtr(sb)
        water_flux_data%sub_wyld(sb) = water_flux_data%sub_wyld(sb) / hydrology_data%subfr_nowtr(sb)
        water_flux_data%sub_latq(sb) = water_flux_data%sub_latq(sb) / hydrology_data%subfr_nowtr(sb)
        water_flux_data%sub_tileq(sb) = water_flux_data%sub_tileq(sb) / hydrology_data%subfr_nowtr(sb)
      else
        water_state_data%sub_snom(sb) = 0.0
        soil_data%sub_sumfc(sb) = 0.0
        water_state_data%sub_sw(sb) = 0.0
        water_flux_data%sub_sep(sb) = 0.0
        water_flux_data%sub_qd(sb) = 0.0
        water_flux_data%sub_gwq(sb) = 0.0
        water_flux_data%sub_wyld(sb) = 0.0
        water_flux_data%sub_latq(sb) = 0.0
        water_flux_data%sub_tileq(sb) = 0.0
      end if

      !
      if (control_data%ievent > 0) then
        !
        ! Subdaily surface runoff, upland sediment for the subbasin
        !

        ! ----------------------------------------------------
        ! Simulate distributed urban BMPs in the subbasin
        call distributed_bmps()
        ! ----------------------------------------------------

        ! Add urban runoff and non-urban runoff
        water_flux_data%sub_hhqd(sb, 1:control_data%nstep) = water_flux_data%sub_hhqd(sb, 1:control_data%nstep) &
          + conservation_data%sub_ubnrunoff(sb, 1:control_data%nstep)
        sediment_data%sub_hhsedy(sb, 1:control_data%nstep) = sediment_data%sub_hhsedy(sb, 1:control_data%nstep) &
          + sediment_data%sub_ubntss(sb, 1:control_data%nstep)

        ! Route surface runoff in the subbasin
        hqd = 0.; hsd = 0.  ! Added on Oct. 22, 2007
        do ii = 1, control_data%nstep
          do ib = 1, topology_data%itb(sb)
            hqd(ib+ii-1) = hqd(ib+ii-1) + water_flux_data%sub_hhqd(sb, ii) * hydrology_data%uh(sb, ib)
            hsd(ib+ii-1) = hsd(ib+ii-1) + sediment_data%sub_hhsedy(sb, ii) * &
              hydrology_data%uh(sb, ib)
          end do
        end do

        do ii = 1, topology_data%itb(sb)
          hqd(ii) = hqd(ii) + hydrology_data%hqdsave(sb, ii)
          hsd(ii) = hsd(ii) + sediment_data%hsdsave(sb, ii)
        end do

        water_flux_data%sub_hhqd(sb, 1:control_data%nstep) = max(0., hqd(1:control_data%nstep))
        sediment_data%sub_hhsedy(sb, 1:control_data%nstep) = max(0., hsd(1:control_data%nstep))

        do ii = 1, topology_data%itb(sb)
          hydrology_data%hqdsave(sb, ii) = hqd(ii+control_data%nstep)  ! Save flow after midnight for next day J.Jeong 4/17/2009
          sediment_data%hsdsave(sb, ii) = hsd(ii+control_data%nstep)  ! Sediment. J.Jeong 4/22/2009
        end do
      end if



      if (water_flux_data%sub_wyld(sb) > 0.1) then
        weather_data%sub_wtmp(sb) = weather_data%sub_wtmp(sb) / water_flux_data%sub_wyld(sb)
      else
        weather_data%sub_wtmp(sb) = 0.0
      end if


      ! Assign reach loadings for subbasin
      ! Zero out hydrograph storage locations
      do ii = 1, topology_data%mvaro
        hydrology_data%varoute(ii, topology_data%ihout) = 0.
      end do

      ! Set values for different routing variables
      ! Storage locations set to zero are not currently used
      hydrology_data%varoute(1, topology_data%ihout) = weather_data%sub_wtmp(sb)  ! Wtmp
      hydrology_data%varoute(2, topology_data%ihout) = water_flux_data%sub_wyld(sb) * sub_ha * 10.  ! Qdr m3/d
      hydrology_data%varoute(3, topology_data%ihout) = sediment_data%sub_sedy(sb)  ! Sedyld
      hydrology_data%varoute(4, topology_data%ihout) = nitrogen_data%sub_yorgn(sb) * sub_ha  ! Sedorgn
      hydrology_data%varoute(5, topology_data%ihout) = (phosphorus_data%sub_yorgp(sb) + sediment_data%sub_sedps(sb) + &
        sediment_data%sub_sedpa(sb)) * sub_ha  ! Sedorgp & sedminps
      ! Sedorgp & sedminps
      hydrology_data%varoute(6, topology_data%ihout) = (nitrogen_data%sub_no3(sb) + nitrogen_data%sub_latno3(sb) + &
        nitrogen_data%sub_tileno3(sb) + nitrogen_data%sub_gwno3(sb)) * sub_ha  ! Surqno3 & latno3 & no3gw
      hydrology_data%varoute(7, topology_data%ihout) = (phosphorus_data%sub_solp(sb) + phosphorus_data%sub_gwsolp(sb) + phosphorus_data%sub_tilep(sb)) * sub_ha  ! Surqsolp & minpgw & sedminpa
      hydrology_data%varoute(8, topology_data%ihout) = 0.
      hydrology_data%varoute(9, topology_data%ihout) = 0.
      hydrology_data%varoute(10, topology_data%ihout) = 0.
      hydrology_data%varoute(11, topology_data%ihout) = pesticide_data%sub_solpst(sb)  ! Sol pst
      hydrology_data%varoute(12, topology_data%ihout) = pesticide_data%sub_sorpst(sb)  ! Sorb pst
      hydrology_data%varoute(13, topology_data%ihout) = water_quality_data%sub_chl(sb)  ! Chl_a
      hydrology_data%varoute(14, topology_data%ihout) = 0.  ! NH3
      hydrology_data%varoute(15, topology_data%ihout) = 0.  ! NO2
      hydrology_data%varoute(16, topology_data%ihout) = water_quality_data%sub_cbod(sb)  ! Cbodu
      hydrology_data%varoute(17, topology_data%ihout) = water_quality_data%sub_dox(sb)  ! Doxq & soxy
      if (hydrology_data%varoute(2, topology_data%ihout) > .1) then
        hydrology_data%varoute(18, topology_data%ihout) = bacteria_data%sub_bactp(sb) * sub_ha / hydrology_data%varoute(2, topology_data%ihout)  ! Cfu/100ml
        hydrology_data%varoute(19, topology_data%ihout) = bacteria_data%sub_bactlp(sb) * sub_ha / hydrology_data%varoute(2, topology_data%ihout)
      end if
      hydrology_data%varoute(20, topology_data%ihout) = 0.  ! Cmetal #1
      hydrology_data%varoute(21, topology_data%ihout) = 0.  ! Cmetal #2
      hydrology_data%varoute(22, topology_data%ihout) = 0.  ! Cmetal #3
      hydrology_data%varoute(23, topology_data%ihout) = sediment_data%sub_dsan(sb)  ! Detached sand
      hydrology_data%varoute(24, topology_data%ihout) = sediment_data%sub_dsil(sb)  ! Detached silt
      hydrology_data%varoute(25, topology_data%ihout) = sediment_data%sub_dcla(sb)  ! Detached clay
      hydrology_data%varoute(26, topology_data%ihout) = sediment_data%sub_dsag(sb)  ! Detached sml ag
      hydrology_data%varoute(27, topology_data%ihout) = sediment_data%sub_dlag(sb)  ! Detached lrg ag
      hydrology_data%varoute(29, topology_data%ihout) = water_flux_data%sub_qd(sb) * sub_ha * 10.  ! Surface runoff
      hydrology_data%varoute(30, topology_data%ihout) = water_flux_data%sub_latq(sb) * sub_ha * 10.  ! Lateral flow
      hydrology_data%varoute(31, topology_data%ihout) = water_flux_data%sub_tileq(sb) * sub_ha * 10.  ! Tile flow
      hydrology_data%varoute(32, topology_data%ihout) = water_flux_data%sub_gwq(sb) * sub_ha * 10.  ! Groundwater flow
      do ii = 1, 10
        ! Hydrology_data%varoute(33+ii,ihout) = sub_salt(ii,sb)                !! Salt Srini
        hydrology_data%varoute(33+ii, topology_data%ihout) = salinity_data%sub_salt(ii, sb) * sub_ha * 10.  ! SS 6/10/21
      end do

      ! Varoute array has space for 43 different routing components

      ! Sum variables for hyd.out
      do ii = 1, 6
        hydrology_data%shyd(ii, topology_data%ihout) = hydrology_data%shyd(ii, topology_data%ihout) + hydrology_data%varoute(ii+1, topology_data%ihout)
      end do
      hydrology_data%shyd(7, topology_data%ihout) = hydrology_data%shyd(7, topology_data%ihout) + hydrology_data%varoute(11, topology_data%ihout)
      hydrology_data%shyd(8, topology_data%ihout) = hydrology_data%shyd(8, topology_data%ihout) + hydrology_data%varoute(12, topology_data%ihout)

      ! Sub-daily calculations
      if (control_data%ievent > 0) then
        ! Determine the daily total base flow
        baseflw = water_flux_data%sub_gwq(sb) + water_flux_data%sub_latq(sb) + water_flux_data%sub_tileq(sb)
        if (baseflw < 0.) baseflw = 0.

        ! Urban modeling by J.Jeong 4/23/2008
        ! Daily water yield is unevenly distributed over time
        ! Based on fractional rainfall of the day
        sub_hwyld = 0.
        precip_total = sum(weather_data%precipdt)
        do ii = 1, control_data%nstep
          if (baseflw>0.1 .and. precip_total>0.1) then
            bf_fr = management_data%bf_flg * weather_data%precipdt(ii+1) / precip_total + &
              (1. - management_data%bf_flg) * 1. / control_data%nstep
            sub_hwyld(ii) = water_flux_data%sub_hhqd(sb, ii) + baseflw * bf_fr
          else
            sub_hwyld(ii) = water_flux_data%sub_hhqd(sb, ii) + baseflw / control_data%nstep
          end if

          ! Water temperature, equation 2.3.13 in SWAT manual
          weather_data%sub_hhwtmp(sb, ii) = 5.0 + 0.75 * weather_data%sub_atmp(sb, ii)

        end do
        ! Assign reach loadings for subbasin
        ! Zero out hydrograph storage locations
        do kk = 1, control_data%nstep
          hydrology_data%hhvaroute(1:topology_data%mvaro, topology_data%ihout, kk) = 0.
        end do

        ! Set values for different routing variables
        ! Storage locations set to zero are not currently used
        do ii = 1, control_data%nstep
          ratio = 0.
          if (water_flux_data%sub_wyld(sb) > 1.e-3) &
            ratio = sub_hwyld(ii) / water_flux_data%sub_wyld(sb)
          if (sub_hwyld(ii) > 0.) then
            hydrology_data%hhvaroute(1, topology_data%ihout, ii) = weather_data%sub_hhwtmp(sb, ii)  ! Wtmp
            hydrology_data%hhvaroute(2, topology_data%ihout, ii) = sub_hwyld(ii) * sub_ha * 10.  ! Water
            hydrology_data%hhvaroute(3, topology_data%ihout, ii) = sediment_data%sub_hhsedy(sb, ii)  ! Sedyld
            hydrology_data%hhvaroute(4, topology_data%ihout, ii) = hydrology_data%varoute(4, topology_data%ihout) * ratio  ! Sedorgn
            hydrology_data%hhvaroute(5, topology_data%ihout, ii) = hydrology_data%varoute(5, topology_data%ihout) * ratio  ! Sedorgp
            hydrology_data%hhvaroute(6, topology_data%ihout, ii) = hydrology_data%varoute(6, topology_data%ihout) * ratio  ! No3
            hydrology_data%hhvaroute(7, topology_data%ihout, ii) = hydrology_data%varoute(7, topology_data%ihout) * ratio  ! Minp
            hydrology_data%hhvaroute(8, topology_data%ihout, ii) = 0.
            hydrology_data%hhvaroute(9, topology_data%ihout, ii) = 0.
            hydrology_data%hhvaroute(10, topology_data%ihout, ii) = 0.
            hydrology_data%hhvaroute(11, topology_data%ihout, ii) = hydrology_data%varoute(11, topology_data%ihout) * ratio  ! Sol pst
            hydrology_data%hhvaroute(12, topology_data%ihout, ii) = hydrology_data%varoute(12, topology_data%ihout) * ratio  ! Sorb pst
            hydrology_data%hhvaroute(13, topology_data%ihout, ii) = hydrology_data%varoute(13, topology_data%ihout) * ratio  ! Chl_a
            hydrology_data%hhvaroute(14, topology_data%ihout, ii) = 0.  ! NH3
            hydrology_data%hhvaroute(15, topology_data%ihout, ii) = 0.  ! NO2
            hydrology_data%hhvaroute(16, topology_data%ihout, ii) = hydrology_data%varoute(16, topology_data%ihout) * ratio  ! Cbodu
            hydrology_data%hhvaroute(17, topology_data%ihout, ii) = hydrology_data%varoute(17, topology_data%ihout) * ratio  ! Doxq & soxy
            hydrology_data%hhvaroute(18, topology_data%ihout, ii) = hydrology_data%varoute(18, topology_data%ihout)  ! Bactp
            hydrology_data%hhvaroute(19, topology_data%ihout, ii) = hydrology_data%varoute(19, topology_data%ihout)  ! Bactlp
            hydrology_data%hhvaroute(20, topology_data%ihout, ii) = 0.  ! Cmetal#1
            hydrology_data%hhvaroute(21, topology_data%ihout, ii) = 0.  ! Cmetal#2
            hydrology_data%hhvaroute(22, topology_data%ihout, ii) = 0.  ! Cmetal#3
          end if
          hydrology_data%qhy(ii, topology_data%ihout, hydrology_data%ihx(1))=hydrology_data%hhvaroute(2, topology_data%ihout, ii)/(hydrology_data%dthy * 3600.)  ! M3 -> m3/s Jaehak flood routing 2017
        end do
      end if

      ! Summary calculations
      if (indices_data%curyr > control_data%nyskip) then
        output_data%submono(1, sb) = output_data%submono(1, sb) + water_flux_data%sub_subp(sb)
        output_data%submono(2, sb) = output_data%submono(2, sb) + water_state_data%sub_snom(sb)
        output_data%submono(3, sb) = output_data%submono(3, sb) + water_flux_data%sub_qd(sb)
        output_data%submono(4, sb) = output_data%submono(4, sb) + water_flux_data%sub_wyld(sb)
        output_data%submono(5, sb) = output_data%submono(5, sb) + weather_data%sub_pet(sb)
        output_data%submono(6, sb) = output_data%submono(6, sb) + water_flux_data%sub_etday(sb)
        output_data%submono(7, sb) = output_data%submono(7, sb) + sediment_data%sub_sedy(sb) / sub_ha
        output_data%submono(8, sb) = output_data%submono(8, sb) + nitrogen_data%sub_yorgn(sb)
        output_data%submono(9, sb) = output_data%submono(9, sb) + phosphorus_data%sub_yorgp(sb)
        output_data%submono(10, sb) = output_data%submono(10, sb) + nitrogen_data%sub_no3(sb)
        output_data%submono(11, sb) = output_data%submono(11, sb) + phosphorus_data%sub_solp(sb)
        output_data%submono(12, sb) = output_data%submono(12, sb) + water_flux_data%sub_gwq(sb)
        output_data%submono(13, sb) = output_data%submono(13, sb) + water_flux_data%sub_sep(sb)
        output_data%submono(14, sb) = output_data%submono(14, sb) + sediment_data%sub_sedpa(sb) + sediment_data%sub_sedps(sb)
        output_data%submono(15, sb) = output_data%submono(15, sb) + water_flux_data%sub_latq(sb)
        output_data%submono(16, sb) = output_data%submono(16, sb) + nitrogen_data%sub_latno3(sb)
        output_data%submono(17, sb) = output_data%submono(17, sb) + nitrogen_data%sub_gwno3(sb)
        output_data%submono(18, sb) = output_data%submono(18, sb) + water_flux_data%sub_tileq(sb)  ! Jane f.
        output_data%submono(19, sb) = output_data%submono(19, sb) + nitrogen_data%sub_tileno3(sb)
        output_data%submono(20, sb) = output_data%submono(20, sb) + water_flux_data%sub_vaptile(sb)  ! Jane f.

        if (output_data%iprint == 1) call subday()
      end if
    end if

    ! Initialize irrigation/overland flow variables
    ! These variable must be initialized here because irrigation/overland
    ! Flow is performed in different command loops and the water used in
    ! Irrigation will not be reported in output files if the
    ! Variables are initialized in the regular place

    ! If rch or res sources reset aird here

    ! Srin's irrigation source by each application changes
    ! Management_data%irrsc(j) = irr_sc(nro(j),nirr(j),j)
    ! Srin's irrigation source by each application changes


    management_data%shallirr(j) = 0.
    management_data%deepirr(j) = 0.
    hydrology_data%ovrlnd(j) = 0.
    water_flux_data%potflwi(j) = 0.
    sediment_data%potsedi(j) = 0.
    sediment_data%potsani(j) = 0.
    sediment_data%potsili(j) = 0.
    sediment_data%potclai(j) = 0.
    sediment_data%potsagi(j) = 0.
    sediment_data%potlagi(j) = 0.
    ! End of day calculations
    weather_data%tmpavp(j) = 0.
    weather_data%tmpavp(j) = weather_data%tmpav(j)

    return
  end subroutine virtual
end module swat_virtual_kernel
