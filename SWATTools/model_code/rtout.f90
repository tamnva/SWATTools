module swat_rtout_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_temparms_kernel, only: temparms
  use parm, only: bacteria_data, control_data, hydrology_data, nitrogen_data, output_data, &
    & pesticide_data, phosphorus_data, salinity_data, sediment_data, topology_data, water_flux_data, &
    & water_quality_data, weather_data
  implicit none
  private
  public :: rtout
contains

  subroutine rtout

    !> @brief This subroutine summarizes data for reaches
    !!
    !! @param[in] nitrogen_data%ammonian(:)
    !!     ammonia concentration in reach (units: mg N/L)
    !! @param[in] pesticide_data%bury
    !!     loss of pesticide from active sediment layer by burial (units: mg pst)
    !! @param[in] sediment_data%ch_l2(:)
    !!     length of main channel (units: km)
    !! @param[in] hydrology_data%ch_w(2,:)
    !!     average width of main channel (units: m)
    !! @param[in] water_quality_data%chlora(:)
    !!     chlorophyll-a concentration in reach (units: mg chl-a/L)
    !! @param[in] pesticide_data%difus
    !!     diffusion of pesticide from sediment to reach (units: mg pst)
    !! @param[in] phosphorus_data%disolvp(:)
    !!     dissolved phosphorus concentration in reach (units: mg P/L)
    !! @param[in] bacteria_data%hbactlp(:)
    !!     less persistent bacteria in reach/outflow during hour (units: # cfu/100mL)
    !! @param[in] bacteria_data%hbactp(:)
    !!     persistent bacteria in reach/outflow during hour (units: # cfu/100mL)
    !! @param[in] water_quality_data%hbod(:)
    !!     carbonaceous biochemical oxygen demand in reach at end of hour (units: mg O2/L)
    !! @param[in] water_quality_data%hchla(:)
    !!     chlorophyll-a concentration in reach at end of hour (units: mg chl-a/L)
    !! @param[in] water_quality_data%hdisox(:)
    !!     dissolved oxygen concentration in reach at end of hour (units: mg O2/L)
    !! @param[in] nitrogen_data%hnh4(:)
    !!     ammonia concentration in reach at end of hour (units: mg N/L)
    !! @param[in] nitrogen_data%hno2(:)
    !!     nitrite concentration in reach at end of hour (units: mg N/L)
    !! @param[in] nitrogen_data%hno3(:)
    !!     nitrate concentration in reach at end of hour (units: mg N/L)
    !! @param[in] nitrogen_data%horgn(:)
    !!     organic nitrogen concentration in reach at end of hour (units: mg N/L)
    !! @param[in] phosphorus_data%horgp(:)
    !!     organic phosphorus concentration in reach at end of hour (units: mg P/L)
    !! @param[in] sediment_data%hsedyld(:)
    !!     sediment transported out of reach during hour (units: metric tons)
    !! @param[in] phosphorus_data%hsolp(:)
    !!     dissolved phosphorus concentration in reach at end of hour (units: mg P/L)
    !! @param[in] pesticide_data%hsolpst(:)
    !!     soluble pesticide concentration in outflow on day (units: mg pst/m^3)
    !! @param[in] pesticide_data%hsorpst(:)
    !!     sorbed pesticide concentration in outflow on day (units: mg pst/m^3)
    !! @param[in] hydrology_data%hrtwtr(:)
    !!     water leaving reach during hour (units: m^3 H2O)
    !! @param[in] control_data%ievent
    !!     rainfall/runoff code 0 daily rainfall/curve number technique 1 sub-daily
    !!     rainfall/Green&Ampt/hourly routing 3 sub-daily rainfall/Green&Ampt/hourly routing
    !! @param[in] topology_data%ihout
    !!     outflow hydrograph location
    !! @param[in] topology_data%inum1
    !!     reach number
    !! @param[in] topology_data%inum2
    !!     inflow hydrograph location
    !! @param[in] nitrogen_data%nitraten(:)
    !!     nitrate concentration in reach (units: mg N/L)
    !! @param[in] nitrogen_data%nitriten(:)
    !!     nitrite concentration in reach (units: mg N/L)
    !! @param[in] nitrogen_data%organicn(:)
    !!     organic nitrogen concentration in reach (units: mg N/L)
    !! @param[in] phosphorus_data%organicp(:)
    !!     organic phosphorus concentration in reach (units: mg P/L)
    !! @param[in] bacteria_data%rch_bactlp(:)
    !!     less persistent bacteria in reach/outflow at end of day (units: # cfu/100ml)
    !! @param[in] bacteria_data%rch_bactp(:)
    !!     persistent bacteria in reach/outflow at end of day (units: # cfu/100ml)
    !! @param[in] water_quality_data%rch_cbod(:)
    !!     carbonaceous biochemical oxygen demand in reach (units: mg O2/L)
    !! @param[in] water_quality_data%rch_dox(:)
    !!     dissolved oxygen concentration in reach (units: mg O2/L)
    !! @param[in] pesticide_data%reactb
    !!     amount of pesticide in sediment that is lost through reactions (units: mg pst)
    !! @param[in] pesticide_data%reactw
    !!     amount of pesticide in reach that is lost through reactions (units: mg pst)
    !! @param[in] pesticide_data%resuspst
    !!     amount of pesticide moving from sediment to reach due to resuspension (units: mg pst)
    !! @param[in] hydrology_data%rnum1
    !!     fraction of inflow that is overland flow
    !! @param[in] water_flux_data%rtevp
    !!     evaporation from reach on day (units: m^3 H2O)
    !! @param[in] water_flux_data%rttlc
    !!     transmission losses from reach on day (units: m^3 H2O)
    !! @param[in] hydrology_data%rtwtr
    !!     water leaving reach on day (units: m^3 H2O)
    !! @param[in] pesticide_data%sedpst_act(:)
    !!     depth of active sediment layer in reach for pesticide (units: m)
    !! @param[in] pesticide_data%sedpst_conc(:)
    !!     inital pesticide concentration in river bed sediment (units: mg/(m**3))
    !! @param[in] sediment_data%sedrch
    !!     sediment transported out of channel during time step (units: metric tons)
    !! @param[in] pesticide_data%setlpst
    !!     amount of pesticide moving from water to sediment due to settling (units: mg pst)
    !! @param[in] pesticide_data%solpesto
    !!     soluble pesticide concentration in outflow on day (units: mg pst/m^3)
    !! @param[in] pesticide_data%sorpesto
    !!     sorbed pesticide concentration in outflow on day (units: mg pst/m^3)
    !! @param[in] pesticide_data%volatpst
    !!     amount of pesticide in reach lost by volatilization (units: mg pst)
    !! @param[out] hydrology_data%hhvaroute(1,:,:)
    !!     temperature (units: deg C)
    !! @param[out] hydrology_data%hhvaroute(2,:,:)
    !!     water (units: m^3 H2O)
    !! @param[out] hydrology_data%hhvaroute(3,:,:)
    !!     sediment or suspended solid load (units: metric tons)
    !! @param[out] hydrology_data%hhvaroute(4,:,:)
    !!     organic nitrogen (units: kg N)
    !! @param[out] hydrology_data%hhvaroute(5,:,:)
    !!     organic phosphorus (units: kg P)
    !! @param[out] hydrology_data%hhvaroute(6,:,:)
    !!     nitrate (units: kg N)
    !! @param[out] hydrology_data%hhvaroute(7,:,:)
    !!     mineral phosphorus (units: kg P)
    !! @param[out] hydrology_data%hhvaroute(11,:,:)
    !!     pesticide in solution (units: mg pst)
    !! @param[out] hydrology_data%hhvaroute(12,:,:)
    !!     pesticide sorbed to sediment (units: mg pst)
    !! @param[out] hydrology_data%hhvaroute(13,:,:)
    !!     chlorophyll-a (units: kg)
    !! @param[out] hydrology_data%hhvaroute(16,:,:)
    !!     carbonaceous biological oxygen demand (units: kg)
    !! @param[out] hydrology_data%hhvaroute(17,:,:)
    !!     dissolved oxygen (units: kg)
    !! @param[out] hydrology_data%hhvaroute(18,:,:)
    !!     persistent bacteria (units: # cfu/100ml)
    !! @param[out] hydrology_data%hhvaroute(19,:,:)
    !!     less persistent bacteria (units: # cfu/100ml)
    !! @param[out] hydrology_data%hhvaroute(20,:,:)
    !!     conservative metal #1 (units: kg)
    !! @param[out] hydrology_data%hhvaroute(21,:,:)
    !!     conservative metal #2 (units: kg)
    !! @param[out] hydrology_data%hhvaroute(22,:,:)
    !!     conservative metal #3 (units: kg)
    !! @param[out] output_data%rchdy(1,:)
    !!     flow into reach on day (units: m^3/s)
    !! @param[out] output_data%rchdy(2,:)
    !!     flow out of reach on day (units: m^3/s)
    !! @param[out] output_data%rchdy(3,:)
    !!     evaporation from reach on day (units: m^3/s)
    !! @param[out] output_data%rchdy(4,:)
    !!     transmission losses from reach on day (units: m^3/s)
    !! @param[out] output_data%rchdy(5,:)
    !!     sediment transported into reach on day (units: metric tons)
    !! @param[out] output_data%rchdy(6,:)
    !!     sediment transported out of reach on day (units: metric tons)
    !! @param[out] output_data%rchdy(7,:)
    !!     sediment concentration in outflow (units: mg/L)
    !! @param[out] output_data%rchdy(8,:)
    !!     organic N transported into reach on day (units: kg N)
    !! @param[out] output_data%rchdy(9,:)
    !!     organic N transported out of reach on day (units: kg N)
    !! @param[out] output_data%rchdy(10,:)
    !!     organic P transported into reach on day (units: kg P)
    !! @param[out] output_data%rchdy(11,:)
    !!     organic P transported out of reach on day (units: kg P)
    !! @param[out] output_data%rchdy(12,:)
    !!     nitrate transported into reach on day (units: kg N)
    !! @param[out] output_data%rchdy(13,:)
    !!     nitrate transported out of reach on day (units: kg N)
    !! @param[out] output_data%rchdy(14,:)
    !!     ammonia transported into reach on day (units: kg N)
    !! @param[out] output_data%rchdy(15,:)
    !!     ammonia transported out of reach on day (units: kg N)
    !! @param[out] output_data%rchdy(16,:)
    !!     nitrite transported into reach on day (units: kg N)
    !! @param[out] output_data%rchdy(17,:)
    !!     nitrite transported out of reach on day (units: kg N)
    !! @param[out] output_data%rchdy(18,:)
    !!     soluble P transported into reach on day (units: kg P)
    !! @param[out] output_data%rchdy(19,:)
    !!     soluble P transported out of reach on day (units: kg P)
    !! @param[out] output_data%rchdy(20,:)
    !!     chlorophyll-a transported into reach on day (units: kg chla)
    !! @param[out] output_data%rchdy(21,:)
    !!     chlorophyll-a transported out of reach on day (units: kg chla)
    !! @param[out] output_data%rchdy(22,:)
    !!     CBOD transported into reach on day (units: kg O2)
    !! @param[out] output_data%rchdy(23,:)
    !!     CBOD transported out of reach on day (units: kg O2)
    !! @param[out] output_data%rchdy(24,:)
    !!     dissolved oxygen transported into reach on day (units: kg O2)
    !! @param[out] output_data%rchdy(25,:)
    !!     dissolved oxygen transported out of reach on day (units: kg O2)
    !! @param[out] output_data%rchdy(26,:)
    !!     soluble pesticide transported into reach on day (units: mg pst)
    !! @param[out] output_data%rchdy(27,:)
    !!     soluble pesticide transported out of reach on day (units: mg pst)
    !! @param[out] output_data%rchdy(28,:)
    !!     sorbed pesticide transported into reach on day (units: mg pst)
    !! @param[out] output_data%rchdy(29,:)
    !!     sorbed pesticide transported out of reach on day (units: mg pst)
    !! @param[out] output_data%rchdy(30,:)
    !!     amount of pesticide lost through reactions in reach on day (units: mg pst)
    !! @param[out] output_data%rchdy(31,:)
    !!     amount of pesticide lost through volatilization from reach on day (units: mg pst)
    !! @param[out] output_data%rchdy(32,:)
    !!     amount of pesticide settling out of reach to bed sediment on day (units: mg pst)
    !! @param[out] output_data%rchdy(33,:)
    !!     amount of pesticide resuspended from bed sediment to reach on day (units: mg pst)
    !! @param[out] output_data%rchdy(34,:)
    !!     amount of pesticide diffusing from reach to bed sediment on day (units: mg pst)
    !! @param[out] output_data%rchdy(35,:)
    !!     amount of pesticide in sediment layer lost through reactions on day (units: mg pst)
    !! @param[out] output_data%rchdy(36,:)
    !!     amount of pesticide in sediment layer lost through burial on day (units: mg pst)
    !! @param[out] output_data%rchdy(37,:)
    !!     amount of pesticide stored in river bed sediments (units: mg pst)
    !! @param[out] output_data%rchdy(38,:)
    !!     persistent bacteria transported out of reach on day (units: # cfu/100mL)
    !! @param[out] output_data%rchdy(39,:)
    !!     less persistent bacteria transported out of reach on day (units: # cfu/100mL)
    !! @param[out] output_data%rchdy(40,:)
    !!     amount of conservative metal #1 transported out of reach on day (units: kg)
    !! @param[out] output_data%rchdy(41,:)
    !!     amount of conservative metal #2 transported out of reach on day (units: kg)
    !! @param[out] output_data%rchdy(42,:)
    !!     amount of conservative metal #3 transported out of reach on day (units: kg)
    !! @param[out] output_data%rchmono(1,:)
    !!     flow into reach during month (units: m^3/s)
    !! @param[out] output_data%rchmono(2,:)
    !!     flow out of reach during month (units: m^3/s)
    !! @param[out] output_data%rchmono(3,:)
    !!     sediment transported into reach during month (units: metric tons)
    !! @param[out] output_data%rchmono(4,:)
    !!     sediment transported out of reach during month (units: metric tons)
    !! @param[out] output_data%rchmono(5,:)
    !!     sediment concentration in outflow during month (units: mg/L)
    !! @param[out] output_data%rchmono(6,:)
    !!     organic N transported into reach during month (units: kg N)
    !! @param[out] output_data%rchmono(7,:)
    !!     organic N transported out of reach during month (units: kg N)
    !! @param[out] output_data%rchmono(8,:)
    !!     organic P transported into reach during month (units: kg P)
    !! @param[out] output_data%rchmono(9,:)
    !!     organic P transported out of reach during month (units: kg P)
    !! @param[out] output_data%rchmono(10,:)
    !!     evaporation from reach during month (units: m^3/s)
    !! @param[out] output_data%rchmono(11,:)
    !!     transmission losses from reach during month (units: m^3/s)
    !! @param[out] output_data%rchmono(12,:)
    !!     conservative metal #1 transported out of reach during month (units: kg)
    !! @param[out] output_data%rchmono(13,:)
    !!     conservative metal #2 transported out of reach during month (units: kg)
    !! @param[out] output_data%rchmono(14,:)
    !!     conservative metal #3 transported out of reach during month (units: kg)
    !! @param[out] output_data%rchmono(15,:)
    !!     nitrate transported into reach during month (units: kg N)
    !! @param[out] output_data%rchmono(16,:)
    !!     nitrate transported out of reach during month (units: kg N)
    !! @param[out] output_data%rchmono(17,:)
    !!     soluble P transported into reach during month (units: kg P)
    !! @param[out] output_data%rchmono(18,:)
    !!     soluble P transported out of reach during month (units: kg P)
    !! @param[out] output_data%rchmono(19,:)
    !!     soluble pesticide transported into reach during month (units: mg pst)
    !! @param[out] output_data%rchmono(20,:)
    !!     soluble pesticide transported out of reach during month (units: mg pst)
    !! @param[out] output_data%rchmono(21,:)
    !!     sorbed pesticide transported into reach during month (units: mg pst)
    !! @param[out] output_data%rchmono(22,:)
    !!     sorbed pesticide transported out of reach during month (units: mg pst)
    !! @param[out] output_data%rchmono(23,:)
    !!     amount of pesticide lost through reactions in reach during month (units: mg pst)
    !! @param[out] output_data%rchmono(24,:)
    !!     amount of pesticide lost through volatilization from reach during month (units: mg pst)
    !! @param[out] output_data%rchmono(25,:)
    !!     amount of pesticide settling out of reach to bed sediment during month (units: mg pst)
    !! @param[out] output_data%rchmono(26,:)
    !!     amount of pesticide resuspended from bed sediment to reach during month (units: mg pst)
    !! @param[out] output_data%rchmono(27,:)
    !!     amount of pesticide diffusing from reach to bed sediment during month (units: mg pst)
    !! @param[out] output_data%rchmono(28,:)
    !!     amount of pesticide in sediment layer lost through reactions during month (units: mg pst)
    !! @param[out] output_data%rchmono(29,:)
    !!     amount of pesticide in sediment layer lost through burial during month (units: mg pst)
    !! @param[out] output_data%rchmono(30,:)
    !!     chlorophyll-a transported into reach during month (units: kg chla)
    !! @param[out] output_data%rchmono(31,:)
    !!     chlorophyll-a transported out of reach during month (units: kg chla)
    !! @param[out] output_data%rchmono(32,:)
    !!     ammonia transported into reach during month (units: kg N)
    !! @param[out] output_data%rchmono(33,:)
    !!     ammonia transported out of reach during month (units: kg N)
    !! @param[out] output_data%rchmono(34,:)
    !!     nitrite transported into reach during month (units: kg N)
    !! @param[out] output_data%rchmono(35,:)
    !!     nitrite transported out of reach during month (units: kg N)
    !! @param[out] output_data%rchmono(36,:)
    !!     CBOD transported into reach during month (units: kg O2)
    !! @param[out] output_data%rchmono(37,:)
    !!     CBOD transported out of reach during month (units: kg O2)
    !! @param[out] output_data%rchmono(38,:)
    !!     dissolved oxygen transported into reach during month (units: kg O2)
    !! @param[out] output_data%rchmono(39,:)
    !!     dissolved oxygen transported out of reach during month (units: kg O2)
    !! @param[out] output_data%rchmono(40,:)
    !!     persistent bacteria transported out of reach during month (units: # cfu/100mL)
    !! @param[out] output_data%rchmono(41,:)
    !!     less persistent bacteria transported out of reach during month (units: # cfu/100mL)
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
    !!     soluble phosphorus (units: kg P)
    !! @param[out] hydrology_data%varoute(11,:)
    !!     pesticide in solution (units: mg pst)
    !! @param[out] hydrology_data%varoute(12,:)
    !!     pesticide sorbed to sediment (units: mg pst)
    !! @param[out] hydrology_data%varoute(13,:)
    !!     chlorophyll-a (units: kg)
    !! @param[out] hydrology_data%varoute(14,:)
    !!     ammonia (units: kg N)
    !! @param[out] hydrology_data%varoute(15,:)
    !!     nitrite (units: kg N)
    !! @param[out] hydrology_data%varoute(16,:)
    !!     carbonaceous biological oxygen demand (units: kg)
    !! @param[out] hydrology_data%varoute(17,:)
    !!     dissolved oxygen (units: kg)
    !! @param[out] hydrology_data%varoute(18,:)
    !!     persistent bacteria (units: # cfu/100mL)
    !! @param[out] hydrology_data%varoute(19,:)
    !!     less persistent bacteria (units: # cfu/100mL)
    !! @param[out] hydrology_data%varoute(20,:)
    !!     conservative metal #1 (units: kg)
    !! @param[out] hydrology_data%varoute(21,:)
    !!     conservative metal #2 (units: kg)
    !! @param[out] hydrology_data%varoute(22,:)
    !!     conservative metal #3 (units: kg)
    !! @param[out] hydrology_data%varoute(34,:)
    !!     Salt Constituent 1 (units: kg)
    !! @param[out] hydrology_data%varoute(35,:)
    !!     Salt Constituent 2 (units: kg)
    !! @param[out] hydrology_data%varoute(36,:)
    !!     Salt Constituent 3 (units: kg)
    !! @param[out] hydrology_data%varoute(37,:)
    !!     Salt Constituent 4 (units: kg)
    !! @param[out] hydrology_data%varoute(38,:)
    !!     Salt Constituent 5 (units: kg)
    !! @param[out] hydrology_data%varoute(39,:)
    !!     Salt Constituent 6 -- salt Srini (units: kg)
    !! @param[out] hydrology_data%varoute(40,:)
    !!     Salt Constituent 7 (units: kg)
    !! @param[out] hydrology_data%varoute(41,:)
    !!     Salt Constituent 8 (units: kg)
    !! @param[out] hydrology_data%varoute(42,:)
    !!     Salt Constituent 9 (units: kg)
    !! @param[out] hydrology_data%varoute(43,:)
    !!     Salt Constituent 10 (units: kg)
    !! @par Local definitions
    !! - bedvol: volume of river bed sediment (units: m^3)
    !! - ii: counter
    !! - jrch: reach number
    !! - sedcon: sediment concentration in outflow (units: mg/L)
    !! - sedpest: pesticide in river bed sediment (units: mg pst)
    !!

    implicit none

    ! Local variables
    integer(int64) :: jrch, ii
    real(real64) :: sedcon, bedvol, sedpest

    jrch = topology_data%inum1

    call temparms()
    if (control_data%inutr == 0) then
      sediment_data%sedrch = 0.
      sediment_data%rch_san = 0.
      sediment_data%rch_sil = 0.
      sediment_data%rch_cla = 0.
      sediment_data%rch_sag = 0.
      sediment_data%rch_lag = 0.
      sediment_data%rch_gra = 0.
      hydrology_data%varoute(3:28, topology_data%ihout) = 0.
      if (control_data%ievent > 0) hydrology_data%hhvaroute(3:22, topology_data%ihout, :) = 0.
    end if
    ! Set values for routing variables
    hydrology_data%varoute(1, topology_data%ihout) = weather_data%wtmp
    hydrology_data%varoute(2, topology_data%ihout) = hydrology_data%rtwtr
    hydrology_data%varoute(3, topology_data%ihout) = sediment_data%sedrch
    hydrology_data%varoute(8, topology_data%ihout) = 0.
    hydrology_data%varoute(9, topology_data%ihout) = 0.
    hydrology_data%varoute(10, topology_data%ihout) = 0.
    hydrology_data%varoute(18, topology_data%ihout) = bacteria_data%rch_bactp(jrch)
    hydrology_data%varoute(19, topology_data%ihout) = bacteria_data%rch_bactlp(jrch)
    hydrology_data%varoute(20, topology_data%ihout) = hydrology_data%varoute(20, topology_data%inum2) * (1. - hydrology_data%rnum1)
    hydrology_data%varoute(21, topology_data%ihout) = hydrology_data%varoute(21, topology_data%inum2) * (1. - hydrology_data%rnum1)
    hydrology_data%varoute(22, topology_data%ihout) = hydrology_data%varoute(22, topology_data%inum2) * (1. - hydrology_data%rnum1)
    hydrology_data%varoute(34, topology_data%ihout) = hydrology_data%varoute(34, topology_data%inum2) * salinity_data%saltdr(jrch)  ! Salt Srini
    hydrology_data%varoute(35, topology_data%ihout) = hydrology_data%varoute(35, topology_data%inum2) * salinity_data%saltdr(jrch)
    hydrology_data%varoute(36, topology_data%ihout) = hydrology_data%varoute(36, topology_data%inum2) * salinity_data%saltdr(jrch)
    hydrology_data%varoute(37, topology_data%ihout) = hydrology_data%varoute(37, topology_data%inum2) * salinity_data%saltdr(jrch)
    hydrology_data%varoute(38, topology_data%ihout) = hydrology_data%varoute(38, topology_data%inum2) * salinity_data%saltdr(jrch)  ! Salt Srini
    hydrology_data%varoute(39, topology_data%ihout) = hydrology_data%varoute(39, topology_data%inum2) * salinity_data%saltdr(jrch)
    hydrology_data%varoute(40, topology_data%ihout) = hydrology_data%varoute(40, topology_data%inum2) * salinity_data%saltdr(jrch)
    hydrology_data%varoute(41, topology_data%ihout) = hydrology_data%varoute(41, topology_data%inum2) * salinity_data%saltdr(jrch)
    hydrology_data%varoute(42, topology_data%ihout) = hydrology_data%varoute(42, topology_data%inum2) * salinity_data%saltdr(jrch)
    hydrology_data%varoute(43, topology_data%ihout) = hydrology_data%varoute(43, topology_data%inum2) * salinity_data%saltdr(jrch)
    ! Hydrology_data%varoute(44,ihout) = varoute(34,inum2)
    ! Sediment routing
    hydrology_data%varoute(23, topology_data%ihout) = sediment_data%rch_san
    hydrology_data%varoute(24, topology_data%ihout) = sediment_data%rch_sil
    hydrology_data%varoute(25, topology_data%ihout) = sediment_data%rch_cla
    hydrology_data%varoute(26, topology_data%ihout) = sediment_data%rch_sag
    hydrology_data%varoute(27, topology_data%ihout) = sediment_data%rch_lag
    hydrology_data%varoute(28, topology_data%ihout) = sediment_data%rch_gra
    if (control_data%ievent == 0) then
      hydrology_data%varoute(4, topology_data%ihout) = nitrogen_data%organicn(jrch) * hydrology_data%rtwtr / 1000. + nitrogen_data%ch_orgn(jrch)
      hydrology_data%varoute(5, topology_data%ihout) = phosphorus_data%organicp(jrch) * hydrology_data%rtwtr / 1000. + phosphorus_data%ch_orgp(jrch)
      hydrology_data%varoute(6, topology_data%ihout) = nitrogen_data%nitraten(jrch) * hydrology_data%rtwtr / 1000.
      hydrology_data%varoute(7, topology_data%ihout) = phosphorus_data%disolvp(jrch) * hydrology_data%rtwtr / 1000.
      hydrology_data%varoute(11, topology_data%ihout) = pesticide_data%solpesto * hydrology_data%rtwtr
      hydrology_data%varoute(12, topology_data%ihout) = pesticide_data%sorpesto * hydrology_data%rtwtr
      if (water_quality_data%chlora(jrch) < 1.e-6) water_quality_data%chlora(jrch) = 0.0  ! Srin ohio
      hydrology_data%varoute(13, topology_data%ihout) = water_quality_data%chlora(jrch) * hydrology_data%rtwtr / 1000.
      if (hydrology_data%varoute(13, topology_data%ihout) < 1.e-6) hydrology_data%varoute(13, topology_data%ihout) = 0.0  ! Srin ohio
      if (hydrology_data%varoute(13, topology_data%ihout) > 1.e6)  hydrology_data%varoute(13, topology_data%ihout) = 1.e6  ! Srin ohio
      hydrology_data%varoute(14, topology_data%ihout) = nitrogen_data%ammonian(jrch) * hydrology_data%rtwtr / 1000.
      hydrology_data%varoute(15, topology_data%ihout) = nitrogen_data%nitriten(jrch) * hydrology_data%rtwtr / 1000.
      hydrology_data%varoute(16, topology_data%ihout) = water_quality_data%rch_cbod(jrch) *  hydrology_data%rtwtr/ 1000.
      hydrology_data%varoute(17, topology_data%ihout) = water_quality_data%rch_dox(jrch) *  hydrology_data%rtwtr/ 1000.
    else
      do ii = 1, control_data%nstep
        hydrology_data%hhvaroute(2, topology_data%ihout, ii) = hydrology_data%hrtwtr(ii)  ! Urban modeling by J.Jeong
        hydrology_data%hhvaroute(3, topology_data%ihout, ii) = sediment_data%hsedyld(ii)  ! Urban modeling by J.Jeong

        ! From this point, check each variables if it is simulated at subdaily interval before using the output - Jaehak 9/11/09
        hydrology_data%hhvaroute(1, topology_data%ihout, ii) = 0.
        hydrology_data%hhvaroute(4, topology_data%ihout, ii) = nitrogen_data%horgn(ii) * hydrology_data%hrtwtr(ii) / 1000.
        hydrology_data%hhvaroute(5, topology_data%ihout, ii) = phosphorus_data%horgp(ii) *  hydrology_data%hrtwtr(ii) / 1000.
        hydrology_data%hhvaroute(6, topology_data%ihout, ii) = nitrogen_data%hno3(ii) * hydrology_data%hrtwtr(ii) / 1000.
        hydrology_data%hhvaroute(7, topology_data%ihout, ii) = phosphorus_data%hsolp(ii) * hydrology_data%hrtwtr(ii) / 1000.
        hydrology_data%hhvaroute(8, topology_data%ihout, ii) = 0.
        hydrology_data%hhvaroute(9, topology_data%ihout, ii) = 0.
        hydrology_data%hhvaroute(10, topology_data%ihout, ii) = 0.
        hydrology_data%hhvaroute(11, topology_data%ihout, ii) = pesticide_data%hsolpst(ii) * hydrology_data%hrtwtr(ii)
        hydrology_data%hhvaroute(12, topology_data%ihout, ii) = pesticide_data%hsorpst(ii) * hydrology_data%hrtwtr(ii)
        hydrology_data%hhvaroute(13, topology_data%ihout, ii) = water_quality_data%hchla(ii) * hydrology_data%hrtwtr(ii) / 1000.
        hydrology_data%hhvaroute(14, topology_data%ihout, ii) = nitrogen_data%hnh4(ii) * hydrology_data%hrtwtr(ii) / 1000.
        hydrology_data%hhvaroute(15, topology_data%ihout, ii) = nitrogen_data%hno2(ii) * hydrology_data%hrtwtr(ii) / 1000.
        hydrology_data%hhvaroute(16, topology_data%ihout, ii) = water_quality_data%hbod(ii) *  hydrology_data%hrtwtr(ii)/ 1000.
        hydrology_data%hhvaroute(17, topology_data%ihout, ii) = water_quality_data%hdisox(ii) *  hydrology_data%hrtwtr(ii)/ 1000.
        hydrology_data%hhvaroute(18, topology_data%ihout, ii) = bacteria_data%hbactp(ii)
        hydrology_data%hhvaroute(19, topology_data%ihout, ii) = bacteria_data%hbactlp(ii)
        hydrology_data%hhvaroute(20, topology_data%ihout, ii) = hydrology_data%hhvaroute(20, topology_data%inum2, ii) * (1. - hydrology_data%rnum1)
        hydrology_data%hhvaroute(21, topology_data%ihout, ii) = hydrology_data%hhvaroute(21, topology_data%inum2, ii) * (1. - hydrology_data%rnum1)
        hydrology_data%hhvaroute(22, topology_data%ihout, ii) = hydrology_data%hhvaroute(22, topology_data%inum2, ii) * (1. - hydrology_data%rnum1)

        hydrology_data%varoute(4, topology_data%ihout) = hydrology_data%varoute(4, topology_data%ihout) + hydrology_data%hhvaroute(4, topology_data%ihout, ii)
        hydrology_data%varoute(5, topology_data%ihout) = hydrology_data%varoute(5, topology_data%ihout) + hydrology_data%hhvaroute(5, topology_data%ihout, ii)
        hydrology_data%varoute(6, topology_data%ihout) = hydrology_data%varoute(6, topology_data%ihout) + hydrology_data%hhvaroute(6, topology_data%ihout, ii)
        hydrology_data%varoute(7, topology_data%ihout) = hydrology_data%varoute(7, topology_data%ihout) + hydrology_data%hhvaroute(7, topology_data%ihout, ii)
        hydrology_data%varoute(11, topology_data%ihout) = hydrology_data%varoute(11, topology_data%ihout) + hydrology_data%hhvaroute(11, topology_data%ihout, ii)
        hydrology_data%varoute(12, topology_data%ihout) = hydrology_data%varoute(12, topology_data%ihout) + hydrology_data%hhvaroute(12, topology_data%ihout, ii)
        hydrology_data%varoute(13, topology_data%ihout) = hydrology_data%varoute(13, topology_data%ihout) + hydrology_data%hhvaroute(13, topology_data%ihout, ii)
        hydrology_data%varoute(14, topology_data%ihout) = hydrology_data%varoute(14, topology_data%ihout) + hydrology_data%hhvaroute(14, topology_data%ihout, ii)
        hydrology_data%varoute(15, topology_data%ihout) = hydrology_data%varoute(15, topology_data%ihout) + hydrology_data%hhvaroute(15, topology_data%ihout, ii)
        hydrology_data%varoute(16, topology_data%ihout) = hydrology_data%varoute(16, topology_data%ihout) + hydrology_data%hhvaroute(16, topology_data%ihout, ii)
        hydrology_data%varoute(17, topology_data%ihout) = hydrology_data%varoute(17, topology_data%ihout) + hydrology_data%hhvaroute(17, topology_data%ihout, ii)
      end do
    end if

    ! Set subdaily reach output    - by jaehak jeong for urban project, subdaily output in output.rch file
    if (control_data%ievent==1.and.output_data%iprint==3) then
      do ii=1, control_data%nstep
        ! Determine sediment concentration in outflow
        sedcon = 0.
        if (hydrology_data%hrtwtr(ii) > 0.01) then
          sedcon = sediment_data%hsedyld(ii) / hydrology_data%hrtwtr(ii) * 1.e6
        else
          sedcon = 0.
        end if
        hydrology_data%rchhr(1, jrch, ii) = hydrology_data%hhvaroute(2, topology_data%inum2, ii) * (1. - hydrology_data%rnum1) &  ! Flow in (m^3/s)
          / (control_data%idt * 60.)
        hydrology_data%rchhr(2, jrch, ii) = hydrology_data%hrtwtr(ii) / (control_data%idt * 60.)  ! Flow out (m^3/s)
        hydrology_data%rchhr(3, jrch, ii) = water_flux_data%hrtevp(ii) / (control_data%idt * 60.)  ! Evap (m^3/s)
        hydrology_data%rchhr(4, jrch, ii) = water_flux_data%hrttlc(ii) / (control_data%idt * 60.)  ! Tloss (m^3/s)
        hydrology_data%rchhr(5, jrch, ii) = hydrology_data%hhvaroute(3, topology_data%inum2, ii) * (1. - hydrology_data%rnum1)  ! Sed in (tons)
        hydrology_data%rchhr(6, jrch, ii) = sediment_data%hsedyld(ii)  ! Sed out (tons)
        hydrology_data%rchhr(7, jrch, ii) = sedcon  ! Sed conc (mg/L)
      end do
    end if

    ! Determine sediment concentration in outflow
    sedcon = 0.
    if (hydrology_data%rtwtr > 0.01) then
      sedcon = sediment_data%sedrch / hydrology_data%rtwtr * 1.e6
    else
      sedcon = 0.
    end if
    if (sedcon > 200000.) sedcon = 200000.

    ! Determine amount of pesticide in river bed sediments
    bedvol = 0.
    sedpest = 0.
    bedvol = hydrology_data%ch_w(2, jrch) * sediment_data%ch_l2(jrch) * 1000. * pesticide_data%sedpst_act(jrch)
    sedpest = pesticide_data%sedpst_conc(jrch) * bedvol

    ! Set daily reach output
    output_data%rchdy(1, jrch) = hydrology_data%varoute(2, topology_data%inum2) * (1. - hydrology_data%rnum1) / 86400.  ! Flow in (m^3/s)
    output_data%rchdy(2, jrch) = hydrology_data%rtwtr / 86400.  ! Flow out (m^3/s)

    output_data%rchdy(3, jrch) = water_flux_data%rtevp / 86400.  ! Evap (m^3/s)
    output_data%rchdy(4, jrch) = water_flux_data%rttlc / 86400.  ! Tloss (m^3/s)
    output_data%rchdy(5, jrch) = hydrology_data%varoute(3, topology_data%inum2) * (1. - hydrology_data%rnum1)  ! Sed in (tons)
    output_data%rchdy(6, jrch) = sediment_data%sedrch  ! Sed out (tons)
    output_data%rchdy(7, jrch) = sedcon  ! Sed conc (mg/L)
    output_data%rchdy(8, jrch) = hydrology_data%varoute(4, topology_data%inum2) * (1. - hydrology_data%rnum1)  ! OrgN in (kg N)
    output_data%rchdy(9, jrch) = hydrology_data%varoute(4, topology_data%ihout)  ! OrgN out (kg N)
    output_data%rchdy(10, jrch) = hydrology_data%varoute(5, topology_data%inum2) * (1. - hydrology_data%rnum1)  ! OrgP in (kg P)
    output_data%rchdy(11, jrch) = hydrology_data%varoute(5, topology_data%ihout)  ! OrgP out (kg P)
    output_data%rchdy(12, jrch) = hydrology_data%varoute(6, topology_data%inum2) * (1. - hydrology_data%rnum1)  ! NO3 in (kg N)
    output_data%rchdy(13, jrch) = hydrology_data%varoute(6, topology_data%ihout)  ! NO3 out (kg N)
    output_data%rchdy(14, jrch) = hydrology_data%varoute(14, topology_data%inum2) * (1. - hydrology_data%rnum1)  ! NH4 in (kg)
    output_data%rchdy(15, jrch) = hydrology_data%varoute(14, topology_data%ihout)  ! NH4 out (kg)
    output_data%rchdy(16, jrch) = hydrology_data%varoute(15, topology_data%inum2) * (1. - hydrology_data%rnum1)  ! NO2 in (kg)
    output_data%rchdy(17, jrch) = hydrology_data%varoute(15, topology_data%ihout)  ! NO2 out (kg)
    output_data%rchdy(18, jrch) = hydrology_data%varoute(7, topology_data%inum2) * (1. - hydrology_data%rnum1)  ! SolP in (kg P)
    output_data%rchdy(19, jrch) = hydrology_data%varoute(7, topology_data%ihout)  ! SolP out (kg P)
    output_data%rchdy(20, jrch) = hydrology_data%varoute(13, topology_data%inum2) * (1. - hydrology_data%rnum1)  ! Chl-a in (kg)
    output_data%rchdy(21, jrch) = hydrology_data%varoute(13, topology_data%ihout)  ! Chl-a out (kg)
    output_data%rchdy(22, jrch) = hydrology_data%varoute(16, topology_data%inum2) * (1. - hydrology_data%rnum1)  ! CBOD in (kg)
    output_data%rchdy(23, jrch) = hydrology_data%varoute(16, topology_data%ihout)  ! CBOD out (kg)
    output_data%rchdy(24, jrch) = hydrology_data%varoute(17, topology_data%inum2) * (1. - hydrology_data%rnum1)  ! Dis O2 in (kg)
    output_data%rchdy(25, jrch) = hydrology_data%varoute(17, topology_data%ihout)  ! Dis O2 out (kg)
    output_data%rchdy(26, jrch) = hydrology_data%varoute(11, topology_data%inum2) * (1. - hydrology_data%rnum1)  ! Solpst in (mg pst)
    output_data%rchdy(27, jrch) = hydrology_data%varoute(11, topology_data%ihout)  ! Solpst out (mg pst)
    output_data%rchdy(28, jrch) = hydrology_data%varoute(12, topology_data%inum2) * (1. - hydrology_data%rnum1)  ! Srbpst in (mg pst)
    output_data%rchdy(29, jrch) = hydrology_data%varoute(12, topology_data%ihout)  ! Srbpst out (mg pst)
    output_data%rchdy(30, jrch) = pesticide_data%reactw  ! Reacted pst (mg pst)
    output_data%rchdy(31, jrch) = pesticide_data%volatpst  ! Volatilized pst (mg)
    output_data%rchdy(32, jrch) = pesticide_data%setlpst  ! Pst settling (mg pst)
    output_data%rchdy(33, jrch) = pesticide_data%resuspst  ! Pst resuspension (mg)
    output_data%rchdy(34, jrch) = -pesticide_data%difus  ! Pst diffuse to sed mg
    output_data%rchdy(35, jrch) = pesticide_data%reactb  ! React pst/sed (mg)
    output_data%rchdy(36, jrch) = pesticide_data%bury  ! Pst bury (mg)
    output_data%rchdy(37, jrch) = sedpest  ! Pst in rivbed sed mg
    output_data%rchdy(38, jrch) = hydrology_data%varoute(18, topology_data%ihout)  ! Persistent bact out
    output_data%rchdy(39, jrch) = hydrology_data%varoute(19, topology_data%ihout)  ! Lpersistent bact out
    output_data%rchdy(40, jrch) = hydrology_data%varoute(20, topology_data%ihout)  ! Cmetal #1
    output_data%rchdy(41, jrch) = hydrology_data%varoute(21, topology_data%ihout)  ! Cmetal #2
    output_data%rchdy(42, jrch) = hydrology_data%varoute(22, topology_data%ihout)  ! Cmetal #3
    output_data%rchdy(60, jrch) = hydrology_data%varoute(1, topology_data%ihout)  ! Water temp deg c
    do ii=1, 10
      output_data%rchdy(60+ii, jrch) = hydrology_data%varoute(33+ii, topology_data%ihout)  ! Salt 1 - Srini
    end do
    ! Sediment routing
    ! Assumed all silt for default sediment routine
    ! For other sediment routing models particle size are tracked
    if (sediment_data%ch_eqn(jrch) .ne. 0) then
      output_data%rchdy(43, jrch) = hydrology_data%varoute(23, topology_data%inum2) * (1. - hydrology_data%rnum1)  ! Sand in
      output_data%rchdy(44, jrch) = hydrology_data%varoute(23, topology_data%ihout)  ! Sand out
      output_data%rchdy(45, jrch) = hydrology_data%varoute(24, topology_data%inum2) * (1. - hydrology_data%rnum1)  ! Silt in
      output_data%rchdy(46, jrch) = hydrology_data%varoute(24, topology_data%ihout)  ! Silt out
      output_data%rchdy(47, jrch) = hydrology_data%varoute(25, topology_data%inum2) * (1. - hydrology_data%rnum1)  ! Clay in
      output_data%rchdy(48, jrch) = hydrology_data%varoute(25, topology_data%ihout)  ! Clay out
      output_data%rchdy(49, jrch) = hydrology_data%varoute(26, topology_data%inum2) * (1. - hydrology_data%rnum1)  ! Sm ag in
      output_data%rchdy(50, jrch) = hydrology_data%varoute(26, topology_data%ihout)  ! Sm ag out
      output_data%rchdy(51, jrch) = hydrology_data%varoute(27, topology_data%inum2) * (1. - hydrology_data%rnum1)  ! Lg ag in
      output_data%rchdy(52, jrch) = hydrology_data%varoute(27, topology_data%ihout)  ! Lg ag out
      output_data%rchdy(53, jrch) = hydrology_data%varoute(28, topology_data%inum2) * (1. - hydrology_data%rnum1)  ! Gravel in
      output_data%rchdy(54, jrch) = hydrology_data%varoute(28, topology_data%ihout)  ! Gravel out
    else
      output_data%rchdy(43, jrch) = 0.  ! Sand in
      output_data%rchdy(44, jrch) = 0.  ! Sand out
      output_data%rchdy(45, jrch) = hydrology_data%varoute(3, topology_data%inum2) * (1. - hydrology_data%rnum1)  ! Silt in
      output_data%rchdy(46, jrch) = hydrology_data%varoute(3, topology_data%ihout)  ! Silt out
      output_data%rchdy(47, jrch) = 0.  ! Clay in
      output_data%rchdy(48, jrch) = 0.  ! Clay out
      output_data%rchdy(49, jrch) = 0.  ! Sm ag in
      output_data%rchdy(50, jrch) = 0.  ! Sm ag out
      output_data%rchdy(51, jrch) = 0.  ! Lg ag in
      output_data%rchdy(52, jrch) = 0.  ! Lg ag out
      output_data%rchdy(53, jrch) = 0.  ! Gravel in
      output_data%rchdy(54, jrch) = 0.  ! Gravel out
    end if

    ! Summarize monthly reach output
    output_data%rchmono(1, jrch) = output_data%rchmono(1, jrch) + output_data%rchdy(1, jrch)
    output_data%rchmono(2, jrch) = output_data%rchmono(2, jrch) + output_data%rchdy(2, jrch)
    output_data%rchmono(3, jrch) = output_data%rchmono(3, jrch) + output_data%rchdy(5, jrch)
    output_data%rchmono(4, jrch) = output_data%rchmono(4, jrch) + output_data%rchdy(6, jrch)
    output_data%rchmono(5, jrch) = output_data%rchmono(5, jrch) + output_data%rchdy(7, jrch)
    output_data%rchmono(6, jrch) = output_data%rchmono(6, jrch) + output_data%rchdy(8, jrch)
    output_data%rchmono(7, jrch) = output_data%rchmono(7, jrch) + output_data%rchdy(9, jrch)
    output_data%rchmono(8, jrch) = output_data%rchmono(8, jrch) + output_data%rchdy(10, jrch)
    output_data%rchmono(9, jrch) = output_data%rchmono(9, jrch) + output_data%rchdy(11, jrch)
    output_data%rchmono(10, jrch) = output_data%rchmono(10, jrch) + output_data%rchdy(3, jrch)
    output_data%rchmono(11, jrch) = output_data%rchmono(11, jrch) + output_data%rchdy(4, jrch)
    output_data%rchmono(12, jrch) = output_data%rchmono(12, jrch) + output_data%rchdy(40, jrch)
    output_data%rchmono(13, jrch) = output_data%rchmono(13, jrch) + output_data%rchdy(41, jrch)
    output_data%rchmono(14, jrch) = output_data%rchmono(14, jrch) + output_data%rchdy(42, jrch)
    output_data%rchmono(15, jrch) = output_data%rchmono(15, jrch) + output_data%rchdy(12, jrch)
    output_data%rchmono(16, jrch) = output_data%rchmono(16, jrch) + output_data%rchdy(13, jrch)
    output_data%rchmono(17, jrch) = output_data%rchmono(17, jrch) + output_data%rchdy(18, jrch)
    output_data%rchmono(18, jrch) = output_data%rchmono(18, jrch) + output_data%rchdy(19, jrch)
    output_data%rchmono(19, jrch) = output_data%rchmono(19, jrch) + output_data%rchdy(26, jrch)
    output_data%rchmono(20, jrch) = output_data%rchmono(20, jrch) + output_data%rchdy(27, jrch)
    output_data%rchmono(21, jrch) = output_data%rchmono(21, jrch) + output_data%rchdy(28, jrch)
    output_data%rchmono(22, jrch) = output_data%rchmono(22, jrch) + output_data%rchdy(29, jrch)
    output_data%rchmono(23, jrch) = output_data%rchmono(23, jrch) + output_data%rchdy(30, jrch)
    output_data%rchmono(24, jrch) = output_data%rchmono(24, jrch) + output_data%rchdy(31, jrch)
    output_data%rchmono(25, jrch) = output_data%rchmono(25, jrch) + output_data%rchdy(32, jrch)
    output_data%rchmono(26, jrch) = output_data%rchmono(26, jrch) + output_data%rchdy(33, jrch)
    output_data%rchmono(27, jrch) = output_data%rchmono(27, jrch) + output_data%rchdy(34, jrch)
    output_data%rchmono(28, jrch) = output_data%rchmono(28, jrch) + output_data%rchdy(35, jrch)
    output_data%rchmono(29, jrch) = output_data%rchmono(29, jrch) + output_data%rchdy(36, jrch)
    output_data%rchmono(30, jrch) = output_data%rchmono(30, jrch) + output_data%rchdy(20, jrch)
    output_data%rchmono(31, jrch) = output_data%rchmono(31, jrch) + output_data%rchdy(21, jrch)
    output_data%rchmono(32, jrch) = output_data%rchmono(32, jrch) + output_data%rchdy(14, jrch)
    output_data%rchmono(33, jrch) = output_data%rchmono(33, jrch) + output_data%rchdy(15, jrch)
    output_data%rchmono(34, jrch) = output_data%rchmono(34, jrch) + output_data%rchdy(16, jrch)
    output_data%rchmono(35, jrch) = output_data%rchmono(35, jrch) + output_data%rchdy(17, jrch)
    output_data%rchmono(36, jrch) = output_data%rchmono(36, jrch) + output_data%rchdy(22, jrch)
    output_data%rchmono(37, jrch) = output_data%rchmono(37, jrch) + output_data%rchdy(23, jrch)
    output_data%rchmono(38, jrch) = output_data%rchmono(38, jrch) + output_data%rchdy(24, jrch)
    output_data%rchmono(39, jrch) = output_data%rchmono(39, jrch) + output_data%rchdy(25, jrch)
    output_data%rchmono(40, jrch) = output_data%rchmono(40, jrch) + output_data%rchdy(38, jrch)
    output_data%rchmono(41, jrch) = output_data%rchmono(41, jrch) + output_data%rchdy(39, jrch)
    ! Sediment routing
    output_data%rchmono(42, jrch) = output_data%rchmono(42, jrch) + output_data%rchdy(43, jrch)
    output_data%rchmono(43, jrch) = output_data%rchmono(43, jrch) + output_data%rchdy(44, jrch)
    output_data%rchmono(44, jrch) = output_data%rchmono(44, jrch) + output_data%rchdy(45, jrch)
    output_data%rchmono(45, jrch) = output_data%rchmono(45, jrch) + output_data%rchdy(46, jrch)
    output_data%rchmono(46, jrch) = output_data%rchmono(46, jrch) + output_data%rchdy(47, jrch)
    output_data%rchmono(47, jrch) = output_data%rchmono(47, jrch) + output_data%rchdy(48, jrch)
    output_data%rchmono(48, jrch) = output_data%rchmono(48, jrch) + output_data%rchdy(49, jrch)
    output_data%rchmono(49, jrch) = output_data%rchmono(49, jrch) + output_data%rchdy(50, jrch)
    output_data%rchmono(50, jrch) = output_data%rchmono(50, jrch) + output_data%rchdy(51, jrch)
    output_data%rchmono(51, jrch) = output_data%rchmono(51, jrch) + output_data%rchdy(52, jrch)
    output_data%rchmono(52, jrch) = output_data%rchmono(52, jrch) + output_data%rchdy(53, jrch)
    output_data%rchmono(53, jrch) = output_data%rchmono(53, jrch) + output_data%rchdy(54, jrch)
    output_data%rchmono(54, jrch) = output_data%rchmono(54, jrch) + output_data%rchdy(55, jrch)
    output_data%rchmono(55, jrch) = output_data%rchmono(55, jrch) + output_data%rchdy(56, jrch)
    output_data%rchmono(56, jrch) = output_data%rchmono(56, jrch) + output_data%rchdy(57, jrch)
    output_data%rchmono(57, jrch) = output_data%rchmono(57, jrch) + output_data%rchdy(58, jrch)
    output_data%rchmono(58, jrch) = output_data%rchmono(58, jrch) + output_data%rchdy(59, jrch)

    ! Salt - srini
    do ii=1, 10
      output_data%rchmono(58+ii, jrch) = output_data%rchmono(58+ii, jrch) + output_data%rchdy(60+ii, jrch)
    end do

    return
  end subroutine rtout
end module swat_rtout_kernel
