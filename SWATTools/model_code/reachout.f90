module swat_reachout_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, hydrology_data, nitrogen_data, output_data, pesticide_data, &
    & phosphorus_data, sediment_data, topology_data, water_flux_data, water_quality_data
  implicit none
  private
  public :: reachout
contains

  subroutine reachout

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
    !! @param[in] water_quality_data%rch_dox(:)
    !!     dissolved oxygen concentration in reach (units: mg O2/L)
    !! @param[in] hydrology_data%hrtwtr(:)
    !!     water leaving reach during hour (units: m^3 H2O)
    !! @param[in] control_data%ievent
    !!     rainfall/runoff code 0 daily rainfall/curve number technique 1 sub-daily
    !!     rainfall/Green&Ampt/hourly routing 3 sub-daily rainfall/Green&Ampt/hourly routing
    !! @param[in] topology_data%inum1
    !!     reach number
    !! @param[in] nitrogen_data%nitraten(:)
    !!     nitrate concentration in reach (units: mg N/L)
    !! @param[in] nitrogen_data%nitriten(:)
    !!     nitrite concentration in reach (units: mg N/L)
    !! @param[in] nitrogen_data%organicn(:)
    !!     organic nitrogen concentration in reach (units: mg N/L)
    !! @param[in] phosphorus_data%organicp(:)
    !!     organic phosphorus concentration in reach (units: mg P/L)
    !! @param[in] water_quality_data%rch_cbod(:)
    !!     carbonaceous biochemical oxygen demand in reach (units: mg O2/L)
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
    !!     persistent bacteria transported out of reach on day (units: kg bact)
    !! @param[out] output_data%rchdy(39,:)
    !!     less persistent bacteria transported out of reach on day (units: kg bact)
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
    !!     persistent bacteria transported out of reach during month (units: kg bact)
    !! @param[out] output_data%rchmono(41,:)
    !!     less persistent bacteria transported out of reach during month (units: kg bact)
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
    !!     persistent bacteria (units: # bact/ha)
    !! @param[out] hydrology_data%varoute(19,:)
    !!     less persistent bacteria (units: # bact/ha)
    !! @param[out] hydrology_data%varoute(20,:)
    !!     conservative metal #1 (units: kg)
    !! @param[out] hydrology_data%varoute(21,:)
    !!     conservative metal #2 (units: kg)
    !! @param[out] hydrology_data%varoute(22,:)
    !!     conservative metal #3 (units: kg)
    !! @par Local definitions
    !! - bedvol: volume of river bed sediment (units: m^3)
    !! - ii: counter
    !! - jrch: reach number
    !! - sedcon: sediment concentration in outflow (units: mg/L)
    !! - sedpest: pesticide in river bed sediment (units: mg pst)
    !!


    ! Local variables
    integer(int64) :: jrch, ii
    real(real64) :: sedcon, bedvol, sedpest

    jrch = topology_data%inum1

    ! Set values for routing variables
    hydrology_data%varoute(1, topology_data%ihout) = 0.
    hydrology_data%varoute(2, topology_data%ihout) = hydrology_data%rtwtr
    hydrology_data%varoute(3, topology_data%ihout) = sediment_data%sedrch
    hydrology_data%varoute(8, topology_data%ihout) = 0.
    hydrology_data%varoute(9, topology_data%ihout) = 0.
    hydrology_data%varoute(10, topology_data%ihout) = 0.
    ! Varoute(18,ihout) set in rtbact
    ! Varoute(19,ihout) set in rtbact
    hydrology_data%varoute(20, topology_data%ihout) = hydrology_data%varoute(20, topology_data%inum2) * (1. - hydrology_data%rnum1)
    hydrology_data%varoute(21, topology_data%ihout) = hydrology_data%varoute(21, topology_data%inum2) * (1. - hydrology_data%rnum1)
    hydrology_data%varoute(22, topology_data%ihout) = hydrology_data%varoute(22, topology_data%inum2) * (1. - hydrology_data%rnum1)
    if (control_data%ievent == 0) then
      hydrology_data%varoute(4, topology_data%ihout) = nitrogen_data%organicn(jrch) * hydrology_data%rtwtr / 1000.
      hydrology_data%varoute(5, topology_data%ihout) = phosphorus_data%organicp(jrch) *  hydrology_data%rtwtr / 1000.
      hydrology_data%varoute(6, topology_data%ihout) = nitrogen_data%nitraten(jrch) * hydrology_data%rtwtr / 1000.
      hydrology_data%varoute(7, topology_data%ihout) = phosphorus_data%disolvp(jrch) * hydrology_data%rtwtr / 1000.
      hydrology_data%varoute(11, topology_data%ihout) = pesticide_data%solpesto * hydrology_data%rtwtr
      hydrology_data%varoute(12, topology_data%ihout) = pesticide_data%sorpesto * hydrology_data%rtwtr
      hydrology_data%varoute(13, topology_data%ihout) = water_quality_data%chlora(jrch) * hydrology_data%rtwtr / 1000.
      hydrology_data%varoute(14, topology_data%ihout) = nitrogen_data%ammonian(jrch) * hydrology_data%rtwtr / 1000.
      hydrology_data%varoute(15, topology_data%ihout) = nitrogen_data%nitriten(jrch) * hydrology_data%rtwtr / 1000.
      hydrology_data%varoute(16, topology_data%ihout) = water_quality_data%rch_cbod(jrch) *  hydrology_data%rtwtr/ 1000.
      hydrology_data%varoute(17, topology_data%ihout) = water_quality_data%rch_dox(jrch) *  hydrology_data%rtwtr/ 1000.
    else
      do ii = 1, control_data%nstep
        hydrology_data%hhvaroute(1, topology_data%ihout, ii) = 0.
        hydrology_data%hhvaroute(2, topology_data%ihout, ii) = hydrology_data%hrtwtr(ii)
        hydrology_data%hhvaroute(3, topology_data%ihout, ii) = sediment_data%hsedyld(ii)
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
        ! Hhvaroute(18,ihout,ii) set in rtbact
        ! Hhvaroute(19,ihout,ii) set in rtbact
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
    output_data%rchdy(60, jrch) = hydrology_data%varoute(1, topology_data%ihout)  ! Water temperature deg c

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

    return
  end subroutine reachout
end module swat_reachout_kernel
