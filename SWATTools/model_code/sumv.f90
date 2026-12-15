module swat_sumv_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: bacteria_data, control_data, hydrology_data, indices_data, management_data, &
    & nitrogen_data, output_data, pesticide_data, phosphorus_data, plant_data, sediment_data, &
    & septic_data, soil_data, topology_data, water_flux_data, water_state_data, weather_data
  implicit none
  private
  public :: sumv
contains

  subroutine sumv

    !> @brief This subroutine performs summary calculations for HRU
    !!
    !! @param[in] nitrogen_data%auton
    !!     amount of nitrogen applied in auto-fert application (units: kg N/ha)
    !! @param[in] phosphorus_data%autop
    !!     amount of phosphorus applied in auto-fert application (units: kg P/ha)
    !! @param[in] bacteria_data%bactrolp
    !!     less persistent bacteria transported to main channel with surface runoff (units: #
    !!     colonies/ha)
    !! @param[in] bacteria_data%bactrop
    !!     persistent bacteria transported to main channel with surface runoff (units: #
    !!     colonies/ha)
    !! @param[in] bacteria_data%bactsedlp
    !!     less persistent bacteria transported with sediment in surface runoff (units: #
    !!     colonies/ha)
    !! @param[in] bacteria_data%bactsedp
    !!     persistent bacteria transported with sediment in surface runoff (units: # colonies/ha)
    !! @param[in] nitrogen_data%cfertn
    !!     amount of nitrogen added to soil in continuous fertilizer operation on day (units: kg
    !!     N/ha)
    !! @param[in] phosphorus_data%cfertp
    !!     amount of phosphorus added to soil in continuous fertilizer operation on day (units: kg
    !!     P/ha)
    !! @param[in] hydrology_data%cnday(:)
    !!     curve number for current day, HRU and at current soil moisture
    !! @param[in] indices_data%curyr
    !!     current year of simulation
    !! @param[in] management_data%deepirr(:)
    !!     amount of water removed from deep aquifer for irrigation (units: mm H2O)
    !! @param[in] water_flux_data%ep_day
    !!     actual amount of transpiration that occurs on day in HRU (units: mm H2O)
    !! @param[in] water_flux_data%es_day
    !!     actual amount of evaporation (from soil) that occurs on day in HRU (units: mm H2O)
    !! @param[in] water_flux_data%etday
    !!     actual amount of evapotranspiration that occurs on day in HRU (units: mm H2O)
    !! @param[in] nitrogen_data%fertn
    !!     total amount of nitrogen added to soil in HRU on day in fertilizer application (units: kg
    !!     N/ha)
    !! @param[in] phosphorus_data%fertp
    !!     total amount of phosphorus added to soil in HRU on day in fertilizer application (units:
    !!     kg P/ha)
    !! @param[in] nitrogen_data%fixn
    !!     amount of nitrogen added to plant biomass via fixation on the day in HRU (units: kg N/ha)
    !! @param[in] nitrogen_data%grazn
    !!     amount of nitrogen added to soil in grazing on the day in HRU (units: kg N/ha)
    !! @param[in] phosphorus_data%grazp
    !!     amount of phosphorus added to soil in grazing on the day in HRU (units: kg P/ha)
    !! @param[in] water_flux_data%gw_q(:)
    !!     groundwater contribution to streamflow from HRU on current day (units: mm H2O)
    !! @param[in] water_flux_data%gwseep
    !!     amount of water recharging deep aquifer on current day (units: mm H2O)
    !! @param[in] nitrogen_data%hmntl
    !!     amount of nitrogen moving from active organic to nitrate pool in soil profile on current
    !!     day in HRU (units: kg N/ha)
    !! @param[in] phosphorus_data%hmptl
    !!     amount of phosphorus moving from the organic to labile pool in soil profile on current
    !!     day in HRU (units: kg P/ha)
    !! @param[in] topology_data%hru_dafr(:)
    !!     fraction of watershed area in HRU
    !! @param[in] topology_data%hru_ha(:)
    !!     area of HRU in hectares (units: ha)
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] pesticide_data%lat_pst(:)
    !!     amount of pesticide in lateral flow in HRU for the day (units: kg pst/ha)
    !! @param[in] nitrogen_data%latno3(:)
    !!     amount of NO3-N in lateral flow in HRU for the day (units: kg N/ha)
    !! @param[in] water_flux_data%latq(:)
    !!     amount of water in lateral flow in HRU for the day (units: mm H2O)
    !! @param[in] phosphorus_data%minpgw(:)
    !!     soluble P loading to reach in groundwater (units: kg P/ha)
    !! @param[in] nitrogen_data%no3gw(:)
    !!     nitrate loading to reach in groundwater (units: kg N/ha)
    !! @param[in] nitrogen_data%no3pcp
    !!     nitrate added to the soil in rainfall (units: kg N/ha)
    !! @param[in] nitrogen_data%nplnt(:)
    !!     plant uptake of nitrogen in HRU for the day (units: kg N/ha)
    !! @param[in] topology_data%npmx
    !!     number of different pesticides used in the simulation
    !! @param[in] control_data%nyskip
    !!     number of years to skip output summarization and printing
    !! @param[in] nitrogen_data%percn(:)
    !!     NO3-N leached from soil profile during the day (units: kg N/ha)
    !! @param[in] water_flux_data%pet_day
    !!     potential evapotranspiration for day in HRU (units: mm H2O)
    !! @param[in] water_flux_data%pndev
    !!     evaporation from pond on day (units: m^3 H2O)
    !! @param[in] water_flux_data%pndflwi
    !!     volume of water flowing into pond on day (units: m^3 H2O)
    !! @param[in] water_flux_data%pndflwo
    !!     volume of water flowing out of pond on day (units: m^3 H2O)
    !! @param[in] water_flux_data%pndpcp
    !!     precipitation on pond during day (units: m^3 H2O)
    !! @param[in] sediment_data%pndsedc
    !!     net change in sediment in pond during day (units: metric tons)
    !! @param[in] sediment_data%pndsedin
    !!     sediment entering pond during day (units: metric tons)
    !! @param[in] sediment_data%pndsedo
    !!     sediment leaving pond during day (units: metric tons)
    !! @param[in] water_flux_data%pndsep
    !!     seepage from pond on day (units: m^3 H2O)
    !! @param[in] water_flux_data%potevmm
    !!     volume of water evaporated from pothole expressed as depth over HRU (units: mm H2O)
    !! @param[in] water_flux_data%potflwi(:)
    !!     water entering pothole on day (units: m^3 H2O)
    !! @param[in] water_flux_data%potflwo
    !!     discharge from pothole expressed as depth over HRU (units: mm H2O)
    !! @param[in] water_flux_data%potpcpmm
    !!     precipitation falling on pothole water body expressed as depth over HRU (units: mm H2O)
    !! @param[in] sediment_data%potsedi(:)
    !!     sediment entering pothole on day (units: metric tons)
    !! @param[in] sediment_data%potsedo
    !!     sediment leaving pothole on day (units: metric tons)
    !! @param[in] water_flux_data%potsepmm
    !!     seepage from pothole expressed as depth over HRU (units: mm H2O)
    !! @param[in] plant_data%pplnt(:)
    !!     plant uptake of phosphorus in HRU for the day (units: kg P/ha)
    !! @param[in] pesticide_data%pst_sed(:,:)
    !!     pesticide loading from HRU sorbed onto sediment (units: kg/ha)
    !! @param[in] pesticide_data%pst_surq(:,:)
    !!     amount of pesticide type lost in surface runoff on current day in HRU (units: kg/ha)
    !! @param[in] pesticide_data%pstsol(:)
    !!     amount of pesticide type leached from soil profile on current day (units: kg/ha)
    !! @param[in] water_flux_data%qday
    !!     surface runoff loading to main channel for day in HRU (units: mm H2O)
    !! @param[in] water_flux_data%qdr(:)
    !!     total amount of water entering main channel for day from HRU (units: mm H2O)
    !! @param[in] water_flux_data%qtile
    !!     drainage tile flow for day in HRU (units: mm H2O)
    !! @param[in] water_flux_data%rchrg(:)
    !!     amount of water recharging both aquifers on current day in HRU (units: mm H2O)
    !! @param[in] water_flux_data%revapday
    !!     amount of water moving from the shallow aquifer into the soil profile or being taken up
    !!     by plant roots in the shallow aquifer (units: mm H2O)
    !! @param[in] nitrogen_data%rmn2tl
    !!     amount of nitrogen moving from the fresh organic (residue) to the nitrate(80%) and active
    !!     organic(20%) pools in soil profile on current day in HRU (units: kg N/ha)
    !! @param[in] phosphorus_data%rmp1tl
    !!     amount of phosphorus moving from the labile mineral pool to the active mineral pool in
    !!     the soil profile on the current day in the HRU (units: kg P/ha)
    !! @param[in] phosphorus_data%rmptl
    !!     amount of phosphorus moving from the fresh organic (residue) to the labile(80%) and
    !!     organic(20%) pools in soil profile on current day in HRU (units: kg P/ha)
    !! @param[in] phosphorus_data%roctl
    !!     amount of phosphorus moving from the active mineral pool to the stable mineral pool in
    !!     the soil profile on the current day in the HRU (units: kg P/ha)
    !! @param[in] nitrogen_data%rwntl
    !!     amount of nitrogen moving from active organic to stable organic pool in soil profile on
    !!     current day in HRU (units: kg N/ha)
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
    !! @param[in] management_data%shallirr(:)
    !!     amount of water removed from shallow aquifer for irrigation (units: mm H2O)
    !! @param[in] water_flux_data%snoev
    !!     amount of water in snow lost through sublimation on current day in HRU (units: mm H2O)
    !! @param[in] water_flux_data%snofall
    !!     amount of precipitation falling as freezing rain/snow on day in HRU (units: mm H2O)
    !! @param[in] water_flux_data%snomlt
    !!     amount of water in snow melt for the day in HRU (units: mm H2O)
    !! @param[in] soil_data%sol_cnsw(:)
    !!     soil water content used to calculate daily CN value (initial soil wter content for day)
    !!     (units: mm H2O)
    !! @param[in] water_state_data%sol_sw(:)
    !!     amount of water stored in the soil profile on any given day (units: mm H2O)
    !! @param[in] soil_data%sol_tmp(2,:)
    !!     daily average temperature of second soil layer (units: deg C)
    !! @param[in] plant_data%strsn(:)
    !!     fraction of potential plant growth achieved on the day where the reduction is caused by
    !!     nitrogen stress
    !! @param[in] plant_data%strsp(:)
    !!     fraction of potential plant growth achieved on the day where the reduction is caused by
    !!     phosphorus stress
    !! @param[in] plant_data%strstmp(:)
    !!     fraction of potential plant growth achieved on the day in HRU where the reduction is
    !!     caused by temperature stress
    !! @param[in] plant_data%strsw(:)
    !!     fraction of potential plant growth achieved on the day where the reduction is caused by
    !!     water stress
    !! @param[in] water_flux_data%subp(:)
    !!     precipitation for the day in HRU (units: mm H2O)
    !! @param[in] water_flux_data%surfq(:)
    !!     surface runoff generated on day in HRU (units: mm H2O)
    !! @param[in] nitrogen_data%surqno3(:)
    !!     amount of NO3-N in surface runoff in HRU for the day (units: kg N/ha)
    !! @param[in] phosphorus_data%surqsolp(:)
    !!     amount of soluble phosphorus in surface runoff in HRU for the day (units: kg P/ha)
    !! @param[in] water_flux_data%tloss
    !!     amount of water removed from surface runoff via transmission losses on day in HRU (units:
    !!     mm H2O)
    !! @param[in] weather_data%tmn(:)
    !!     minimum temperature for the day in HRU (units: deg C)
    !! @param[in] weather_data%tmx(:)
    !!     maximum temperature for the day in HRU (units: deg C)
    !! @param[in] sediment_data%usle
    !!     daily soil loss predicted with USLE equation (units: metric tons)
    !! @param[in] nitrogen_data%wdntl
    !!     amount of nitrogen lost from nitrate pool by denitrification in soil profile on current
    !!     day in HRU (units: kg N/ha)
    !! @param[in] water_flux_data%wetev
    !!     evaporation from wetland for day (units: m^3 H2O)
    !! @param[in] water_flux_data%wetflwi
    !!     volume of water flowing in wetland on day (units: m^3 H2O)
    !! @param[in] water_flux_data%wetflwo
    !!     volume of water flowing out wetland on day (units: m^3 H2O)
    !! @param[in] water_flux_data%wetpcp
    !!     precipitation on wetland for day (units: m^3 H2O)
    !! @param[in] sediment_data%wetsedc
    !!     net change in sediment in wetland during day (units: metric tons)
    !! @param[in] sediment_data%wetsedi
    !!     sediment loading to wetland for day (units: metric tons)
    !! @param[in] sediment_data%wetsedo
    !!     sediment loading from wetland for day (units: metric tons)
    !! @param[in] water_flux_data%wetsep
    !!     seepage from wetland bottom for day (units: m^3 H2O)
    !! @param[out] pesticide_data%hrupstd(:,1,:)
    !!     amount of pesticide type in surface runoff contribution to stream from HRU on day (in
    !!     solution) (units: mg pst)
    !! @param[out] pesticide_data%hrupstd(:,2,:)
    !!     amount of pesticide type in surface runoff contribution to stream from HRU on day (sorbed
    !!     to sediment) (units: mg pst)
    !! @param[out] pesticide_data%hrupstd(:,3,:)
    !!     total pesticide loading to stream in surface runoff from HRU (units: mg pst/ha)
    !! @param[out] pesticide_data%hrupstd(:,4,:)
    !!     amount of pesticide type in lateral flow contribution to stream from HRU on day (in
    !!     solution) (units: mg pst)
    !! @param[out] output_data%hrumono(1,:)
    !!     precipitation in HRU during month (units: mm H2O)
    !! @param[out] output_data%hrumono(2,:)
    !!     amount of precipitation falling as freezing rain/snow in HRU during month (units: mm H2O)
    !! @param[out] output_data%hrumono(3,:)
    !!     amount of snow melt in HRU during month (units: mm H2O)
    !! @param[out] output_data%hrumono(4,:)
    !!     amount of surface runoff to main channel from HRU during month (ignores impact of
    !!     transmission losses) (units: mm H2O)
    !! @param[out] output_data%hrumono(5,:)
    !!     amount of lateral flow contribution to main channel from HRU during month (units: mm H2O)
    !! @param[out] output_data%hrumono(6,:)
    !!     amount of groundwater flow contribution to main channel from HRU during month (units: mm
    !!     H2O)
    !! @param[out] output_data%hrumono(7,:)
    !!     amount of water moving from shallow aquifer to plants or soil profile in HRU during month
    !!     (units: mm H2O)
    !! @param[out] output_data%hrumono(8,:)
    !!     amount of water recharging deep aquifer in HRU during month (units: mm H2O)
    !! @param[out] output_data%hrumono(9,:)
    !!     total amount of water entering both aquifers from HRU during month (units: mm H2O)
    !! @param[out] output_data%hrumono(10,:)
    !!     water yield (total amount of water entering main channel) from HRU during month (units:
    !!     mm H2O)
    !! @param[out] output_data%hrumono(11,:)
    !!     amount of water percolating out of the soil profile and into the vadose zone in HRU
    !!     during month (units: mm H2O)
    !! @param[out] output_data%hrumono(12,:)
    !!     actual evapotranspiration in HRU during month (units: mm H2O)
    !! @param[out] output_data%hrumono(13,:)
    !!     amount of transmission losses from tributary channels in HRU for month (units: mm H2O)
    !! @param[out] output_data%hrumono(14,:)
    !!     sediment yield from HRU for month (units: metric tons/ha)
    !! @param[out] output_data%hrumono(15,:)
    !!     actual amount of transpiration that occurs during month in HRU (units: mm H2O)
    !! @param[out] output_data%hrumono(16,:)
    !!     actual amount of evaporation (from soil) that occurs during month in HRU (units: mm H2O)
    !! @param[out] output_data%hrumono(17,:)
    !!     amount of nitrogen applied in continuous fertilizer operation during month in HRU (units:
    !!     kg N/ha)
    !! @param[out] output_data%hrumono(18,:)
    !!     amount of phosphorus applied in continuous fertilizer operation during month in HRU
    !!     (units: kg P/ha)
    !! @param[out] output_data%hrumono(19,:)
    !!     amount of surface runoff generated during month in HRU (units: mm H2O)
    !! @param[out] output_data%hrumono(20,:)
    !!     CN values during month in HRU
    !! @param[out] output_data%hrumono(21,:)
    !!     sum of daily soil water values used to calculate the curve number (units: mm H2O)
    !! @param[out] output_data%hrumono(23,:)
    !!     amount of water removed from shallow aquifer in HRU for irrigation during month (units:
    !!     mm H2O)
    !! @param[out] output_data%hrumono(24,:)
    !!     amount of water removed from deep aquifer in HRU for irrigation during month (units: mm
    !!     H2O)
    !! @param[out] output_data%hrumono(25,:)
    !!     potential evapotranspiration in HRU during month (units: mm H2O)
    !! @param[out] output_data%hrumono(26,:)
    !!     monthly amount of N (organic & mineral) applied in HRU during grazing (units: kg N/ha)
    !! @param[out] output_data%hrumono(27,:)
    !!     monthly amount of P (organic & mineral) applied in HRU during grazing (units: kg P/ha)
    !! @param[out] output_data%hrumono(28,:)
    !!     monthly amount of N (organic & mineral) auto-applied in HRU (units: kg N/ha)
    !! @param[out] output_data%hrumono(29,:)
    !!     monthly amount of P (organic & mineral) auto-applied in HRU (units: kg P/ha)
    !! @param[out] output_data%hrumono(30,:)
    !!     sum of daily soil temperature values (units: deg C)
    !! @param[out] output_data%hrumono(31,:)
    !!     water stress days in HRU during month (units: stress days)
    !! @param[out] output_data%hrumono(32,:)
    !!     temperature stress days in HRU during month (units: stress days)
    !! @param[out] output_data%hrumono(33,:)
    !!     nitrogen stress days in HRU during month (units: stress days)
    !! @param[out] output_data%hrumono(34,:)
    !!     phosphorus stress days in HRU during month (units: stress days)
    !! @param[out] output_data%hrumono(35,:)
    !!     organic nitrogen in surface runoff in HRU during month (units: kg N/ha)
    !! @param[out] output_data%hrumono(36,:)
    !!     organic phosphorus in surface runoff in HRU during month (units: kg P/ha)
    !! @param[out] output_data%hrumono(37,:)
    !!     nitrate in surface runoff in HRU during month (units: kg N/ha)
    !! @param[out] output_data%hrumono(38,:)
    !!     nitrate in lateral flow in HRU during month (units: kg N/ha)
    !! @param[out] output_data%hrumono(39,:)
    !!     soluble phosphorus in surface runoff in HRU during month (units: kg P/ha)
    !! @param[out] output_data%hrumono(40,:)
    !!     amount of nitrogen removed from soil by plant uptake in HRU during month (units: kg N/ha)
    !! @param[out] output_data%hrumono(41,:)
    !!     nitrate percolating past bottom of soil profile in HRU during month (units: kg N/ha)
    !! @param[out] output_data%hrumono(42,:)
    !!     amount of phosphorus removed from soil by plant uptake in HRU during month (units: kg
    !!     P/ha)
    !! @param[out] output_data%hrumono(43,:)
    !!     amount of phosphorus moving from labile mineral to active mineral pool in HRU during
    !!     month (units: kg P/ha)
    !! @param[out] output_data%hrumono(44,:)
    !!     amount of phosphorus moving from active mineral to stable mineral pool in HRU during
    !!     month (units: kg P/ha)
    !! @param[out] output_data%hrumono(45,:)
    !!     amount of nitrogen applied to HRU in fertilizer and grazing operations during month
    !!     (units: kg N/ha)
    !! @param[out] output_data%hrumono(46,:)
    !!     amount of phosphorus applied to HRU in fertilizer and grazing operations during month
    !!     (units: kg P/ha)
    !! @param[out] output_data%hrumono(47,:)
    !!     amount of nitrogen added to soil by fixation in HRU during month (units: kg N/ha)
    !! @param[out] output_data%hrumono(48,:)
    !!     amount of nitrogen lost by denitrification in HRU during month (units: kg N/ha)
    !! @param[out] output_data%hrumono(49,:)
    !!     amount of nitrogen moving from active organic to nitrate pool in HRU during month (units:
    !!     kg N/ha)
    !! @param[out] output_data%hrumono(50,:)
    !!     amount of nitrogen moving from active organic to stable organic pool in HRU during month
    !!     (units: kg N/ha)
    !! @param[out] output_data%hrumono(51,:)
    !!     amount of phosphorus moving from organic to labile mineral pool in HRU during month
    !!     (units: kg P/ha)
    !! @param[out] output_data%hrumono(52,:)
    !!     amount of nitrogen moving from fresh organic to nitrate and active organic pools in HRU
    !!     during month (units: kg N/ha)
    !! @param[out] output_data%hrumono(53,:)
    !!     amount of phosphorus moving from fresh organic to the labile mineral and organic pools in
    !!     HRU during month (units: kg P/ha)
    !! @param[out] output_data%hrumono(54,:)
    !!     amount of nitrogen added to soil in rain (units: kg N/ha)
    !! @param[out] output_data%hrumono(61,:)
    !!     daily soil loss predicted with USLE equation (units: metric tons/ha)
    !! @param[out] output_data%hrumono(62,:)
    !!     drainage tile flow contribution to main channel from HRU in month (units: mm H2O)
    !! @param[out] output_data%hrumono(63,:)
    !!     persistent bacteria transported to main channel from HRU during month (units: #
    !!     bacteria/ha)
    !! @param[out] output_data%hrumono(64,:)
    !!     less persistent bacteria transported to main channel from HRU during month (units: #
    !!     bacteria/ha)
    !! @param[out] output_data%hrumono(65,:)
    !!     nitrate loading from groundwater in HRU to main channel during month (units: kg N/ha)
    !! @param[out] output_data%hrumono(66,:)
    !!     soluble P loading from groundwater in HRU to main channel during month (units: kg P/ha)
    !! @param[out] output_data%hrumono(67,:)
    !!     loading of mineral P attached to sediment in HRU to main channel during month (units: kg
    !!     P/ha)
    !! @param[out] pesticide_data%wpstdayo(:,1)
    !!     amount of pesticide type in surface runoff contribution to stream in watershed on day (in
    !!     solution) (units: mg pst/ha)
    !! @param[out] pesticide_data%wpstdayo(:,2)
    !!     amount of pesticide type in surface runoff contribution to stream in watershed on day
    !!     (sorbed to sediment) (units: mg pst/ha)
    !! @param[out] pesticide_data%wpstdayo(:,3)
    !!     amount of pesticide type leached from soil profile in watershed on day (units: kg pst/ha)
    !! @param[out] pesticide_data%wpstdayo(:,4)
    !!     amount of pesticide type in lateral flow contribution to stream in watershed on day
    !!     (units: kg pst/ha)
    !! @param[out] output_data%wshddayo(1)
    !!     average amount of precipitation in watershed for the day (units: mm H2O)
    !! @param[out] output_data%wshddayo(3)
    !!     surface runoff in watershed for day (units: mm H2O)
    !! @param[out] output_data%wshddayo(4)
    !!     lateral flow contribution to streamflow in watershed for day (units: mm H2O)
    !! @param[out] output_data%wshddayo(5)
    !!     water percolation past bottom of soil profile in watershed for day (units: mm H2O)
    !! @param[out] output_data%wshddayo(6)
    !!     water yield to streamflow from HRUs in watershed for day (units: mm H2O)
    !! @param[out] output_data%wshddayo(7)
    !!     actual evapotranspiration in watershed for day (units: mm H2O)
    !! @param[out] output_data%wshddayo(8)
    !!     average maximum temperature in watershed for the day (units: deg C)
    !! @param[out] output_data%wshddayo(9)
    !!     average minimum temperature in watershed for the day (units: deg C)
    !! @param[out] output_data%wshddayo(12)
    !!     sediment yield from HRUs in watershed for day (units: metric tons)
    !! @param[out] output_data%wshddayo(13)
    !!     sediment loading to ponds in watershed for day (units: metric tons)
    !! @param[out] output_data%wshddayo(14)
    !!     sediment loading from ponds in watershed for day (units: metric tons)
    !! @param[out] output_data%wshddayo(15)
    !!     net change in sediment level in ponds in watershed for day (units: metric tons)
    !! @param[out] output_data%wshddayo(16)
    !!     sediment loading to wetlands for day in watershed (units: metric tons)
    !! @param[out] output_data%wshddayo(17)
    !!     sediment loading to main channels from wetlands for day in watershed (units: metric tons)
    !! @param[out] output_data%wshddayo(18)
    !!     net change in sediment in wetlands for day in watershed (units: metric tons)
    !! @param[out] output_data%wshddayo(19)
    !!     evaporation from ponds in watershed for day (units: m^3 H2O)
    !! @param[out] output_data%wshddayo(20)
    !!     seepage from ponds in watershed for day (units: m^3 H2O)
    !! @param[out] output_data%wshddayo(21)
    !!     precipitation on ponds in watershed for day (units: m^3 H2O)
    !! @param[out] output_data%wshddayo(22)
    !!     volume of water entering ponds in watershed for day (units: m^3 H2O)
    !! @param[out] output_data%wshddayo(23)
    !!     volume of water leaving ponds in watershed for day (units: m^3 H2O)
    !! @param[out] output_data%wshddayo(24)
    !!     evaporation from wetlands for day in watershed (units: m^3 H2O)
    !! @param[out] output_data%wshddayo(25)
    !!     seepage from wetlands for day in watershed (units: m^3 H2O)
    !! @param[out] output_data%wshddayo(26)
    !!     precipitation on wetlands for day in watershed (units: m^3 H2O)
    !! @param[out] output_data%wshddayo(27)
    !!     volume of water entering wetlands on day in watershed (units: m^3 H2O)
    !! @param[out] output_data%wshddayo(28)
    !!     volume of water leaving wetlands on day in watershed (units: m^3 H2O)
    !! @param[out] output_data%wshddayo(33)
    !!     net change in water volume of ponds in watershed for day (units: m^3 H2O)
    !! @param[out] output_data%wshddayo(35)
    !!     amount of water stored in soil profile in watershed for day (units: mm H2O)
    !! @param[out] output_data%wshddayo(36)
    !!     snow melt in watershed for day (units: mm H2O)
    !! @param[out] output_data%wshddayo(37)
    !!     sublimation in watershed for day (units: mm H2O)
    !! @param[out] output_data%wshddayo(38)
    !!     average amount of tributary channel transmission losses in watershed on day (units: mm
    !!     H2O)
    !! @param[out] output_data%wshddayo(39)
    !!     freezing rain/snow fall in watershed for day (units: mm H2O)
    !! @param[out] output_data%wshddayo(40)
    !!     organic N loading to stream in watershed for day (units: kg N/ha)
    !! @param[out] output_data%wshddayo(41)
    !!     organic P loading to stream in watershed for day (units: kg P/ha)
    !! @param[out] output_data%wshddayo(42)
    !!     nitrate loading to stream in surface runoff in watershed for day (units: kg N/ha)
    !! @param[out] output_data%wshddayo(43)
    !!     soluble P loading to stream in watershed for day (units: kg P/ha)
    !! @param[out] output_data%wshddayo(44)
    !!     plant uptake of N in watershed for day (units: kg N/ha)
    !! @param[out] output_data%wshddayo(45)
    !!     nitrate loading to stream in lateral flow in watershed for day (units: kg N/ha)
    !! @param[out] output_data%wshddayo(46)
    !!     nitrate percolation past bottom of soil profile in watershed for day (units: kg N/ha)
    !! @param[out] output_data%wshddayo(104)
    !!     groundwater contribution to stream in watershed on day (units: mm H2O)
    !! @param[out] output_data%wshddayo(105)
    !!     amount of water moving from shallow aquifer to plants/soil profile in watershed on day
    !!     (units: mm H2O)
    !! @param[out] output_data%wshddayo(106)
    !!     deep aquifer recharge in watershed on day (units: mm H2O)
    !! @param[out] output_data%wshddayo(107)
    !!     total amount of water entering both aquifers in watershed on day (units: mm H2O)
    !! @param[out] output_data%wshddayo(108)
    !!     potential evapotranspiration in watershed on day (units: mm H2O)
    !! @param[out] output_data%wshddayo(109)
    !!     drainage tile flow contribution to stream in watershed on day (units: mm H2O)
    !! @param[out] output_data%wshddayo(110)
    !!     NO3 yield (gwq) (units: kg/ha)
    !! @param[out] output_data%wshddayo(111)
    !!     NO3 yield (tile) (units: mm H2O)
    !! @param[out] output_data%wtrmon(1,:)
    !!     evaporation from ponds in HRU for month (units: mm H2O)
    !! @param[out] output_data%wtrmon(2,:)
    !!     seepage from ponds in HRU for month (units: mm H2O)
    !! @param[out] output_data%wtrmon(3,:)
    !!     precipitation on ponds in HRU for month (units: mm H2O)
    !! @param[out] output_data%wtrmon(4,:)
    !!     amount of water entering ponds in HRU for month (units: mm H2O)
    !! @param[out] output_data%wtrmon(5,:)
    !!     sediment entering ponds in HRU for month (units: metric tons/ha)
    !! @param[out] output_data%wtrmon(6,:)
    !!     amount of water leaving ponds in HRU for month (units: mm H2O)
    !! @param[out] output_data%wtrmon(7,:)
    !!     sediment leaving ponds in HRU for month (units: metric tons/ha)
    !! @param[out] output_data%wtrmon(8,:)
    !!     precipitation on wetlands in HRU for month (units: mm H2O)
    !! @param[out] output_data%wtrmon(9,:)
    !!     volume of water entering wetlands from HRU for month (units: mm H2O)
    !! @param[out] output_data%wtrmon(10,:)
    !!     sediment loading to wetlands for month from HRU (units: metric tons/ha)
    !! @param[out] output_data%wtrmon(11,:)
    !!     evaporation from wetlands in HRU for month (units: mm H2O)
    !! @param[out] output_data%wtrmon(12,:)
    !!     seeepage from wetlands in HRU for month (units: mm H2O)
    !! @param[out] output_data%wtrmon(13,:)
    !!     volume of water leaving wetlands in HRU for month (units: mm H2O)
    !! @param[out] output_data%wtrmon(14,:)
    !!     sediment loading from wetlands in HRU to main channel during month (units: metric
    !!     tons/ha)
    !! @param[out] output_data%wtrmon(15,:)
    !!     precipitation on potholes in HRU for month (units: mm H2O)
    !! @param[out] output_data%wtrmon(16,:)
    !!     evaporation from potholes in HRU for month (units: mm H2O)
    !! @param[out] output_data%wtrmon(17,:)
    !!     seepage from potholes in HRU for month (units: mm H2O)
    !! @param[out] output_data%wtrmon(18,:)
    !!     water leaving potholes in HRU for month (units: mm H2O)
    !! @param[out] output_data%wtrmon(19,:)
    !!     water entering potholes in HRU for month (units: mm H2O)
    !! @param[out] output_data%wtrmon(20,:)
    !!     sediment entering potholes in HRU for month (units: metric tons/ha)
    !! @param[out] output_data%wtrmon(21,:)
    !!     sediment leaving potholes in HRU for month (units: metric tons/ha)
    !! @par Local definitions
    !! - cnv: conversion factor (mm/ha => m^3)
    !! - j: HRU number
    !! - k: counter (pesticides)
    !!

    ! Local variables
    integer(int64) :: ii

    integer(int64) :: j, k
    real(real64) :: cnv

    j = indices_data%ihru

    cnv = 0.
    cnv = 10. * topology_data%hru_ha(j)

    if (indices_data%curyr > control_data%nyskip) then
      ! HRU summations
      output_data%hrumono(1, j) = output_data%hrumono(1, j) + water_flux_data%subp(j)
      output_data%hrumono(2, j) = output_data%hrumono(2, j) + water_flux_data%snofall
      output_data%hrumono(3, j) = output_data%hrumono(3, j) + water_flux_data%snomlt
      output_data%hrumono(4, j) = output_data%hrumono(4, j) + water_flux_data%qday
      output_data%hrumono(5, j) = output_data%hrumono(5, j) + water_flux_data%latq(j)
      output_data%hrumono(6, j) = output_data%hrumono(6, j) + water_flux_data%gw_q(j)
      output_data%hrumono(7, j) = output_data%hrumono(7, j) + water_flux_data%revapday
      output_data%hrumono(8, j) = output_data%hrumono(8, j) + water_flux_data%gwseep
      output_data%hrumono(9, j) = output_data%hrumono(9, j) + water_flux_data%rchrg(j)
      output_data%hrumono(10, j) = output_data%hrumono(10, j) + water_flux_data%qdr(j)
      output_data%hrumono(11, j) = output_data%hrumono(11, j) + septic_data%sepbtm(j)
      output_data%hrumono(12, j) = output_data%hrumono(12, j) + water_flux_data%etday
      output_data%hrumono(13, j) = output_data%hrumono(13, j) + water_flux_data%tloss
      output_data%hrumono(14, j) = output_data%hrumono(14, j) + sediment_data%sedyld(j) / topology_data%hru_ha(j)
      output_data%hrumono(15, j) = output_data%hrumono(15, j) + water_flux_data%ep_day
      output_data%hrumono(16, j) = output_data%hrumono(16, j) + water_flux_data%es_day
      output_data%hrumono(17, j) = output_data%hrumono(17, j) + nitrogen_data%cfertn
      output_data%hrumono(18, j) = output_data%hrumono(18, j) + phosphorus_data%cfertp
      output_data%hrumono(19, j) = output_data%hrumono(19, j) + water_flux_data%surfq(j)
      output_data%hrumono(20, j) = output_data%hrumono(20, j) + hydrology_data%cnday(j)
      output_data%hrumono(21, j) = output_data%hrumono(21, j) + soil_data%sol_cnsw(j)
      ! Hrumono(22,j) calculated in irrigate.f
      output_data%hrumono(23, j) = output_data%hrumono(23, j) + management_data%shallirr(j)
      output_data%hrumono(24, j) = output_data%hrumono(24, j) + management_data%deepirr(j)
      output_data%hrumono(25, j) = output_data%hrumono(25, j) + water_flux_data%pet_day
      output_data%hrumono(26, j) = output_data%hrumono(26, j) + nitrogen_data%grazn
      output_data%hrumono(27, j) = output_data%hrumono(27, j) + phosphorus_data%grazp
      output_data%hrumono(28, j) = output_data%hrumono(28, j) + nitrogen_data%auton
      output_data%hrumono(29, j) = output_data%hrumono(29, j) + phosphorus_data%autop
      output_data%hrumono(30, j) = output_data%hrumono(30, j) + soil_data%sol_tmp(2, j)
      output_data%hrumono(31, j) = output_data%hrumono(31, j) + (1.-plant_data%strsw(j))
      output_data%hrumono(32, j) = output_data%hrumono(32, j) + (1.-plant_data%strstmp(j))
      output_data%hrumono(33, j) = output_data%hrumono(33, j) + (1.-plant_data%strsn(j))
      output_data%hrumono(34, j) = output_data%hrumono(34, j) + (1.-plant_data%strsp(j))
      output_data%hrumono(35, j) = output_data%hrumono(35, j) + nitrogen_data%sedorgn(j)
      output_data%hrumono(36, j) = output_data%hrumono(36, j) + phosphorus_data%sedorgp(j)
      output_data%hrumono(37, j) = output_data%hrumono(37, j) + nitrogen_data%surqno3(j)
      output_data%hrumono(38, j) = output_data%hrumono(38, j) + nitrogen_data%latno3(j)
      output_data%hrumono(39, j) = output_data%hrumono(39, j) + phosphorus_data%surqsolp(j)
      output_data%hrumono(40, j) = output_data%hrumono(40, j) + nitrogen_data%nplnt(j)
      output_data%hrumono(41, j) = output_data%hrumono(41, j) + nitrogen_data%percn(j)
      output_data%hrumono(42, j) = output_data%hrumono(42, j) + plant_data%pplnt(j)
      output_data%hrumono(43, j) = output_data%hrumono(43, j) + phosphorus_data%rmp1tl
      output_data%hrumono(44, j) = output_data%hrumono(44, j) + phosphorus_data%roctl
      output_data%hrumono(45, j) = output_data%hrumono(45, j) + nitrogen_data%fertn
      output_data%hrumono(46, j) = output_data%hrumono(46, j) + phosphorus_data%fertp
      output_data%hrumono(47, j) = output_data%hrumono(47, j) + nitrogen_data%fixn
      output_data%hrumono(48, j) = output_data%hrumono(48, j) + nitrogen_data%wdntl
      output_data%hrumono(49, j) = output_data%hrumono(49, j) + nitrogen_data%hmntl
      output_data%hrumono(50, j) = output_data%hrumono(50, j) + nitrogen_data%rwntl
      output_data%hrumono(51, j) = output_data%hrumono(51, j) + phosphorus_data%hmptl
      output_data%hrumono(52, j) = output_data%hrumono(52, j) + nitrogen_data%rmn2tl
      output_data%hrumono(53, j) = output_data%hrumono(53, j) + phosphorus_data%rmptl
      output_data%hrumono(54, j) = output_data%hrumono(54, j) + nitrogen_data%no3pcp
      output_data%hrumono(55, j) = output_data%hrumono(55, j) + weather_data%tmx(j)
      output_data%hrumono(56, j) = output_data%hrumono(56, j) + weather_data%tmn(j)
      output_data%hrumono(57, j) = output_data%hrumono(57, j) + weather_data%tmpav(j)
      output_data%hrumono(58, j) = output_data%hrumono(58, j) + weather_data%hru_ra(j)

      output_data%hrumono(61, j) = output_data%hrumono(61, j) + sediment_data%usle
      output_data%hrumono(62, j) = output_data%hrumono(62, j) + water_flux_data%qtile
      output_data%hrumono(63, j) = output_data%hrumono(63, j) + bacteria_data%bactrop + bacteria_data%bactsedp
      output_data%hrumono(64, j) = output_data%hrumono(64, j) + bacteria_data%bactrolp + bacteria_data%bactsedlp
      output_data%hrumono(65, j) = output_data%hrumono(65, j) + nitrogen_data%no3gw(j)
      output_data%hrumono(66, j) = output_data%hrumono(66, j) + phosphorus_data%minpgw(j)
      output_data%hrumono(67, j) = output_data%hrumono(67, j) + phosphorus_data%sedminpa(j) + phosphorus_data%sedminps(j)
      output_data%hrumono(68, j) = output_data%hrumono(68, j) + nitrogen_data%tileno3(j)
      output_data%hrumono(69, j) = output_data%hrumono(69, j) + nitrogen_data%latno3(j)
      output_data%hrumono(70, j) = output_data%hrumono(70, j) + water_flux_data%gw_qdeep(j)
      output_data%hrumono(71, j) = output_data%hrumono(71, j) + water_flux_data%latq(j) - water_flux_data%lpndloss - water_flux_data%lwetloss
      output_data%hrumono(72, j) = output_data%hrumono(72, j) + water_flux_data%vap_tile

      output_data%wtrmon(1, j) = output_data%wtrmon(1, j) + water_flux_data%pndev / cnv
      output_data%wtrmon(2, j) = output_data%wtrmon(2, j) + water_flux_data%pndsep / cnv
      output_data%wtrmon(3, j) = output_data%wtrmon(3, j) + water_flux_data%pndpcp / cnv
      output_data%wtrmon(4, j) = output_data%wtrmon(4, j) + water_flux_data%pndflwi / cnv
      output_data%wtrmon(5, j) = output_data%wtrmon(5, j) + sediment_data%pndsedin / topology_data%hru_ha(j)
      output_data%wtrmon(6, j) = output_data%wtrmon(6, j) + water_flux_data%pndflwo / cnv
      output_data%wtrmon(7, j) = output_data%wtrmon(7, j) + sediment_data%pndsedo / topology_data%hru_ha(j)
      output_data%wtrmon(8, j) = output_data%wtrmon(8, j) + water_flux_data%wetpcp / cnv
      output_data%wtrmon(9, j) = output_data%wtrmon(9, j) + water_flux_data%wetflwi / cnv
      output_data%wtrmon(10, j) = output_data%wtrmon(10, j) + sediment_data%wetsedi / topology_data%hru_ha(j)
      output_data%wtrmon(11, j) = output_data%wtrmon(11, j) + water_flux_data%wetev / cnv
      output_data%wtrmon(12, j) = output_data%wtrmon(12, j) + water_flux_data%wetsep / cnv
      output_data%wtrmon(13, j) = output_data%wtrmon(13, j) + water_flux_data%wetflwo / cnv
      output_data%wtrmon(14, j) = output_data%wtrmon(14, j) + sediment_data%wetsedo / topology_data%hru_ha(j)
      output_data%wtrmon(15, j) = output_data%wtrmon(15, j) + water_flux_data%potpcpmm
      output_data%wtrmon(16, j) = output_data%wtrmon(16, j) + water_flux_data%potevmm
      output_data%wtrmon(17, j) = output_data%wtrmon(17, j) + water_flux_data%potsepmm
      output_data%wtrmon(18, j) = output_data%wtrmon(18, j) + water_flux_data%potflwo
      output_data%wtrmon(19, j) = output_data%wtrmon(19, j) + water_flux_data%potflwi(j) / cnv
      output_data%wtrmon(20, j) = output_data%wtrmon(20, j) + sediment_data%potsedi(j) / topology_data%hru_ha(j)
      output_data%wtrmon(21, j) = output_data%wtrmon(21, j) + sediment_data%potsedo / topology_data%hru_ha(j)

      ! Watershed summations
      if (weather_data%ffcst == 0 .and. indices_data%iscen == 1) then
        output_data%wshddayo(1) = output_data%wshddayo(1) + water_flux_data%subp(j) * topology_data%hru_dafr(j)
        output_data%wshddayo(3) = output_data%wshddayo(3) + water_flux_data%surfq(j) * topology_data%hru_dafr(j)
        output_data%wshddayo(4) = output_data%wshddayo(4) + water_flux_data%latq(j) * topology_data%hru_dafr(j)
        output_data%wshddayo(5) = output_data%wshddayo(5) + septic_data%sepbtm(j) * topology_data%hru_dafr(j)
        output_data%wshddayo(6) = output_data%wshddayo(6) + water_flux_data%qdr(j) * topology_data%hru_dafr(j)
        output_data%wshddayo(7) = output_data%wshddayo(7) + water_flux_data%etday * topology_data%hru_dafr(j)
        output_data%wshddayo(8) = output_data%wshddayo(8) + weather_data%tmx(j) * topology_data%hru_dafr(j)
        output_data%wshddayo(9) = output_data%wshddayo(9) + weather_data%tmn(j) * topology_data%hru_dafr(j)
        output_data%wshddayo(12) = output_data%wshddayo(12) + sediment_data%sedyld(j)
        output_data%wshddayo(13) = output_data%wshddayo(13) + sediment_data%pndsedin
        output_data%wshddayo(14) = output_data%wshddayo(14) + sediment_data%pndsedo
        output_data%wshddayo(15) = output_data%wshddayo(15) + sediment_data%pndsedc
        output_data%wshddayo(16) = output_data%wshddayo(16) + sediment_data%wetsedi
        output_data%wshddayo(17) = output_data%wshddayo(17) + sediment_data%wetsedo
        output_data%wshddayo(18) = output_data%wshddayo(18) + sediment_data%wetsedc
        output_data%wshddayo(19) = output_data%wshddayo(19) + water_flux_data%pndev
        output_data%wshddayo(20) = output_data%wshddayo(20) + water_flux_data%pndsep
        output_data%wshddayo(21) = output_data%wshddayo(21) + water_flux_data%pndpcp
        output_data%wshddayo(22) = output_data%wshddayo(22) + water_flux_data%pndflwi
        output_data%wshddayo(23) = output_data%wshddayo(23) + water_flux_data%pndflwo
        output_data%wshddayo(24) = output_data%wshddayo(24) + water_flux_data%wetev
        output_data%wshddayo(25) = output_data%wshddayo(25) + water_flux_data%wetsep
        output_data%wshddayo(26) = output_data%wshddayo(26) + water_flux_data%wetpcp
        output_data%wshddayo(27) = output_data%wshddayo(27) + water_flux_data%wetflwi
        output_data%wshddayo(28) = output_data%wshddayo(28) + water_flux_data%wetflwo
        output_data%wshddayo(33) = output_data%wshddayo(33) + water_flux_data%pndflwi - water_flux_data%pndflwo
        output_data%wshddayo(35) = output_data%wshddayo(35) + water_state_data%sol_sw(j) * topology_data%hru_dafr(j)
        output_data%wshddayo(36) = output_data%wshddayo(36) + water_flux_data%snomlt * topology_data%hru_dafr(j)
        output_data%wshddayo(37) = output_data%wshddayo(37) + water_flux_data%snoev * topology_data%hru_dafr(j)
        output_data%wshddayo(38) = output_data%wshddayo(38) + water_flux_data%tloss * topology_data%hru_dafr(j)
        output_data%wshddayo(39) = output_data%wshddayo(39) + water_flux_data%snofall * topology_data%hru_dafr(j)
        output_data%wshddayo(40) = output_data%wshddayo(40) + nitrogen_data%sedorgn(j) * topology_data%hru_dafr(j)
        output_data%wshddayo(41) = output_data%wshddayo(41) + phosphorus_data%sedorgp(j) * topology_data%hru_dafr(j)
        output_data%wshddayo(42) = output_data%wshddayo(42) + nitrogen_data%surqno3(j) * topology_data%hru_dafr(j)
        output_data%wshddayo(43) = output_data%wshddayo(43) + phosphorus_data%surqsolp(j) * topology_data%hru_dafr(j)
        output_data%wshddayo(44) = output_data%wshddayo(44) + nitrogen_data%nplnt(j) * topology_data%hru_dafr(j)
        output_data%wshddayo(45) = output_data%wshddayo(45) + nitrogen_data%latno3(j) * topology_data%hru_dafr(j)
        output_data%wshddayo(46) = output_data%wshddayo(46) + nitrogen_data%percn(j) * topology_data%hru_dafr(j)

        ! Wshddayo(47) - wshddayo (103) not used

        output_data%wshddayo(104) = output_data%wshddayo(104) + water_flux_data%gw_q(j) * topology_data%hru_dafr(j)
        output_data%wshddayo(105) = output_data%wshddayo(105) + water_flux_data%revapday * topology_data%hru_dafr(j)
        output_data%wshddayo(106) = output_data%wshddayo(106) + water_flux_data%gwseep * topology_data%hru_dafr(j)
        output_data%wshddayo(107) = output_data%wshddayo(107) + water_flux_data%rchrg(j) * topology_data%hru_dafr(j)
        output_data%wshddayo(108) = output_data%wshddayo(108) + water_flux_data%pet_day * topology_data%hru_dafr(j)
        output_data%wshddayo(109) = output_data%wshddayo(109) + water_flux_data%qtile * topology_data%hru_dafr(j)
        output_data%wshddayo(110) = output_data%wshddayo(110) + nitrogen_data%no3gw(j) * topology_data%hru_dafr(j)
        output_data%wshddayo(111) = output_data%wshddayo(111) + nitrogen_data%tileno3(j) * topology_data%hru_dafr(j)
        output_data%wshddayo(113) = output_data%wshddayo(113) + water_flux_data%gw_qdeep(j) * topology_data%hru_dafr(j)
        do ii=1, output_data%mstdo
          if (output_data%wshddayo(ii).ne.output_data%wshddayo(ii)) output_data%wshddayo(ii) = 0  ! Float error debug, Jaehak Jeong, 2011 Feb
        end do

      else if (weather_data%ffcst == 1) then
        if (j == 1) control_data%fcstcnt = control_data%fcstcnt + 1
        output_data%fcstaao(1) = output_data%fcstaao(1) + water_flux_data%subp(j) * topology_data%hru_dafr(j)
        output_data%fcstaao(2) = output_data%fcstaao(2) + water_flux_data%snofall * topology_data%hru_dafr(j)
        output_data%fcstaao(3) = output_data%fcstaao(3) + water_flux_data%snomlt * topology_data%hru_dafr(j)
        output_data%fcstaao(4) = output_data%fcstaao(4) + water_flux_data%snoev * topology_data%hru_dafr(j)
        output_data%fcstaao(5) = output_data%fcstaao(5) + (water_flux_data%qday + water_flux_data%tloss) * topology_data%hru_dafr(j)
        output_data%fcstaao(6) = output_data%fcstaao(6) + water_flux_data%latq(j) * topology_data%hru_dafr(j)
        output_data%fcstaao(7) = output_data%fcstaao(7) + water_flux_data%qtile * topology_data%hru_dafr(j)
        output_data%fcstaao(8) = output_data%fcstaao(8) + water_flux_data%gw_q(j) * topology_data%hru_dafr(j)
        output_data%fcstaao(9) = output_data%fcstaao(9) + water_flux_data%revapday * topology_data%hru_dafr(j)
        output_data%fcstaao(10) = output_data%fcstaao(10) + water_flux_data%gwseep * topology_data%hru_dafr(j)
        output_data%fcstaao(11) = output_data%fcstaao(11) + water_flux_data%rchrg(j) * topology_data%hru_dafr(j)
        output_data%fcstaao(12) = output_data%fcstaao(12) + water_flux_data%qdr(j) * topology_data%hru_dafr(j)
        output_data%fcstaao(13) = output_data%fcstaao(13) + septic_data%sepbtm(j) * topology_data%hru_dafr(j)
        output_data%fcstaao(14) = output_data%fcstaao(14) + water_flux_data%etday * topology_data%hru_dafr(j)
        output_data%fcstaao(15) = output_data%fcstaao(15) + water_flux_data%pet_day * topology_data%hru_dafr(j)
        output_data%fcstaao(16) = output_data%fcstaao(16) + water_flux_data%tloss * topology_data%hru_dafr(j)
      end if

      ! Pesticide summary
      if (pesticide_data%hrupest(j) == 1) then
        do k = 1, topology_data%npmx
          ! HRU summary
          pesticide_data%hrupstd(k, 1, j) = pesticide_data%pst_surq(k, j) * 1.e6 * topology_data%hru_ha(j)
          pesticide_data%hrupstd(k, 2, j) = pesticide_data%pst_sed(k, j) * 1.e6 * topology_data%hru_ha(j)
          pesticide_data%hrupstd(k, 3, j) = (pesticide_data%pst_surq(k, j) + pesticide_data%pst_sed(k, j)) * 1.e6
          pesticide_data%hrupstd(k, 4, j) = pesticide_data%lat_pst(k) * 1.e6 * topology_data%hru_ha(j)
          ! Watershed summary
          pesticide_data%wpstdayo(k, 1) = pesticide_data%wpstdayo(k, 1) + pesticide_data%pst_surq(k, j) * topology_data%hru_dafr(j) &
            * 1.e6
          pesticide_data%wpstdayo(k, 2) = pesticide_data%wpstdayo(k, 2) + pesticide_data%pst_sed(k, j) * topology_data%hru_dafr(j) * &
            1.e6
          pesticide_data%wpstdayo(k, 3) = pesticide_data%wpstdayo(k, 3) + pesticide_data%pstsol(k) * topology_data%hru_dafr(j)
          pesticide_data%wpstdayo(k, 4) = pesticide_data%wpstdayo(k, 4) + pesticide_data%lat_pst(k) * topology_data%hru_dafr(j)
        end do
      end if
    end if

    return
  end subroutine sumv
end module swat_sumv_kernel
