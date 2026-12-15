module swat_varinit_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use parm, only: bacteria_data, conservation_data, control_data, hydrology_data, indices_data, &
    & nitrogen_data, pesticide_data, phosphorus_data, plant_data, sediment_data, septic_data, &
    & soil_data, water_flux_data, water_quality_data, water_state_data, watershed_data, weather_data
  implicit none
  private
  public :: varinit
contains

  subroutine varinit

    !> @brief This subroutine initializes variables for the daily simulation of the Land phase of the hydrologic cycle (the subbasin command loop)
    !!
    !! @param[in] water_state_data%deepst(:)
    !!     depth of water in deep aquifer (units: mm H2O)
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] control_data%nstep
    !!     number of lines of rainfall data for each day
    !! @param[in] weather_data%rainsub(:,:)
    !!     precipitation for the time step during the day in HRU (units: mm H2O)
    !! @param[in] water_state_data%shallst(:)
    !!     depth of water in shallow aquifer (units: mm H2O)
    !! @param[in] water_state_data%sno_hru(:)
    !!     amount of water stored as snow (units: mm H2O)
    !! @param[in] water_state_data%sol_sw(:)
    !!     amount of water stored in soil profile on any given day (units: mm H2O)
    !! @param[in] water_flux_data%subp(:)
    !!     precipitation for the day in HRU (units: mm H2O)
    !! @param[out] weather_data%al5
    !!     fraction of total rainfall that occurs during 0.5h of highest intensity rain
    !! @param[out] weather_data%albday
    !!     albedo for the day in HRU
    !! @param[out] nitrogen_data%auton
    !!     amount of nitrogen applied in auto-fert application (units: kg N/ha)
    !! @param[out] phosphorus_data%autop
    !!     amount of phosphorus applied in auto-fert application (units: kg P/ha)
    !! @param[out] bacteria_data%bactlchlp
    !!     less persistent bacteria removed from soil surface layer by percolation (units: #
    !!     colonies/ha)
    !! @param[out] bacteria_data%bactlchp
    !!     persistent bacteria removed from soil surface layer by percolation (units: # colonies/ha)
    !! @param[out] bacteria_data%bactrolp
    !!     less persistent bacteria transported to main channel with surface runoff (units: #
    !!     colonies/ha)
    !! @param[out] bacteria_data%bactrop
    !!     persistent bacteria transported to main channel with surface runoff (units: #
    !!     colonies/ha)
    !! @param[out] bacteria_data%bactsedlp
    !!     less persistent bacteria transported with sediment in surface runoff (units: #
    !!     colonies/ha)
    !! @param[out] bacteria_data%bactsedp
    !!     persistent bacteria transported with sediment in surface runoff (units: # colonies/ha)
    !! @param[out] plant_data%bioday
    !!     biomass generated on current day in HRU (units: kg)
    !! @param[out] water_state_data%bsprev
    !!     surface runoff lagged from prior day of simulation (units: mm H2O)
    !! @param[out] water_state_data%bssprev
    !!     lateral flow lagged from prior day of simulation (units: mm H2O)
    !! @param[out] water_flux_data%canev
    !!     amount of water evaporated from canopy storage (units: mm H2O)
    !! @param[out] nitrogen_data%cfertn
    !!     amount of nitrogen added to soil in continuous fertilizer operation on day (units: kg
    !!     N/ha)
    !! @param[out] phosphorus_data%cfertp
    !!     amount of phosphorus added to soil in continuous fertilizer operation on day (units: kg
    !!     P/ha)
    !! @param[out] hydrology_data%crk
    !!     percolation due to crack flow (units: mm H2O)
    !! @param[out] water_state_data%deepstp
    !!     depth of water in deep aquifer in HRU (units: mm H2O)
    !! @param[out] sediment_data%enratio
    !!     enrichment ratio calculated for day in HRU
    !! @param[out] water_flux_data%ep_day
    !!     actual amount of transpiration that occurs on day in HRU (units: mm H2O)
    !! @param[out] water_flux_data%ep_max
    !!     maximum amount of transpiration (plant et) that can occur on day in HRU (units: mm H2O)
    !! @param[out] water_flux_data%es_day
    !!     actual amount of evaporation (from soil) that occurs on day in HRU (units: mm H2O)
    !! @param[out] water_flux_data%etday
    !!     actual amount of evapotranspiration that occurs on day in HRU (units: mm H2O)
    !! @param[out] nitrogen_data%fertn
    !!     total amount of nitrogen added to soil in HRU on day (units: kg N/ha)
    !! @param[out] phosphorus_data%fertp
    !!     total amount of phosphorus added to soil in HRU on day (units: kg P/ha)
    !! @param[out] nitrogen_data%fixn
    !!     amount of nitrogen added to plant biomass via fixation on the day in HRU (units: kg N/ha)
    !! @param[out] nitrogen_data%grazn
    !!     amount of nitrogen added to soil in grazing on the day in HRU (units: kg N/ha)
    !! @param[out] phosphorus_data%grazp
    !!     amount of phosphorus added to soil in grazing on the day in HRU (units: kg P/ha)
    !! @param[out] water_flux_data%gwseep
    !!     amount of water recharging deep aquifer on current day (units: mm H2O)
    !! @param[out] water_flux_data%hhqday(:)
    !!     surface runoff from HRU for every hour in day (units: mm H2O)
    !! @param[out] nitrogen_data%hmntl
    !!     amount of nitrogen moving from active organic to nitrate pool in soil profile on current
    !!     day in HRU (units: kg N/ha)
    !! @param[out] phosphorus_data%hmptl
    !!     amount of phosphorus moving from the organic to labile pool in soil profile on current
    !!     day in HRU (units: kg P/ha)
    !! @param[out] water_flux_data%inflpcp
    !!     amount of precipitation that infiltrates into soil (enters soil) (units: mm H2O)
    !! @param[out] pesticide_data%lat_pst(:)
    !!     amount of pesticide in lateral flow in HRU for the day (units: kg pst/ha)
    !! @param[out] water_flux_data%latlyr
    !!     amount of water in lateral flow in layer in HRU for the day (units: mm H2O)
    !! @param[out] nitrogen_data%no3pcp
    !!     nitrate added to the soil in rainfall (units: kg N/ha)
    !! @param[out] hydrology_data%peakr
    !!     peak runoff rate for the day in HRU (units: m^3/s)
    !! @param[out] water_flux_data%pet_day
    !!     potential evapotranspiration for day in HRU (units: mm H2O)
    !! @param[out] water_flux_data%pndev
    !!     evaporation from pond on day (units: m^3 H2O)
    !! @param[out] water_flux_data%pndflwi
    !!     volume of water flowing into pond on day (units: m^3 H2O)
    !! @param[out] water_flux_data%pndflwo
    !!     volume of water flowing out of pond on day (units: m^3 H2O)
    !! @param[out] water_flux_data%pndpcp
    !!     precipitation on pond during day (units: m^3 H2O)
    !! @param[out] sediment_data%pndsedc
    !!     net change in sediment in pond during day (units: metric tons)
    !! @param[out] sediment_data%pndsedin
    !!     sediment inflow to the pond from HRU (units: metric tons)
    !! @param[out] sediment_data%pndsedo
    !!     sediment leaving pond during day (units: metric tons)
    !! @param[out] water_flux_data%pndsep
    !!     seepage from pond on day (units: m^3 H2O)
    !! @param[out] water_flux_data%potevmm
    !!     volume of water evaporated from pothole expressed as depth over HRU (units: mm H2O)
    !! @param[out] water_flux_data%potflwo
    !!     volume of water released to main channel from pothole exporessed as depth over HRU
    !!     (units: mm H2O)
    !! @param[out] water_flux_data%potpcpmm
    !!     precipitation falling on pothole water body expressed as depth over HRU (units: mm H2O)
    !! @param[out] sediment_data%potsedo
    !!     sediment released to main channel from HRU (units: t/ha)
    !! @param[out] water_flux_data%potsepmm
    !!     seepage from pothole expressed as depth over HRU (units: mm H2O)
    !! @param[out] weather_data%precipday
    !!     precipitation for the day in HRU (units: mm H2O)
    !! @param[out] weather_data%precipdt(:)
    !!     precipitation for the time step during day (units: mm H2O)
    !! @param[out] pesticide_data%pstsol(:)
    !!     soluble pesticide leached from bottom of soil profile (units: kg pst/ha)
    !! @param[out] water_flux_data%qday
    !!     surface runoff loading to main channel for day in HRU (units: mm H2O)
    !! @param[out] water_flux_data%qdfr
    !!     fraction of water yield that is surface runoff
    !! @param[out] water_flux_data%qtile
    !!     drainage tile flow for day in HRU (units: mm H2O)
    !! @param[out] water_flux_data%revapday
    !!     amount of water moving from the shallow aquifer into the soil profile or being taken up
    !!     by plant roots in the shallow aquifer (units: mm H2O)
    !! @param[out] nitrogen_data%rmn2tl
    !!     amount of nitrogen moving from the fresh organic (residue) to the nitrate(80%) and active
    !!     organic(20%) pools in soil profile on current day in HRU (units: kg N/ha)
    !! @param[out] phosphorus_data%rmp1tl
    !!     amount of phosphorus moving from the labile mineral pool to the active mineral pool in
    !!     the soil profile on the current day in the HRU (units: kg P/ha)
    !! @param[out] phosphorus_data%rmptl
    !!     amount of phosphorus moving from the fresh organic (residue) to the labile(80%) and
    !!     organic(20%) pools in soil profile on current day in HRU (units: kg P/ha)
    !! @param[out] phosphorus_data%roctl
    !!     amount of phosphorus moving from the active mineral pool to the stable mineral pool in
    !!     the soil profile on the current day in the HRU (units: kg P/ha)
    !! @param[out] nitrogen_data%rwntl
    !!     amount of nitrogen moving from active organic to stable organic pool in soil profile on
    !!     current day in HRU (units: kg N/ha)
    !! @param[out] septic_data%sepday
    !!     percolation from bottom of the soil layer on day in HRU (units: mm H2O)
    !! @param[out] water_state_data%shallstp
    !!     depth of water in shallow aquifer in HRU on previous day (units: mm H2O)
    !! @param[out] water_flux_data%snoev
    !!     amount of water in snow lost through sublimation on current day in HRU (units: mm H2O)
    !! @param[out] water_flux_data%snofall
    !!     amount of precipitation falling as freezing rain/snow on day in HRU (units: mm H2O)
    !! @param[out] water_flux_data%snomlt
    !!     amount of water in snow melt for the day in HRU (units: mm H2O)
    !! @param[out] water_state_data%snoprev
    !!     amount of water stored as snow on previous day (units: mm H2O)
    !! @param[out] soil_data%sol_rd
    !!     current rooting depth (units: mm)
    !! @param[out] water_quality_data%soxy
    !!     saturation dissolved oxygen concentration (units: mg/L)
    !! @param[out] water_state_data%sw_excess
    !!     amount of water in soil that exceeds field capacity (gravity drained water) (units: mm
    !!     H2O)
    !! @param[out] water_state_data%swprev
    !!     amount of water stored in soil profile in the HRU on the previous day (units: mm H2O)
    !! @param[out] water_flux_data%tloss
    !!     amount of water removed from surface runoff via transmission losses on day in HRU (units:
    !!     mm H2O)
    !! @param[out] hydrology_data%twlpnd
    !!     water lost through seepage from ponds on day in HRU (units: mm H2O)
    !! @param[out] hydrology_data%twlwet
    !!     water lost through seepage from wetlands on day in HRU (units: mm H2O)
    !! @param[out] nitrogen_data%uno3d
    !!     plant nitrogen deficiency for day in HRU (units: kg N/ha)
    !! @param[out] sediment_data%usle
    !!     daily soil loss predicted with USLE equation (units: metric tons/ha)
    !! @param[out] sediment_data%usle_ei
    !!     USLE erodibility index on day for HRU
    !! @param[out] weather_data%vpd
    !!     vapor pressure deficit (units: kPa)
    !! @param[out] watershed_data%voltot
    !!     total volume of cracks expressed as depth per unit area (units: mm)
    !! @param[out] nitrogen_data%wdntl
    !!     amount of nitrogen lost from nitrate pool by denitrification in soil profile on current
    !!     day in HRU (units: kg N/ha)
    !! @param[out] water_flux_data%wetev
    !!     evaporation from wetland for day (units: m^3 H2O)
    !! @param[out] water_flux_data%wetflwi
    !!     volume of water flowing in wetland on day (units: m^3 H2O)
    !! @param[out] water_flux_data%wetflwo
    !!     volume of water flowing out wetland on day (units: m^3 H2O)
    !! @param[out] water_flux_data%wetpcp
    !!     precipitation on wetland for day (units: m^3 H2O)
    !! @param[out] sediment_data%wetsedc
    !!     net change in sediment in wetland during day (units: metric tons)
    !! @param[out] sediment_data%wetsedi
    !!     sediment loading to wetland for day (units: metric tons)
    !! @param[out] sediment_data%wetsedo
    !!     sediment loading from wetland for day (units: metric tons)
    !! @param[out] water_flux_data%wetsep
    !!     seepage from wetland bottom for day (units: m^3 H2O)
    !! @par Local definitions
    !! - j: HRU number
    !! - ly: counter
    !!

    ! Local variables
    integer(int64) :: ii

    integer(int64) :: j

    j = indices_data%ihru

    ! Initialize variables
    weather_data%al5 = 0.
    weather_data%albday = 0.
    nitrogen_data%auton = 0.
    phosphorus_data%autop = 0.
    bacteria_data%bactlchlp = 0.
    bacteria_data%bactlchp = 0.
    bacteria_data%bactrolp = 0.
    bacteria_data%bactrop = 0.
    bacteria_data%bactsedlp = 0.
    bacteria_data%bactsedp = 0.
    plant_data%bioday = 0.
    water_state_data%bsprev = 0.
    water_state_data%bssprev = 0.
    water_flux_data%canev = 0.
    nitrogen_data%cfertn = 0.
    phosphorus_data%cfertp = 0.
    hydrology_data%crk = 0.
    water_state_data%deepstp = 0.
    water_state_data%deepstp = water_state_data%deepst(j)
    sediment_data%enratio = 0.
    water_flux_data%ep_day = 0.
    water_flux_data%ep_max = 0.
    water_flux_data%es_day = 0.
    water_flux_data%etday = 0.
    nitrogen_data%fertn = 0.
    phosphorus_data%fertp = 0.
    nitrogen_data%fixn = 0.
    nitrogen_data%grazn = 0.
    phosphorus_data%grazp = 0.
    water_flux_data%gwseep = 0.
    water_flux_data%hhqday = 0.
    nitrogen_data%hmntl = 0.
    phosphorus_data%hmptl = 0.
    water_flux_data%inflpcp = 0.
    pesticide_data%lat_pst = 0.
    water_flux_data%latlyr = 0.
    hydrology_data%lyrtile = 0.
    nitrogen_data%no3pcp = 0.
    hydrology_data%peakr = 0.
    water_flux_data%pet_day = 0.
    water_flux_data%pndev = 0.
    water_flux_data%pndflwi = 0.
    water_flux_data%pndflwo = 0.
    water_flux_data%pndpcp = 0.
    sediment_data%pndsedc = 0.
    sediment_data%pndsedin = 0.
    sediment_data%pndsedo = 0.

    sediment_data%pndsanin = 0.
    sediment_data%pndsilin = 0.
    sediment_data%pndclain = 0.
    sediment_data%pndsagin = 0.
    sediment_data%pndlagin = 0.
    sediment_data%pndsano = 0.
    sediment_data%pndsilo = 0.
    sediment_data%pndclao = 0.
    sediment_data%pndsago = 0.
    sediment_data%pndlago = 0.

    water_flux_data%pndsep = 0.
    water_flux_data%potevmm = 0.
    water_flux_data%potflwo = 0.
    water_flux_data%potpcpmm = 0.
    sediment_data%potsedo = 0.

    sediment_data%potsano = 0.
    sediment_data%potsilo = 0.
    sediment_data%potclao = 0.
    sediment_data%potsago = 0.
    sediment_data%potlago = 0.

    water_flux_data%potsepmm = 0.
    weather_data%precipday = 0.
    weather_data%precipday = water_flux_data%subp(j)
    weather_data%precipdt = 0.
    if (control_data%nstep > 0) then
      do ii = 1, control_data%nstep
        weather_data%precipdt(ii+1) = weather_data%rainsub(j, ii)
      end do
    end if
    pesticide_data%pstsol = 0.
    water_flux_data%qday = 0.
    water_flux_data%qdfr = 0.
    water_flux_data%qtile = 0.
    water_flux_data%revapday = 0.
    nitrogen_data%rmn2tl = 0.
    phosphorus_data%rmp1tl = 0.
    phosphorus_data%rmptl = 0.
    phosphorus_data%roctl = 0.
    nitrogen_data%rwntl = 0.
    septic_data%sepday = 0.
    water_state_data%shallstp = 0.
    water_state_data%shallstp = water_state_data%shallst(j)
    water_flux_data%snoev = 0.
    water_flux_data%snofall = 0.
    water_flux_data%snomlt = 0.
    water_state_data%snoprev = 0.
    water_state_data%snoprev = water_state_data%sno_hru(j)
    soil_data%sol_rd = 0.
    water_quality_data%soxy = 0.
    water_state_data%sw_excess = 0.
    water_state_data%swprev = 0.
    water_state_data%swprev = water_state_data%sol_sw(j)
    water_flux_data%tloss = 0.
    hydrology_data%twlpnd = 0.
    hydrology_data%twlwet = 0.
    nitrogen_data%uno3d = 0.
    sediment_data%usle = 0.
    sediment_data%usle_ei = 0.
    weather_data%vpd = 0.
    watershed_data%voltot = 0.
    nitrogen_data%wdntl = 0.
    water_flux_data%wetev = 0.
    water_flux_data%wetflwi = 0.
    water_flux_data%wetflwo = 0.
    water_flux_data%wetpcp = 0.
    sediment_data%wetsedc = 0.
    sediment_data%wetsedi = 0.
    sediment_data%wetsedo = 0.
    water_flux_data%wetsep = 0.
    plant_data%yield = 0.

    ! Urban modeling by J.Jeong
    sediment_data%sedprev = 0.
    conservation_data%ubnrunoff = 0.
    conservation_data%irmmdt = 0.
    sediment_data%hhsedy = 0.
    sediment_data%ubntss = 0.

    return
  end subroutine varinit
end module swat_varinit_kernel
