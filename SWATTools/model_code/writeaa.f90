module swat_writeaa_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_hruaa_kernel, only: hruaa
  use swat_impndaa_kernel, only: impndaa
  use swat_rchaa_kernel, only: rchaa
  use swat_rsedaa_kernel, only: rsedaa
  use swat_stdaa_kernel, only: stdaa
  use swat_subaa_kernel, only: subaa
  use parm, only: bacteria_data, carbon_data, control_data, hydrology_data, indices_data, input_data, &
    & management_data, nitrogen_data, output_data, pesticide_data, phosphorus_data, plant_data, &
    & septic_data, soil_data, topology_data, water_flux_data, weather_data
  implicit none
  private
  public :: writeaa
contains

  subroutine writeaa

    !> @brief This subroutine writes average annual output
    !!
    !! @param[in] management_data%aairr(:)
    !!     average annual amount of irrigation water applied to HRU (units: mm H2O)
    !! @param[in] plant_data%bio_aams(:)
    !!     average annual biomass (dry weight) in HRU (units: metric tons/ha)
    !! @param[in] plant_data%bio_hv(:,:,:)
    !!     harvested biomass (dry weight) (units: kg/ha)
    !! @param[in] topology_data%da_ha
    !!     area of watershed in hectares (units: ha)
    !! @param[in] topology_data%hru_dafr(:)
    !!     fraction of watershed area in HRU
    !! @param[in] output_data%hruaao
    !!     HRU average annual output array (units: varies)
    !! @param[in] pesticide_data%hrupest(:)
    !!     pesticide use flag: 0: no pesticides used in HRU 1: pesticides used in HRU
    !! @param[in] pesticide_data%hrupsta(:,1,:)
    !!     amount of pesticide type in surface runoff contribution to stream from HRU during
    !!     simulation (in solution) (units: mg pst)
    !! @param[in] pesticide_data%hrupsta(:,2,:)
    !!     amount of pesticide type in surface runoff contribution to stream from HRU during
    !!     simulation (sorbed to sediment) (units: mg pst)
    !! @param[in] topology_data%icodes(:)
    !!     routing command code: 0 = finish 9 = save 1 = subbasin 10 = recday 2 = route 11 = reccnst
    !!     3 = routres 12 = structure 4 = transfer 13 = 5 = add 14 = saveconc 6 = rechour 15 = 7 =
    !!     recmon 8 = recyear
    !! @param[in] control_data%idaf
    !!     beginning day of simulation (units: julian date)
    !! @param[in] control_data%idal
    !!     ending day of simulation (units: julian date)
    !! @param[in] topology_data%ihouts(:)
    !!     For ICODES equal to 0: not used 1,2,3,5,7,8,10,11: hydrograph storage location number 4:
    !!     water source type (1=reach) (2=reservoir) 9: hydrograph storage location of data to be
    !!     printed to event file 14:hydrograph storage location of data to be printed to saveconc
    !!     file
    !! @param[in] topology_data%inum1s(:)
    !!     For ICODES equal to 0: not used 1: HRU number 2: reach number 3: reservoir number 4:
    !!     reach or res # flow is diverted from 5: hydrograph storage location of 1st dataset to be
    !!     added 7,8,9,10,11,14: file number
    !! @param[in] topology_data%inum2s(:)
    !!     For ICODES equal to 0,1,7,8,10,11: not used 2,3: inflow hydrograph storage location 4:
    !!     destination type (1=reach) (2=reservoir) 5: hydrograph storage location of 2nd dataset to
    !!     be added 9,14:print frequency (0=daily) (1=hourly)
    !! @param[in] topology_data%inum3s(:)
    !!     For ICODES equal to 0,1,2,3,5,7,8,10,11: not used 4: destination number. Reach or
    !!     reservoir receiving water 9: print format (0=normal, fixed format) (1=txt format for AV
    !!     interface,recday)
    !! @param[in] control_data%iprp
    !!     print code for output.pes file 0 do not print pesticide output 1 print pesticide output
    !! @param[in] management_data%irn(:)
    !!     average annual number of irrigation applications in HRU
    !! @param[in] plant_data%lai_aamx(:)
    !!     average annual maximum leaf area index in HRU
    !! @param[in] control_data%leapyr
    !!     leap year flag: 0 leap year 1 regular year
    !! @param[in] topology_data%mcr
    !!     max number of crops grown per year
    !! @param[in] control_data%nbyr
    !!     number of calendar years simulated management_data%ncrops(:,:,:)|
    !! @param[in] control_data%ndays(:)
    !!     julian date for last day of preceding month (where the array location is the number of
    !!     the month). The dates are for leap years (units: julian date)
    !! @param[in] control_data%ndmo(:)
    !!     cumulative number of days accrued in the month since the simulation began where the array
    !!     location number is the number of the month (units: days)
    !! @param[in] topology_data%nhru
    !!     number of HRUs in watershed
    !! @param[in] topology_data%npmx
    !!     number of different pesticides used in the simulation
    !! @param[in] topology_data%nres
    !!     number of reservoirs in watershed
    !! @param[in] management_data%nrot(:)
    !!     number of years of rotation
    !! @param[in] control_data%nyskip
    !!     number of years to skip output summarization and printing
    !! @param[in] output_data%rchaao
    !!     reach average annual output array (units: varies)
    !! @param[in] output_data%resouta(3,:)
    !!     sediment entering reservoir during simulation (units: metric tons)
    !! @param[in] output_data%resouta(4,:)
    !!     sediment leaving reservoir during simulation (units: metric tons)
    !! @param[in] output_data%resouta(17,:)
    !!     evaporation from reservoir during simulation (units: m^3 H2O)
    !! @param[in] output_data%resouta(18,:)
    !!     seepage from reservoir during simulation (units: m^3 H2O)
    !! @param[in] output_data%resouta(19,:)
    !!     precipitation on reservoir during simulation (units: m^3 H2O)
    !! @param[in] output_data%resouta(20,:)
    !!     water flowing into reservoir during simulation (units: m^3 H2O)
    !! @param[in] output_data%resouta(21,:)
    !!     water flowing out of reservoir during simulation (units: m^3 H2O)
    !! @param[in] bacteria_data%sbactlchlp
    !!     average annual number of less persistent bacteria lost from soil surface layer by
    !!     percolation (units: # colonies/ha)
    !! @param[in] bacteria_data%sbactlchp
    !!     average annual number of persistent bacteria lost from soil surface layer by percolation
    !!     (units: # colonies/ha)
    !! @param[in] bacteria_data%sbactrolp
    !!     average annual number of less persistent bacteria transported to main channel with
    !!     surface runoff in solution (units: # colonies/ha)
    !! @param[in] bacteria_data%sbactrop
    !!     average annual number of persistent bacteria transported to main channel with surface
    !!     runoff in solution (units: # colonies/ha)
    !! @param[in] bacteria_data%sbactsedlp
    !!     average annual number of less persistent bacteria transported with sediment in surface
    !!     runoff (units: # colonies/ha)
    !! @param[in] bacteria_data%sbactsedp
    !!     average annual number of persistent bacteria transported with sediment in surface runoff
    !!     (units: # colonies/ha)
    !! @param[in] bacteria_data%sdiegrolpq
    !!     average annual change in the number of less persistent bacteria colonies in soil solution
    !!     in watershed (units: # colonies/ha)
    !! @param[in] bacteria_data%sdiegrolps
    !!     average annual change in the number of less persistent bacteria colonies on soil
    !!     particles in watershed (units: # colonies/ha)
    !! @param[in] bacteria_data%sdiegropq
    !!     average annual change in the number of persistent bacteria colonies in soil solution in
    !!     watershed (units: # colonies/ha)
    !! @param[in] bacteria_data%sdiegrops
    !!     average annual change in the number of persistent bacteria colonies on soil particles in
    !!     watershed (units: # colonies/ha)
    !! @param[in] hydrology_data%shyd(1,:)
    !!     water (units: m^3 H2O)
    !! @param[in] hydrology_data%shyd(2,:)
    !!     sediment or suspended solid load (units: metric tons)
    !! @param[in] hydrology_data%shyd(3,:)
    !!     organic nitrogen (units: kg N)
    !! @param[in] hydrology_data%shyd(4,:)
    !!     organic phosphorus (units: kg P)
    !! @param[in] hydrology_data%shyd(5,:)
    !!     nitrate (units: kg N)
    !! @param[in] hydrology_data%shyd(6,:)
    !!     soluble phosphorus (units: kg P)
    !! @param[in] hydrology_data%shyd(7,:)
    !!     soluble pesticide (units: mg pst)
    !! @param[in] hydrology_data%shyd(8,:)
    !!     sorbed pesticide (units: mg pst)
    !! @param[in] nitrogen_data%sno3up
    !!     amount of nitrate moving upward in the soil profile in watershed (units: kg N/ha)
    !! @param[in] phosphorus_data%sol_actp(:,:)
    !!     amount of phosphorus stored in the active mineral phosphorus pool (units: kg P/ha)
    !! @param[in] nitrogen_data%sol_aorgn(:,:)
    !!     amount of nitrogen stored in the active organic (humic) nitrogen pool (units: kg N/ha)
    !! @param[in] nitrogen_data%sol_fon(:,:)
    !!     amount of nitrogen stored in the fresh organic (residue) pool (units: kg N/ha)
    !! @param[in] phosphorus_data%sol_fop(:,:)
    !!     amount of phosphorus stored in the fresh organic (residue) pool (units: kg P/ha)
    !! @param[in] soil_data%sol_nly(:)
    !!     number of layers in soil profile
    !! @param[in] nitrogen_data%sol_no3(:,:)
    !!     amount of nitrogen stored in the nitrate pool. (units: kg N/ha)
    !! @param[in] nitrogen_data%sol_orgn(:,:)
    !!     amount of nitrogen stored in the stable organic N pool (units: kg N/ha)
    !! @param[in] phosphorus_data%sol_orgp(:,:)
    !!     amount of phosphorus stored in the organic P pool (units: kg P/ha)
    !! @param[in] phosphorus_data%sol_solp(:,:)
    !!     amount of phosohorus stored in solution (units: kg P/ha)
    !! @param[in] phosphorus_data%sol_stap(:,:)
    !!     amount of phosphorus in the soil layer stored in the stable mineral phosphorus pool
    !!     (units: kg P/ha)
    !! @param[in] water_flux_data%spadyev
    !!     average annual amount of water removed from potholes by evaporation in watershed (units:
    !!     mm H2O)
    !! @param[in] water_flux_data%spadyo
    !!     average annual amount of water released to main channel from potholes in watershed
    !!     (units: mm H2O)
    !! @param[in] water_flux_data%spadyrfv
    !!     average annual amount of precipitation on potholes in watershed (units: mm H2O)
    !! @param[in] water_flux_data%spadysp
    !!     average annual amount of water removed from potholes by seepage in watershed (units: mm
    !!     H2O)
    !! @param[in] output_data%subaao
    !!     subbasin average annual output array (units: varies)
    !! @param[in] soil_data%sumix(:)
    !!     sum of mixing efficiencies in HRU
    !! @param[in] output_data%wshd_aamon(:,:)
    !!     array of watershed monthly average values (units: varies)
    !! @param[in] nitrogen_data%wshd_dnit
    !!     average annual amount of nitrogen lost from nitrate pool due to denitrification in
    !!     watershed (units: kg N/ha)
    !! @param[in] nitrogen_data%wshd_fixn
    !!     average annual amount of nitrogen added to plant biomass via fixation (units: kg N/ha)
    !! @param[in] phosphorus_data%wshd_fminp
    !!     average annual amount of mineral P applied in watershed (units: kg P/ha)
    !! @param[in] nitrogen_data%wshd_fnh3
    !!     average annual amount of NH3-N applied in watershed (units: kg N/ha)
    !! @param[in] nitrogen_data%wshd_fno3
    !!     average annual amount of NO3-N applied in watershed (units: kg N/ha)
    !! @param[in] nitrogen_data%wshd_forgn
    !!     average annual amount of organic N applied in watershed (units: kg N/ha)
    !! @param[in] phosphorus_data%wshd_forgp
    !!     average annual amount of organic P applied in watershed (units: kg P/ha)
    !! @param[in] nitrogen_data%wshd_ftotn
    !!     average annual amount of N (mineral & organic) applied in watershed (units: kg N/ha)
    !! @param[in] phosphorus_data%wshd_ftotp
    !!     average annual amount of P (mineral & organic) applied in watershed (units: kg P/ha)
    !! @param[in] nitrogen_data%wshd_hmn
    !!     average annual amount of nitrogen moving from active organic to nitrate pool in watershed
    !!     (units: kg N/ha)
    !! @param[in] phosphorus_data%wshd_hmp
    !!     average annual amount of phosphorus moving from organic to labile pool in watershed
    !!     (units: kg P/ha)
    !! @param[in] nitrogen_data%wshd_nitn
    !!     average annual amount of nitrogen moving from the NH3 to the NO3 pool by nitrification in
    !!     the watershed (units: kg N/ha)
    !! @param[in] plant_data%wshd_nstrs
    !!     average annual number of nitrogen stress units in watershed (units: stress units)
    !! @param[in] phosphorus_data%wshd_pal
    !!     average annual amount of phosphorus moving from labile mineral to active mineral pool in
    !!     watershed (units: kg P/ha)
    !! @param[in] phosphorus_data%wshd_pas
    !!     average annual amount of phosphorus moving from active mineral to stable mineral pool in
    !!     watershed (units: kg P/ha)
    !! @param[in] phosphorus_data%wshd_plch
    !!     average annual amount of phosphorus leached into second soil layer (units: kg P/ha)
    !! @param[in,out] pesticide_data%wshd_pstap(:)
    !!     total amount of pesticide type applied in watershed during simulation (units: kg pst/ha)
    !! @param[in,out] pesticide_data%wshd_pstdg(:)
    !!     amount of pesticide lost through degradation in watershed (units: kg pst/ha)
    !! @param[in] plant_data%wshd_pstrs
    !!     average annual number of phosphorus stress units in watershed (units: stress units)
    !! @param[in] phosphorus_data%wshd_pup
    !!     average annual amount of plant uptake of phosphorus (units: kg P/ha)
    !! @param[in] nitrogen_data%wshd_raino3
    !!     average annual amount of NO3 added to soil by rainfall in watershed (units: kg N/ha)
    !! @param[in] nitrogen_data%wshd_rmn
    !!     average annual amount of nitrogen moving from fresh organic (residue) to nitrate and
    !!     active organic pools in watershed (units: kg N/ha)
    !! @param[in] phosphorus_data%wshd_rmp
    !!     average annual amount of phosphorus moving from fresh organic (residue) to labile and
    !!     organic pools in watershed (units: kg P/ha)
    !! @param[in] nitrogen_data%wshd_rwn
    !!     average annual amount of nitrogen moving from active organic to stable organic pool in
    !!     watershed (units: kg N/ha)
    !! @param[in] plant_data%wshd_tstrs
    !!     average annual number of temperature stress units in watershed (units: stress units)
    !! @param[in] nitrogen_data%wshd_voln
    !!     average annual amount if nitrogen lost by ammonia volatilization in watershed (units: kg
    !!     N/ha)
    !! @param[in] plant_data%wshd_wstrs
    !!     average annual number of water stress units in watershed (units: stress units)
    !! @param[in] plant_data%wshd_yldn
    !!     amount of nitrogen removed from soil in watershed in the yield (units: kg N/ha)
    !! @param[in] plant_data%wshd_yldp
    !!     amount of phosphorus removed from soil in watershed in the yield (units: kg P/ha)
    !! @param[in] output_data%wshdaao
    !!     watershed average annual output array (units: varies)
    !! @param[in] output_data%wtraa(:,:)
    !!     HRU impoundment average annual output array (units: varies)
    !! @param[in] plant_data%yldaa(:)
    !!     average annual yield (dry weight) in HRU (units: metric tons/ha)
    !! @param[in] plant_data%yldkg(:,:,:)
    !!     yield (dry weight) by crop type in the HRU (units: kg/ha)
    !! @param[out] phosphorus_data%basminpf
    !!     final average amount of phosphorus in the mineral P pool in watershed soil (units: kg
    !!     P/ha)
    !! @param[out] nitrogen_data%basno3f
    !!     final average amount of nitrogen in the nitrate pool in watershed soil (units: kg N/ha)
    !! @param[out] nitrogen_data%basorgnf
    !!     final average amount of nitrogen in the organic N pool in watershed soil (units: kg N/ha)
    !! @param[out] phosphorus_data%basorgpf
    !!     final average amount of phosphorus in the organic P pool in watershed soil (units: kg
    !!     P/ha)
    !! @param[out] plant_data%bio_aahv(:,:,:)
    !!     harvested biomass of plant (units: kg/ha)
    !! @param[out] input_data%resdata(1)
    !!     average annual evaporation from reservoirs in watershed (units: mm H2O)
    !! @param[out] input_data%resdata(2)
    !!     average annual seepage from reservoirs in watershed (units: mm H2O)
    !! @param[out] input_data%resdata(3)
    !!     average annual precipitation on reservoirs in watershed (units: mm H2O)
    !! @param[out] input_data%resdata(4)
    !!     average annual amount of water transported into reservoirs in watershed (units: mm H2O)
    !! @param[out] input_data%resdata(5)
    !!     average annual amount of sediment transported into reservoirs in watershed (units: metric
    !!     tons/ha)
    !! @param[out] input_data%resdata(6)
    !!     average annual amount of water transported out of reservoirs in watershed (units: mm H2O)
    !! @param[out] input_data%resdata(7)
    !!     average annual amount of sediment transported out of reservoirs in watershed (units:
    !!     metric tons/ha)
    !! @param[out] plant_data%yldn(:,:,:)
    !!     average value for yield of crop (units: kg/ha)
    !! @par Local definitions
    !! - ic: hydrograph storage location number
    !! - idum: line # in .fig file
    !! - ii: counter
    !! - j: counter
    !! - k: counter
    !! - ly: counter
    !! - nicr: crop number in sequence within year
    !! - nnro: year number in rotation sequence
    !! - summinp: total mineral P in HRU soil profile (units: kg P/ha)
    !! - sumno3: total nitrate in HRU soil profile (units: kg N/ha)
    !! - sumorgn: total organic N in HRU soil profile (units: kg N/ha)
    !! - sumorgp: total organic P in HRU soil profile (units: kg P/ha)
    !! - yrs: length of simulation (units: years)
    !! - xmm: number of months simulated (units: months)
    !! - xx: days in year
    !! @par Called routines
    !! - Intrinsic: real*8
    !! - SWAT: hruaa, impndaa, rchaa, subaa, stdaa
    !!

    ! Local variables
    integer(int64) :: idmm

    real(real64) :: yrs, xx, xmm, sumno3, sumorgn, summinp, sumorgp
    integer(int64) :: j, nicr, k, ly, ic, ii

    ! Calculate number of years simulated
    yrs = 0.
    do j = 1, control_data%nbyr
      xx = 0.
      xx = 366. - dfloat(control_data%leapyr)
      if (j > control_data%nyskip) then
        if (j == 1 .and. control_data%idaf > 0) then
          yrs = yrs + (xx - (dfloat(control_data%idaf) - 1. - dfloat(control_data%fcstcnt))) / xx
        else if (j == control_data%nbyr .and. control_data%idal > 0) then
          yrs = yrs + ((dfloat(control_data%idal) - dfloat(control_data%fcstcnt)) / xx)
        else
          yrs = yrs + 1.
        end if
      end if
    end do
    if (yrs <= 0) return

    if (topology_data%da_ha < 1.e-9) then
      output_data%rchaao = output_data%rchaao / yrs
      if (output_data%iprint /=1) then
        call rchaa(yrs)
        call rsedaa(yrs)
      end if
      return
    end if

    ! Calculate average annual values for HRU data
    output_data%hruaao = output_data%hruaao / yrs
    output_data%wtraa = output_data%wtraa / yrs
    plant_data%bio_aams = plant_data%bio_aams / yrs
    plant_data%lai_aamx = plant_data%lai_aamx / yrs
    plant_data%yldaa = plant_data%yldaa / yrs
    management_data%irn = management_data%irn / yrs
    management_data%aairr = management_data%aairr / yrs
    do j = 1, topology_data%nhru
      do nicr = 1, topology_data%mcrhru(j)
        if (management_data%ncrops(nicr, j) > 0) then
          plant_data%yldn(nicr, j) = plant_data%yldkg(nicr, j) /  management_data%ncrops(nicr, j)
          plant_data%bio_aahv(nicr, j) = plant_data%bio_hv(nicr, j) / management_data%ncrops(nicr, j)
        else
          plant_data%yldn(nicr, j) = 0.
          plant_data%bio_aahv(nicr, j) = 0.
        end if
      end do
    end do
    pesticide_data%hrupsta = pesticide_data%hrupsta / yrs
    soil_data%sumix = soil_data%sumix / yrs

    ! Calculate average annual values for reach data
    output_data%rchaao = output_data%rchaao / yrs

    ! Calculate average annual values for subbasin data
    output_data%subaao = output_data%subaao / yrs

    ! Calculate average annual values for reservoir data
    output_data%resouta = output_data%resouta / yrs
    do j = 1, topology_data%nres
      input_data%resdata(1) = input_data%resdata(1) + output_data%resouta(17, j)
      input_data%resdata(2) = input_data%resdata(2) + output_data%resouta(18, j)
      input_data%resdata(3) = input_data%resdata(3) + output_data%resouta(19, j)
      input_data%resdata(4) = input_data%resdata(4) + output_data%resouta(20, j)
      input_data%resdata(5) = input_data%resdata(5) + output_data%resouta(3, j)
      input_data%resdata(6) = input_data%resdata(6) + output_data%resouta(21, j)
      input_data%resdata(7) = input_data%resdata(7) + output_data%resouta(4, j)
    end do
    input_data%resdata(1) = input_data%resdata(1) / (topology_data%da_ha * 10.)
    input_data%resdata(2) = input_data%resdata(2) / (topology_data%da_ha * 10.)
    input_data%resdata(3) = input_data%resdata(3) / (topology_data%da_ha * 10.)
    input_data%resdata(4) = input_data%resdata(4) / (topology_data%da_ha * 10.)
    input_data%resdata(5) = input_data%resdata(5) / topology_data%da_ha
    input_data%resdata(6) = input_data%resdata(6) / (topology_data%da_ha * 10.)
    input_data%resdata(7) = input_data%resdata(7) / topology_data%da_ha

    ! Calculate average annual values for watershed data
    output_data%wshdaao = output_data%wshdaao / yrs
    pesticide_data%wpstaao = pesticide_data%wpstaao / yrs
    ! Convert metric tons to metric tons/ha
    output_data%wshdaao(11) = output_data%wshdaao(11) / topology_data%da_ha
    ! Wshdaao(12) converted in writem.f
    do j = 13, 18
      output_data%wshdaao(j) = output_data%wshdaao(j) / topology_data%da_ha
    end do
    ! Convert m^3 H2O to mm H2O
    do j = 19, 34
      output_data%wshdaao(j) = output_data%wshdaao(j) / (topology_data%da_ha * 10.)
    end do
    pesticide_data%wshd_pstap = pesticide_data%wshd_pstap / yrs
    pesticide_data%wshd_pstdg = pesticide_data%wshd_pstdg / yrs
    ! Calculate monthly averages
    do j = 1, 12
      xmm = dfloat(control_data%ndmo(j)) / dfloat(control_data%ndays(j+1) - control_data%ndays(j))
      if (xmm > 0.) then
        do k = 1, 8
          output_data%wshd_aamon(j, k) = output_data%wshd_aamon(j, k) / xmm
        end do
      end if
    end do
    ! Calculate average stresses for watershed
    plant_data%wshd_wstrs = plant_data%wshd_wstrs / yrs
    plant_data%wshd_tstrs = plant_data%wshd_tstrs / yrs
    plant_data%wshd_nstrs = plant_data%wshd_nstrs / yrs
    plant_data%wshd_pstrs = plant_data%wshd_pstrs / yrs
    plant_data%wshd_astrs = plant_data%wshd_astrs / yrs
    ! Calculate watershed pothole averages
    water_flux_data%spadyo = water_flux_data%spadyo / yrs
    water_flux_data%spadyosp = water_flux_data%spadyosp / yrs
    water_flux_data%spadyev = water_flux_data%spadyev / yrs
    water_flux_data%spadysp = water_flux_data%spadysp / yrs
    water_flux_data%spadyrfv = water_flux_data%spadyrfv / yrs
    ! Calculate watershed nutrient averages
    phosphorus_data%wshd_pup = phosphorus_data%wshd_pup / yrs
    phosphorus_data%wshd_plch = phosphorus_data%wshd_plch / yrs
    phosphorus_data%wshd_pinlet = phosphorus_data%wshd_pinlet / yrs
    phosphorus_data%wshd_ptile = phosphorus_data%wshd_ptile / yrs
    phosphorus_data%wshd_pal = phosphorus_data%wshd_pal / yrs
    phosphorus_data%wshd_pas = phosphorus_data%wshd_pas / yrs
    nitrogen_data%wshd_ftotn = nitrogen_data%wshd_ftotn / yrs
    phosphorus_data%wshd_ftotp = phosphorus_data%wshd_ftotp / yrs
    nitrogen_data%wshd_dnit = nitrogen_data%wshd_dnit / yrs
    nitrogen_data%wshd_fixn = nitrogen_data%wshd_fixn / yrs  ! Fix

    if (carbon_data%cswat == 0) then
      nitrogen_data%wshd_hmn = nitrogen_data%wshd_hmn / yrs  ! Humus n for active
      nitrogen_data%wshd_rwn = nitrogen_data%wshd_rwn / yrs  ! Active to stable
      phosphorus_data%wshd_hmp = phosphorus_data%wshd_hmp / yrs  ! Humus min on active org
    end if

    nitrogen_data%wshd_rmn = nitrogen_data%wshd_rmn / yrs  ! Min from fresh orgn
    phosphorus_data%wshd_rmp = phosphorus_data%wshd_rmp / yrs  ! Min from fresh orgp
    nitrogen_data%wshd_raino3 = nitrogen_data%wshd_raino3 / yrs
    nitrogen_data%wshd_fno3 = nitrogen_data%wshd_fno3 / yrs
    nitrogen_data%wshd_fnh3 = nitrogen_data%wshd_fnh3 / yrs
    nitrogen_data%wshd_forgn = nitrogen_data%wshd_forgn / yrs
    phosphorus_data%wshd_fminp = phosphorus_data%wshd_fminp / yrs
    phosphorus_data%wshd_forgp = phosphorus_data%wshd_forgp / yrs
    plant_data%wshd_yldn = plant_data%wshd_yldn / yrs
    plant_data%wshd_yldp = plant_data%wshd_yldp / yrs
    nitrogen_data%wshd_voln = nitrogen_data%wshd_voln / yrs
    nitrogen_data%wshd_nitn = nitrogen_data%wshd_nitn / yrs
    nitrogen_data%sno3up = nitrogen_data%sno3up / yrs
    ! Calculate final nutrient levels in watershed soils
    do j = 1, topology_data%nhru
      sumno3 = 0.
      sumorgn = 0.
      summinp = 0.
      sumorgp = 0.
      do ly = 1, soil_data%sol_nly(j)
        sumno3 = sumno3 + nitrogen_data%sol_no3(ly, j)
        if (carbon_data%cswat == 0) then
          sumorgn = sumorgn + nitrogen_data%sol_aorgn(ly, j) + nitrogen_data%sol_orgn(ly, j) + &
            nitrogen_data%sol_fon(ly, j)
          sumorgp = sumorgp + phosphorus_data%sol_fop(ly, j) + phosphorus_data%sol_orgp(ly, j)
        end if
        if (carbon_data%cswat == 1) then
          sumorgn = sumorgn + nitrogen_data%sol_orgn(ly, j) + nitrogen_data%sol_fon(ly, j) + &
            carbon_data%sol_mn(ly, j)
          sumorgp = sumorgp + phosphorus_data%sol_fop(ly, j) + phosphorus_data%sol_orgp(ly, j) + &
            carbon_data%sol_mp(ly, j)
        end if
        ! Add by zhang
        ! =======================
        if (carbon_data%cswat == 2) then
          sumorgn = sumorgn + carbon_data%sol_lmn(ly, j) + carbon_data%sol_lsn(ly, j) + &
            carbon_data%sol_hpn(ly, j) + carbon_data%sol_bmn(ly, j) + carbon_data%sol_hsn(ly, j)
          sumorgp = sumorgp + phosphorus_data%sol_fop(ly, j) + phosphorus_data%sol_orgp(ly, j)
        end if
        ! Add by zhang
        ! =======================

        summinp = summinp + phosphorus_data%sol_solp(ly, j) + phosphorus_data%sol_actp(ly, j) + &
          phosphorus_data%sol_stap(ly, j)
      end do
      nitrogen_data%basno3f = nitrogen_data%basno3f + sumno3 * topology_data%hru_dafr(j)
      nitrogen_data%basorgnf = nitrogen_data%basorgnf + sumorgn * topology_data%hru_dafr(j)
      phosphorus_data%basminpf = phosphorus_data%basminpf + summinp * topology_data%hru_dafr(j)
      phosphorus_data%basorgpf = phosphorus_data%basorgpf + sumorgp * topology_data%hru_dafr(j)
    end do
    ! Calculate watershed bacteria averages
    bacteria_data%sdiegropq = bacteria_data%sdiegropq / yrs
    bacteria_data%sdiegrolpq = bacteria_data%sdiegrolpq / yrs
    bacteria_data%sdiegrops = bacteria_data%sdiegrops / yrs
    bacteria_data%sdiegrolps = bacteria_data%sdiegrolps / yrs
    bacteria_data%sbactrop = bacteria_data%sbactrop / yrs
    bacteria_data%sbactrolp = bacteria_data%sbactrolp / yrs
    bacteria_data%sbactsedp = bacteria_data%sbactsedp / yrs
    bacteria_data%sbactsedlp = bacteria_data%sbactsedlp / yrs
    bacteria_data%sbactlchp = bacteria_data%sbactlchp / yrs
    bacteria_data%sbactlchlp = bacteria_data%sbactlchlp / yrs

    ! Write average annual data
    if (output_data%iprint /= 1) then
      ! Write average annual output--HRU (output.hru)
      call hruaa(yrs)
      call impndaa(yrs)

      ! Write average annual output--reach (.rch)
      if (output_data%iprint /= 3) call rchaa(yrs)

      ! !! write average annual output--sediment routing (.sed)
      call rsedaa(yrs)

      ! Write average annual output--subbasin (output.sub)
      call subaa(yrs)
    end if

    ! Write average annual pesticide data (output.pes)
    if (control_data%iprp == 1) then
      write (30, 5500)
      do j = 1, topology_data%nhru
        if (pesticide_data%hrupest(j) == 1) then
          write (30, 5600) topology_data%subnum(j), topology_data%hruno(j), yrs, &
            (pesticide_data%hrupsta(k, 1, j), pesticide_data%hrupsta(k, 2, j), k = 1, topology_data%npmx)
        end if
      end do
    end if

    ! Write to hydrograph output file
    do idmm = 1, topology_data%mhyd
      ic = topology_data%ihouts(idmm)
      if (ic > 0) then
        write(11123, 9400) topology_data%icodes(idmm), ic, topology_data%inum1s(idmm), topology_data%inum2s(idmm), &
          topology_data%inum3s(idmm), topology_data%subed(ic), pesticide_data%recmonps(ic), pesticide_data%reccnstps(ic), &
          (hydrology_data%shyd(ii, ic), ii = 1, 8)
      end if
    end do

    ! Average septic outputs for output.std
    septic_data%wshd_sepno3 = septic_data%wshd_sepno3 / yrs
    septic_data%wshd_sepnh3 = septic_data%wshd_sepnh3 / yrs
    septic_data%wshd_seporgn = septic_data%wshd_seporgn / yrs
    septic_data%wshd_sepfon = septic_data%wshd_sepfon / yrs
    septic_data%wshd_seporgp = septic_data%wshd_seporgp / yrs
    septic_data%wshd_sepfop = septic_data%wshd_sepfop / yrs
    septic_data%wshd_sepsolp = septic_data%wshd_sepsolp / yrs
    septic_data%wshd_sepbod = septic_data%wshd_sepbod / yrs
    septic_data%wshd_sepmm = septic_data%wshd_sepmm / yrs
    ! Average septic outputs for output.std

    ! Write average annual summary tables in standard output file (.std)
    call stdaa()

    ! Write average annual forecast table
    if (weather_data%ffcst == 1 .and. control_data%fcstcnt > 0) then
      write (18, *) indices_data%iscen, (output_data%fcstaao(j), j = 1, 16)
    end if

    ! Write life span of septic HRUs (time to first failure, years)
    write(173,'(1/,a50)') ' Year the first failure occurred'
    write(173,'(1/,20x,a5,a7)') 'HRU',' Failyr'
    do j=1, topology_data%nhru
      if (septic_data%isep_opt(j)/=0) then
        if (septic_data%failyr(j)==0) write(173,'(20x,i5,a8)') j,' No Fail'
        if (septic_data%failyr(j)/=0) write(173,'(20x,i5,f7.3)') j, septic_data%failyr(j)
      end if
    end do

    return
    5500 format ("Average Annual Loadings")
    5600 format (1x, a5, a4, 1x, f4.0, 4x, 1x, 250(e16.4, 1x))
    ! Changed the format for hyd.out for Bill Komar
    9400 format (6(i8, 1x), 2(a10, 1x), 8e12.4)
  end subroutine writeaa
end module swat_writeaa_kernel
