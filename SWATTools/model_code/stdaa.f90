module swat_stdaa_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: bacteria_data, control_data, hydrology_data, indices_data, input_data, &
    & management_data, nitrogen_data, output_data, phosphorus_data, plant_data, sediment_data, &
    & septic_data, soil_data, topology_data, water_flux_data
  implicit none
  private
  public :: stdaa
contains

  subroutine stdaa

    !> @brief This subroutine writes average annual output to .std file
    !!
    !! @param[in] management_data%aairr(:)
    !!     average annual amount of irrigation water applied to HRU (units: mm H2O)
    !! @param[in] phosphorus_data%basminpf
    !!     final average amount of phosphorus in the mineral P pool in watershed soil (units: kg
    !!     P/ha)
    !! @param[in] phosphorus_data%basminpi
    !!     initial average amount of phosphorus in the mineral P pool in watershed soil (units: kg
    !!     P/ha)
    !! @param[in] nitrogen_data%basno3f
    !!     final average amount of nitrogen in the nitrate pool in watershed soil (units: kg N/ha)
    !! @param[in] nitrogen_data%basno3i
    !!     initial average amount of nitrogen in the nitrate pool in watershed soil (units: kg N/ha)
    !! @param[in] nitrogen_data%basorgnf
    !!     final average amount of nitrogen in the organic N pool in watershed soil (units: kg N/ha)
    !! @param[in] nitrogen_data%basorgni
    !!     initial average amount of nitrogen in the organic N pool in watershed soil (units: kg
    !!     N/ha)
    !! @param[in] phosphorus_data%basorgpf
    !!     final average amount of phosphorus in the organic P pool in watershed soil (units: kg
    !!     P/ha)
    !! @param[in] phosphorus_data%basorgpi
    !!     initial average amount of phosphorus in the organic P pool in watershed soil (units: kg
    !!     P/ha)
    !! @param[in] plant_data%bio_aahv(:,:,:)
    !!     harvested biomass of plant (units: kg/ha)
    !! @param[in] plant_data%bio_aams(:)
    !!     average annual biomass (dry weight) in HRU (units: metric tons/ha)
    !! @param[in] hydrology_data%cn2(:)
    !!     SCS runoff curve number for moisture condition II
    !! @param[in] plant_data%cpnm(:)
    !!     four character code to represent crop name (units: NA)
    !! @param[in] topology_data%hru_km(:)
    !!     area of HRU in square kilometers (units: km^2)
    !! @param[in] topology_data%hru_sub(:)
    !!     subbasin in which HRU is located
    !! @param[in] output_data%hruaao(1,:)
    !!     precipitation in HRU during simulation (units: mm H2O)
    !! @param[in] output_data%hruaao(4,:)
    !!     amount of surface runoff to main channel from HRU during simulation (ignores impact of
    !!     transmission losses) (units: mm H2O)
    !! @param[in] output_data%hruaao(5,:)
    !!     amount of lateral flow contribution to main channel from HRU during simulation (units: mm
    !!     H2O)
    !! @param[in] output_data%hruaao(6,:)
    !!     amount of groundwater flow contribution to main channel from HRU during simulation
    !!     (units: mm H2O)
    !! @param[in] output_data%hruaao(12,:)
    !!     actual evapotranspiration in HRU during simulation (units: mm H2O)
    !! @param[in] output_data%hruaao(14,:)
    !!     sediment yield from HRU for simulation (units: metric tons/ha)
    !! @param[in] output_data%hruaao(22,:)
    !!     amount of irrigation water applied to HRU during simulation (units: mm H2O)
    !! @param[in] output_data%hruaao(28,:)
    !!     average annual amount of N (organic & mineral) auto-applied in HRU (units: kg N/ha)
    !! @param[in] output_data%hruaao(29,:)
    !!     average annual amount of P (organic & mineral) auto-applied in HRU (units: kg P/ha)
    !! @param[in] output_data%hruaao(35,:)
    !!     organic nitrogen in surface runoff in HRU during simulation (units: kg N/ha)
    !! @param[in] output_data%hruaao(37,:)
    !!     nitrate in surface runoff in HRU during simulation (units: kg N/ha)
    !! @param[in] output_data%hruaao(38,:)
    !!     nitrate in lateral flow in HRU during simulation (units: kg N/ha)
    !! @param[in] management_data%icr(:)
    !!     sequence number of crop grown within the current year
    !! @param[in] plant_data%idplt(:,:,:)
    !!     land cover code from crop.dat
    !! @param[in] ipot(:)
    !!     number of HRU (in subbasin) that is ponding water--the HRU that the surface runoff from
    !!     current HRU drains into. This variable is used only for rice paddys or closed
    !!     depressional areas
    !! @param[in] management_data%irn(:)
    !!     average annual number of irrigation applications in HRU
    !! @param[in] control_data%isproj
    !!     special project code: 1 test rewind (run simulation twice)
    !! @param[in] topology_data%mcr
    !!     max number of crops grown per year
    !! @param[in] topology_data%nhru
    !!     number of HRUs in watershed
    !! @param[in] management_data%nro(:)
    !!     sequence number of year in rotation
    !! @param[in] management_data%nrot(:)
    !!     number of years of rotation
    !! @param[in] output_data%prog
    !!     program name and version (units: NA)
    !! @param[in] input_data%resdata(1)
    !!     average annual evaporation from reservoirs in watershed (units: mm H2O)
    !! @param[in] input_data%resdata(2)
    !!     average annual seepage from reservoirs in watershed (units: mm H2O)
    !! @param[in] input_data%resdata(3)
    !!     average annual precipitation on reservoirs in watershed (units: mm H2O)
    !! @param[in] input_data%resdata(4)
    !!     average annual amount of water transported into reservoirs in watershed (units: mm H2O)
    !! @param[in] input_data%resdata(5)
    !!     average annual amount of sediment transported into reservoirs in watershed (units: metric
    !!     tons/ha)
    !! @param[in] input_data%resdata(6)
    !!     average annual amount of water transported out of reservoirs in watershed (units: mm H2O)
    !! @param[in] input_data%resdata(7)
    !!     average annual amount of sediment transported out of reservoirs in watershed (units:
    !!     metric tons/ha)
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
    !! @param[in] input_data%snam(:)
    !!     soil series name (units: NA)
    !! @param[in] nitrogen_data%sno3up
    !!     amount of nitrate moving upward in the soil profile in watershed (units: kg N/ha)
    !! @param[in] soil_data%sol_sumfc(:)
    !!     amount of water held in the soil profile at field capacity (units: mm H2O)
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
    !! @param[in] soil_data%sumix(:)
    !!     sum of mixing efficiencies in HRU
    !! @param[in] output_data%title
    !!     title from file.cio (units: NA)
    !! @param[in] sediment_data%usle_ls(:)
    !!     USLE equation length slope (LS) factor
    !! @param[in] output_data%wshd_aamon(:,1)
    !!     average annual precipitation in watershed falling during month (units: mm H2O)
    !! @param[in] output_data%wshd_aamon(:,2)
    !!     average annual freezing rain in watershed falling during month (units: mm H2O)
    !! @param[in] output_data%wshd_aamon(:,3)
    !!     average annual surface runoff in watershed during month (units: mm H2O)
    !! @param[in] output_data%wshd_aamon(:,4)
    !!     average annual lateral flow in watershed during month (units: mm H2O)
    !! @param[in] output_data%wshd_aamon(:,5)
    !!     average annual water yield in watershed during month (units: mm H2O)
    !! @param[in] output_data%wshd_aamon(:,6)
    !!     average annual actual evapotranspiration in watershed during month (units: mm H2O)
    !! @param[in] output_data%wshd_aamon(:,7)
    !!     average annual sediment yield in watershed during month (units: metric tons)
    !! @param[in] output_data%wshd_aamon(:,8)
    !!     average annual potential evapotranspiration in watershed during month (units: mm H2O)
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
    !! @param[in] output_data%wshdaao(1)
    !!     average amount of precipitation in watershed for the simulation (units: mm H2O)
    !! @param[in] output_data%wshdaao(3)
    !!     surface runoff in watershed for simulation (units: mm H2O)
    !! @param[in] output_data%wshdaao(4)
    !!     lateral flow contribution to streamflow in watershed for simulation (units: mm H2O)
    !! @param[in] output_data%wshdaao(5)
    !!     water percolation past bottom of soil profile in watershed for simulation (units: mm H2O)
    !! @param[in] output_data%wshdaao(6)
    !!     water yield to streamflow from HRUs in watershed for simulation (units: mm H2O)
    !! @param[in] output_data%wshdaao(7)
    !!     actual evapotranspiration in watershed for simulation (units: mm H2O)
    !! @param[in] output_data%wshdaao(11)
    !!     net change in sediment of reservoirs in watershed during simulation (units: metric
    !!     tons/ha)
    !! @param[in] output_data%wshdaao(12)
    !!     sediment yield from HRUs in watershed for the simulation (units: metric tons/ha)
    !! @param[in] output_data%wshdaao(13)
    !!     sediment loading to ponds in watershed during simulation (units: metric tons/ha)
    !! @param[in] output_data%wshdaao(14)
    !!     sediment loading from ponds in watershed during simulation (units: metric tons/ha)
    !! @param[in] output_data%wshdaao(15)
    !!     net change in sediment level in ponds in watershed during simulation (units: metric
    !!     tons/ha)
    !! @param[in] output_data%wshdaao(19)
    !!     evaporation from ponds in watershed during simulation (units: mm H2O)
    !! @param[in] output_data%wshdaao(20)
    !!     seepage from ponds in watershed during simulation (units: mm H2O)
    !! @param[in] output_data%wshdaao(21)
    !!     precipitation on ponds in watershed during simulation (units: mm H2O)
    !! @param[in] output_data%wshdaao(22)
    !!     volume of water entering ponds in watershed during simulation (units: mm H2O)
    !! @param[in] output_data%wshdaao(23)
    !!     volume of water leaving ponds in watershed during simulation (units: mm H2O)
    !! @param[in] output_data%wshdaao(33)
    !!     net change in water volume of ponds in watershed during simulation (units: mm H2O)
    !! @param[in] output_data%wshdaao(34)
    !!     net change in water volume of reservoirs in watershed during simulation (units: mm H2O)
    !! @param[in] output_data%wshdaao(36)
    !!     snow melt in watershed for simulation (units: mm H2O)
    !! @param[in] output_data%wshdaao(38)
    !!     average amount of tributary channel transmission losses in watershed during simulation
    !!     (units: mm H2O)
    !! @param[in] output_data%wshdaao(39)
    !!     freezing rain/snow fall in watershed for the simulation (units: mm H2O)
    !! @param[in] output_data%wshdaao(40)
    !!     organic N loading to stream in watershed for the simulation (units: kg N/ha)
    !! @param[in] output_data%wshdaao(41)
    !!     organic P loading to stream in watershed for the simulation (units: kg P/ha)
    !! @param[in] output_data%wshdaao(42)
    !!     nitrate loading to stream in surface runoff in watershed for the simulation (units: kg
    !!     N/ha)
    !! @param[in] output_data%wshdaao(43)
    !!     soluble P loading to stream in watershed for the simulation (units: kg P/ha)
    !! @param[in] output_data%wshdaao(44)
    !!     plant uptake of N in watershed for the simulation (units: kg N/ha)
    !! @param[in] output_data%wshdaao(45)
    !!     nitrate loading to stream in lateral flow in watershed for the simulation (units: kg
    !!     N/ha)
    !! @param[in] output_data%wshdaao(46)
    !!     nitrate percolation past bottom of soil profile in watershed for the simulation (units:
    !!     kg N/ha)
    !! @param[in] output_data%wshdaao(104)
    !!     groundwater contribution to stream in watershed for the simulation (shallow aquifer)
    !!     (units: mm H2O)
    !! @param[in] output_data%wshdaao(105)
    !!     amount of water moving from shallow aquifer to plants/soil profile in watershed during
    !!     simulation (units: mm H2O)
    !! @param[in] output_data%wshdaao(106)
    !!     deep aquifer recharge in watershed during simulation (units: mm H2O)
    !! @param[in] output_data%wshdaao(107)
    !!     total amount of water entering both aquifers in watershed during simulation (units: mm
    !!     H2O)
    !! @param[in] output_data%wshdaao(108)
    !!     potential evapotranspiration in watershed for the simulation (units: mm H2O)
    !! @param[in] output_data%wshdaao(109)
    !!     drainage tile flow contribution to stream in watershed for the simulation (units: mm H2O)
    !! @param[in] output_data%wshdaao(113)
    !!     groundwater contribution to stream in watershed for the simulation (deep aquifer) (units:
    !!     mm H2O)
    !! @param[in] plant_data%yldaa(:)
    !!     average annual yield (dry weight) in HRU (units: metric tons/ha)
    !! @param[in] plant_data%yldn(:,:,:)
    !!     average value for yield of crop (units: kg/ha)
    !! @par Local definitions
    !! - j: counter
    !! - k: counter
    !! - nicr: sequence number for crop in year
    !! - nnro: sequence number for year in rotation
    !! - sumpady: number of HRUs with potholes
    !! - xirr: average annual amount of irrigation water applied to watershed (units: mm H2O)
    !!

    ! Local variables
    real(real64) :: solpyldjga

    real(real64) :: xirr
    integer(int64) :: j, nicr, k, ncrp
    character*4 cropname

    if (indices_data%iscen == 1) then
      write (26, 1000) output_data%prog
      write (26, 1100) output_data%title
      write (26, 1200)
    else if (control_data%isproj == 1) then
      write (19, 1000) output_data%prog
      write (19, 1100) output_data%title
      write (19, 1200)
    end if
    xirr = 0.
    xirr = sum(management_data%aairr)
    ! Print irrigation data
    if (xirr > 0.) then
      if (indices_data%iscen == 1) then
        write (26, 1300)
      else if (control_data%isproj == 1) then
        write (19, 1300)
      end if
      do j = 1, topology_data%nhru
        if (indices_data%iscen == 1) then
          if (management_data%aairr(j) > 1.e-4) write (26, 1400) j, management_data%irn(j), management_data%aairr(j)
        else if (control_data%isproj == 1) then
          if (management_data%aairr(j) > 1.e-4) write (19, 1400) j, management_data%irn(j), management_data%aairr(j)
        end if
      end do
    end if

    ! Write average crop information to std output file
    ncrp = topology_data%mcr
    if (indices_data%iscen == 1) then
      write (26, 1000) output_data%prog
      write (26, 1100) output_data%title
      write (26, 1500)
    else if (control_data%isproj == 1) then
      write (19, 1000) output_data%prog
      write (19, 1100) output_data%title
      write (19, 1500)
    end if
    do j = 1, topology_data%nhru
      if (indices_data%iscen == 1) then
        if (topology_data%mcrhru(j) > 0) then
          write (26, 1600) j, topology_data%hru_sub(j), (plant_data%cpnm(management_data%idplrot(nicr, j)), &
            plant_data%yldn(nicr, j), plant_data%bio_aahv(nicr, j), nicr = 1, topology_data%mcrhru(j))
        else
          write (26, 1601) j, ' BARE'
        end if
      else if (control_data%isproj == 1) then
        if (topology_data%mcrhru(j) > 0) then
          write (19, 1602) j, (plant_data%cpnm(management_data%idplrot(nicr, j)), &
            plant_data%yldn(nicr, j), plant_data%bio_aahv(nicr, j), nicr = 1, topology_data%mcrhru(j))
        else
          write (26, 1601) j, ' BARE'
        end if
      end if
    end do

    ! Write average annual HRU data

    if (indices_data%iscen == 1) then
      write (26, 1700)
      write (26, 1800)
      do j = 1, topology_data%nhru
        if (plant_data%idplt(j) > 0) then
          cropname = plant_data%cpnm(plant_data%idplt(j))
        else
          cropname = 'BARE'
        end if
        write (26, 1900) j, topology_data%hru_sub(j), &
          input_data%snam(j), topology_data%hru_km(j), hydrology_data%cn2(j), soil_data%sol_sumfc(j), sediment_data%usle_ls(j), &
          output_data%hruaao(22, j), output_data%hruaao(28, j), output_data%hruaao(29, j), soil_data%sumix(j), &
          output_data%hruaao(1, j), output_data%hruaao(19, j), output_data%hruaao(5, j) + output_data%hruaao(6, j), &
          output_data%hruaao(12, j), output_data%hruaao(14, j), output_data%hruaao(37, j) + output_data%hruaao(38, j), &
          output_data%hruaao(35, j), plant_data%bio_aams(j), plant_data%yldaa(j), output_data%hruaao(4, j)
      end do
    else if (control_data%isproj == 1) then
      write (19, 1700)
      write (19, 1800)
      do j = 1, topology_data%nhru
        if (plant_data%idplt(j) > 0) then
          cropname = plant_data%cpnm(plant_data%idplt(j))
        else
          cropname = 'BARE'
        end if
        write (19, 1900) j, topology_data%hru_sub(j), cropname, &
          input_data%snam(j), topology_data%hru_km(j), hydrology_data%cn2(j), soil_data%sol_sumfc(j), sediment_data%usle_ls(j), &
          output_data%hruaao(22, j), output_data%hruaao(28, j), output_data%hruaao(29, j), soil_data%sumix(j), &
          output_data%hruaao(1, j), output_data%hruaao(19, j), output_data%hruaao(5, j) + output_data%hruaao(6, j), &
          output_data%hruaao(12, j), output_data%hruaao(14, j), output_data%hruaao(37, j) + output_data%hruaao(38, j), &
          output_data%hruaao(35, j), plant_data%bio_aams(j), plant_data%yldaa(j), output_data%hruaao(4, j)
      end do
    end if

    ! Write average annual watershed monthly values
    if (indices_data%iscen == 1) then
      write (26, 2000)
      do j = 1, 12
        write (26, 2100) j, (output_data%wshd_aamon(j, k), k = 1, 8)
      end do
    else if (control_data%isproj == 1) then
      write (19, 2000)
      do j = 1, 12
        write (19, 2100) j, (output_data%wshd_aamon(j, k), k = 1, 8)
      end do
    end if

    ! Write average annual stress values
    if (indices_data%iscen == 1) then
      write (26, 2200) plant_data%wshd_wstrs, plant_data%wshd_tstrs, plant_data%wshd_nstrs, plant_data%wshd_pstrs, &
        plant_data%wshd_astrs
    else if (control_data%isproj == 1) then
      write (19, 2200) plant_data%wshd_wstrs, plant_data%wshd_tstrs, plant_data%wshd_nstrs, plant_data%wshd_pstrs, &
        plant_data%wshd_astrs
    end if

    ! Watershed summary water balance table
    if (indices_data%iscen == 1) then
      write (26, 1000) output_data%prog
      write (26, 1100) output_data%title
      write (26, 2300) output_data%wshdaao(1), output_data%wshdaao(39), output_data%wshdaao(36), output_data%wshdaao(37), &
        output_data%wshdaao(3), output_data%wshdaao(4), output_data%wshdaao(109), output_data%wshdaao(104), output_data%wshdaao(113), &
        output_data%wshdaao(105), output_data%wshdaao(106), output_data%wshdaao(107), output_data%wshdaao(6), &
        output_data%wshdaao(5), output_data%wshdaao(7), output_data%wshdaao(108), output_data%wshdaao(38), &
        septic_data%wshd_sepmm,  output_data%wshdaao(12)

    else if (control_data%isproj == 1) then
      write (19, 1000) output_data%prog
      write (19, 1100) output_data%title
      write (19, 2300) output_data%wshdaao(1), output_data%wshdaao(39), output_data%wshdaao(36), output_data%wshdaao(37), &
        output_data%wshdaao(3), output_data%wshdaao(4), output_data%wshdaao(109), output_data%wshdaao(104), output_data%wshdaao(113), &
        output_data%wshdaao(105), output_data%wshdaao(106), output_data%wshdaao(107), output_data%wshdaao(6), &
        output_data%wshdaao(5), output_data%wshdaao(7), output_data%wshdaao(108), output_data%wshdaao(38), &
        output_data%wshdaao(12)
    end if

    ! Watershed pothole summary values
    if (indices_data%iscen == 1) then
      write (26, 2500) water_flux_data%spadyo, water_flux_data%spadyev, water_flux_data%spadysp, water_flux_data%spadyosp
    else if (control_data%isproj == 1) then
      write (19, 2500) water_flux_data%spadyo, water_flux_data%spadyev, water_flux_data%spadysp, water_flux_data%spadyosp
    end if

    ! Watershed summary nutrient table
    if (indices_data%iscen == 1) then
      write (26, 1000) output_data%prog
      write (26, 1100) output_data%title
      write (26, 2600)
      write (26, 2700)output_data%wshdaao(40), output_data%wshdaao(41), output_data%wshdaao(42), output_data%wshdaao(45), &
        output_data%wshdaao(111), phosphorus_data%wshd_ptile, phosphorus_data%wshd_pinlet, &
        output_data%wshdaao(43), output_data%wshdaao(46), phosphorus_data%wshd_plch, output_data%wshdaao(44), phosphorus_data%wshd_pup, &
        output_data%wshdaao(110)
      write (26, 2800) phosphorus_data%wshd_pal, phosphorus_data%wshd_pas, nitrogen_data%wshd_ftotn, phosphorus_data%wshd_ftotp, &
        nitrogen_data%wshd_fixn, nitrogen_data%wshd_dnit
      write (26, 2900) nitrogen_data%wshd_hmn, nitrogen_data%wshd_rwn, phosphorus_data%wshd_hmp, nitrogen_data%wshd_rmn, phosphorus_data%wshd_rmp
      write (26, 3000) nitrogen_data%wshd_raino3, nitrogen_data%basno3i, nitrogen_data%basno3f, nitrogen_data%basorgni, nitrogen_data%basorgnf, &
        phosphorus_data%basminpi, phosphorus_data%basminpf, phosphorus_data%basorgpi, phosphorus_data%basorgpf, nitrogen_data%wshd_fno3, &
        nitrogen_data%wshd_fnh3, nitrogen_data%wshd_forgn, phosphorus_data%wshd_fminp, phosphorus_data%wshd_forgp, plant_data%wshd_yldn, &
        plant_data%wshd_yldp, nitrogen_data%wshd_voln, nitrogen_data%wshd_nitn, nitrogen_data%sno3up
    else if (control_data%isproj == 1) then
      write (19, 1000) output_data%prog
      write (19, 1100) output_data%title
      write (19, 2600)
      write (19, 2700) output_data%wshdaao(40), output_data%wshdaao(41), output_data%wshdaao(42), &
        output_data%wshdaao(45), output_data%wshdaao(43), solpyldjga, phosphorus_data%tile_solpo(j), &
        output_data%wshdaao(46), phosphorus_data%wshd_plch, output_data%wshdaao(44), &
        phosphorus_data%wshd_pup, output_data%wshdaao(110)
      write (19, 2800) phosphorus_data%wshd_pal, phosphorus_data%wshd_pas, nitrogen_data%wshd_ftotn, phosphorus_data%wshd_ftotp, &
        nitrogen_data%wshd_fixn, nitrogen_data%wshd_dnit
      write (19, 2900) nitrogen_data%wshd_hmn, nitrogen_data%wshd_rwn, phosphorus_data%wshd_hmp, nitrogen_data%wshd_rmn, phosphorus_data%wshd_rmp
      write (19, 3000) nitrogen_data%wshd_raino3, nitrogen_data%basno3i, nitrogen_data%basno3f, nitrogen_data%basorgni, nitrogen_data%basorgnf, &
        phosphorus_data%basminpi, phosphorus_data%basminpf, phosphorus_data%basorgpi, phosphorus_data%basorgpf, nitrogen_data%wshd_fno3, &
        nitrogen_data%wshd_fnh3, nitrogen_data%wshd_forgn, phosphorus_data%wshd_fminp, phosphorus_data%wshd_forgp, plant_data%wshd_yldn, &
        plant_data%wshd_yldp, nitrogen_data%wshd_voln, nitrogen_data%wshd_nitn, nitrogen_data%sno3up
    end if

    ! Watershed bacteria summary table
    if (indices_data%iscen == 1) then
      write (26, 3100) bacteria_data%sdiegropq, bacteria_data%sdiegrolpq, bacteria_data%sdiegrops, bacteria_data%sdiegrolps, &
        bacteria_data%sbactrop, bacteria_data%sbactrolp, bacteria_data%sbactsedp, bacteria_data%sbactsedlp, bacteria_data%sbactlchp, bacteria_data%sbactlchlp
    else if (control_data%isproj == 1) then
      write (19, 3100) bacteria_data%sdiegropq, bacteria_data%sdiegrolpq, bacteria_data%sdiegrops, bacteria_data%sdiegrolps, &
        bacteria_data%sbactrop, bacteria_data%sbactrolp, bacteria_data%sbactsedp, bacteria_data%sbactsedlp, bacteria_data%sbactlchp, bacteria_data%sbactlchlp
    end if

    ! Septic variables to output.std
    write (26, 3101) septic_data%wshd_sepno3, septic_data%wshd_sepnh3, septic_data%wshd_seporgn, &
      septic_data%wshd_sepfon, septic_data%wshd_seporgp, septic_data%wshd_sepfop, septic_data%wshd_sepsolp, &
      septic_data%wshd_sepbod

    3101 format (t20,'NITRATE SEPTIC = ', f12.2,' (kg/ha)', /, t20, &
      'AMMONIA SEPTIC = ', f12.2,' (kg/ha)', /, t20, &
      'ORG N SEPTIC = ', f12.2,' (kg/ha)', /, t20, &
      'FRESH ORGN SEPTIC = ', f12.2,' (kg/ha)', /, t20, &
      'ORG P SEPTIC = ', f12.2,' (kg/ha)', /, t20, &
      'FRESH ORGP SEPTIC = ', f12.2,' (kg/ha)', /, t20, &
      'SOL P SEPTIC = 'f12.2,' (kg/ha)', /, t20, &
      'BOD SEPTIC = ', f12.2,' (kg/ha)')

    return

    1000 format ('1', /t5, a80, t105, 2(a2,'/'), a2, 5x, 2(i2,':'), i2)
    1100 format (/(t5, 20a4))
    1200 format (t5,'FINAL VALUES'/)
    1300 format (//t21,'IRRIGATION - AVE. ANNUAL', /, t14,'HRU', t27, &
      'NO.OF ', t44,'VOLUME', /, t14,'NO.', t24,'APPLICATIONS', t42, &
      'APPLIED(MM)', /)
    1400 format (11x, i6, 9x, i4, 13x, f8.3)
    1500 format (44x,'Average Plant Values (kg/ha)', /)
    ! 1600 format (1x,'HRU ',i6,1x,6(a4,'  Yld =',f8.1,1x,'BIOM = ',f8.1,2x))
    1600 format (1x,' HRU ', i7,' SUB', i4, 1x, 6(a4,'  Yld =', f8.1, 1x, &
      'BIOM = ', f8.1, 2x))
    1601 format (1x,' HRU ', i7, a)
    1602 format (1x,'HRU ', i6, 1x, 6(a4, 2f8.1, 2x))
    1700 format (/t5,'HRU STATISTICS'//t17,'AVE ANNUAL VALUES'/)
    1800 format (3x,'HRU', t8,' SUB', t14,'SOIL', t25,'AREAkm2', &
      t36,'CN', &
      t43,'AWCmm', t51,'USLE_LS', t60,'IRRmm', t67,'AUTONkh ', t75, &
      'AUTOPkh ', t84,'MIXEF', t90,'PRECmm', t97,'SURQGENmm', t109, &
      'GWQmm', t118,'ETmm', t125,'SEDth ', t132,'NO3kgh ', t140, &
      'ORGNkgh ', t148,'BIOMth', t157,'YLDth', t164,'SURQmm')
    1900 format (i7, i4, 3x, a8, 3x, e8.3, 17f8.2)
    2000 format (///, t17,'AVE MONTHLY BASIN VALUES', /t20,'SNOW', t46, &
      'WATER', t66,'SED', /t3,'MON', t11,'RAIN', t20,'FALL', t27,'SURF Q', &
      t37,'LAT Q', t46,'YIELD', t58,'ET', t64,'YIELD', t75,'PET', /t11, &
      '(MM)', t20,'(MM)', t29,'(MM)', t38,'(MM)', t47,'(MM)', t56,'(MM)', &
      t63,'(T/HA)', t74,'(MM)')
    2100 format (i5, 14f9.2)
    2200 format (/, t5,' AVE ANNUAL BASIN STRESS DAYS', /, t15, &
      ' WATER STRESS DAYS = ', f8.2, /, t15, &
      ' TEMPERATURE STRESS DAYS = ', f8.2, /, t15, &
      ' NITROGEN STRESS DAYS = ', f8.2, /, t15, &
      ' PHOSPHORUS STRESS DAYS = ', f8.2, /, t15, &
      ' AERATION STRESS DAYS = ', f8.2)
    2300 format (t10,'AVE ANNUAL BASIN VALUES'// &
      t15,'PRECIP = ', f8.1,' MM'/ &
      t15,'SNOW FALL =', f8.2,' MM'/ &
      t15,'SNOW MELT = ', f8.2,' MM'/ &
      t15,'SUBLIMATION = ', f8.2,' MM'/ &
      t15,'SURFACE RUNOFF Q = ', f8.2,' MM'/ &
      t15,'LATERAL SOIL Q =', f8.2,' MM'/ &
      t15,'TILE Q = ', f8.2,' MM'/ &
      t15,'GROUNDWATER (SHAL AQ) Q = ', f8.2,' MM'/ &
      t15,'GROUNDWATER (DEEP AQ) Q = ', f8.2,' MM'/ &
      t15,'REVAP (SHAL AQ => SOIL/PLANTS) =', f8.2,' MM'/ &
      t15,'DEEP AQ RECHARGE = ', f8.2,' MM'/ &
      t15,'TOTAL AQ RECHARGE =', f8.2,' MM'/ &
      t15,'TOTAL WATER YLD = ', f8.2,' MM'/ &
      t15,'PERCOLATION OUT OF SOIL =', f8.2,' MM'/ &
      t15,'ET = ', f8.1,' MM'/ &
      t15,'PET = ', f8.1,'MM'/ &
      t15,'TRANSMISSION LOSSES = ', f8.2,' MM'/ &
      t15,'SEPTIC INFLOW = ', f8.2,' MM'/ &
      t15,'TOTAL SEDIMENT LOADING =  ', f8.2,' T/HA')

    2500 format (t15,'TILE FROM IMPOUNDED WATER =  ', f8.3,' (MM)', /, t15, &
      'EVAPORATION FROM IMPOUNDED WATER =  ', f8.3,' (MM)', /, t15, &
      'SEEPAGE INTO SOIL FROM IMPOUNDED WATER = ', f8.3,' (MM)', /, t15 &
      ,'OVERFLOW FROM IMPOUNDED WATER = ', f8.3,' (MM)')
    2600 format (t15,'AVE ANNUAL BASIN VALUES')
    2700 format (//, t15,'NUTRIENTS', /, t20,'ORGANIC N =  ', f8.3,' (KG/HA)', &
      /, t20,'ORGANIC P =  ', f8.3,' (KG/HA)', /, t20, &
      'NO3 YIELD (SQ) =  ', f8.3,' (KG/HA)', /, t20, &
      'NO3 YIELD (LAT) = ', f8.3,' (KG/HA)', &
      /, t20,'NO3 YIELD (TILE) = ', f10.3,' (KG/HA)', &
      /, t20,'SOLP YIELD (TILE) = ', f8.3, '(KG/HA)', &
      /, t20,'SOLP YIELD (SURF INLET RISER) = ', f8.3, &
      ' (KG/HA)', &
      /, t20,'SOL P YIELD = ', f8.3,' (KG/HA)', &
      /, t20,'NO3 LEACHED =  ', f8.3,' (KG/HA)', /, t20, &
      'P LEACHED =  ', f8.3,' (KG/HA)', /, t20, &
      'N UPTAKE =  ', f8.3,' (KG/HA)', /, t20,'P UPTAKE = ', f8.3, &
      ' (KG/HA)', /, t20,'NO3 YIELD (GWQ) =  ', f8.3,' (KG/HA)')
    2800 format (t20,'ACTIVE TO SOLUTION P FLOW =  ', f12.3,' (KG/HA)', /, t20 &
      ,'ACTIVE TO STABLE P FLOW =  ', f12.3,' (KG/HA)', /, t20, &
      'N FERTILIZER APPLIED = ', f9.3,' (KG/HA)', /, t20, &
      'P FERTILIZER APPLIED = ', f9.3,' (KG/HA)', /, t20, &
      'N FIXATION = ', f9.3,' (KG/HA)', /, t20,'DENITRIFICATION = ', f9 &
      .3,' (KG/HA)')
    2900 format (t20,'HUMUS MIN ON ACTIVE ORG N =  ', f8.3,' (KG/HA)', /, t20, &
      'ACTIVE TO STABLE ORG N =  ', f8.3,' (KG/HA)', /, t20, &
      'HUMUS MIN ON ACTIVE ORG P = ', f8.3,' (KG/HA)', /, t20, &
      'MIN FROM FRESH ORG N = ', f8.3,' (KG/HA)', /, t20, &
      'MIN FROM FRESH ORG P = ', f8.3,' (KG/HA)')
    3000 format (t20,'NO3 IN RAINFALL =  ', f10.3,' (KG/HA)', /, t20, &
      'INITIAL NO3 IN SOIL =  ', f10.3,' (KG/HA)', /, t20, &
      'FINAL NO3 IN SOIL =  ', f12.3,' (KG/HA)', /, t20, &
      'INITIAL ORG N IN SOIL =  ', f10.3,' (KG/HA)', /, t20, &
      'FINAL ORG N IN SOIL =  ', f12.3,' (KG/HA)', /, t20, &
      'INITIAL MIN P IN SOIL =  ', f10.3,' (KG/HA)', /, t20, &
      'FINAL MIN P IN SOIL =  ', f12.3,' (KG/HA)', /, t20, &
      'INITIAL ORG P IN SOIL =  ', f10.3,' (KG/HA)', /, t20, &
      'FINAL ORG P IN SOIL =  ', f10.3,' (KG/HA)', /, t20, &
      'NO3 IN FERT =  ', f8.3,' (KG/HA)', /, t20, &
      'AMMONIA IN FERT =  ', f8.3,' (KG/HA)', /, t20, &
      'ORG N IN FERT =  ', f8.3,' (KG/HA)', /, t20, &
      'MINERAL P IN FERT =  ', f8.3,' (KG/HA)', /, t20, &
      'ORG P IN FERT =  ', f8.3,' (KG/HA)', /, t20, &
      'N REMOVED IN YIELD =  ', f8.3,' (KG/HA)', /, t20, &
      'P REMOVED IN YIELD =  ', f8.3,' (KG/HA)', /, t20, &
      'AMMONIA VOLATILIZATION =  ', f8.3,' (KG/HA)', /, t20, &
      'AMMONIA NITRIFICATION = ', f10.3,' (KG/HA)', /, t20, &
      'NO3 EVAP-LAYER 2 TO 1 = ', f8.3)
    3100 format (/, t20,'DIE-GRO P Q =  ', f12.1,' (No/M2)', /, t20, &
      'DIE-GRO LP Q =  ', f12.1,' (No/M2)', /, t20, &
      'DIE-GRO P SED = ', f12.1,' (No/M2)', /, t20, &
      'DIE-GRO LP SED = ', f12.1,' (No/M2)', /, t20, &
      'BACT P RUNOFF = ', f12.1,' (No/M2)', /, t20, &
      'BACT LP RUNOFF = ', f12.1,' (No/M2)', /, t20, &
      'BACT P SEDIMENT = ', f12.1,' (No/M2)', /, t20, &
      'BACT LP SEDIMENT = ', f12.1,' (No/M2)', /, t20, &
      'BACT P INCORP = ', f12.1,' (No/M2)', /, t20, &
      'BACT LP INCORP = ', f12.1,' (No/M2)', /)
  end subroutine stdaa
end module swat_stdaa_kernel
