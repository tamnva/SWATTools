module swat_routres_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_irr_res_kernel, only: irr_res
  use swat_lakeq_kernel, only: lakeq
  use swat_res_kernel, only: res
  use swat_reshr_kernel, only: reshr
  use swat_resinit_kernel, only: resinit
  use swat_resnut_kernel, only: resnut
  use parm, only: control_data, hydrology_data, indices_data, management_data, nitrogen_data, &
    & output_data, pesticide_data, phosphorus_data, sediment_data, topology_data, water_flux_data, &
    & water_quality_data, water_state_data
  implicit none
  private
  public :: routres
contains

  subroutine routres

    !> @brief This subroutine performs reservoir routing
    !!
    !! @param[in] pesticide_data%bury
    !!     loss of pesticide from active sediment layer by burial (units: mg pst)
    !! @param[in] indices_data%curyr
    !!     current year of simulation
    !! @param[in] topology_data%da_ha
    !!     area of watershed in hectares (units: ha)
    !! @param[in] pesticide_data%difus
    !!     diffusion of pesticide from sediment to lake water (units: mg pst)
    !! @param[in] control_data%iida
    !!     day being simulated (current julian date) (units: julian date)
    !! @param[in] topology_data%ihout
    !!     outflow hydrograph storage location number
    !! @param[in] topology_data%inum1
    !!     reservoir number
    !! @param[in] topology_data%inum2
    !!     inflow hydrograph storage location number
    !! @param[in] output_data%iprint
    !!     print code: 0 monthly 1 daily 2 annually
    !! @param[in] control_data%isproj
    !!     special project code: 1 test rewind (run simulation twice)
    !! @param[in] control_data%iyr
    !!     current year of simulation (eg 1980) (units: year)
    !! @param[in] control_data%iyres(:)
    !!     year of the simulation that the reservoir becomes operational
    !! @param[in] pesticide_data%lkpst_conc(:)
    !!     pesticide concentration in lake water (units: mg/m^3)
    !! @param[in] pesticide_data%lkspst_conc(:)
    !!     pesticide concentration in lake bed sediment (units: mg/m^3)
    !! @param[in] indices_data%i_mo
    !!     current month of simulation
    !! @param[in] management_data%mores(:)
    !!     month the reservoir becomes operational
    !! @param[in] topology_data%mvaro
    !!     max number of variables routed through the reach
    !! @param[in] topology_data%nhru
    !!     number of HRUs in watershed
    !! @param[in] control_data%nyskip
    !!     number of years to skip output summarization and printing
    !! @param[in] pesticide_data%reactb
    !!     amount of pesticide in sediment that is lost through reactions (units: mg pst)
    !! @param[in] pesticide_data%reactw
    !!     amount of pesticide in lake water lost through reactions (units: mg pst)
    !! @param[in] nitrogen_data%res_nh3(:)
    !!     amount of ammonia in reservoir (units: kg N)
    !! @param[in] nitrogen_data%res_no2(:)
    !!     amount of nitrite in reservoir (units: kg N)
    !! @param[in] nitrogen_data%res_no3(:)
    !!     amount of nitrate in reservoir (units: kg N)
    !! @param[in] nitrogen_data%res_orgn(:)
    !!     amount of organic N in reservoir (units: kg N)
    !! @param[in] phosphorus_data%res_orgp(:)
    !!     amount of organic P in reservoir (units: kg P)
    !! @param[in] sediment_data%res_sed(:)
    !!     amount of sediment in reservoir (units: kg/L (ton/m^3))
    !! @param[in] phosphorus_data%res_solp(:)
    !!     amount of soluble P in reservoir (units: kg P)
    !! @param[in] water_quality_data%res_seci(:)
    !!     secchi-disk depth (units: m)
    !! @param[in] topology_data%res_sub(:)
    !!     number of subbasin reservoir is in
    !! @param[in] water_state_data%res_vol(:)
    !!     reservoir volume (units: m^3 H2O)
    !! @param[in] water_quality_data%reschlao
    !!     amount of chlorophyll-a leaving reservoir on day (units: kg chl-a)
    !! @param[in] water_flux_data%resev
    !!     evaporation from reservoir on day (units: m^3 H2O)
    !! @param[in] water_flux_data%resflwi
    !!     water entering reservoir on day (units: m^3 H2O)
    !! @param[in] water_flux_data%resflwo
    !!     water leaving reservoir on day (units: m^3 H2O)
    !! @param[in] nitrogen_data%resnh3o
    !!     amount of ammonia leaving reservoir on day (units: kg N)
    !! @param[in] nitrogen_data%resno2o
    !!     amount of nitrite leaving reservoir on day (units: kg N)
    !! @param[in] nitrogen_data%resno3o
    !!     amount of nitrate leaving reservoir on day (units: kg N)
    !! @param[in] nitrogen_data%resorgno
    !!     amount of organic N leaving reservoir on day (units: kg N)
    !! @param[in] phosphorus_data%resorgpo
    !!     amount of organic P leaving reservoir on day (units: kg P)
    !! @param[in] water_flux_data%respcp
    !!     precipitation on reservoir for day (units: m^3 H2O)
    !! @param[in] pesticide_data%respesti
    !!     pesticide entering reservoir on day (units: mg pst)
    !! @param[in] sediment_data%ressedi
    !!     sediment entering reservoir during time step (units: metric tons)
    !! @param[in] sediment_data%ressedo
    !!     sediment leaving reservoir during time step (units: metric tons)
    !! @param[in] water_flux_data%ressep
    !!     seepage from reservoir on day (units: m^3 H2O)
    !! @param[in] phosphorus_data%ressolpo
    !!     amount of soluble P leaving reservoir on day (units: kg P)
    !! @param[in] pesticide_data%resuspst
    !!     amount of pesticide moving from sediment to lake water due to resuspension (units: mg
    !!     pst)
    !! @param[in] pesticide_data%setlpst
    !!     amount of pesticide moving from water to sediment due to settling (units: mg pst)
    !! @param[in,out] water_state_data%shallst(:)
    !!     depth of water in shallow aquifer (units: mm H2O)
    !! @param[in] pesticide_data%solpesto
    !!     soluble pesticide in outflow on day (units: mg pst)
    !! @param[in] pesticide_data%sorpesto
    !!     sorbed pesticide in outflow on day (units: mg pst)
    !! @param[in] topology_data%sub_fr(:)
    !!     fraction of watershed area in subbasin
    !! @param[in] pesticide_data%volatpst
    !!     amount of pesticide lost from lake water by volatilization (units: mg pst)
    !! @param[out] output_data%resoutm(1,:)
    !!     flow into reservoir during month (units: m^3/s)
    !! @param[out] output_data%resoutm(2,:)
    !!     flow out of reservoir during month (units: m^3/s)
    !! @param[out] output_data%resoutm(3,:)
    !!     sediment entering reservoir during month (units: metric tons)
    !! @param[out] output_data%resoutm(4,:)
    !!     sediment leaving reservoir during month (units: metric tons)
    !! @param[out] output_data%resoutm(5,:)
    !!     sediment concentration in reservoir during month (units: mg/L)
    !! @param[out] output_data%resoutm(6,:)
    !!     pesticide entering reservoir during month (units: mg pst)
    !! @param[out] output_data%resoutm(7,:)
    !!     pesticide lost from reservoir through reactions during month (units: mg pst)
    !! @param[out] output_data%resoutm(8,:)
    !!     pesticide lost from reservoir through volatilization during month (units: mg pst)
    !! @param[out] output_data%resoutm(9,:)
    !!     pesticide moving from water to sediment < through settling during month (units: mg pst)
    !! @param[out] output_data%resoutm(10,:)
    !!     pesticide moving from sediment to water < through resuspension during month (units: mg
    !!     pst)
    !! @param[out] output_data%resoutm(11,:)
    !!     pesticide moving from water to sediment < through diffusion during month (units: mg pst)
    !! @param[out] output_data%resoutm(12,:)
    !!     pesticide lost from reservoir sediment layer < through reactions during month (units: mg
    !!     pst)
    !! @param[out] output_data%resoutm(13,:)
    !!     pesticide lost from reservoir sediment layer < through burial during month (units: mg
    !!     pst)
    !! @param[out] output_data%resoutm(14,:)
    !!     pesticide transported out of reservoir during < month (units: mg pst)
    !! @param[out] output_data%resoutm(15,:)
    !!     pesticide concentration in reservoir water during month (units: mg pst/m^3)
    !! @param[out] output_data%resoutm(16,:)
    !!     pesticide concentration in reservoir sediment < layer during month (units: mg pst/m^3)
    !! @param[out] output_data%resoutm(17,:)
    !!     evaporation from reservoir during month (units: m^3 H2O)
    !! @param[out] output_data%resoutm(18,:)
    !!     seepage from reservoir during month (units: m^3 H2O)
    !! @param[out] output_data%resoutm(19,:)
    !!     precipitation on reservoir during month (units: m^3 H2O)
    !! @param[out] output_data%resoutm(20,:)
    !!     water flowing into reservoir during month (units: m^3 H2O)
    !! @param[out] output_data%resoutm(21,:)
    !!     water flowing out of reservoir during month (units: m^3 H2O)
    !! @param[out] output_data%resoutm(22,:)
    !!     organic N entering reservoir during month (units: kg N)
    !! @param[out] output_data%resoutm(23,:)
    !!     organic N leaving reservoir during month (units: kg N)
    !! @param[out] output_data%resoutm(24,:)
    !!     organic P entering reservoir during month (units: kg P)
    !! @param[out] output_data%resoutm(25,:)
    !!     organic P leaving reservoir during month (units: kg P)
    !! @param[out] output_data%resoutm(26,:)
    !!     nitrate entering reservoir during month (units: kg N)
    !! @param[out] output_data%resoutm(27,:)
    !!     nitrate leaving reservoir during month (units: kg N)
    !! @param[out] output_data%resoutm(28,:)
    !!     nitrite entering reservoir during month (units: kg N)
    !! @param[out] output_data%resoutm(29,:)
    !!     nitrite leaving reservoir during month (units: kg N)
    !! @param[out] output_data%resoutm(30,:)
    !!     ammonia entering reservoir during month (units: kg N)
    !! @param[out] output_data%resoutm(31,:)
    !!     ammonia leaving reservoir during month (units: kg N)
    !! @param[out] output_data%resoutm(32,:)
    !!     mineral P entering reservoir during month (units: kg P)
    !! @param[out] output_data%resoutm(33,:)
    !!     mineral P leaving reservoir during month (units: kg P)
    !! @param[out] output_data%resoutm(34,:)
    !!     chlorophyll-a entering reservoir during month (units: kg chla)
    !! @param[out] output_data%resoutm(35,:)
    !!     chlorophyll-a leaving reservoir during month (units: kg chla)
    !! @param[out] output_data%resoutm(36,:)
    !!     average organic P concentration in reservoir during month (units: mg P/L)
    !! @param[out] output_data%resoutm(37,:)
    !!     average soluble P concentration in reservoir during month (units: mg P/L)
    !! @param[out] output_data%resoutm(38,:)
    !!     average organic N concentration in reservoir during month (units: mg N/L)
    !! @param[out] output_data%resoutm(39,:)
    !!     average nitrate concentration in reservoir during month (units: mg N/L)
    !! @param[out] output_data%resoutm(40,:)
    !!     average nitrite concentration in reservoir during month (units: mg N/L)
    !! @param[out] output_data%resoutm(41,:)
    !!     average ammonia concentration in reservoir during month (units: mg N/L)
    !! @param[out] output_data%wshddayo(11)
    !!     net change in sediment of reservoirs in watershed for day (units: metric tons)
    !! @param[out] output_data%wshddayo(34)
    !!     net change in water volume of reservoirs in watershed for day (units: m^3 H2O)
    !! @param[out] hydrology_data%varoute(2,:)
    !!     water (units: m^3 H2O)
    !! @param[out] hydrology_data%varoute(3,:)
    !!     sediment or suspended solid load (units: metric tons)
    !! @param[out] hydrology_data%varoute(4,:)
    !!     organic nitrogen (units: kg N)
    !! @param[out] hydrology_data%varoute(5,:)
    !!     organic posphorus (units: kg P)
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
    !! @param[out] hydrology_data%varoute(18,:)
    !!     persistent bacteria (units: # cfu/100ml)
    !! @param[out] hydrology_data%varoute(19,:)
    !!     less persistent bacteria (units: # cfu/100ml)
    !! @param[out] hydrology_data%varoute(20,:)
    !!     conservative metal #1 (units: kg)
    !! @param[out] hydrology_data%varoute(21,:)
    !!     conservative metal #2 (units: kg)
    !! @param[out] hydrology_data%varoute(22,:)
    !!     conservative metal #3 (units: kg)
    !! @par Local definitions
    !! - ii: counter
    !! - jres: reservoir number
    !! - k: counter
    !! - sedcon: sediment concentration in reservoir water during day (units: mg/L)
    !! - sepmm: depth of reservoir seepage over subbasin area (units: mm H2O)
    !! - resnh3c: concentration of ammonia in reservoir on day (units: mg N/L)
    !! - resno2c: concentration of nitrite in reservoir on day (units: mg N/L)
    !! - resno3c: concentration of nitrate in reservoir on day (units: mg N/L)
    !! - resorgnc: concentration of organic N in reservoir on day (units: mg N/L)
    !! - resorgpc: concentration of organic P in reservoir on day (units: mg P/L)
    !! - ressolpc: concentration of soluble P in reservoir on day (units: mg P/L)
    !! @par Called routines
    !! - SWAT: resinit, irr_res, res, resnut, lakeq
    !!

    ! Local variables
    integer(int64) :: ires_code

    integer(int64) :: jres, k, ii
    real(real64) :: sepmm, resorgpc, ressolpc, sedcon, resorgnc, resno3c
    real(real64) :: resno2c, resnh3c, zz

    jres = topology_data%inum1
    ! Ires_code = 0 do not turn off reservoirs
    ! Ires_code = 1 turn off reservoirs for santhi

    ires_code = 0

    ! Initialize variables for reservoir daily simulation
    call resinit()
    if (ires_code == 1) then

      hydrology_data%varoute(1, topology_data%ihout) = 0.  ! Undefined
      hydrology_data%varoute(2, topology_data%ihout) = hydrology_data%varoute(2, topology_data%inum2)
      hydrology_data%varoute(3, topology_data%ihout) = hydrology_data%varoute(3, topology_data%inum2)
      hydrology_data%varoute(4, topology_data%ihout) = hydrology_data%varoute(4, topology_data%inum2)
      hydrology_data%varoute(5, topology_data%ihout) = hydrology_data%varoute(5, topology_data%inum2)
      hydrology_data%varoute(6, topology_data%ihout) = hydrology_data%varoute(6, topology_data%inum2)
      hydrology_data%varoute(7, topology_data%ihout) = hydrology_data%varoute(7, topology_data%inum2)
      hydrology_data%varoute(8, topology_data%ihout) = 0.  ! Undefined
      hydrology_data%varoute(9, topology_data%ihout) = 0.  ! Undefined
      hydrology_data%varoute(10, topology_data%ihout) = 0.  ! Undefined
      hydrology_data%varoute(11, topology_data%ihout) = hydrology_data%varoute(11, topology_data%inum2)
      hydrology_data%varoute(12, topology_data%ihout) = hydrology_data%varoute(12, topology_data%inum2)
      hydrology_data%varoute(13, topology_data%ihout) = hydrology_data%varoute(13, topology_data%inum2)
      hydrology_data%varoute(14, topology_data%ihout) = hydrology_data%varoute(14, topology_data%inum2)
      hydrology_data%varoute(15, topology_data%ihout) = hydrology_data%varoute(15, topology_data%inum2)
      hydrology_data%varoute(16, topology_data%ihout) = 0.  ! CBOD
      hydrology_data%varoute(17, topology_data%ihout) = 0.  ! Dis O2
      hydrology_data%varoute(18, topology_data%ihout) = hydrology_data%varoute(18, topology_data%inum2)  ! Persistent bact
      hydrology_data%varoute(19, topology_data%ihout) = hydrology_data%varoute(19, topology_data%inum2)  ! Less persistent bact
      hydrology_data%varoute(20, topology_data%ihout) = hydrology_data%varoute(20, topology_data%inum2)  ! Conservative metal #1
      hydrology_data%varoute(21, topology_data%ihout) = hydrology_data%varoute(21, topology_data%inum2)  ! Conservative metal #2
      hydrology_data%varoute(22, topology_data%ihout) = hydrology_data%varoute(22, topology_data%inum2)  ! Conservative metal #3
    else

      if (control_data%iyr > control_data%iyres(jres) .or. &
        (indices_data%i_mo >= management_data%mores(jres) .and. control_data%iyr == control_data%iyres(jres))) then

        ! Adjust Reservoir Storage for Irrigation Diversions
        call irr_res()
        zz=hydrology_data%varoute(19, topology_data%inum2)
        ! Perform reservoir water/sediment balance
        if (control_data%ievent == 0) then  ! Urban modeling by J.Jeong
          call res()
        else
          call reshr()
        end if

        ! Perform reservoir nutrient balance
        if (control_data%inutr /= 0) call resnut()

        ! Perform reservoir pesticide transformations
        if (control_data%inutr /= 0) call lakeq()

        ! Add reservoir seepage to shallow aquifer convert from m^3 to mm
        if (water_flux_data%ressep > 0.) then
          sepmm = 0.
          sepmm = water_flux_data%ressep / (topology_data%da_ha * topology_data%sub_fr(topology_data%res_sub(jres)) * 10.)
          do k = 1, topology_data%nhru
            if (topology_data%hru_sub(k) == topology_data%res_sub(jres)) then
              water_state_data%shallst(k) = water_state_data%shallst(k) + sepmm
            end if
          end do
        end if

        ! Set values for routing variables
        hydrology_data%varoute(1, topology_data%ihout) = 0.  ! Undefined
        hydrology_data%varoute(2, topology_data%ihout) = water_flux_data%resflwo
        hydrology_data%varoute(3, topology_data%ihout) = sediment_data%ressedo
        hydrology_data%varoute(4, topology_data%ihout) = nitrogen_data%resorgno
        hydrology_data%varoute(5, topology_data%ihout) = phosphorus_data%resorgpo
        hydrology_data%varoute(6, topology_data%ihout) = nitrogen_data%resno3o
        hydrology_data%varoute(7, topology_data%ihout) = phosphorus_data%ressolpo
        hydrology_data%varoute(8, topology_data%ihout) = 0.  ! Undefined
        hydrology_data%varoute(9, topology_data%ihout) = 0.  ! Undefined
        hydrology_data%varoute(10, topology_data%ihout) = 0.  ! Undefined
        hydrology_data%varoute(11, topology_data%ihout) = pesticide_data%solpesto
        hydrology_data%varoute(12, topology_data%ihout) = pesticide_data%sorpesto
        hydrology_data%varoute(13, topology_data%ihout) = water_quality_data%reschlao
        hydrology_data%varoute(14, topology_data%ihout) = nitrogen_data%resnh3o
        hydrology_data%varoute(15, topology_data%ihout) = nitrogen_data%resno2o
        hydrology_data%varoute(16, topology_data%ihout) = 0.  ! CBOD
        hydrology_data%varoute(17, topology_data%ihout) = 0.  ! Dis O2
        hydrology_data%varoute(18, topology_data%ihout) = hydrology_data%varoute(18, topology_data%inum2)  ! Persistent bact
        hydrology_data%varoute(19, topology_data%ihout) = hydrology_data%varoute(19, topology_data%inum2)  ! Less persistent bact
        hydrology_data%varoute(20, topology_data%ihout) = hydrology_data%varoute(20, topology_data%inum2)  ! Conservative metal #1
        hydrology_data%varoute(21, topology_data%ihout) = hydrology_data%varoute(21, topology_data%inum2)  ! Conservative metal #2
        hydrology_data%varoute(22, topology_data%ihout) = hydrology_data%varoute(22, topology_data%inum2)  ! Conservative metal #3

        if (control_data%inutr == 0) hydrology_data%varoute(3:22, topology_data%ihout) = 0.

        if (control_data%ievent > 0) then
          do ii = 1, control_data%nstep
            hydrology_data%hhvaroute(1, topology_data%ihout, ii) = 0.  ! Undefined
            hydrology_data%hhvaroute(2, topology_data%ihout, ii) = water_flux_data%hhresflwo(ii)
            hydrology_data%hhvaroute(3, topology_data%ihout, ii) = sediment_data%hhressedo(ii)
            hydrology_data%hhvaroute(4, topology_data%ihout, ii) = nitrogen_data%resorgno / dfloat(control_data%nstep)
            hydrology_data%hhvaroute(5, topology_data%ihout, ii) = phosphorus_data%resorgpo / dfloat(control_data%nstep)
            hydrology_data%hhvaroute(6, topology_data%ihout, ii) = nitrogen_data%resno3o / dfloat(control_data%nstep)
            hydrology_data%hhvaroute(7, topology_data%ihout, ii) = phosphorus_data%ressolpo / dfloat(control_data%nstep)
            hydrology_data%hhvaroute(8, topology_data%ihout, ii) = 0.  ! Undefined
            hydrology_data%hhvaroute(9, topology_data%ihout, ii) = 0.  ! Undefined
            hydrology_data%hhvaroute(10, topology_data%ihout, ii) = 0.  ! Undefined
            hydrology_data%hhvaroute(11, topology_data%ihout, ii) = pesticide_data%solpesto / dfloat(control_data%nstep)
            hydrology_data%hhvaroute(12, topology_data%ihout, ii) = pesticide_data%sorpesto / dfloat(control_data%nstep)
            hydrology_data%hhvaroute(13, topology_data%ihout, ii) = water_quality_data%reschlao / dfloat(control_data%nstep)
            hydrology_data%hhvaroute(14, topology_data%ihout, ii) = nitrogen_data%resnh3o / dfloat(control_data%nstep)
            hydrology_data%hhvaroute(15, topology_data%ihout, ii) = nitrogen_data%resno2o / dfloat(control_data%nstep)
            hydrology_data%hhvaroute(16, topology_data%ihout, ii) = 0.  ! CBOD
            hydrology_data%hhvaroute(17, topology_data%ihout, ii) = 0.  ! Dis O2
            hydrology_data%hhvaroute(18, topology_data%ihout, ii) = hydrology_data%hhvaroute(18, topology_data%inum2, ii)  ! Persistent bact
            hydrology_data%hhvaroute(19, topology_data%ihout, ii) = hydrology_data%hhvaroute(19, topology_data%inum2, ii)  ! Less persist bact
            hydrology_data%hhvaroute(20, topology_data%ihout, ii) = hydrology_data%varoute(20, topology_data%inum2) / dfloat(control_data%nstep)  ! Cons metal #1
            hydrology_data%hhvaroute(21, topology_data%ihout, ii) = hydrology_data%varoute(21, topology_data%inum2) / dfloat(control_data%nstep)  ! Cons metal #2
            hydrology_data%hhvaroute(22, topology_data%ihout, ii) = hydrology_data%varoute(22, topology_data%inum2) / dfloat(control_data%nstep)  ! Cons metal #3

            hydrology_data%hhvaroute(23, topology_data%ihout, ii) = hydrology_data%varoute(23, topology_data%inum2) / dfloat(control_data%nstep)  ! Sand out
            hydrology_data%hhvaroute(24, topology_data%ihout, ii) = hydrology_data%varoute(24, topology_data%inum2) / dfloat(control_data%nstep)  ! Silt out
            hydrology_data%hhvaroute(25, topology_data%ihout, ii) = hydrology_data%varoute(25, topology_data%inum2) / dfloat(control_data%nstep)  ! Clay out
            hydrology_data%hhvaroute(26, topology_data%ihout, ii) = hydrology_data%varoute(26, topology_data%inum2) / dfloat(control_data%nstep)  ! Small agg out
            hydrology_data%hhvaroute(27, topology_data%ihout, ii) = hydrology_data%varoute(27, topology_data%inum2) / dfloat(control_data%nstep)  ! Large agg out
            hydrology_data%hhvaroute(28, topology_data%ihout, ii) = hydrology_data%varoute(28, topology_data%inum2) / dfloat(control_data%nstep)  ! Gravel out

          end do
        end if

        ! Summarization calculations
        if (indices_data%curyr > control_data%nyskip) then
          ! Calculate concentrations
          resorgnc = 0.
          resnh3c = 0.
          resno3c = 0.
          resno2c = 0.
          resorgpc = 0.
          ressolpc = 0.
          sedcon = 0.
          resorgnc = nitrogen_data%res_orgn(jres) / (water_state_data%res_vol(jres)+.1) * 1000.
          resno3c = nitrogen_data%res_no3(jres) / (water_state_data%res_vol(jres)+.1) * 1000.
          resno2c = nitrogen_data%res_no2(jres) / (water_state_data%res_vol(jres)+.1) * 1000.
          resnh3c = nitrogen_data%res_nh3(jres) / (water_state_data%res_vol(jres)+.1) * 1000.
          resorgpc = phosphorus_data%res_orgp(jres) / (water_state_data%res_vol(jres)+.1) * 1000.
          ressolpc = phosphorus_data%res_solp(jres) / (water_state_data%res_vol(jres)+.1) * 1000.
          sedcon = sediment_data%res_sed(jres) * 1.e6

          output_data%resoutm(1, jres) = output_data%resoutm(1, jres) + water_flux_data%resflwi / 86400.
          output_data%resoutm(2, jres) = output_data%resoutm(2, jres) + water_flux_data%resflwo / 86400.
          output_data%resoutm(3, jres) = output_data%resoutm(3, jres) + sediment_data%ressedi
          output_data%resoutm(4, jres) = output_data%resoutm(4, jres) + sediment_data%ressedo
          output_data%resoutm(5, jres) = output_data%resoutm(5, jres) + sedcon
          output_data%resoutm(6, jres) = output_data%resoutm(6, jres) + pesticide_data%respesti
          output_data%resoutm(7, jres) = output_data%resoutm(7, jres) + pesticide_data%reactw
          output_data%resoutm(8, jres) = output_data%resoutm(8, jres) + pesticide_data%volatpst
          output_data%resoutm(9, jres) = output_data%resoutm(8, jres) + pesticide_data%setlpst
          output_data%resoutm(10, jres) = output_data%resoutm(10, jres) + pesticide_data%resuspst
          output_data%resoutm(11, jres) = output_data%resoutm(11, jres) - pesticide_data%difus
          output_data%resoutm(12, jres) = output_data%resoutm(12, jres) + pesticide_data%reactb
          output_data%resoutm(13, jres) = output_data%resoutm(13, jres) + pesticide_data%bury
          output_data%resoutm(14, jres) = output_data%resoutm(14, jres) + pesticide_data%solpesto + pesticide_data%sorpesto
          output_data%resoutm(15, jres) = output_data%resoutm(15, jres) + pesticide_data%lkpst_conc(jres)
          output_data%resoutm(16, jres) = output_data%resoutm(16, jres) + pesticide_data%lkspst_conc(jres)
          output_data%resoutm(17, jres) = output_data%resoutm(17, jres) + water_flux_data%resev
          output_data%resoutm(18, jres) = output_data%resoutm(18, jres) + water_flux_data%ressep
          output_data%resoutm(19, jres) = output_data%resoutm(19, jres) + water_flux_data%respcp
          output_data%resoutm(20, jres) = output_data%resoutm(20, jres) + water_flux_data%resflwi
          output_data%resoutm(21, jres) = output_data%resoutm(21, jres) + water_flux_data%resflwo
          output_data%resoutm(22, jres) = output_data%resoutm(22, jres) + hydrology_data%varoute(4, topology_data%inum2)
          output_data%resoutm(23, jres) = output_data%resoutm(23, jres) + nitrogen_data%resorgno
          output_data%resoutm(24, jres) = output_data%resoutm(24, jres) + hydrology_data%varoute(5, topology_data%inum2)
          output_data%resoutm(25, jres) = output_data%resoutm(25, jres) + phosphorus_data%resorgpo
          output_data%resoutm(26, jres) = output_data%resoutm(26, jres) + hydrology_data%varoute(6, topology_data%inum2)
          output_data%resoutm(27, jres) = output_data%resoutm(27, jres) + nitrogen_data%resno3o
          output_data%resoutm(28, jres) = output_data%resoutm(28, jres) + hydrology_data%varoute(15, topology_data%inum2)
          output_data%resoutm(29, jres) = output_data%resoutm(29, jres) + nitrogen_data%resno2o
          output_data%resoutm(30, jres) = output_data%resoutm(30, jres) + hydrology_data%varoute(14, topology_data%inum2)
          output_data%resoutm(31, jres) = output_data%resoutm(31, jres) + nitrogen_data%resnh3o
          output_data%resoutm(32, jres) = output_data%resoutm(32, jres) + hydrology_data%varoute(7, topology_data%inum2)
          output_data%resoutm(33, jres) = output_data%resoutm(33, jres) + phosphorus_data%ressolpo
          output_data%resoutm(34, jres) = output_data%resoutm(34, jres) + hydrology_data%varoute(13, topology_data%inum2)
          output_data%resoutm(35, jres) = output_data%resoutm(35, jres) + water_quality_data%reschlao
          output_data%resoutm(36, jres) = output_data%resoutm(36, jres) + resorgpc
          output_data%resoutm(37, jres) = output_data%resoutm(37, jres) + ressolpc
          output_data%resoutm(38, jres) = output_data%resoutm(38, jres) + resorgnc
          output_data%resoutm(39, jres) = output_data%resoutm(39, jres) + resno3c
          output_data%resoutm(40, jres) = output_data%resoutm(40, jres) + resno2c
          output_data%resoutm(41, jres) = output_data%resoutm(41, jres) + resnh3c
          output_data%wshddayo(11) = output_data%wshddayo(11) + sediment_data%ressedc
          output_data%wshddayo(34) = output_data%wshddayo(34) + water_flux_data%resflwi - water_flux_data%resflwo
        end if

        if (output_data%iprint == 1 .and. indices_data%curyr > control_data%nyskip) then
          if (indices_data%iscen == 1.and. control_data%isproj == 0) then
            write (8, 5000) jres, control_data%iida, water_state_data%res_vol(jres), water_flux_data%resflwi / 86400., &
              (water_flux_data%resflwo / 86400.), water_flux_data%respcp, water_flux_data%resev, water_flux_data%ressep, sediment_data%ressedi, sediment_data%ressedo, &
              sedcon, hydrology_data%varoute(4, topology_data%inum2), nitrogen_data%resorgno, resorgnc, &
              hydrology_data%varoute(5, topology_data%inum2), phosphorus_data%resorgpo, resorgpc, hydrology_data%varoute(6, topology_data%inum2), &
              nitrogen_data%resno3o, resno3c, hydrology_data%varoute(15, topology_data%inum2), nitrogen_data%resno2o, resno2c, &
              hydrology_data%varoute(14, topology_data%inum2), nitrogen_data%resnh3o, resnh3c, hydrology_data%varoute(7, topology_data%inum2), &
              phosphorus_data%ressolpo, ressolpc, hydrology_data%varoute(13, topology_data%inum2), water_quality_data%reschlao, &
              water_quality_data%res_seci(jres), pesticide_data%respesti, pesticide_data%reactw, pesticide_data%volatpst, pesticide_data%setlpst, pesticide_data%resuspst, &
              pesticide_data%difus, pesticide_data%reactb, pesticide_data%bury, pesticide_data%solpesto + pesticide_data%sorpesto, pesticide_data%lkpst_conc(jres), &
              pesticide_data%lkspst_conc(jres), control_data%iyr
          else if (control_data%isproj == 1) then
            write (22, 5000) jres, control_data%iida, water_state_data%res_vol(jres), water_flux_data%resflwi / 86400., &
              (water_flux_data%resflwo / 86400.), water_flux_data%respcp, water_flux_data%resev, water_flux_data%ressep, sediment_data%ressedi, sediment_data%ressedo, &
              sedcon, hydrology_data%varoute(4, topology_data%inum2), nitrogen_data%resorgno, resorgnc, &
              hydrology_data%varoute(5, topology_data%inum2), phosphorus_data%resorgpo, resorgpc, hydrology_data%varoute(6, topology_data%inum2), &
              nitrogen_data%resno3o, resno3c, hydrology_data%varoute(15, topology_data%inum2), nitrogen_data%resno2o, resno2c, &
              hydrology_data%varoute(14, topology_data%inum2), nitrogen_data%resnh3o, resnh3c, hydrology_data%varoute(7, topology_data%inum2), &
              phosphorus_data%ressolpo, ressolpc, hydrology_data%varoute(13, topology_data%inum2), water_quality_data%reschlao, &
              water_quality_data%res_seci(jres), pesticide_data%respesti, pesticide_data%reactw, pesticide_data%volatpst, pesticide_data%setlpst, pesticide_data%resuspst, &
              pesticide_data%difus, pesticide_data%reactb, pesticide_data%bury, pesticide_data%solpesto + pesticide_data%sorpesto, pesticide_data%lkpst_conc(jres), &
              pesticide_data%lkspst_conc(jres), control_data%iyr
          else if (indices_data%iscen == 1 .and. control_data%isproj == 2) then
            write (8, 6000) jres, control_data%iida, water_state_data%res_vol(jres), water_flux_data%resflwi / 86400., &
              (water_flux_data%resflwo / 86400.), water_flux_data%respcp, water_flux_data%resev, water_flux_data%ressep, sediment_data%ressedi, sediment_data%ressedo, &
              sedcon, hydrology_data%varoute(4, topology_data%inum2), nitrogen_data%resorgno, resorgnc, &
              hydrology_data%varoute(5, topology_data%inum2), phosphorus_data%resorgpo, resorgpc, hydrology_data%varoute(6, topology_data%inum2), &
              nitrogen_data%resno3o, resno3c, hydrology_data%varoute(15, topology_data%inum2), nitrogen_data%resno2o, resno2c, &
              hydrology_data%varoute(14, topology_data%inum2), nitrogen_data%resnh3o, resnh3c, hydrology_data%varoute(7, topology_data%inum2), &
              phosphorus_data%ressolpo, ressolpc, hydrology_data%varoute(13, topology_data%inum2), water_quality_data%reschlao, &
              water_quality_data%res_seci(jres), pesticide_data%respesti, pesticide_data%reactw, pesticide_data%volatpst, pesticide_data%setlpst, pesticide_data%resuspst, &
              pesticide_data%difus, pesticide_data%reactb, pesticide_data%bury, pesticide_data%solpesto + pesticide_data%sorpesto, pesticide_data%lkpst_conc(jres), &
              pesticide_data%lkspst_conc(jres), control_data%iyr
          end if
        end if
      else
        ! Reservoir has not been constructed yet
        do ii = 1, topology_data%mvaro
          hydrology_data%varoute(ii, topology_data%ihout) = hydrology_data%varoute(ii, topology_data%inum2)
        end do
      end if
    end if

    return
    5000 format ('RES   ', i8, 1x, i4, 41e12.4, 1x, i4)
    6000 format ('RES   ', i8, 1x, i4, 41e12.4, 1x, i4)
  end subroutine routres
end module swat_routres_kernel
