module swat_resnut_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_theta_kernel, only: theta
  use parm, only: hydrology_data, indices_data, nitrogen_data, phosphorus_data, topology_data, &
    & water_flux_data, water_quality_data, water_state_data, weather_data
  implicit none
  private
  public :: resnut
contains

  subroutine resnut

    !> @brief This subroutine routes soluble nitrogen and soluble phosphorus through reservoirs
    !!
    !! @param[in] water_quality_data%chlar(:)
    !!     chlorophyll-a production coefficient for reservoir
    !! @param[in] topology_data%inum1
    !!     reservoir number
    !! @param[in] topology_data%inum2
    !!     inflow hydrograph storage location number
    !! @param[in] topology_data%ires1(:)
    !!     beginning of mid-year nutrient settling "season"
    !! @param[in] topology_data%ires2(:)
    !!     end of mid-year nutrient settling "season"
    !! @param[in] indices_data%i_mo
    !!     current month of simulation
    !! @param[in] nitrogen_data%nsetlr(1,:)
    !!     nitrogen settling rate for 1st season (units: m/day)
    !! @param[in] nitrogen_data%nsetlr(2,:)
    !!     nitrogen settling rate for 2nd season (units: m/day)
    !! @param[in] phosphorus_data%psetlr(1,:)
    !!     phosphorus settling rate for 1st season (units: m/day)
    !! @param[in] phosphorus_data%psetlr(2,:)
    !!     phosphorus settling rate for 2nd season (units: m/day)
    !! @param[in,out] nitrogen_data%res_nh3(:)
    !!     amount of ammonia in reservoir (units: kg N)
    !! @param[in,out] nitrogen_data%res_no2(:)
    !!     amount of nitrite in reservoir (units: kg N)
    !! @param[in,out] nitrogen_data%res_no3(:)
    !!     amount of nitrate in reservoir (units: kg N)
    !! @param[in,out] nitrogen_data%res_orgn(:)
    !!     amount of organic N in reservoir (units: kg N)
    !! @param[in,out] phosphorus_data%res_orgp(:)
    !!     amount of organic P in reservoir (units: kg P)
    !! @param[in,out] phosphorus_data%res_solp(:)
    !!     amount of soluble P in reservoir (units: kg P)
    !! @param[in] water_state_data%res_vol(:)
    !!     reservoir volume (units: m^3 H2O)
    !! @param[in] water_flux_data%resflwo
    !!     water leaving reservoir on day (units: m^3 H2O)
    !! @param[in] hydrology_data%ressa
    !!     surface area of reservoir on day (units: ha)
    !! @param[in] water_quality_data%seccir(:)
    !!     water clarity coefficient for reservoir
    !! @param[in] hydrology_data%varoute(4,:)
    !!     organic nitrogen (units: kg N)
    !! @param[in] hydrology_data%varoute(5,:)
    !!     organic posphorus (units: kg P)
    !! @param[in] hydrology_data%varoute(6,:)
    !!     nitrate (units: kg N)
    !! @param[in] hydrology_data%varoute(7,:)
    !!     soluble phosphorus (units: kg P)
    !! @param[in] hydrology_data%varoute(14,:)
    !!     ammonia (units: kg N)
    !! @param[in] hydrology_data%varoute(15,:)
    !!     nitrite (units: kg N)
    !! @param[out] water_quality_data%res_chla(:)
    !!     amount of chlorophyll-a in reservoir (units: kg chl-a)
    !! @param[out] water_quality_data%res_seci(:)
    !!     secchi-disk depth (units: m)
    !! @param[out] water_quality_data%reschlao
    !!     amount of chlorophyll-a leaving reaservoir on day (units: kg chl-a)
    !! @param[out] nitrogen_data%resnh3o
    !!     amount of ammonia leaving reservoir on day (units: kg N)
    !! @param[out] nitrogen_data%resno2o
    !!     amount of nitrite leaving reservoir on day (units: kg N)
    !! @param[out] nitrogen_data%resno3o
    !!     amount of nitrate leaving reservoir on day (units: kg N)
    !! @param[out] nitrogen_data%resorgno
    !!     amount of organic N leaving reservoir on day (units: kg N)
    !! @param[out] phosphorus_data%resorgpo
    !!     amount of organic P leaving reservoir on day (units: kg P)
    !! @param[out] phosphorus_data%ressolpo
    !!     amount of soluble P leaving reservoir on day (units: kg P)
    !! @par Local definitions
    !! - chlaco: chlorophyll-a concentration (units: ppb (ug/L))
    !! - iseas: nutrient settling rate season
    !! - jres: reservior number
    !! - nitrok: fraction of nitrogen in reservoir removed by settling
    !! - phosk: fraction of phosphorus in reservoir removed by settling
    !! - tpco: concentration of phosphorus in water on day (units: ppb (ug/L))
    !!


    ! Local variables
    integer(int64) :: jres, iseas
    real(real64) :: nitrok, phosk, tpco, chlaco, conc_p, conc_n

    jres = topology_data%inum1

    ! If reservoir volume less than 1 m^3, set all nutrient levels to
    ! Zero and perform no nutrient calculations
    if (water_state_data%res_vol(jres) < 1.) then
      nitrogen_data%res_orgn(jres) = 0.
      phosphorus_data%res_orgp(jres) = 0.
      nitrogen_data%res_no3(jres) = 0.
      nitrogen_data%res_nh3(jres) = 0.
      nitrogen_data%res_no2(jres) = 0.
      phosphorus_data%res_solp(jres) = 0.
      water_quality_data%res_chla(jres) = 0.
      water_quality_data%res_seci(jres) = 0.
    end if
    if (water_state_data%res_vol(jres) < 1.) return

    ! If reservoir volume greater than 1 m^3, perform nutrient calculations
    if (indices_data%i_mo >= topology_data%ires1(jres) .and. indices_data%i_mo <= topology_data%ires2(jres)) then
      iseas = 1
    else
      iseas = 2
    end if

    ! Add incoming nutrients to those in reservoir
    ! Equation 29.1.1 in SWAT manual
    nitrogen_data%res_orgn(jres) = nitrogen_data%res_orgn(jres) + hydrology_data%varoute(4, topology_data%inum2)
    phosphorus_data%res_orgp(jres) = phosphorus_data%res_orgp(jres) + hydrology_data%varoute(5, topology_data%inum2)
    nitrogen_data%res_no3(jres) = nitrogen_data%res_no3(jres) + hydrology_data%varoute(6, topology_data%inum2)
    nitrogen_data%res_nh3(jres) = nitrogen_data%res_nh3(jres) + hydrology_data%varoute(14, topology_data%inum2)
    nitrogen_data%res_no2(jres) = nitrogen_data%res_no2(jres) + hydrology_data%varoute(15, topology_data%inum2)
    phosphorus_data%res_solp(jres) = phosphorus_data%res_solp(jres) + hydrology_data%varoute(7, topology_data%inum2)

    conc_p = (phosphorus_data%res_orgp(jres) + phosphorus_data%res_solp(jres)) / water_state_data%res_vol(jres)
    conc_n = (nitrogen_data%res_orgn(jres) + nitrogen_data%res_no3(jres) + nitrogen_data%res_nh3(jres) + &
      nitrogen_data%res_no2(jres)) / water_state_data%res_vol(jres)
    conc_n = nitrogen_data%res_no3(jres) / water_state_data%res_vol(jres)

    ! Settling rate/mean depth
    ! Part of equation 29.1.3 in SWAT manual
    ! Topology_data%ires_nut = 1 new equations 0 = old equations (Ikenberry)
    if (topology_data%ires_nut == 1) then
      phosk = hydrology_data%ressa * 10000. * (conc_p - phosphorus_data%con_pirr(jres)) * &
        theta(phosphorus_data%psetlr(iseas, jres), phosphorus_data%theta_p(jres), weather_data%tmpav(topology_data%res_sub(jres)))
      nitrok = hydrology_data%ressa * 10000. * (conc_n - nitrogen_data%con_nirr(jres)) * &
        theta(nitrogen_data%nsetlr(iseas, jres), nitrogen_data%theta_n(jres), weather_data%tmpav(topology_data%res_sub(jres)))
    else
      phosk = phosphorus_data%psetlr(iseas, jres) * hydrology_data%ressa * 10000. / &
        (water_state_data%res_vol(jres) + water_flux_data%resflwo)
      nitrok = nitrogen_data%nsetlr(iseas, jres) * hydrology_data%ressa * 10000. / &
        (water_state_data%res_vol(jres) + water_flux_data%resflwo)
    end if
    nitrok = max(nitrok, 0.)
    phosk = max(phosk, 0.)
    nitrok = min(nitrok, 1.)
    phosk = min(phosk, 1.)

    ! Charles ikenberry output file

    ! Remove nutrients from reservoir by settling
    ! Other part of equation 29.1.3 in SWAT manual
    phosphorus_data%res_solp(jres) = phosphorus_data%res_solp(jres) * (1. - phosk)
    phosphorus_data%res_orgp(jres) = phosphorus_data%res_orgp(jres) * (1. - phosk)
    nitrogen_data%res_orgn(jres) = nitrogen_data%res_orgn(jres) * (1. - nitrok)
    nitrogen_data%res_no3(jres) = nitrogen_data%res_no3(jres) * (1. - nitrok)
    nitrogen_data%res_nh3(jres) = nitrogen_data%res_nh3(jres) * (1. - nitrok)
    nitrogen_data%res_no2(jres) = nitrogen_data%res_no2(jres) * (1. - nitrok)

    ! Calculate chlorophyll-a and water clarity
    tpco = 0.
    chlaco = 0.
    water_quality_data%res_chla(jres) = 0.
    water_quality_data%res_seci(jres) = 0.
    tpco = 1.e+6 * (phosphorus_data%res_solp(jres) + phosphorus_data%res_orgp(jres)) / &
      (water_state_data%res_vol(jres) + water_flux_data%resflwo)
    if (tpco > 1.e-4) then
      ! Equation 29.1.6 in SWAT manual
      chlaco = water_quality_data%chlar(jres) * 0.551 * (tpco**0.76)
      water_quality_data%res_chla(jres) = chlaco * (water_state_data%res_vol(jres) + water_flux_data%resflwo) * 1.e-6
    end if
    if (chlaco > 1.e-4) then
      ! Equation 29.1.8 in SWAT manual
      water_quality_data%res_seci(jres) = water_quality_data%seccir(jres) * 6.35 * (chlaco**(-0.473))
    end if

    ! Calculate amount of nutrients leaving reservoir
    if (nitrogen_data%res_no3(jres) < 1.e-4) nitrogen_data%res_no3(jres) = 0.0
    if (nitrogen_data%res_orgn(jres) < 1.e-4) nitrogen_data%res_orgn(jres) = 0.0
    if (phosphorus_data%res_orgp(jres) < 1.e-4) phosphorus_data%res_orgp(jres) = 0.0
    if (phosphorus_data%res_solp(jres) < 1.e-4) phosphorus_data%res_solp(jres) = 0.0
    if (water_quality_data%res_chla(jres) < 1.e-4) water_quality_data%res_chla(jres) = 0.0
    if (nitrogen_data%res_nh3(jres) < 1.e-4) nitrogen_data%res_nh3(jres) = 0.0
    if (nitrogen_data%res_no2(jres) < 1.e-4) nitrogen_data%res_no2(jres) = 0.0
    nitrogen_data%resno3o = nitrogen_data%res_no3(jres) * water_flux_data%resflwo / (water_state_data%res_vol(jres) + water_flux_data%resflwo)
    nitrogen_data%resorgno = nitrogen_data%res_orgn(jres) * water_flux_data%resflwo / (water_state_data%res_vol(jres) + water_flux_data%resflwo)
    phosphorus_data%resorgpo = phosphorus_data%res_orgp(jres) * water_flux_data%resflwo / (water_state_data%res_vol(jres) + water_flux_data%resflwo)
    phosphorus_data%ressolpo = phosphorus_data%res_solp(jres) * water_flux_data%resflwo / (water_state_data%res_vol(jres) + water_flux_data%resflwo)
    water_quality_data%reschlao = water_quality_data%res_chla(jres) * water_flux_data%resflwo / (water_state_data%res_vol(jres) + water_flux_data%resflwo)
    nitrogen_data%resnh3o = nitrogen_data%res_nh3(jres) * water_flux_data%resflwo / (water_state_data%res_vol(jres) + water_flux_data%resflwo)
    nitrogen_data%resno2o = nitrogen_data%res_no2(jres) * water_flux_data%resflwo / (water_state_data%res_vol(jres) + water_flux_data%resflwo)
    nitrogen_data%res_orgn(jres) = nitrogen_data%res_orgn(jres) - nitrogen_data%resorgno
    phosphorus_data%res_orgp(jres) = phosphorus_data%res_orgp(jres) - phosphorus_data%resorgpo
    nitrogen_data%res_no3(jres) = nitrogen_data%res_no3(jres) - nitrogen_data%resno3o
    nitrogen_data%res_nh3(jres) = nitrogen_data%res_nh3(jres) - nitrogen_data%resnh3o
    nitrogen_data%res_no2(jres) = nitrogen_data%res_no2(jres) - nitrogen_data%resno2o
    phosphorus_data%res_solp(jres) = phosphorus_data%res_solp(jres) - phosphorus_data%ressolpo
    water_quality_data%res_chla(jres) = water_quality_data%res_chla(jres) - water_quality_data%reschlao

    return
  end subroutine resnut
end module swat_resnut_kernel
