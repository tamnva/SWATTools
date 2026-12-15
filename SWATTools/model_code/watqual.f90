module swat_watqual_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_temparms_kernel, only: temparms
  use swat_theta_kernel, only: theta
  use parm, only: hydrology_data, indices_data, nitrogen_data, output_data, phosphorus_data, &
    & plant_data, topology_data, water_quality_data, weather_data
  implicit none
  private
  public :: watqual
contains

  subroutine watqual

    !> @brief This subroutine performs in-stream nutrient transformations and water
    !!
    !! @details
    !! Quality calculations
    !! @param[in] water_quality_data%ai0
    !!     ratio of chlorophyll-a to algal biomass (units: ug chla/mg alg)
    !! @param[in] water_quality_data%ai1
    !!     fraction of algal biomass that is nitrogen (units: mg N/mg alg)
    !! @param[in] water_quality_data%ai2
    !!     fraction of algal biomass that is phosphorus (units: mg P/mg alg)
    !! @param[in] water_quality_data%ai3
    !!     the rate of oxygen production per unit of algal photosynthesis (units: mg O2/mg alg)
    !! @param[in] water_quality_data%ai4
    !!     the rate of oxygen uptake per unit of algae respiration (units: mg O2/mg alg)
    !! @param[in] water_quality_data%ai5
    !!     the rate of oxygen uptake per unit of NH3 nitrogen oxidation (units: mg O2/mg N)
    !! @param[in] water_quality_data%ai6
    !!     the rate of oxygen uptake per unit of NO2 nitrogen oxidation (units: mg O2/mg N)
    !! @param[in,out] water_quality_data%algae(:)
    !!     algal biomass concentration in reach (units: mg alg/L)
    !! @param[in,out] nitrogen_data%ammonian(:)
    !!     ammonia concentration in reach (units: mg N/L)
    !! @param[in] water_quality_data%bc1(:)
    !!     rate constant for biological oxidation of NH3 to NO2 in reach at 20 deg C (units: 1/day)
    !! @param[in] water_quality_data%bc2(:)
    !!     rate constant for biological oxidation of NO2 to NO3 in reach at 20 deg C (units: 1/day)
    !! @param[in] water_quality_data%bc3(:)
    !!     rate constant for hydrolysis of organic N to ammonia in reach at 20 deg C (units: 1/day)
    !! @param[in] water_quality_data%bc4(:)
    !!     rate constant for the decay of organic P to dissolved P in reach at 20 deg C (units:
    !!     1/day)
    !! @param[in,out] water_quality_data%chlora(:)
    !!     chlorophyll-a concentration in reach (units: mg chl-a/L)
    !! @param[in] weather_data%dayl(:)
    !!     day length for current day (units: hours)
    !! @param[in,out] phosphorus_data%disolvp(:)
    !!     dissolved phosphorus concentration in reach (units: mg P/L)
    !! @param[in] weather_data%hru_ra(:)
    !!     solar radiation for the day in HRU (units: MJ/m^2)
    !! @param[in] plant_data%igropt
    !!     Qual2E option for calculating the local specific growth rate of algae 1: multiplicative:
    !!     u = mumax * fll * fnn * fpp 2: limiting nutrient u = mumax * fll * Min(fnn, fpp) 3:
    !!     harmonic mean u = mumax * fll * 2. / ((1/fnn)+(1/fpp))
    !! @param[in] topology_data%inum1
    !!     reach number
    !! @param[in] topology_data%inum2
    !!     inflow hydrograph storage location number
    !! @param[in] water_quality_data%k_l
    !!     half saturation coefficient for light (units: MJ/(m2*hr))
    !! @param[in] water_quality_data%k_n
    !!     michaelis-menton half-saturation constant for nitrogen (units: mg N/L)
    !! @param[in] water_quality_data%k_p
    !!     michaelis-menton half saturation constant for phosphorus (units: mg P/L)
    !! @param[in] water_quality_data%lambda0
    !!     non-algal portion of the light extinction coefficient (units: 1/m)
    !! @param[in] water_quality_data%lambda1
    !!     linear algal self-shading coefficient water_quality_data%lambda2 |(1/m)(ug
    !!     chla/L)**(-2/3) nonlinear algal self-shading coefficient (units: 1/(m*ug chla/L))
    !! @param[in] water_quality_data%mumax
    !!     maximum specific algal growth rate at 20 deg C (units: 1/day)
    !! @param[in,out] nitrogen_data%nitraten(:)
    !!     nitrate concentration in reach (units: mg N/L)
    !! @param[in,out] nitrogen_data%nitriten(:)
    !!     nitrite concentration in reach (units: mg N/L)
    !! @param[in,out] nitrogen_data%organicn(:)
    !!     organic nitrogen concentration in reach (units: mg N/L)
    !! @param[in,out] phosphorus_data%organicp(:)
    !!     organic phosphorus concentration in reach (units: mg P/L)
    !! @param[in] water_quality_data%p_n
    !!     algal preference factor for ammonia
    !! @param[in,out] water_quality_data%rch_cbod(:)
    !!     carbonaceous biochemical oxygen demand in reach (units: mg O2/L)
    !! @param[in,out] water_quality_data%rch_dox(:)
    !!     dissolved oxygen concentration in reach (units: mg O2/L)
    !! @param[in] hydrology_data%rchdep
    !!     depth of flow on day (units: m)
    !! @param[in] hydrology_data%rchwtr
    !!     water stored in reach at beginning of day (units: m^3 H2O)
    !! @param[in] water_quality_data%rhoq
    !!     algal respiration rate at 20 deg C (units: 1/day)
    !! @param[in] water_quality_data%rk1(:)
    !!     CBOD deoxygenation rate coefficient in reach at 20 deg C (units: 1/day)
    !! @param[in] water_quality_data%rk2(:)
    !!     reaeration rate in accordance with Fickian diffusion in reach at 20 deg C (units: 1/day)
    !! @param[in] water_quality_data%rk3(:)
    !!     rate of loss of CBOD due to settling in reach at 20 deg C (units: 1/day)
    !! @param[in] water_quality_data%rk4(:)
    !!     sediment oxygen demand rate in reach ((m**2)*day)|at 20 deg C (units: mg O2/)
    !! @param[in] hydrology_data%rnum1
    !!     fraction of overland flow
    !! @param[in] water_quality_data%rs1(:)
    !!     local algal settling rate in reach at 20 deg C (units: m/day)
    !! @param[in] water_quality_data%rs2(:)
    !!     benthos source rate for dissolved phosphorus ((m**2)*day)|in reach at 20 deg C (units:
    !!     (mg disP-P)/)
    !! @param[in] water_quality_data%rs3(:)
    !!     benthos source rate for ammonia nitrogen in ((m**2)*day)|reach at 20 deg C (units: (mg
    !!     NH4-N)/)
    !! @param[in] water_quality_data%rs4(:)
    !!     rate coefficient for organic nitrogen settling in reach at 20 deg C (units: 1/day)
    !! @param[in] water_quality_data%rs5(:)
    !!     organic phosphorus settling rate in reach at 20 deg C (units: 1/day)
    !! @param[in] hydrology_data%rttime
    !!     reach travel time (units: hr)
    !! @param[in] hydrology_data%rtwtr
    !!     flow out of reach (units: m^3 H2O)
    !! @param[in] water_quality_data%tfact
    !!     fraction of solar radiation computed in the temperature heat balance that is
    !!     photosynthetically active
    !! @param[in] weather_data%tmpav(:)
    !!     average air temperature on current day in HRU (units: deg C)
    !! @param[in] hydrology_data%varoute(2,:)
    !!     water (units: m^3 H2O)
    !! @param[in] hydrology_data%varoute(4,:)
    !!     organic nitrogen (units: kg N)
    !! @param[in] hydrology_data%varoute(5,:)
    !!     organic posphorus (units: kg P)
    !! @param[in] hydrology_data%varoute(6,:)
    !!     nitrate (units: kg N)
    !! @param[in] hydrology_data%varoute(7,:)
    !!     soluble phosphorus (units: kg P)
    !! @param[in] hydrology_data%varoute(13,:)
    !!     chlorophyll-a (units: kg)
    !! @param[in] hydrology_data%varoute(14,:)
    !!     ammonium (units: kg N)
    !! @param[in] hydrology_data%varoute(15,:)
    !!     nitrite (units: kg N)
    !! @param[in] hydrology_data%varoute(16,:)
    !!     carbonaceous biological oxygen demand (units: kg)
    !! @param[in] hydrology_data%varoute(17,:)
    !!     dissolved oxygen (units: kg O2)
    !! @param[out] water_quality_data%soxy
    !!     saturation concetration of dissolved oxygen (units: mg O2/L)
    !! @par Local definitions
    !! - algcon: initial algal biomass concentration in reach (units: mg alg/L)
    !! - algi: daylight average, photosynthetically active, light intensity (units: MJ/(m2*hr))
    !! - algin: algal biomass concentration in inflow (units: mg alg/L)
    !! - ammoin: ammonium N concentration in inflow (units: mg N/L)
    !! - bc1mod: rate constant for biological oxidation of NH3 to NO2 modified to reflect impact of
    !! - bc1mod: low oxygen concentration (units: 1/day)
    !! - bc2mod: rate constant for biological oxidation of NO2 to NO3 modified to reflect impact of
    !! - bc2mod: low oxygen concentration (units: 1/day)
    !! - cbodcon: initial carbonaceous biological oxygen demand concentration in reach (units: mg/L)
    !! - cbodin: carbonaceous biological oxygen demand concentration in inflow (units: mg/L)
    !! - chlin: chlorophyll-a concentration in inflow (units: mg chl-a/L)
    !! - cinn: effective available nitrogen concentration (units: mg N/L)
    !! - cordo: nitrification rate correction factor
    !! - disoxin: dissolved oxygen concentration in inflow (units: mg O2/L)
    !! - dispin: soluble P concentration in inflow (units: mg P/L)
    !! - f1: fraction of algal nitrogen uptake from ammonia pool
    !! - fl_1: growth attenuation factor for light, based on daylight-average light intensity
    !! - fll: growth attenuation factor for light averaged over the diurnal cycle
    !! - fnn: algal growth limitation factor for nitrogen
    !! - fpp: algal growth limitation factor for phosphorus
    !! - gra: local algal growth rate at 20 deg C (units: 1/day)
    !! - jrch: reach number
    !! - lambda: light extinction coefficient (units: 1/m)
    !! - nh3con: initial ammonia concentration in reach (units: mg N/L)
    !! - nitratin: nitrate concentration in inflow (units: mg N/L)
    !! - nitritin: nitrite concentration in inflow (units: mg N/L)
    !! - no2con: initial nitrite concentration in reach (units: mg N/L)
    !! - no3con: initial nitrate concentration in reach (units: mg N/L)
    !! - o2con: initial dissolved oxygen concentration in reach (units: mg O2/L)
    !! - orgncon: initial organic N concentration in reach (units: mg N/L)
    !! - orgnin: organic N concentration in inflow (units: mg N/L)
    !! - orgpcon: initial organic P concentration in reach (units: mg P/L)
    !! - orgpin: organic P concentration in inflow (units: mg P/L)
    !! - solpcon: initial soluble P concentration in reach (units: mg P/L)
    !! - tday: flow duration (fraction of 24 hr)
    !! - thbc1: temperature adjustment factor for local biological oxidation of NH3 to NO2
    !! - thbc2: temperature adjustment factor for local biological oxidation of NO2 to NO3
    !! - thbc3: temperature adjustment factor for local hydrolysis of organic N to ammonia N
    !! - thbc4: temperature adjustment factor for local decay of organic P to dissolved P
    !! - thgra: temperature adjustment factor for local algal growth rate
    !! - thrho: temperature adjustment factor for local algal respiration rate
    !! - thrk1: temperature adjustment factor for local CBOD deoxygenation
    !! - thrk2: temperature adjustment factor for local oxygen reaeration rate
    !! - thrk3: temperature adjustment factor for loss of CBOD due to settling
    !! - thrk4: temperature adjustment factor for local sediment oxygen demand
    !! - thrs1: temperature adjustment factor for local algal settling rate
    !! - thrs2: temperature adjustment factor for local benthos source rate for dissolved phosphorus
    !! - thrs3: temperature adjustment factor for local benthos source rate for ammonia nitrogen
    !! - thrs4: temperature adjustment factor for local organic N settling rate
    !! - thrs5: temperature adjustment factor for local organic P settling rate
    !! - weather_data%wtmp: temperature of water in reach (units: deg C)
    !! - wtrin: water flowing into reach on day (units: m^3 H2O)
    !! - uu: variable to hold intermediate calculation result (units: varies)
    !! - vv: variable to hold intermediate calculation result (units: varies)
    !! - wtrtot: inflow + storage water (units: m^3 H2O)
    !! - ww: variable to hold intermediate calculation result (units: varies)
    !! - xx: variable to hold intermediate calculation result (units: varies)
    !! - yy: variable to hold intermediate calculation result (units: varies)
    !! - zz: variable to hold intermediate calculation result (units: varies)
    !! @par Called routines
    !! - Intrinsic: Log, Exp, Min
    !! - SWAT: Theta
    !!

    ! Local variables
    real(real64), parameter :: min_normal_exponent = log(tiny(1.0_real64))
    real(real64) :: cbodrch, coef, dcoef, doxrch, oxygen_exponent

    integer(int64) :: jrch
    real(real64) :: wtrin, chlin, algin, orgnin, ammoin, nitratin, nitritin
    real(real64) :: orgpin, dispin, cbodin, disoxin, tday, fll, gra
    real(real64) :: lambda, fnn, fpp, algi, fl_1, xx, yy, zz, ww, cinn
    real(real64) :: uu, vv, cordo, f1, algcon, orgncon, nh3con, no2con, no3con
    real(real64) :: orgpcon, solpcon, cbodcon, o2con, wtrtot, bc1mod, bc2mod
    real(real64) :: thgra = 1.047, thrho = 1.047, thrs1 = 1.024
    real(real64) :: thrs2 = 1.074, thrs3 = 1.074, thrs4 = 1.024, thrs5 = 1.024
    real(real64) :: thbc1 = 1.083, thbc2 = 1.047, thbc3 = 1.047, thbc4 = 1.047
    real(real64) :: thrk1 = 1.047, thrk2 = 1.024, thrk3 = 1.024, thrk4 = 1.060

    jrch = topology_data%inum1
    dcoef= 3.

    ! Initialize water flowing into reach
    wtrin = 0.
    wtrin = hydrology_data%varoute(2, topology_data%inum2) * (1. - hydrology_data%rnum1)

    if (wtrin > 1.e-4) then
      ! Concentrations
      ! Initialize inflow concentrations
      chlin = 0.
      algin = 0.
      orgnin = 0.
      ammoin = 0.
      nitritin = 0.
      nitratin = 0.
      orgpin = 0.
      dispin = 0.
      cbodin = 0.
      disoxin = 0.
      cinn = 0.
      if (wtrin > 0.001) then
        chlin = 1000. * hydrology_data%varoute(13, topology_data%inum2) * (1. - hydrology_data%rnum1) / wtrin
        algin = 1000. * chlin / water_quality_data%ai0  ! QUAL2E equation III-1
        orgnin = 1000. * hydrology_data%varoute(4, topology_data%inum2) * (1. - hydrology_data%rnum1) / wtrin
        ammoin = 1000. * hydrology_data%varoute(14, topology_data%inum2) * (1. - hydrology_data%rnum1) / wtrin
        nitritin = 1000. * hydrology_data%varoute(15, topology_data%inum2) * (1. - hydrology_data%rnum1) / wtrin
        nitratin = 1000. * hydrology_data%varoute(6, topology_data%inum2) * (1. - hydrology_data%rnum1) / wtrin
        orgpin = 1000. * hydrology_data%varoute(5, topology_data%inum2) * (1. - hydrology_data%rnum1) / wtrin
        dispin = 1000. * hydrology_data%varoute(7, topology_data%inum2) * (1. - hydrology_data%rnum1) / wtrin
        cbodin = 1000. * hydrology_data%varoute(16, topology_data%inum2) * (1. - hydrology_data%rnum1) / wtrin
        disoxin = 1000. * hydrology_data%varoute(17, topology_data%inum2) * (1. - hydrology_data%rnum1) / wtrin
      end if

      ! Initialize concentration of nutrient in reach
      wtrtot = 0.
      algcon = 0.
      orgncon = 0.
      nh3con = 0.
      no2con = 0.
      no3con = 0.
      orgpcon = 0.
      solpcon = 0.
      cbodcon = 0.
      o2con = 0.
      water_quality_data%rch_cbod(jrch) = dmax1(1.e-6, water_quality_data%rch_cbod(jrch))
      wtrtot = wtrin + hydrology_data%rchwtr
      algcon = (algin * wtrin + water_quality_data%algae(jrch) * hydrology_data%rchwtr) / wtrtot
      orgncon = (orgnin * wtrin + nitrogen_data%organicn(jrch) * hydrology_data%rchwtr) / wtrtot
      nh3con = (ammoin * wtrin + nitrogen_data%ammonian(jrch) * hydrology_data%rchwtr) / wtrtot
      no2con = (nitritin * wtrin + nitrogen_data%nitriten(jrch) * hydrology_data%rchwtr) / wtrtot
      no3con = (nitratin * wtrin + nitrogen_data%nitraten(jrch) * hydrology_data%rchwtr) / wtrtot
      orgpcon = (orgpin * wtrin + phosphorus_data%organicp(jrch) * hydrology_data%rchwtr) / wtrtot
      solpcon = (dispin * wtrin + phosphorus_data%disolvp(jrch) * hydrology_data%rchwtr) / wtrtot
      cbodcon = (cbodin * wtrin + water_quality_data%rch_cbod(jrch) * hydrology_data%rchwtr) / wtrtot
      o2con = (disoxin * wtrin + water_quality_data%rch_dox(jrch) * hydrology_data%rchwtr) / wtrtot

      if (orgncon < 1.e-6) orgncon = 0.0
      if (nh3con < 1.e-6) nh3con = 0.0
      if (no2con < 1.e-6) no2con = 0.0
      if (no3con < 1.e-6) no3con = 0.0
      if (orgpcon < 1.e-6) orgpcon = 0.0
      if (solpcon < 1.e-6) solpcon = 0.0
      if (cbodcon < 1.e-6) cbodcon = 0.0
      if (o2con < 1.e-6) o2con = 0.0

      ! Calculate temperature in stream
      ! Stefan and Preudhomme. 1993.  Stream temperature estimation
      ! From air temperature.  Water Res. Bull. p. 27-45
      ! SWAT manual equation 2.3.13
      call temparms()
      if (weather_data%wtmp <= 0.) weather_data%wtmp = 0.1

      ! Calculate effective concentration of available nitrogen
      ! QUAL2E equation III-15
      cinn = nh3con + no3con

      ! Calculate saturation concentration for dissolved oxygen
      ! QUAL2E section 3.6.1 equation III-29
      ww = 0.
      xx = 0.
      yy = 0.
      zz = 0.
      ww = -139.34410 + (1.575701e05 / (weather_data%wtmp + 273.15))
      xx = 6.642308e07 / ((weather_data%wtmp + 273.15)**2)
      yy = 1.243800e10 / ((weather_data%wtmp + 273.15)**3)
      zz = 8.621949e11 / ((weather_data%wtmp + 273.15)**4)
      water_quality_data%soxy = exp(ww - xx + yy - zz)
      if (water_quality_data%soxy < 1.e-6) water_quality_data%soxy = 0.
      ! End initialize concentrations

      ! O2 impact calculations
      ! Calculate nitrification rate correction factor for low
      ! Oxygen QUAL2E equation III-21
      cordo = 0.
      if (o2con.le.0.001) o2con=0.001
      if (o2con.gt.30.) o2con=30.
      cordo = 1.0 - exp(-0.6 * o2con)
      ! Modify ammonia and nitrite oxidation rates to account for
      ! Low oxygen
      bc1mod = 0.
      bc2mod = 0.
      bc1mod = water_quality_data%bc1(jrch) * cordo
      bc2mod = water_quality_data%bc2(jrch) * cordo
      ! End O2 impact calculations

      ! Calculate flow duration
      tday = hydrology_data%rttime / 24.0
      if (tday > 1.0) tday = 1.0
      ! Tday = 1.0

      ! Algal growth
      ! Calculate light extinction coefficient
      ! (algal self shading) QUAL2E equation III-12
      if (water_quality_data%ai0 * algcon > 1.e-6) then
        lambda = water_quality_data%lambda0 + (water_quality_data%lambda1 * water_quality_data%ai0 * algcon) + water_quality_data%lambda2 * &
          (water_quality_data%ai0 * algcon) ** (.66667)
      else
        lambda = water_quality_data%lambda0
      end if

      if (lambda > water_quality_data%lambda0) lambda = water_quality_data%lambda0

      ! Calculate algal growth limitation factors for nitrogen
      ! And phosphorus QUAL2E equations III-13 & III-14
      fnn = 0.
      fpp = 0.
      fnn = cinn / (cinn + water_quality_data%k_n)
      fpp = solpcon / (solpcon + water_quality_data%k_p)

      ! Calculate daylight average, photosynthetically active,
      ! Light intensity QUAL2E equation III-8
      ! Light Averaging Option # 2
      algi = 0.
      if (weather_data%dayl(topology_data%hru1(jrch)) > 0.) then
        algi = weather_data%hru_ra(topology_data%hru1(jrch)) * water_quality_data%tfact / weather_data%dayl(topology_data%hru1(jrch))
      else
        algi = 0.
      end if

      ! Calculate growth attenuation factor for light, based on
      ! Daylight average light intensity QUAL2E equation III-7b
      fl_1 = 0.
      fll = 0.
      fl_1 = (1. / (lambda * hydrology_data%rchdep)) * &
        log((water_quality_data%k_l + algi) / (water_quality_data%k_l + algi * (exp(-lambda * hydrology_data%rchdep))))
      fll = 0.92 * (weather_data%dayl(topology_data%hru1(jrch)) / 24.) * fl_1

      ! Calculcate local algal growth rate
      gra = 0.
      select case (plant_data%igropt)
      case (1)
        ! Multiplicative QUAL2E equation III-3a
        gra = water_quality_data%mumax * fll * fnn * fpp
      case (2)
        ! Limiting nutrient QUAL2E equation III-3b
        gra = water_quality_data%mumax * fll * min(fnn, fpp)
      case (3)
        ! Harmonic mean QUAL2E equation III-3c
        if (fnn > 1.e-6 .and. fpp > 1.e-6) then
          gra = water_quality_data%mumax * fll * 2. / ((1. / fnn) + (1. / fpp))
        else
          gra = 0.
        end if
      end select

      ! Calculate algal biomass concentration at end of day
      ! (phytoplanktonic algae)
      ! QUAL2E equation III-2
      water_quality_data%algae(jrch) = 0.
      water_quality_data%algae(jrch) = algcon + (theta(gra, thgra, weather_data%wtmp) * algcon - &
        theta(water_quality_data%rhoq, thrho, weather_data%wtmp) * algcon - theta(water_quality_data%rs1(jrch), thrs1, weather_data%wtmp) &
        / hydrology_data%rchdep * algcon) * tday
      if (water_quality_data%algae(jrch) < 1.e-6) water_quality_data%algae(jrch) = 0.
      ! JGA added to set algae limit *****
      if (water_quality_data%algae(jrch) > 5000.) water_quality_data%algae(jrch) = 5000.
      if (water_quality_data%algae(jrch) > dcoef * algcon) water_quality_data%algae(jrch) = dcoef * algcon

      ! Calculate chlorophyll-a concentration at end of day
      ! QUAL2E equation III-1
      water_quality_data%chlora(jrch) = 0.
      water_quality_data%chlora(jrch) = water_quality_data%algae(jrch) * water_quality_data%ai0 / 1000.
      ! End algal growth

      ! Oxygen calculations
      ! Calculate carbonaceous biological oxygen demand at end
      ! Of day QUAL2E section 3.5 equation III-26
      yy = 0.
      zz = 0.
      yy = theta(water_quality_data%rk1(jrch), thrk1, weather_data%wtmp) * cbodcon
      zz = theta(water_quality_data%rk3(jrch), thrk3, weather_data%wtmp) * cbodcon
      water_quality_data%rch_cbod(jrch) = 0.
      water_quality_data%rch_cbod(jrch) = cbodcon - (yy + zz) * tday

      ! Deoxygenation rate
      coef = exp(-theta(water_quality_data%rk1(jrch), thrk1, weather_data%wtmp) * tday)
      cbodrch = coef * cbodcon
      ! Cbod rate loss due to settling
      coef = exp(-theta(water_quality_data%rk3(jrch), thrk3, weather_data%wtmp) * tday)
      cbodrch = coef * cbodrch

      water_quality_data%rch_cbod(jrch) = cbodrch
      if (water_quality_data%rch_cbod(jrch) < 1.e-6) water_quality_data%rch_cbod(jrch) = 0.
      if (water_quality_data%rch_cbod(jrch) > dcoef * cbodcon) water_quality_data%rch_cbod(jrch) = dcoef * &
        cbodcon

      ! Calculate dissolved oxygen concentration if reach at
      ! End of day QUAL2E section 3.6 equation III-28
      uu = 0.
      vv = 0.
      ww = 0.
      xx = 0.
      yy = 0.
      zz = 0.
      water_quality_data%rhoq = 1.0
      water_quality_data%rk2(jrch) = 1.0
      uu = theta(water_quality_data%rk2(jrch), thrk2, weather_data%wtmp) * (water_quality_data%soxy - o2con)
      vv = (water_quality_data%ai3 * theta(gra, thgra, weather_data%wtmp) - water_quality_data%ai4 * &
        theta(water_quality_data%rhoq, thrho, weather_data%wtmp)) * algcon
      ww = theta(water_quality_data%rk1(jrch), thrk1, weather_data%wtmp) * cbodcon
      xx = theta(water_quality_data%rk4(jrch), thrk4, weather_data%wtmp) / (hydrology_data%rchdep * 1000.)
      yy = water_quality_data%ai5 * theta(bc1mod, thbc1, weather_data%wtmp) * nh3con
      zz = water_quality_data%ai6 * theta(bc2mod, thbc2, weather_data%wtmp) * no2con
      water_quality_data%rch_dox(jrch) = o2con + (uu + vv - ww - xx - yy - zz) * tday
      water_quality_data%rch_dox(jrch) = dmin1(0.1, water_quality_data%rch_dox(jrch))

      ! Algea O2 production minus respiration
      doxrch = water_quality_data%soxy

      ! Cbod deoxygenation
      oxygen_exponent = -0.1 * ww
      ! (changed by codex) Treat attenuation below the normal real64 range
      ! as zero rather than evaluating a subnormal exponential.
      if (oxygen_exponent <= min_normal_exponent) then
        doxrch = 0.0_real64
      else
        doxrch = exp(oxygen_exponent) * doxrch
      end if

      ! Benthic sediment oxidation
      coef = 1. - (theta(water_quality_data%rk4(jrch), thrk4, weather_data%wtmp) / 100.)
      doxrch = coef * doxrch

      ! Ammonia oxydation
      coef = exp(-0.05 * yy)
      doxrch = coef * doxrch

      ! Nitrite oxydation
      coef = exp(-0.05 * zz)
      doxrch = coef * doxrch

      ! Reaeration
      uu = theta(water_quality_data%rk2(jrch), thrk2, weather_data%wtmp) / 100. * (water_quality_data%soxy - doxrch)
      water_quality_data%rch_dox(jrch) = doxrch + uu

      if (water_quality_data%rch_dox(jrch) < 1.e-6) water_quality_data%rch_dox(jrch) = 0.
      if (water_quality_data%rch_dox(jrch) > water_quality_data%soxy) water_quality_data%rch_dox(jrch) = water_quality_data%soxy
      ! End oxygen calculations

      ! Nitrogen calculations
      ! Calculate organic N concentration at end of day
      ! QUAL2E section 3.3.1 equation III-16
      xx = 0.
      yy = 0.
      zz = 0.
      xx = water_quality_data%ai1 * theta(water_quality_data%rhoq, thrho, weather_data%wtmp) * algcon
      yy = theta(water_quality_data%bc3(jrch), thbc3, weather_data%wtmp) * orgncon
      zz = theta(water_quality_data%rs4(jrch), thrs4, weather_data%wtmp) * orgncon
      nitrogen_data%organicn(jrch) = 0.
      nitrogen_data%organicn(jrch) = orgncon + (xx - yy - zz) * tday
      if (nitrogen_data%organicn(jrch) < 1.e-6) nitrogen_data%organicn(jrch) = 0.
      if (nitrogen_data%organicn(jrch) > dcoef * orgncon) nitrogen_data%organicn(jrch) = dcoef * &
        orgncon

      ! Calculate fraction of algal nitrogen uptake from ammonia
      ! Pool QUAL2E equation III-18
      f1 = 0.
      f1 = water_quality_data%p_n * nh3con / (water_quality_data%p_n * nh3con + (1. - water_quality_data%p_n) * no3con + &
        1.e-6)

      ! Calculate ammonia nitrogen concentration at end of day
      ! QUAL2E section 3.3.2 equation III-17
      ww = 0.
      xx = 0.
      yy = 0.
      zz = 0.
      ww = theta(water_quality_data%bc3(jrch), thbc3, weather_data%wtmp) * orgncon
      xx = theta(bc1mod, thbc1, weather_data%wtmp) * nh3con
      yy = theta(water_quality_data%rs3(jrch), thrs3, weather_data%wtmp) / (hydrology_data%rchdep * 1000.)
      zz = f1 * water_quality_data%ai1 * algcon * theta(gra, thgra, weather_data%wtmp)
      nitrogen_data%ammonian(jrch) = 0.
      nitrogen_data%ammonian(jrch) = nh3con + (ww - xx + yy - zz) * tday
      if (nitrogen_data%ammonian(jrch) < 1.e-6) nitrogen_data%ammonian(jrch) = 0.
      if (nitrogen_data%ammonian(jrch) > dcoef * nh3con .and. nh3con > 0.) &
        nitrogen_data%ammonian(jrch) = dcoef * nh3con

      ! Calculate concentration of nitrite at end of day
      ! QUAL2E section 3.3.3 equation III-19
      yy = 0.
      zz = 0.
      yy = theta(bc1mod, thbc1, weather_data%wtmp) * nh3con
      zz = theta(bc2mod, thbc2, weather_data%wtmp) * no2con
      nitrogen_data%nitriten(jrch) = 0.
      nitrogen_data%nitriten(jrch) = no2con + (yy - zz) * tday
      if (nitrogen_data%nitriten(jrch) < 1.e-6) nitrogen_data%nitriten(jrch) = 0.
      if (nitrogen_data%nitriten(jrch) > dcoef * no2con .and. no2con > 0.) &
        nitrogen_data%nitriten(jrch) = dcoef * no2con

      ! Calculate nitrate concentration at end of day
      ! QUAL2E section 3.3.4 equation III-20
      yy = 0.
      zz = 0.
      yy = theta(bc2mod, thbc2, weather_data%wtmp) * no2con
      zz = (1. - f1) * water_quality_data%ai1 * algcon * theta(gra, thgra, weather_data%wtmp)
      nitrogen_data%nitraten(jrch) = 0.
      nitrogen_data%nitraten(jrch) = no3con + (yy - zz) * tday
      if (nitrogen_data%nitraten(jrch) > dcoef * no3con) nitrogen_data%nitraten(jrch) = dcoef * &
        no3con

      if (nitrogen_data%nitraten(jrch) < 1.e-6) nitrogen_data%nitraten(jrch) = 0.
      ! End nitrogen calculations

      ! Phosphorus calculations
      ! Calculate organic phosphorus concentration at end of
      ! Day QUAL2E section 3.3.6 equation III-24
      xx = 0.
      yy = 0.
      zz = 0.
      xx = water_quality_data%ai2 * theta(water_quality_data%rhoq, thrho, weather_data%wtmp) * algcon
      yy = theta(water_quality_data%bc4(jrch), thbc4, weather_data%wtmp) * orgpcon
      zz = theta(water_quality_data%rs5(jrch), thrs5, weather_data%wtmp) * orgpcon
      phosphorus_data%organicp(jrch) = 0.
      phosphorus_data%organicp(jrch) = orgpcon + (xx - yy - zz) * tday
      if (phosphorus_data%organicp(jrch) < 1.e-6) phosphorus_data%organicp(jrch) = 0.
      if (phosphorus_data%organicp(jrch) > dcoef * orgpcon) phosphorus_data%organicp(jrch) = dcoef * &
        orgpcon

      ! Calculate dissolved phosphorus concentration at end
      ! Of day QUAL2E section 3.4.2 equation III-25
      xx = 0.
      yy = 0.
      zz = 0.
      xx = theta(water_quality_data%bc4(jrch), thbc4, weather_data%wtmp) * orgpcon
      yy = theta(water_quality_data%rs2(jrch), thrs2, weather_data%wtmp) / (hydrology_data%rchdep * 1000.)
      zz = water_quality_data%ai2 * theta(gra, thgra, weather_data%wtmp) * algcon
      phosphorus_data%disolvp(jrch) = 0.
      phosphorus_data%disolvp(jrch) = solpcon + (xx + yy - zz) * tday
      if (phosphorus_data%disolvp(jrch) < 1.e-6) phosphorus_data%disolvp(jrch) = 0.
      if (phosphorus_data%disolvp(jrch) > dcoef * solpcon) phosphorus_data%disolvp(jrch) = dcoef * &
        solpcon
      ! End phosphorus calculations

    else
      ! All water quality variables set to zero when no flow
      algin = 0.0
      chlin = 0.0
      orgnin = 0.0
      ammoin = 0.0
      nitritin = 0.0
      nitratin = 0.0
      orgpin = 0.0
      dispin = 0.0
      cbodin = 0.0
      disoxin = 0.0
      water_quality_data%algae(jrch) = 0.0
      water_quality_data%chlora(jrch) = 0.0
      nitrogen_data%organicn(jrch) = 0.0
      nitrogen_data%ammonian(jrch) = 0.0
      nitrogen_data%nitriten(jrch) = 0.0
      nitrogen_data%nitraten(jrch) = 0.0
      phosphorus_data%organicp(jrch) = 0.0
      phosphorus_data%disolvp(jrch) = 0.0
      water_quality_data%rch_cbod(jrch) = 0.0
      water_quality_data%rch_dox(jrch) = 0.0
      water_quality_data%soxy = 0.0
      orgncon = 0.0
    end if

    ! Commented following statements per conversation with
    ! Srini 10/22/08
    ! Write for srinisan 12/07/2004
    ! Write added back 03/02/2010 - per Srin email
    if (output_data%ihumus == 1) then
      write (82, 5000) jrch, indices_data%i, weather_data%tmpav(jrch), &
        chlin, water_quality_data%chlora(jrch), orgncon, nitrogen_data%organicn(jrch), &
        ammoin, nitrogen_data%ammonian(jrch), nitritin, nitrogen_data%nitriten(jrch), &
        nitratin, nitrogen_data%nitraten(jrch), orgpin, phosphorus_data%organicp(jrch), &
        dispin, phosphorus_data%disolvp(jrch), cbodin, water_quality_data%rch_cbod(jrch), water_quality_data%soxy, &
        disoxin, water_quality_data%rch_dox(jrch), hydrology_data%varoute (2, topology_data%inum2), hydrology_data%rttime
      5000 format ('REACH', i4, i5, 22e12.4)
    end if

    return
  end subroutine watqual
end module swat_watqual_kernel
