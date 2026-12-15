module swat_hhnoqual_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_temparms_kernel, only: temparms
  use parm, only: control_data, hydrology_data, nitrogen_data, phosphorus_data, topology_data, &
    & water_quality_data, weather_data
  implicit none
  private
  public :: hhnoqual
contains

  subroutine hhnoqual

    !> @brief This subroutine performs in-stream nutrient calculations. No trans-
    !!
    !! @details
    !! Formations are calculated
    !! @param[in] water_quality_data%ai0
    !!     ratio of chlorophyll-a to algal biomass (units: ug chla/mg alg)
    !! @param[in,out] water_quality_data%algae(:)
    !!     algal biomass concentration in reach (units: mg alg/L)
    !! @param[in,out] nitrogen_data%ammonian(:)
    !!     ammonia concentration in reach (units: mg N/L)
    !! @param[in,out] water_quality_data%chlora(:)
    !!     chlorophyll-a concentration in reach (units: mg chl-a/L)
    !! @param[in,out] phosphorus_data%disolvp(:)
    !!     dissolved P concentration in reach (units: mg P/L)
    !! @param[in] hydrology_data%hhvaroute(2,:,:)
    !!     water (units: m^3 H2O)
    !! @param[in] hydrology_data%hhvaroute(4,:,:)
    !!     organic nitrogen (units: kg N)
    !! @param[in] hydrology_data%hhvaroute(5,:,:)
    !!     organic posphorus (units: kg P)
    !! @param[in] hydrology_data%hhvaroute(6,:,:)
    !!     nitrate (units: kg N)
    !! @param[in] hydrology_data%hhvaroute(7,:,:)
    !!     soluble phosphorus (units: kg P)
    !! @param[in] hydrology_data%hhvaroute(13,:,:)
    !!     chlorophyll-a (units: kg)
    !! @param[in] hydrology_data%hhvaroute(14,:,:)
    !!     ammonium (units: kg N)
    !! @param[in] hydrology_data%hhvaroute(15,:,:)
    !!     nitrite (units: kg N)
    !! @param[in] hydrology_data%hhvaroute(16,:,:)
    !!     carbonaceous biological oxygen demand (units: kg)
    !! @param[in] hydrology_data%hhvaroute(17,:,:)
    !!     dissolved oxygen (units: kg O2)
    !! @param[in] hydrology_data%hrchwtr(ii)
    !!     water stored in reach at beginning of day (units: m^3 H2O)
    !! @param[in] hydrology_data%hrtwtr(:)
    !!     flow out of reach (units: m^3 H2O)
    !! @param[in] topology_data%inum1
    !!     reach number
    !! @param[in] topology_data%inum2
    !!     inflow hydrograph storage location number
    !! @param[in,out] nitrogen_data%nitraten(:)
    !!     nitrate concentration in reach (units: mg N/L)
    !! @param[in,out] nitrogen_data%nitriten(:)
    !!     nitrite concentration in reach (units: mg N/L)
    !! @param[in,out] nitrogen_data%organicn(:)
    !!     organic nitrogen concentration in reach (units: mg N/L)
    !! @param[in,out] phosphorus_data%organicp(:)
    !!     organic phosphorus concentration in reach (units: mg P/L)
    !! @param[in,out] water_quality_data%rch_cbod(:)
    !!     carbonaceous biochemical oxygen demand in reach (units: mg O2/L)
    !! @param[in,out] water_quality_data%rch_dox(:)
    !!     dissolved oxygen concentration in reach (units: mg O2/L)
    !! @param[in] hydrology_data%rnum1
    !!     fraction of overland flow
    !! @param[in] weather_data%tmpav(:)
    !!     average air temperature on current day (units: deg C)
    !! @par Local definitions
    !! - algcon: initial algal biomass concentration in reach (units: mg alg/L)
    !! - algin: algal biomass concentration in inflow (units: mg alg/L)
    !! - ammoin: ammonium N concentration in inflow (units: mg N/L)
    !! - cbodcon: initial carbonaceous biological oxygen demand concentration in reach (units: mg/L)
    !! - cbodin: carbonaceous biological oxygen demand concentration in inflow (units: mg/L)
    !! - chlin: chlorophyll-a concentration in inflow (units: mg chl-a/L)
    !! - disoxin: dissolved oxygen concentration in inflow (units: mg O2/L)
    !! - dispin: soluble P concentration in inflow (units: mg P/L)
    !! - jrch: reach number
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
    !! - weather_data%wtmp: temperature of water in reach (units: deg C)
    !! - wtrin: water flowing into reach on day (units: m^3 H2O)
    !! - wtrtot: inflow + storage water (units: m^3 H2O)
    !! @par Called routines
    !! - Intrinsic: Log, Exp, Min
    !! - SWAT: Theta
    !!


    ! Local variables
    integer(int64) :: jrch, ii
    real(real64) :: wtrin, chlin, algin, orgnin, ammoin, nitratin, nitritin
    real(real64) :: orgpin, dispin, cbodin, disoxin
    real(real64) :: orgpcon, solpcon, cbodcon, o2con, wtrtot
    real(real64) :: algcon, orgncon, nh3con, no2con, no3con

    jrch = topology_data%inum1

    ! Hourly loop
    do ii = 1, control_data%nstep
      ! Initialize water flowing into reach
      wtrin = 0.
      wtrin = hydrology_data%hhvaroute(2, topology_data%inum2, ii) * (1. - hydrology_data%rnum1)

      if (hydrology_data%hrtwtr(ii) / (control_data%idt * 60.) > 0.01 .and. wtrin > 0.01) then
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
        if (wtrin > 0.001) then
          chlin = 1000. * hydrology_data%hhvaroute(13, topology_data%inum2, ii) * (1. - hydrology_data%rnum1) / wtrin
          algin = 1000. * chlin / water_quality_data%ai0  ! QUAL2E equation III-1
          orgnin = 1000. * hydrology_data%hhvaroute(4, topology_data%inum2, ii) * (1. - hydrology_data%rnum1) / wtrin
          ammoin = 1000. * hydrology_data%hhvaroute(14, topology_data%inum2, ii) * (1. - hydrology_data%rnum1) / wtrin
          nitritin = 1000. * hydrology_data%hhvaroute(15, topology_data%inum2, ii) * (1. - hydrology_data%rnum1) / &
            wtrin
          nitratin = 1000. * hydrology_data%hhvaroute(6, topology_data%inum2, ii) * (1. - hydrology_data%rnum1) / wtrin
          orgpin = 1000. * hydrology_data%hhvaroute(5, topology_data%inum2, ii) * (1. - hydrology_data%rnum1) / wtrin
          dispin = 1000. * hydrology_data%hhvaroute(7, topology_data%inum2, ii) * (1. - hydrology_data%rnum1) / wtrin
          cbodin = 1000. * hydrology_data%hhvaroute(16, topology_data%inum2, ii) * (1. - hydrology_data%rnum1) / wtrin
          disoxin= 1000. * hydrology_data%hhvaroute(17, topology_data%inum2, ii) * (1. - hydrology_data%rnum1) / wtrin
        end if

        if (chlin < 1.e-6) chlin = 0.0
        if (algin < 1.e-6) algin = 0.0
        if (orgnin < 1.e-6) orgnin = 0.0
        if (ammoin < 1.e-6) ammoin = 0.0
        if (nitritin < 1.e-6) nitritin = 0.0
        if (nitratin < 1.e-6) nitratin = 0.0
        if (orgpin < 1.e-6) orgpin = 0.0
        if (dispin < 1.e-6) dispin = 0.0
        if (cbodin < 1.e-6) cbodin = 0.0
        if (disoxin < 1.e-6) disoxin = 0.0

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
        wtrtot = wtrin + hydrology_data%hrchwtr(ii)
        if (wtrtot > 0.01) then
          if (ii == 1) then
            algcon = (algin * wtrin + water_quality_data%algae(jrch) * hydrology_data%hrchwtr(ii)) / wtrtot
            orgncon = (orgnin * wtrin + nitrogen_data%organicn(jrch) * hydrology_data%hrchwtr(ii)) &
              / wtrtot
            nh3con = (ammoin * wtrin + nitrogen_data%ammonian(jrch) * hydrology_data%hrchwtr(ii)) &
              / wtrtot
            no2con = (nitritin * wtrin + nitrogen_data%nitriten(jrch) * hydrology_data%hrchwtr(ii)) &
              / wtrtot
            no3con = (nitratin * wtrin + nitrogen_data%nitraten(jrch) * hydrology_data%hrchwtr(ii)) &
              / wtrtot
            orgpcon = (orgpin * wtrin + phosphorus_data%organicp(jrch) * hydrology_data%hrchwtr(ii)) &
              / wtrtot
            solpcon = (dispin * wtrin + phosphorus_data%disolvp(jrch) * hydrology_data%hrchwtr(ii)) &
              / wtrtot
            cbodcon = (cbodin * wtrin + water_quality_data%rch_cbod(jrch) * hydrology_data%hrchwtr(ii)) &
              / wtrtot
            o2con = (disoxin * wtrin + water_quality_data%rch_dox(jrch) * hydrology_data%hrchwtr(ii)) &
              / wtrtot
          else
            algcon = (algin * wtrin + water_quality_data%halgae(ii-1) * hydrology_data%hrchwtr(ii)) / wtrtot
            orgncon = (orgnin * wtrin + nitrogen_data%horgn(ii-1) * hydrology_data%hrchwtr(ii)) / wtrtot
            nh3con = (ammoin * wtrin + nitrogen_data%hnh4(ii-1) * hydrology_data%hrchwtr(ii)) / wtrtot
            no2con = (nitritin * wtrin + nitrogen_data%hno2(ii-1) * hydrology_data%hrchwtr(ii)) / wtrtot
            no3con = (nitratin * wtrin + nitrogen_data%hno3(ii-1) * hydrology_data%hrchwtr(ii)) / wtrtot
            orgpcon = (orgpin * wtrin + phosphorus_data%horgp(ii-1) * hydrology_data%hrchwtr(ii)) / wtrtot
            solpcon = (dispin * wtrin + phosphorus_data%hsolp(ii-1) * hydrology_data%hrchwtr(ii)) / wtrtot
            cbodcon = (cbodin * wtrin + water_quality_data%hbod(ii-1) * hydrology_data%hrchwtr(ii)) / wtrtot
            o2con = (disoxin * wtrin + water_quality_data%hdisox(ii-1) * hydrology_data%hrchwtr(ii)) / wtrtot
          end if
        end if

        if (algcon < 1.e-6) algcon = 0.0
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

        ! End initialize concentrations

        ! Calculate algal biomass concentration at end of hour
        ! (phytoplanktonic algae)
        water_quality_data%halgae(ii) = 0.
        water_quality_data%halgae(ii) = algcon
        if (water_quality_data%halgae(ii) < 0.) water_quality_data%halgae(ii) = 0.

        ! Calculate chlorophyll-a concentration at end of hour
        water_quality_data%hchla(ii) = 0.
        water_quality_data%hchla(ii) = water_quality_data%halgae(ii) * water_quality_data%ai0 / 1000.

        ! Oxygen calculations
        ! Calculate carbonaceous biological oxygen demand at end of hour
        water_quality_data%hbod(ii) = 0.
        water_quality_data%hbod(ii) = cbodcon
        if (water_quality_data%hbod(ii) < 0.) water_quality_data%hbod(ii) = 0.

        ! Calculate dissolved oxygen concentration if reach at
        ! End of hour
        water_quality_data%hdisox(ii) = 0.
        water_quality_data%hdisox(ii) = o2con
        if (water_quality_data%hdisox(ii) < 0.) water_quality_data%hdisox(ii) = 0.
        ! End oxygen calculations

        ! Nitrogen calculations
        ! Calculate organic N concentration at end of hour
        nitrogen_data%horgn(ii) = 0.
        nitrogen_data%horgn(ii) = orgncon
        if (nitrogen_data%horgn(ii) < 0.) nitrogen_data%horgn(ii) = 0.

        ! Calculate ammonia nitrogen concentration at end of hour
        nitrogen_data%hnh4(ii) = 0.
        nitrogen_data%hnh4(ii) = nh3con
        if (nitrogen_data%hnh4(ii) < 0.) nitrogen_data%hnh4(ii) = 0.

        ! Calculate concentration of nitrite at end of hour
        nitrogen_data%hno2(ii) = 0.
        nitrogen_data%hno2(ii) = no2con
        if (nitrogen_data%hno2(ii) < 0.) nitrogen_data%hno2(ii) = 0.

        ! Calculate nitrate concentration at end of hour
        nitrogen_data%hno3(ii) = 0.
        nitrogen_data%hno3(ii) = no3con
        if (nitrogen_data%hno3(ii) < 0.) nitrogen_data%hno3(ii) = 0.
        ! End nitrogen calculations

        ! Phosphorus calculations
        ! Calculate organic phosphorus concentration at end of hour
        phosphorus_data%horgp(ii) = 0.
        phosphorus_data%horgp(ii) = orgpcon
        if (phosphorus_data%horgp(ii) < 0.) phosphorus_data%horgp(ii) = 0.

        ! Calculate dissolved phosphorus concentration at end of hour
        phosphorus_data%hsolp(ii) = 0.
        phosphorus_data%hsolp(ii) = solpcon
        if (phosphorus_data%hsolp(ii) < 0.) phosphorus_data%hsolp(ii) = 0.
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
        water_quality_data%halgae(ii) = 0.0
        water_quality_data%hchla(ii) = 0.0
        nitrogen_data%horgn(ii) = 0.0
        nitrogen_data%hnh4(ii) = 0.0
        nitrogen_data%hno2(ii) = 0.0
        nitrogen_data%hno3(ii) = 0.0
        phosphorus_data%horgp(ii) = 0.0
        phosphorus_data%hsolp(ii) = 0.0
        water_quality_data%hbod(ii) = 0.0
        water_quality_data%hdisox(ii) = 0.0
      end if
      if (water_quality_data%halgae(ii) < 1.e-6) water_quality_data%halgae(ii) = 0.0
      if (water_quality_data%hchla(ii) < 1.e-6) water_quality_data%hchla(ii) = 0.0
      if (nitrogen_data%horgn(ii) < 1.e-6) nitrogen_data%horgn(ii) = 0.0
      if (nitrogen_data%hnh4(ii) < 1.e-6) nitrogen_data%hnh4(ii) = 0.0
      if (nitrogen_data%hno2(ii) < 1.e-6) nitrogen_data%hno2(ii) = 0.0
      if (nitrogen_data%hno3(ii) < 1.e-6) nitrogen_data%hno3(ii) = 0.0
      if (phosphorus_data%horgp(ii) < 1.e-6) phosphorus_data%horgp(ii) = 0.0
      if (phosphorus_data%hsolp(ii) < 1.e-6) phosphorus_data%hsolp(ii) = 0.0
      if (water_quality_data%hbod(ii) < 1.e-6) water_quality_data%hbod(ii) = 0.0
      if (water_quality_data%hdisox(ii) < 1.e-6) water_quality_data%hdisox(ii) = 0.0
    end do
    ! End hourly loop

    ! Set end of day concentrations
    water_quality_data%algae(jrch) = water_quality_data%halgae(control_data%nstep)
    water_quality_data%chlora(jrch) = water_quality_data%hchla(control_data%nstep)
    nitrogen_data%organicn(jrch) = nitrogen_data%horgn(control_data%nstep)
    nitrogen_data%ammonian(jrch) = nitrogen_data%hnh4(control_data%nstep)
    nitrogen_data%nitriten(jrch) = nitrogen_data%hno2(control_data%nstep)
    nitrogen_data%nitraten(jrch) = nitrogen_data%hno3(control_data%nstep)
    phosphorus_data%organicp(jrch) = phosphorus_data%horgp(control_data%nstep)
    phosphorus_data%disolvp(jrch) = phosphorus_data%hsolp(control_data%nstep)
    water_quality_data%rch_cbod(jrch) = water_quality_data%hbod(control_data%nstep)
    water_quality_data%rch_dox(jrch) = water_quality_data%hdisox(control_data%nstep)

    if (water_quality_data%algae(jrch) < 1.e-6) water_quality_data%algae(jrch) = 0.0
    if (water_quality_data%chlora(jrch) < 1.e-6) water_quality_data%chlora(jrch) = 0.0
    if (nitrogen_data%organicn(jrch) < 1.e-6) nitrogen_data%organicn(jrch) = 0.0
    if (nitrogen_data%ammonian(jrch) < 1.e-6) nitrogen_data%ammonian(jrch) = 0.0
    if (nitrogen_data%nitriten(jrch) < 1.e-6) nitrogen_data%nitriten(jrch) = 0.0
    if (nitrogen_data%nitraten(jrch) < 1.e-6) nitrogen_data%nitraten(jrch) = 0.0
    if (phosphorus_data%organicp(jrch) < 1.e-6) phosphorus_data%organicp(jrch) = 0.0
    if (phosphorus_data%disolvp(jrch) < 1.e-6) phosphorus_data%disolvp(jrch) = 0.0
    if (water_quality_data%rch_cbod(jrch) < 1.e-6) water_quality_data%rch_cbod(jrch) = 0.0
    if (water_quality_data%rch_dox(jrch) < 1.e-6) water_quality_data%rch_dox(jrch) = 0.0

    return
  end subroutine hhnoqual
end module swat_hhnoqual_kernel
