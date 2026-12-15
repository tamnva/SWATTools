module swat_noqual_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: hydrology_data, nitrogen_data, phosphorus_data, topology_data, water_quality_data
  implicit none
  private
  public :: noqual
contains

  subroutine noqual

    !> @brief This subroutine performs in-stream nutrient calculations. No transformations
    !!
    !! @details
    !! Are calculated. New concentrations of the nutrients are calculated based
    !! On the loading to the reach from upstream.
    !! @param[in] water_quality_data%ai0
    !!     ratio of chlorophyll-a to algal biomass (units: ug chla/mg alg)
    !! @param[in,out] water_quality_data%algae(:)
    !!     algal biomass concentration in reach (units: mg alg/L)
    !! @param[in,out] nitrogen_data%ammonian(:)
    !!     ammonia concentration in reach (units: mg N/L)
    !! @param[in,out] phosphorus_data%disolvp(:)
    !!     dissolved phosphorus concentration in reach (units: mg P/L)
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
    !! @param[in] hydrology_data%rchwtr
    !!     water stored in reach at beginning of day (units: m^3 H2O)
    !! @param[in] hydrology_data%rnum1
    !!     fraction of overland flow
    !! @param[in] hydrology_data%rtwtr
    !!     flow out of reach (units: m^3 H2O)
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
    !! @param[out] water_quality_data%chlora(:)
    !!     chlorophyll-a concentration in reach (units: mg chl-a/L)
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
    !! - wtrin: water flowing into reach on day (units: m^3 H2O)
    !! - wtrtot: inflow + storage water (units: m^3 H2O)
    !!

    ! Local variables
    real(real64) :: cinn

    integer(int64) :: jrch
    real(real64) :: wtrin, chlin, algin, orgnin, ammoin, nitratin, nitritin
    real(real64) :: orgpin, dispin, cbodin, disoxin
    real(real64) :: algcon, orgncon, nh3con, no2con, no3con
    real(real64) :: orgpcon, solpcon, cbodcon, o2con, wtrtot

    jrch = topology_data%inum1

    ! Initialize water flowing into reach
    wtrin = 0.
    wtrin = hydrology_data%varoute(2, topology_data%inum2) * (1. - hydrology_data%rnum1)

    if (hydrology_data%rtwtr / 86400. > 0.01 .and. wtrin > 0.01) then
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
      if (hydrology_data%varoute(13, topology_data%inum2) < 1.e-6) hydrology_data%varoute(13, topology_data%inum2) = 0.0
      chlin = 1000. * hydrology_data%varoute(13, topology_data%inum2) * (1. - hydrology_data%rnum1) / wtrin
      algin = 1000. * chlin / water_quality_data%ai0  ! QUAL2E equation III-1
      orgnin = 1000. * hydrology_data%varoute(4, topology_data%inum2) * (1. - hydrology_data%rnum1) / wtrin
      ammoin = 1000. * hydrology_data%varoute(14, topology_data%inum2) * (1. - hydrology_data%rnum1) / wtrin
      nitritin = 1000. * hydrology_data%varoute(15, topology_data%inum2) * (1. - hydrology_data%rnum1) / wtrin
      nitratin = 1000. * hydrology_data%varoute(6, topology_data%inum2) * (1. - hydrology_data%rnum1) / wtrin
      orgpin = 1000. * hydrology_data%varoute(5, topology_data%inum2) * (1. - hydrology_data%rnum1) / wtrin
      dispin = 1000. * hydrology_data%varoute(7, topology_data%inum2) * (1. - hydrology_data%rnum1) / wtrin
      if (hydrology_data%varoute(16, topology_data%inum2) < 1.e-6) hydrology_data%varoute(16, topology_data%inum2) = 0.0
      cbodin = 1000. * hydrology_data%varoute(16, topology_data%inum2) * (1. - hydrology_data%rnum1) / wtrin
      if (hydrology_data%varoute(17, topology_data%inum2) < 1.e-6) hydrology_data%varoute(17, topology_data%inum2) = 0.0
      disoxin= 1000. * hydrology_data%varoute(17, topology_data%inum2) * (1. - hydrology_data%rnum1) / wtrin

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
      if (water_quality_data%algae(jrch) < 1.e-6) water_quality_data%algae(jrch) = 0.0
      if (nitrogen_data%organicn(jrch) < 1.e-6) nitrogen_data%organicn(jrch) = 0.0
      if (nitrogen_data%ammonian(jrch) < 1.e-6) nitrogen_data%ammonian(jrch) = 0.0
      if (nitrogen_data%nitriten(jrch) < 1.e-6) nitrogen_data%nitriten(jrch) = 0.0
      if (nitrogen_data%nitraten(jrch) < 1.e-6) nitrogen_data%nitraten(jrch) = 0.0
      if (phosphorus_data%organicp(jrch) < 1.e-6) phosphorus_data%organicp(jrch) = 0.0
      if (phosphorus_data%disolvp(jrch) < 1.e-6) phosphorus_data%disolvp(jrch) = 0.0
      if (water_quality_data%rch_cbod(jrch) < 1.e-6) water_quality_data%rch_cbod(jrch) = 0.0
      if (water_quality_data%rch_dox(jrch) < 1.e-6) water_quality_data%rch_dox(jrch) = 0.0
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

      ! Calculate algal biomass concentration at end of day
      water_quality_data%algae(jrch) = 0.
      water_quality_data%algae(jrch) = algcon
      if (water_quality_data%algae(jrch) < 1.e-6) water_quality_data%algae(jrch) = 0.

      ! Calculate chlorophyll-a concentration at end of day
      water_quality_data%chlora(jrch) = 0.
      water_quality_data%chlora(jrch) = water_quality_data%algae(jrch) * water_quality_data%ai0 / 1000.

      ! Oxygen calculations
      ! Calculate carbonaceous biological oxygen demand at end
      ! Of day
      water_quality_data%rch_cbod(jrch) = 0.
      water_quality_data%rch_cbod(jrch) = cbodcon
      if (water_quality_data%rch_cbod(jrch) < 1.e-6) water_quality_data%rch_cbod(jrch) = 0.

      ! Calculate dissolved oxygen concentration if reach at
      ! End of day
      water_quality_data%rch_dox(jrch) = 0.
      water_quality_data%rch_dox(jrch) = o2con
      if (water_quality_data%rch_dox(jrch) < 1.e-6) water_quality_data%rch_dox(jrch) = 0.
      ! End oxygen calculations

      ! Nitrogen calculations
      ! Calculate organic N concentration at end of day
      nitrogen_data%organicn(jrch) = 0.
      nitrogen_data%organicn(jrch) = orgncon
      if (nitrogen_data%organicn(jrch) < 1.e-6) nitrogen_data%organicn(jrch) = 0.

      ! Calculate ammonia nitrogen concentration at end of day
      nitrogen_data%ammonian(jrch) = 0.
      nitrogen_data%ammonian(jrch) = nh3con
      if (nitrogen_data%ammonian(jrch) < 1.e-6) nitrogen_data%ammonian(jrch) = 0.

      ! Calculate concentration of nitrite at end of day
      nitrogen_data%nitriten(jrch) = 0.
      nitrogen_data%nitriten(jrch) = no2con
      if (nitrogen_data%nitriten(jrch) < 1.e-6) nitrogen_data%nitriten(jrch) = 0.

      ! Calculate nitrate concentration at end of day
      nitrogen_data%nitraten(jrch) = 0.
      nitrogen_data%nitraten(jrch) = no3con
      if (nitrogen_data%nitraten(jrch) < 1.e-6) nitrogen_data%nitraten(jrch) = 0.
      ! End nitrogen calculations

      ! Phosphorus calculations
      ! Calculate organic phosphorus concentration at end of
      ! Day
      phosphorus_data%organicp(jrch) = 0.
      phosphorus_data%organicp(jrch) = orgpcon
      if (phosphorus_data%organicp(jrch) < 1.e-6) phosphorus_data%organicp(jrch) = 0.

      ! Calculate dissolved phosphorus concentration at end
      ! Of day (mineral P)
      phosphorus_data%disolvp(jrch) = 0.
      phosphorus_data%disolvp(jrch) = solpcon
      if (phosphorus_data%disolvp(jrch) < 1.e-6) phosphorus_data%disolvp(jrch) = 0.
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
    end if

    return
  end subroutine noqual
end module swat_noqual_kernel
