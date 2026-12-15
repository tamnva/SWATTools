module swat_grow_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_anfert_kernel, only: anfert
  use swat_npup_kernel, only: npup
  use swat_nup_kernel, only: nup
  use swat_tstr_kernel, only: tstr
  use parm, only: carbon_data, control_data, indices_data, management_data, plant_data, &
    & topology_data, water_flux_data, weather_data
  implicit none
  private
  public :: grow
contains

  subroutine grow

    !> @brief This subroutine adjusts plant biomass, leaf area index, and canopy height
    !!
    !! @details
    !! Taking into account the effect of water, temperature and nutrient stresses
    !! On the plant
    !! @param[in] plant_data%blai(:)
    !!     maximum (potential) leaf area index
    !! @param[in] management_data%auto_nstrs(:)
    !!     nitrogen stress factor which triggers auto fertilization
    !! @param[in] plant_data%bio_e(:)
    !!     biomass-energy ratio The potential (unstressed) growth rate per unit of intercepted
    !!     photosynthetically active radiation. (units: (kg/ha)/(MJ/m**2))
    !! @param[in,out] plant_data%bio_ms(:)
    !!     land cover/crop biomass (dry weight) (units: kg/ha)
    !! @param[in] plant_data%bio_targ(:,:,:)
    !!     biomass target (units: kg/ha)
    !! @param[in] plant_data%chtmx(:)
    !!     maximum canopy height (units: m)
    !! @param[in] carbon_data%co2(:)
    !!     CO2 concentration (units: ppmv)
    !! @param[in] indices_data%curyr
    !!     current year of simulation
    !! @param[in] plant_data%dlai(:)
    !!     fraction of growing season when leaf area declines
    !! @param[in] water_flux_data%ep_day
    !!     actual amount of transpiration that occurs on day in HRU (units: mm H2O)
    !! @param[in] water_flux_data%es_day
    !!     actual amount of evaporation (soil et) that occurs on day in HRU (units: mm H2O)
    !! @param[in] topology_data%hru_dafr(:)
    !!     fraction of watershed area in HRU (units: km**2/km**2)
    !! @param[in] weather_data%hru_ra(:)
    !!     solar radiation for the day in HRU (units: MJ/m^2)
    !! @param[in] plant_data%hvsti(:)
    !!     harvest index: crop yield/aboveground biomass (units: (kg/ha)/(kg/ha))
    !! @param[in] management_data%icr(:)
    !!     sequence number of crop grown within the current year
    !! @param[in] plant_data%idc(:)
    !!     crop/landcover category: 1 warm season annual legume 2 cold season annual legume 3
    !!     perennial legume 4 warm season annual 5 cold season annual 6 perennial 7 trees
    !! @param[in] plant_data%idorm(:)
    !!     dormancy status code: 0 land cover growing (not dormant) 1 land cover dormant
    !! @param[in] plant_data%idplt(:)
    !!     land cover code from crop.dat
    !! @param[in] plant_data%igro(:)
    !!     land cover status code: 0 no land cover currently growing 1 land cover growing
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in,out] plant_data%lai_yrmx(:)
    !!     maximum leaf area index for the year in the HRU
    !! @param[in] plant_data%laiday(:)
    !!     leaf area index plant_data%laimxfr(:) | (units: m**2/m**2)
    !! @param[in] plant_data%leaf1(:)
    !!     1st shape parameter for leaf area development equation.
    !! @param[in] plant_data%leaf2(:)
    !!     2nd shape parameter for leaf area development equation.
    !! @param[in] management_data%nro(:)
    !!     sequence number of year in rotation
    !! @param[in] control_data%nyskip
    !!     number of years output summarization and printing is skipped plant_data%olai(:) |
    !! @param[in] water_flux_data%pet_day
    !!     potential evapotranspiration on current day in HRU (units: mm H2O)
    !! @param[in] plant_data%phu_plt(:)
    !!     total number of heat units to bring plant to maturity (units: heat units)
    !! @param[in,out] plant_data%phuacc(:)
    !!     fraction of plant heat units accumulated
    !! @param[in,out] plant_data%plt_et(:)
    !!     actual ET simulated during life of plant (units: mm H2O)
    !! @param[in,out] plant_data%plt_pet(:)
    !!     potential ET simulated during life of plant (units: mm H2O)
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
    !! @param[in] plant_data%t_base(:)
    !!     minimum temperature for plant growth (units: deg C)
    !! @param[in] weather_data%tmpav(:)
    !!     average air temperature on current day in HRU (units: deg C)
    !! @param[in] weather_data%vpd
    !!     vapor pressure deficit (units: kPa)
    !! @param[in] plant_data%wac21(:)
    !!     1st shape parameter for radiation use efficiency equation.
    !! @param[in] plant_data%wac22(:)
    !!     2nd shape parameter for radiation use efficiency equation.
    !! @param[in] plant_data%wavp(:)
    !!     Rate of decline in radiation use efficiency as a function of vapor pressure deficit
    !! @param[in,out] plant_data%wshd_nstrs
    !!     average annual number of nitrogen stress units in watershed (units: stress units)
    !! @param[in,out] plant_data%wshd_pstrs
    !!     average annual number of phosphorus stress units in watershed (units: stress units)
    !! @param[in,out] plant_data%wshd_tstrs
    !!     average annual number of temperature stress units in watershed (units: stress units)
    !! @param[in,out] plant_data%wshd_wstrs
    !!     average annual number of water stress units in watershed (units: stress units)
    !! @param[out] plant_data%bioday
    !!     biomass generated on current day in HRU (units: kg)
    !! @param[out] plant_data%cht(:)
    !!     canopy height (units: m)
    !! @param[out] plant_data%hvstiadj(:)
    !!     harvest index adjusted for water stress
    !! @param[out] rsr1c(:)
    !!     initial root to shoot ratio at beg of growing season
    !! @param[out] rsr2c(:)
    !!     root to shoot ratio at end of growing season
    !! @param[out] plant_data%rwt(:)
    !!     fraction of total plant biomass that is in roots
    !! @par Local definitions
    !! - beadj: radiation-use efficiency for a given CO2 concentration delg | deltalai | (units:
    !! - beadj: (kg/ha)/(MJ/m**2))
    !! - f: fraction of plant's maximum leaf area index corresponding to a given fraction of
    !! - f: potential heat units for plant ff |
    !! - j: HRU number
    !! - laimax: maximum leaf area index
    !! - par: photosynthetically active radiation (units: MJ/m^2)
    !! - reg: stress factor that most limits plant growth on current day
    !! - ruedecl: decline in radiation use efficiency for the plant
    !! @par Called routines
    !! - Intrinsic: Exp, Max, Min, Sqrt
    !! - SWAT: tstr, nup, npup, anfert
    !!

    ! Local variables
    integer(int64) :: idp
    real(real64) :: biomxyr

    integer(int64) :: j
    real(real64) :: delg, par, ruedecl, beadj, reg, f, ff, deltalai
    real(real64) :: laimax, rto

    j = indices_data%ihru
    rto = 1.

    ! Plant will not undergo stress if dormant
    if (plant_data%idorm(j) == 1) return
    idp = plant_data%idplt(j)

    ! Update accumulated heat units for the plant
    delg = 0.
    if (plant_data%phu_plt(j) > 0.1) then
      delg = (weather_data%tmpav(j) - plant_data%t_base(idp)) / plant_data%phu_plt(j)
    end if
    if (delg < 0.) delg = 0.
    plant_data%phuacc(j) = plant_data%phuacc(j) + delg

    ! If plant hasn't reached maturity
    if (plant_data%phuacc(j) <= 1.) then

      ! Compute temperature stress - strstmp(j)
      call tstr()

      ! Calculate optimal biomass

      ! Calculate photosynthetically active radiation
      par = 0.
      par = .5 * weather_data%hru_ra(j) * (1. - exp(-plant_data%ext_coef(idp) * &
        (plant_data%laiday(j) + .05)))

      ! Adjust radiation-use efficiency for CO2
      beadj = 0.
      if (carbon_data%co2(topology_data%hru_sub(j)) > 330.) then
        beadj = 100. * carbon_data%co2(topology_data%hru_sub(j)) / (carbon_data%co2(topology_data%hru_sub(j)) + &
          exp(plant_data%wac21(idp) - carbon_data%co2(topology_data%hru_sub(j)) * plant_data%wac22(idp)))
      else
        beadj = plant_data%bio_e(idp)
      end if

      ! Adjust radiation-use efficiency for vapor pressure deficit
      ! Assumes vapor pressure threshold of 1.0 kPa
      if (weather_data%vpd > 1.0) then
        ruedecl = weather_data%vpd - 1.0
        beadj = beadj - plant_data%wavp(idp) * ruedecl
        beadj = max(beadj, 0.27 * plant_data%bio_e(idp))
      end if

      plant_data%bioday = beadj * par
      if (plant_data%bioday < 0.) plant_data%bioday = 0.

      ! Calculate plant uptake of nitrogen and phosphorus changed by cibin 02/15/12
      ! To make sure no plant N and P uptake under, temperature, water and aeration stress.
      reg = 0.
      reg = min(plant_data%strsw(j), plant_data%strstmp(j), plant_data%strsa(j))
      if (reg < 0.) reg = 0.

      if (control_data%inutr == 0) then
        ! With nutrient simulation disabled, nutrients are assumed optimal and
        ! plant nutrient stress and plant nutrient pools remain zero.
        plant_data%strsn(j) = 1.
        plant_data%strsp(j) = 1.
        plant_data%plantn(j) = 0.
        plant_data%plantp(j) = 0.
      else if (reg > 0.) then
        call nup()
        call npup()
      else
        plant_data%strsn(j) = 1.
        plant_data%strsp(j) = 1.
      end if

      ! Auto fertilization-nitrogen demand (non-legumes only)
      select case (plant_data%idc(idp))
      case (4, 5, 6, 7)
        if (control_data%inutr /= 0 .and. management_data%auto_nstrs(j) > 0.) call anfert()
      end select

      ! Reduce predicted biomass due to stress on plant
      reg = 0.
      reg = min(plant_data%strsw(j), plant_data%strstmp(j), plant_data%strsn(j), plant_data%strsp(j), plant_data%strsa(j))
      if (reg < 0.) reg = 0.
      if (reg > 1.) reg = 1.

      if (plant_data%bio_targ(j) > 1.e-2) then
        plant_data%bioday = plant_data%bioday * (plant_data%bio_targ(j) - plant_data%bio_ms(j)) / &
          plant_data%bio_targ(j)
        reg = 1.
      end if

      plant_data%bio_ms(j) = plant_data%bio_ms(j) + plant_data%bioday * reg
      if (plant_data%idc(idp) == 7 .and. plant_data%igrotree(j) == 0) then
        if (plant_data%mat_yrs(idp) > 0) then
          rto = float(management_data%curyr_mat(j)) / float(plant_data%mat_yrs(idp))
          biomxyr = rto * plant_data%bmx_trees(idp)
          plant_data%bio_ms(j) = min (plant_data%bio_ms(j), biomxyr)
        else
          rto = 1.
        end if
      end if

      plant_data%bio_ms(j) = max(plant_data%bio_ms(j), 0.)

      ! Add by zhang
      ! ============
      if (carbon_data%cswat == 2) then
        carbon_data%nppc_d(j) = carbon_data%nppc_d(j) + plant_data%bioday * reg* 0.42
      end if
      ! Add by zhang
      ! ============

      ! Calculate fraction of total biomass that is in the roots
      plant_data%rwt(j) = plant_data%rsr1(idp) -(plant_data%rsr1(idp) - plant_data%rsr2(idp)) * plant_data%phuacc(j)

      f = 0.
      ff = 0.
      f = plant_data%phuacc(j) / (plant_data%phuacc(j) + exp(plant_data%leaf1(idp) &
        - plant_data%leaf2(idp) * plant_data%phuacc(j)))
      ff = f - plant_data%laimxfr(j)
      plant_data%laimxfr(j) = f

      ! Calculate new canopy height
      if (plant_data%idc(idp) == 7) then
        plant_data%cht(j) = rto * plant_data%chtmx(idp)
      else
        plant_data%cht(j) = plant_data%chtmx(idp) * sqrt(f)
      end if

      ! Calculate new leaf area index
      if (plant_data%phuacc(j) <= plant_data%dlai(idp)) then
        laimax = 0.
        deltalai = 0.
        if (plant_data%idc(idp) == 7) then
          laimax = rto * plant_data%blai(idp)
        else
          laimax = plant_data%blai(idp)
        end if

        if (plant_data%laiday(j) > laimax) plant_data%laiday(j) = laimax
        deltalai = ff * laimax * (1.0 - exp(5.0 * (plant_data%laiday(j) - &
          laimax))) * sqrt(reg)
        plant_data%laiday(j) = plant_data%laiday(j) + deltalai
        if (plant_data%laiday(j) > laimax) plant_data%laiday(j) = laimax
        plant_data%olai(j) = plant_data%laiday(j)
        if (plant_data%laiday(j) > plant_data%lai_yrmx(j)) plant_data%lai_yrmx(j) = plant_data%laiday(j)
      else
        plant_data%laiday(j) = plant_data%olai(j) * (1. - plant_data%phuacc(j)) / &
          (1. - plant_data%dlai(idp))
      end if
      if (plant_data%laiday(j) < plant_data%alai_min(plant_data%idplt(j))) then  ! Sue White dormancy
        plant_data%laiday(j) = plant_data%alai_min(plant_data%idplt(j))
      end if

      ! Calculate plant ET values
      if (plant_data%phuacc(j) > 0.5 .and. plant_data%phuacc(j) < plant_data%dlai(idp)) then
        plant_data%plt_et(j) = plant_data%plt_et(j) + water_flux_data%ep_day + water_flux_data%es_day
        plant_data%plt_pet(j) = plant_data%plt_pet(j) + water_flux_data%pet_day
      end if

      plant_data%hvstiadj(j) = plant_data%hvsti(idp) * 100. * plant_data%phuacc(j) &
        / (100. * plant_data%phuacc(j) + exp(11.1 - 10. * plant_data%phuacc(j)))

      ! Added per JGA for Srini by gsm 9/8/2011
      plant_data%strsw_sum(j) = plant_data%strsw_sum(j) + (1. - plant_data%strsw(j))
      plant_data%strstmp_sum(j) = plant_data%strstmp_sum(j) + (1. - plant_data%strstmp(j))
      plant_data%strsn_sum(j) = plant_data%strsn_sum(j) + (1. - plant_data%strsn(j))
      plant_data%strsp_sum(j) = plant_data%strsp_sum(j) + (1. - plant_data%strsp(j))
      plant_data%strsa_sum(j) = plant_data%strsa_sum(j) + (1. - plant_data%strsa(j))

      ! Summary calculations
      if (indices_data%curyr > control_data%nyskip) then
        plant_data%wshd_wstrs = plant_data%wshd_wstrs + (1.-plant_data%strsw(j)) * topology_data%hru_dafr(j)
        plant_data%wshd_tstrs = plant_data%wshd_tstrs + (1.-plant_data%strstmp(j)) * topology_data%hru_dafr(j)
        plant_data%wshd_nstrs = plant_data%wshd_nstrs + (1.-plant_data%strsn(j)) * topology_data%hru_dafr(j)
        plant_data%wshd_pstrs = plant_data%wshd_pstrs + (1.-plant_data%strsp(j)) * topology_data%hru_dafr(j)
        plant_data%wshd_astrs = plant_data%wshd_astrs + (1.-plant_data%strsa(j)) * topology_data%hru_dafr(j)
      end if
    else  ! Modified by Cibin to include DLAI>1
      if (plant_data%dlai(idp) > 1.) then
        if (plant_data%phuacc(j) > plant_data%dlai(idp)) then
          plant_data%laiday(j) = plant_data%olai(j) * (1. - (plant_data%phuacc(j) - plant_data%dlai(idp)) / &  ! Modified by Cibin to include DLAI>1
            (1.2 - plant_data%dlai(idp)))  ! Modified by Cibin to include DLAI>1
        end if
      end if
      if (plant_data%laiday(j) < 0.) plant_data%laiday(j) = 0.  ! Modified by Cibin to include DLAI>1
    end if

    return
  end subroutine grow
end module swat_grow_kernel
