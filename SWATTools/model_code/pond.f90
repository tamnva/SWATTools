module swat_pond_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: bacteria_data, hydrology_data, indices_data, management_data, nitrogen_data, &
    & phosphorus_data, sediment_data, soil_data, topology_data, water_flux_data, water_quality_data, &
    & water_state_data
  implicit none
  private
  public :: pond
contains

  subroutine pond(k)

    !> @brief This subroutine routes water and sediment through ponds
    !!
    !! @details
    !! And computes evaporation and seepage from the ponds
    !! @param[in] bacteria_data%bp1(:)
    !!     1st shape parameter for pond surface area equation
    !! @param[in] bacteria_data%bp2(:)
    !!     2nd shape parameter for the pond surface area equation
    !! @param[in] water_quality_data%chlap(:)
    !!     chlorophyll-a production coefficient for pond
    !! @param[in] topology_data%hru_sub(:)
    !!     subbasin in which HRU/reach is located
    !! @param[in] management_data%iflod1(:)
    !!     beginning month of non-flood season
    !! @param[in] management_data%iflod2(:)
    !!     ending month of non-flood season
    !! @param[in] topology_data%ipnd1(:)
    !!     beginning month of 2nd "season" of nutrient settling
    !! @param[in] topology_data%ipnd2(:)
    !!     ending month of 2nd "season" of nutrient settling
    !! @param[in] indices_data%i_mo
    !!     current month of simulation
    !! @param[in] management_data%ndtarg(:)
    !!     number of days required to reach target storage from current pond storage
    !! @param[in] nitrogen_data%nsetlp(1,:)
    !!     nitrogen settling rate for 1st season (units: m/day)
    !! @param[in] nitrogen_data%nsetlp(2,:)
    !!     nitrogen settling rate for 2nd season (units: m/day)
    !! @param[in] water_flux_data%pet_day
    !!     potential evapotranspiration on day (units: mm H2O)
    !! @param[in] water_state_data%pnd_evol(:)
    !!     volume of water required to fill pond to the emergency spillway (units: m^3 H2O)
    !! @param[in] hydrology_data%pnd_fr(:)
    !!     fraction of HRU/subbasin area that drains into ponds
    !! @param[in] hydrology_data%pnd_k(:)
    !!     hydraulic conductivity through bottom of ponds (units: mm/hr)
    !! @param[in,out] nitrogen_data%pnd_no3(:)
    !!     amount of nitrate originating from surface runoff in pond at beginning of day (units: kg
    !!     N)
    !! @param[in,out] nitrogen_data%pnd_no3g(:)
    !!     amount of nitrate originating from groundwater in pond at beginning of day (units: kg N)
    !! @param[in,out] nitrogen_data%pnd_no3s(:)
    !!     amount of nitrate originating from lateral flow in pond at beginning of day (units: kg N)
    !! @param[in] sediment_data%pnd_nsed(:)
    !!     normal ratio of sediment to water in pond (units: kg/L)
    !! @param[in,out] nitrogen_data%pnd_orgn(:)
    !!     amount of organic N originating from surface runoff in pond at beginning of day (units:
    !!     kg N)
    !! @param[in,out] phosphorus_data%pnd_orgp(:)
    !!     amount of organic P originating from surface runoff in pond at beginning of day (units:
    !!     kg P)
    !! @param[in,out] sediment_data%pnd_psed(:)
    !!     amount of mineral P attached to sediment originating from surface runoff in pond at
    !!     beginning of day (units: kg P)
    !! @param[in] water_state_data%pnd_pvol(:)
    !!     volume of water required to fill pond to the principal spillway (units: m^3 H2O)
    !! @param[in,out] sediment_data%pnd_sed(:)
    !!     ratio of sediment to water in pond (units: kg/L)
    !! @param[in,out] phosphorus_data%pnd_solp(:)
    !!     amount of soluble P originating from surface runoff in pond at beginning of day (units:
    !!     kg P)
    !! @param[in,out] phosphorus_data%pnd_solpg(:)
    !!     amount of soluble P originating from groundwater in pond at beginning of day (units: kg
    !!     P)
    !! @param[in,out] water_state_data%pnd_vol(:)
    !!     volume of water in pond (units: m^3 H2O)
    !! @param[in] water_flux_data%pndflwi
    !!     volume of water flowing into pond on day (units: m^3 H2O)
    !! @param[in] sediment_data%pndsedin
    !!     sediment entering pond during day (units: metric tons)
    !! @param[in] phosphorus_data%psetlp(1,:)
    !!     phosphorus settling rate for 1st season (units: m/day)
    !! @param[in] phosphorus_data%psetlp(2,:)
    !!     phosphorus settling rate for 2nd season (units: m/day)
    !! @param[in] water_quality_data%seccip(:)
    !!     water clarity coefficient for pond
    !! @param[in] sediment_data%sed_stl(:)
    !!     fraction of sediment remaining suspended in impoundment after settling for one day
    !!     (units: kg/kg)
    !! @param[in] soil_data%sol_sumfc(:)
    !!     amount of water held in the soil profile at field capacity (units: mm H2O)
    !! @param[in] water_state_data%sol_sw(:)
    !!     amount of water stored in the soil profile on any given day (units: mm H2O)
    !! @param[in] water_flux_data%subp(:)
    !!     precipitation for the day in HRU (units: mm H2O)
    !! @param[out] water_quality_data%pnd_chla(:)
    !!     amount of chlorophyll-a in pond at end of day (units: kg chl_a)
    !! @param[out] water_quality_data%pnd_seci(:)
    !!     secchi-disk depth of pond (units: m)
    !! @param[out] water_flux_data%pndev
    !!     evaporation from pond on day (units: m^3 H2O)
    !! @param[out] water_flux_data%pndflwo
    !!     volume of water flowing out of pond on day (units: m^3 H2O)
    !! @param[out] water_flux_data%pndpcp
    !!     precipitation on pond during day (units: m^3 H2O)
    !! @param[out] sediment_data%pndsedc
    !!     net change in sediment in pond during day (units: metric tons)
    !! @param[out] sediment_data%pndsedo
    !!     sediment leaving pond during day (units: metric tons)
    !! @param[out] water_flux_data%pndsep
    !!     seepage from pond on day (units: m^3 H2O)
    !! @par Local definitions
    !! - chlaco: concentration of chlorophyll-a in pond (units: ppb (ug/L))
    !! - iseas: nutrient settling rate season
    !! - k: HRU or reach number
    !! - nitrok: fraction of nitrogen in pond removed by settling
    !! - phosk: fraction of phosphorus in pond removed by settling
    !! - pndsa: surface area of pond on current day (units: ha)
    !! - sed: sediment concentration in pond at beginning of day (units: kg/L)
    !! - targ: target storage level in pond (units: m^3 H2O)
    !! - tpco: concentration of phosphorus in pond water on day (units: ppb (ug/L))
    !! - vol: volume of water in pond at beginning of day (units: m^3 H2O)
    !! - xx: variable to hold intermediate calc result
    !! @par Called routines
    !! - Intrinsic: Min
    !!

    ! Input variables
    integer(int64), intent (in) :: k

    ! Local variables
    real(real64) :: susp, trappnd, velofl

    real(real64) :: vol, sed, pndsa, xx, targ, tpco, phosk, nitrok, chlaco
    integer(int64) :: iseas
    real(real64) :: san, sil, cla, sag, lag, inised, finsed, setsed, remsetsed

    ! Store initial values
    vol = 0.
    sed = 0.
    san = 0.
    sil = 0.
    cla = 0.
    sag = 0.
    lag = 0.
    inised = 0.
    finsed = 0.
    setsed = 0.
    remsetsed = 0.
    vol = water_state_data%pnd_vol(k)
    sed = sediment_data%pnd_sed(k)
    san = sediment_data%pnd_san(k)
    sil = sediment_data%pnd_sil(k)
    cla = sediment_data%pnd_cla(k)
    sag = sediment_data%pnd_sag(k)
    lag = sediment_data%pnd_lag(k)

    ! Calculate water balance for day
    pndsa = 0.
    pndsa = topology_data%hru_fr(k) * bacteria_data%bp1(k) * water_state_data%pnd_vol(k) ** bacteria_data%bp2(k)
    water_flux_data%pndev = 10. * water_flux_data%evpnd(k) * water_flux_data%pet_day * pndsa
    water_flux_data%pndsep = hydrology_data%pnd_k(k) * pndsa * 240.
    water_flux_data%pndpcp = water_flux_data%subp(k) * pndsa * 10.

    ! New water volume for day
    water_state_data%pnd_vol(k) = water_state_data%pnd_vol(k) - water_flux_data%pndsep - water_flux_data%pndev + water_flux_data%pndpcp + water_flux_data%pndflwi

    if (water_state_data%pnd_vol(k) < 0.001) then
      ! If volume deficit in pond reduce seepage
      ! So that the pond volume is zero
      water_flux_data%pndsep = water_flux_data%pndsep + water_state_data%pnd_vol(k)
      water_state_data%pnd_vol(k) = 0.
      ! If seepage is less than the volume deficit, take the remainder
      ! From evaporation
      if (water_flux_data%pndsep < 0.) then
        water_flux_data%pndev = water_flux_data%pndev + water_flux_data%pndsep
        water_flux_data%pndsep = 0.
      end if
      sediment_data%pnd_sed(k) = 0.
      sediment_data%pnd_san(k) = 0.
      sediment_data%pnd_sil(k) = 0.
      sediment_data%pnd_cla(k) = 0.
      sediment_data%pnd_sag(k) = 0.
      sediment_data%pnd_lag(k) = 0.
      phosphorus_data%pnd_solp(k) = 0.
      sediment_data%pnd_psed(k) = 0.
      phosphorus_data%pnd_orgp(k) = 0.
      phosphorus_data%pnd_solpg(k) = 0.
      nitrogen_data%pnd_orgn(k) = 0.
      nitrogen_data%pnd_no3(k) = 0.
      nitrogen_data%pnd_no3s(k) = 0.
      nitrogen_data%pnd_no3g(k) = 0.
      water_quality_data%pnd_chla(k) = 0.
      water_quality_data%pnd_seci(k) = 0.

    else

      ! Compute outflow
      if (water_state_data%pnd_evol(k) <= 0.) then
        ! All storage over principle is outflow
        if (water_state_data%pnd_vol(k) <= water_state_data%pnd_pvol(k)) then
          water_flux_data%pndflwo = 0.
        else
          water_flux_data%pndflwo = water_state_data%pnd_vol(k) - water_state_data%pnd_pvol(k)
        end if
      else if (water_state_data%pnd_vol(k) > water_state_data%pnd_evol(k)) then
        ! If emergency level is defined, anytime pond volume
        ! Exceeds this level, all excess is released
        water_flux_data%pndflwo = water_state_data%pnd_vol(k) - water_state_data%pnd_evol(k)
      else
        ! Target storage based on flood season and soil water
        xx = 0.
        targ = 0.
        if (management_data%iflod2(k) > management_data%iflod1(k)) then
          if (indices_data%i_mo > management_data%iflod1(k) .and. indices_data%i_mo < management_data%iflod2(k)) then
            targ = water_state_data%pnd_evol(k)
          else
            xx = min(water_state_data%sol_sw(k) / soil_data%sol_sumfc(k), 1.)
            targ = water_state_data%pnd_pvol(k) + .5 * (1. - xx) * (water_state_data%pnd_evol(k) - &
              water_state_data%pnd_pvol(k))
          end if
        else
          if (indices_data%i_mo > management_data%iflod1(k) .or. indices_data%i_mo < management_data%iflod2(k)) then
            targ = water_state_data%pnd_evol(k)
          else
            xx = min(water_state_data%sol_sw(k) / soil_data%sol_sumfc(k), 1.)
            targ = water_state_data%pnd_pvol(k) + .5 * (1. - xx) * (water_state_data%pnd_evol(k) - &
              water_state_data%pnd_pvol(k))
          end if
        end if
        if (water_state_data%pnd_vol(k) > targ) then
          water_flux_data%pndflwo = (water_state_data%pnd_vol(k) - targ) / management_data%ndtarg(k)
        else
          water_flux_data%pndflwo = 0.
        end if
      end if

      ! Compute new sediment concentration
      if (sediment_data%pndsedin < 1.e-6) sediment_data%pndsedin = 0.
      if (pndsa == 0.) pndsa = 0.001  ! MJW added line of code 040811
      velofl = (water_flux_data%pndflwo / pndsa) / 10000.
      if (velofl > 1.e-6) then
        trappnd = sediment_data%velsetlp(k) / velofl
        if (trappnd > 1.) trappnd = 1.
        susp = 1. - trappnd
      else
        susp = 1.
      end if

      if (water_state_data%pnd_vol(k) > 0.1) then
        sediment_data%pnd_sed(k) = (sed * vol + susp * sediment_data%pndsedin) / water_state_data%pnd_vol(k)
        sediment_data%pnd_san(k) = (san * vol + sediment_data%pndsanin) / water_state_data%pnd_vol(k)
        sediment_data%pnd_sil(k) = (sil * vol + sediment_data%pndsilin) / water_state_data%pnd_vol(k)
        sediment_data%pnd_cla(k) = (cla * vol + sediment_data%pndclain) / water_state_data%pnd_vol(k)
        sediment_data%pnd_sag(k) = (sag * vol + sediment_data%pndsagin) / water_state_data%pnd_vol(k)
        sediment_data%pnd_lag(k) = (lag * vol + sediment_data%pndlagin) / water_state_data%pnd_vol(k)
      end if

      ! Compute final pond volume
      water_state_data%pnd_vol(k) = water_state_data%pnd_vol(k) - water_flux_data%pndflwo
      if (water_state_data%pnd_vol(k) < 0.) then
        water_flux_data%pndflwo = water_flux_data%pndflwo + water_state_data%pnd_vol(k)
        water_state_data%pnd_vol(k) = 0.
      end if

      ! Compute change in sediment concentration due to settling
      if (sediment_data%sed_stl(k) < 1.e-6) sediment_data%sed_stl(k) = 0.0
      if (sediment_data%pnd_sed(k) > sediment_data%pnd_nsed(k)) then
        inised = sediment_data%pnd_sed(k)
        sediment_data%pnd_sed(k) = (sediment_data%pnd_sed(k) - sediment_data%pnd_nsed(k)) * sediment_data%sed_stl(k) + &
          sediment_data%pnd_nsed(k)
        finsed = sediment_data%pnd_sed(k)
        setsed = inised - finsed

        if (sediment_data%pnd_lag(k) >= setsed) then
          sediment_data%pnd_lag(k) = sediment_data%pnd_lag(k) - setsed
          remsetsed = 0.
        else
          remsetsed = setsed - sediment_data%pnd_lag(k)
          sediment_data%pnd_lag(k) = 0.
          if (sediment_data%pnd_san(k) >= remsetsed) then
            sediment_data%pnd_san(k) = sediment_data%pnd_san(k) - remsetsed
            remsetsed = 0.
          else
            remsetsed = remsetsed - sediment_data%pnd_san(k)
            sediment_data%pnd_san(k) = 0.
            if (sediment_data%pnd_sag(k) >= remsetsed) then
              sediment_data%pnd_sag(k) = sediment_data%pnd_sag(k) - remsetsed
              remsetsed = 0.
            else
              remsetsed = remsetsed - sediment_data%pnd_sag(k)
              sediment_data%pnd_sag(k) = 0.
              if (sediment_data%pnd_sil(k) >= remsetsed) then
                sediment_data%pnd_sil(k) = sediment_data%pnd_sil(k) - remsetsed
                remsetsed = 0.
              else
                remsetsed = remsetsed - sediment_data%pnd_sil(k)
                sediment_data%pnd_sil(k) = 0.
                if (sediment_data%pnd_cla(k) >= remsetsed) then
                  sediment_data%pnd_cla(k) = sediment_data%pnd_cla(k) - remsetsed
                  remsetsed = 0.
                else
                  remsetsed = remsetsed - sediment_data%pnd_cla(k)
                  sediment_data%pnd_cla(k) = 0.
                end if
              end if
            end if
          end if
        end if

      end if
      ! Compute sediment leaving pond
      sediment_data%pndsedo = sediment_data%pnd_sed(k) * water_flux_data%pndflwo
      sediment_data%pndsano = sediment_data%pnd_san(k) * water_flux_data%pndflwo
      sediment_data%pndsilo = sediment_data%pnd_sil(k) * water_flux_data%pndflwo
      sediment_data%pndclao = sediment_data%pnd_cla(k) * water_flux_data%pndflwo
      sediment_data%pndsago = sediment_data%pnd_sag(k) * water_flux_data%pndflwo
      sediment_data%pndlago = sediment_data%pnd_lag(k) * water_flux_data%pndflwo

      ! Net change in amount of sediment in pond for day
      sediment_data%pndsedc = vol * sed + sediment_data%pndsedin - sediment_data%pndsedo - sediment_data%pnd_sed(k) * &
        water_state_data%pnd_vol(k)

      ! Determine settling rate
      ! Part of equation 29.1.3 in SWAT manual
      if (indices_data%i_mo >= topology_data%ipnd1(k) .and. indices_data%i_mo <= topology_data%ipnd2(k)) then
        iseas = 1
      else
        iseas = 2
      end if
      phosk = 0.
      nitrok = 0.
      if (water_state_data%pnd_vol(k) > 1.e-6) then
        phosk = phosphorus_data%psetlp(iseas, k) * pndsa * 10000. / water_state_data%pnd_vol(k)  ! Setl/mean depth
        phosk = min(phosk, 1.)
        nitrok = nitrogen_data%nsetlp(iseas, k) * pndsa * 10000. / water_state_data%pnd_vol(k)  ! Setl/mean depth
        nitrok = min(nitrok, 1.)
      end if

      ! Remove nutrients by settling
      ! Other part of equation 29.1.3 in SWAT manual
      phosphorus_data%pnd_solp(k) = phosphorus_data%pnd_solp(k) * (1. - phosk)
      sediment_data%pnd_psed(k) = sediment_data%pnd_psed(k) * (1. - phosk)
      phosphorus_data%pnd_orgp(k) = phosphorus_data%pnd_orgp(k) * (1. - phosk)
      phosphorus_data%pnd_solpg(k) = phosphorus_data%pnd_solpg(k) * (1. - phosk)
      nitrogen_data%pnd_orgn(k) = nitrogen_data%pnd_orgn(k) * (1. - nitrok)
      nitrogen_data%pnd_no3(k) = nitrogen_data%pnd_no3(k) * (1. - nitrok)
      nitrogen_data%pnd_no3s(k) = nitrogen_data%pnd_no3s(k) * (1. - nitrok)
      nitrogen_data%pnd_no3g(k) = nitrogen_data%pnd_no3g(k) * (1. - nitrok)

      tpco = 0.
      if (water_state_data%pnd_vol(k) + water_flux_data%pndflwo > 0.1) then
        tpco = 1.e+6 * (phosphorus_data%pnd_solp(k) + phosphorus_data%pnd_orgp(k) + sediment_data%pnd_psed(k) + &
          phosphorus_data%pnd_solpg(k)) / (water_state_data%pnd_vol(k) + water_flux_data%pndflwo)
      else
        tpco = 0.
      end if
      chlaco = 0.
      water_quality_data%pnd_chla(k) = 0.
      water_quality_data%pnd_seci(k) = 0.
      if (tpco > 1.e-4) then
        ! Equation 29.1.6 in SWAT manual
        chlaco = water_quality_data%chlap(k) * 0.551 * (tpco**0.76)
        water_quality_data%pnd_chla(k) = chlaco * (water_state_data%pnd_vol(k) + water_flux_data%pndflwo) * 1.e-6
      end if
      if (chlaco > 1.e-4) then
        ! Equation 29.1.8 in SWAT manual
        water_quality_data%pnd_seci(k) = water_quality_data%seccip(k) * 6.35 * (chlaco**(-0.473))
      end if
    end if

    return
  end subroutine pond
end module swat_pond_kernel
