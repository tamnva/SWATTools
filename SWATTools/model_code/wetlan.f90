module swat_wetlan_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: bacteria_data, hydrology_data, indices_data, nitrogen_data, phosphorus_data, &
    & sediment_data, topology_data, water_flux_data, water_quality_data, water_state_data
  implicit none
  private
  public :: wetlan
contains

  subroutine wetlan

    !> @brief This subroutine simulates wetlands
    !!
    !! @param[in] bacteria_data%bw1(:)
    !!     1st shape parameter for wetland surface area equation
    !! @param[in] bacteria_data%bw2(:)
    !!     2nd shape parameter for the wetland surface area equation
    !! @param[in] water_quality_data%chlaw(:)
    !!     chlorophyll-a production coefficient for wetland
    !! @param[in] topology_data%hru_dafr(:)
    !!     fraction of watershed area in HRU
    !! @param[in] topology_data%hru_ha(:)
    !!     area of HRU in hectares (units: ha)
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] topology_data%ipnd1(:)
    !!     beginning month of 2nd "season" of nutrient settling
    !! @param[in] topology_data%ipnd2(:)
    !!     ending month of 2nd "season" of nutrient settling
    !! @param[in] phosphorus_data%minpgw(:)
    !!     soluble P loading to reach in groundwater (units: kg P/ha)
    !! @param[in] nitrogen_data%no3gw(:)
    !!     nitrate loading to reach in groundwater (units: kg N/ha)
    !! @param[in] nitrogen_data%nsetlw(1,:)
    !!     nitrogen settling rate for 1st season (units: m/day)
    !! @param[in] nitrogen_data%nsetlw(2,:)
    !!     nitrogen settling rate for 2nd season (units: m/day)
    !! @param[in] water_flux_data%pet_day
    !!     potential evapotranspiration for day in HRU (units: mm H2O)
    !! @param[in] phosphorus_data%psetlw(1,:)
    !!     phosphorus settling rate for 1st season (units: m/day)
    !! @param[in] phosphorus_data%psetlw(2,:)
    !!     phosphorus settling rate for 2nd season (units: m/day)
    !! @param[in,out] water_flux_data%qdr(:)
    !!     net water loading from HRU to main channel (units: mm H2O)
    !! @param[in] water_quality_data%secciw(:)
    !!     water clarity coefficient for wetland
    !! @param[in] sediment_data%sed_stl(:)
    !!     fraction of sediment remaining suspended in impoundment after settling for one day
    !!     (units: kg/kg)
    !! @param[in] phosphorus_data%sedminpa(:)
    !!     amount of active mineral phosphorus sorbed to sediment in surface runoff in HRU for day
    !!     (units: kg P/ha)
    !! @param[in] phosphorus_data%sedminps(:)
    !!     amount of stable mineral phosphorus sorbed to sediment in surface runoff in HRU for day
    !!     (units: kg P/ha)
    !! @param[in] nitrogen_data%sedorgn(:)
    !!     amount of organic nitrogen in surface runoff in HRU for the day (units: kg N/ha)
    !! @param[in] phosphorus_data%sedorgp(:)
    !!     amount of organic phosphorus in surface runoff in HRU for the day (units: kg P/ha)
    !! @param[in,out] sediment_data%sedyld(:)
    !!     daily soil loss caused by water erosion in HRU (units: metric tons)
    !! @param[in,out] water_state_data%shallst(:)
    !!     depth of water in shallow aquifer (units: mm H2O)
    !! @param[in] water_flux_data%subp(:)
    !!     precipitation for the day in HRU (units: mm H2O)
    !! @param[in] nitrogen_data%surqno3(:)
    !!     amount of NO3-N in surface runoff in HRU for the day (units: kg N/ha)
    !! @param[in] phosphorus_data%surqsolp(:)
    !!     amount of soluble phosphorus in surface runoff in HRU for the day (units: kg P/ha)
    !! @param[in] hydrology_data%wet_fr(:)
    !!     fraction of HRU/subbasin area that drains into wetlands
    !! @param[in] hydrology_data%wet_k(:)
    !!     hydraulic conductivity of bottom of wetlands (units: mm/hr)
    !! @param[in] water_state_data%wet_mxvol(:)
    !!     volume of water required to fill wetlands to maximum water level (units: m^3 H2O)
    !! @param[in,out] nitrogen_data%wet_no3(:)
    !!     amount of nitrate originating from surface runoff in wetland at beginning of day (units:
    !!     kg N)
    !! @param[in,out] nitrogen_data%wet_no3g(:)
    !!     amount of nitrate originating from groundwater in wetland at beginning of day (units: kg
    !!     N)
    !! @param[in,out] nitrogen_data%wet_no3s(:)
    !!     amount of nitrate originating from lateral flow in wetland at beginning of day (units: kg
    !!     N)
    !! @param[in] sediment_data%wet_nsed(:)
    !!     normal sediment concentration in wetland water (units: kg/L)
    !! @param[in] water_state_data%wet_nvol(:)
    !!     volume of water needed to fill wetlands to normal water level (units: m^3 H2O)
    !! @param[in,out] nitrogen_data%wet_orgn(:)
    !!     amount of organic N originating from surface runoff in wetland at beginning of day
    !!     (units: kg N)
    !! @param[in,out] phosphorus_data%wet_orgp(:)
    !!     amount of organic P originating from surface runoff in wetland at beginning of day
    !!     (units: kg P)
    !! @param[in,out] sediment_data%wet_psed(:)
    !!     amount of mineral P attached to sediment originating from surface runoff in wetland at
    !!     beginning of day (units: kg P)
    !! @param[in,out] sediment_data%wet_sed(:)
    !!     sediment concentration in wetland water (units: kg/L)
    !! @param[in,out] phosphorus_data%wet_solp(:)
    !!     amount of soluble P originating from surface runoff in wetland at beginning of day
    !!     (units: kg P)
    !! @param[in,out] phosphorus_data%wet_solpg(:)
    !!     amount of soluble P originating from groundwater in wetland at beginning of day (units:
    !!     kg P)
    !! @param[in,out] water_state_data%wet_vol(:)
    !!     volume of water in wetlands (units: m^3 H2O)
    !! @param[out] hydrology_data%twlwet
    !!     water lost through seepage from wetlands on day in HRU (units: mm H2O)
    !! @param[out] water_quality_data%wet_chla(:)
    !!     amount of chlorophyll-a in wetland at end of day (units: kg chla)
    !! @param[out] water_quality_data%wet_seci(:)
    !!     secchi-disk depth in wetland at end of day (units: m)
    !! @param[out] water_flux_data%wetev
    !!     evaporation from wetland for day (units: m^3 H2O)
    !! @param[out] water_flux_data%wetflwi
    !!     volume of water flowing in wetland on day (units: m^3 H2O)
    !! @param[out] water_flux_data%wetflwo
    !!     volume of water flowing out wetland on day (units: m^3 H2O)
    !! @param[out] water_flux_data%wetpcp
    !!     precipitation on wetland for day (units: m^3 H2O)
    !! @param[out] sediment_data%wetsedc
    !!     net change in sediment in wetland on day (units: metric tons)
    !! @param[out] sediment_data%wetsedi
    !!     sediment loading to wetland for day (units: metric tons)
    !! @param[out] sediment_data%wetsedo
    !!     sediment loading from wetland for day (units: metric tons)
    !! @param[out] water_flux_data%wetsep
    !!     seepage from wetland bottom for day (units: m^3 H2O)
    !! @par Local definitions
    !! - cnv: conversion factor (mm/ha => m^3)
    !! - iseas: nutrient settling rate season
    !! - j: HRU number
    !! - nitrok: fraction of nitrogen in wetland removed by settling
    !! - phosk: fraction of phosphorus in wetland removed by settling
    !! - sed: sediment concentration in wetland at beginning of day (units: kg/kg)
    !! - tpco: concentration of phosphorus in pond water on day (units: ppb (ug/L))
    !! - vol: volume of wetland at beginning of day (units: m^3 H2O)
    !! - wetsa: surface area of wetland on current day (units: ha)
    !! - xx: variable to hold intermediate calculation
    !!

    ! Local variables
    real(real64) :: chlaco, yy

    integer(int64) :: j, iseas
    real(real64) :: vol, cnv, sed, wetsa, xx, phosk, nitrok, tpco
    real(real64) :: wetsani, wetsili, wetclai, wetsagi, wetlagi
    real(real64) :: san, sil, cla, sag, lag, inised, finsed, setsed, remsetsed
    real(real64) :: wetsano, wetsilo, wetclao, wetsago, wetlago
    real(real64) :: qdayi, latqi

    j = indices_data%ihru

    if (hydrology_data%wet_fr(j) > 0.) then
      cnv = 0.
      cnv = topology_data%hru_ha(j) * 10.  ! Conversion factor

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

      vol = water_state_data%wet_vol(j)
      sed = sediment_data%wet_sed(j)
      san = sediment_data%wet_san(j)
      sil = sediment_data%wet_sil(j)
      cla = sediment_data%wet_cla(j)
      sag = sediment_data%wet_sag(j)
      lag = sediment_data%wet_lag(j)

      ! Calculate water balance for day
      wetsa = 0.
      wetsa = topology_data%hru_fr(j) * bacteria_data%bw1(j) * water_state_data%wet_vol(j) ** bacteria_data%bw2(j)

      water_flux_data%wetev = 10. * water_flux_data%evwet(j) * water_flux_data%pet_day * wetsa
      water_flux_data%wetsep = hydrology_data%wet_k(j) * wetsa * 240.
      water_flux_data%wetpcp = water_flux_data%subp(j) * wetsa * 10.

      ! Calculate water flowing into wetland from HRU
      water_flux_data%wetflwi = water_flux_data%qday + water_flux_data%latq(j)
      water_flux_data%wetflwi = water_flux_data%wetflwi * 10. * (topology_data%hru_ha(j) * hydrology_data%wet_fr(j) - wetsa)
      qdayi = water_flux_data%qday
      latqi = water_flux_data%latq(j)
      water_flux_data%qday = water_flux_data%qday * (1. - hydrology_data%wet_fr(j))
      water_flux_data%latq(j) = water_flux_data%latq(j) * (1. - hydrology_data%wet_fr(j))
      water_flux_data%wetloss = qdayi - water_flux_data%qday
      water_flux_data%lwetloss = latqi - water_flux_data%latq(j)

      water_flux_data%qdr(j) = water_flux_data%qdr(j) - water_flux_data%wetloss - water_flux_data%lwetloss

      ! Sediment loading to wetland from HRU
      sediment_data%wetsedi = sediment_data%sedyld(j) * (hydrology_data%wet_fr(j) - (wetsa / topology_data%hru_ha(j)))

      wetsani = sediment_data%sanyld(j) * (hydrology_data%wet_fr(j) - (wetsa / topology_data%hru_ha(j)))
      wetsili = sediment_data%silyld(j) * (hydrology_data%wet_fr(j) - (wetsa / topology_data%hru_ha(j)))
      wetclai = sediment_data%clayld(j) * (hydrology_data%wet_fr(j) - (wetsa / topology_data%hru_ha(j)))
      wetsagi = sediment_data%sagyld(j) * (hydrology_data%wet_fr(j) - (wetsa / topology_data%hru_ha(j)))
      wetlagi = sediment_data%lagyld(j) * (hydrology_data%wet_fr(j) - (wetsa / topology_data%hru_ha(j)))

      sediment_data%sedyld(j) = sediment_data%sedyld(j) - sediment_data%sedyld(j) * hydrology_data%wet_fr(j)
      sediment_data%sanyld(j) = sediment_data%sanyld(j) - sediment_data%sanyld(j) * hydrology_data%wet_fr(j)
      sediment_data%silyld(j) = sediment_data%silyld(j) - sediment_data%silyld(j) * hydrology_data%wet_fr(j)
      sediment_data%clayld(j) = sediment_data%clayld(j) - sediment_data%clayld(j) * hydrology_data%wet_fr(j)
      sediment_data%sagyld(j) = sediment_data%sagyld(j) - sediment_data%sagyld(j) * hydrology_data%wet_fr(j)
      sediment_data%lagyld(j) = sediment_data%lagyld(j) - sediment_data%lagyld(j) * hydrology_data%wet_fr(j)

      ! Compute nitrogen and phosphorus levels in wetland at beginning
      ! Of day
      ! Equation 29.1.1 in SWAT manual
      xx = 0.
      xx = hydrology_data%wet_fr(j) * topology_data%hru_ha(j)
      phosphorus_data%wet_solp(j) = phosphorus_data%wet_solp(j) + (phosphorus_data%surqsolp(j) + phosphorus_data%sedminpa(j)) * xx
      sediment_data%wet_psed(j) = sediment_data%wet_psed(j) + phosphorus_data%sedminps(j) * xx
      phosphorus_data%wet_orgp(j) = phosphorus_data%wet_orgp(j) + phosphorus_data%sedorgp(j) * xx
      phosphorus_data%wet_solpg(j) = phosphorus_data%wet_solpg(j) + phosphorus_data%minpgw(j) * xx
      nitrogen_data%wet_orgn(j) = nitrogen_data%wet_orgn(j) + nitrogen_data%sedorgn(j) * xx
      nitrogen_data%wet_no3(j) = nitrogen_data%wet_no3(j) + nitrogen_data%surqno3(j) * xx
      nitrogen_data%wet_no3s(j) = nitrogen_data%wet_no3s(j) + nitrogen_data%latno3(j) * xx
      nitrogen_data%wet_no3g(j) = nitrogen_data%wet_no3g(j) + nitrogen_data%no3gw(j) * xx

      ! Remove nutrients entering wetlands from HRU loadings
      xx = 0.
      xx = 1. - hydrology_data%wet_fr(j)
      nitrogen_data%sedorgn(j) = nitrogen_data%sedorgn(j) * xx
      nitrogen_data%surqno3(j) = nitrogen_data%surqno3(j) * xx
      nitrogen_data%latno3(j) = nitrogen_data%latno3(j) * xx
      nitrogen_data%no3gw(j) = nitrogen_data%no3gw(j) * xx
      phosphorus_data%sedorgp(j) = phosphorus_data%sedorgp(j) * xx
      phosphorus_data%sedminpa(j) = phosphorus_data%sedminpa(j) * xx
      phosphorus_data%sedminps(j) = phosphorus_data%sedminps(j) * xx
      phosphorus_data%surqsolp(j) = phosphorus_data%surqsolp(j) * xx
      phosphorus_data%minpgw(j) = phosphorus_data%minpgw(j) * xx

      ! New water volume for day
      water_state_data%wet_vol(j) = water_state_data%wet_vol(j) - water_flux_data%wetsep - water_flux_data%wetev + water_flux_data%wetpcp + water_flux_data%wetflwi

      if (water_state_data%wet_vol(j) < 0.001) then

        ! Check for volume deficit in wetland
        ! Reduce seepage so that the wetland volume is zero
        water_flux_data%wetsep = water_flux_data%wetsep + water_state_data%wet_vol(j)
        water_state_data%wet_vol(j) = 0.
        ! If seepage is less than the volume deficit, take the
        ! Remainder from evaporation
        if (water_flux_data%wetsep < 0.) then
          water_flux_data%wetev = water_flux_data%wetev + water_flux_data%wetsep
          water_flux_data%wetsep = 0.
        end if
        sediment_data%wet_sed(j) = 0.

        sediment_data%wet_san(j) = 0.
        sediment_data%wet_sil(j) = 0.
        sediment_data%wet_cla(j) = 0.
        sediment_data%wet_sag(j) = 0.
        sediment_data%wet_lag(j) = 0.

        phosphorus_data%wet_solp(j) = 0.
        sediment_data%wet_psed(j) = 0.
        phosphorus_data%wet_orgp(j) = 0.
        phosphorus_data%wet_solpg(j) = 0.
        nitrogen_data%wet_orgn(j) = 0.
        nitrogen_data%wet_no3(j) = 0.
        nitrogen_data%wet_no3s(j) = 0.
        nitrogen_data%wet_no3g(j) = 0.
        water_quality_data%wet_chla(j) = 0.
        water_quality_data%wet_seci(j) = 0.

      else

        ! Compute new sediment concentration
        sediment_data%wet_sed(j) = (sed * vol + sediment_data%wetsedi) / water_state_data%wet_vol(j)

        sediment_data%wet_san(j) = (san * vol + wetsani) / water_state_data%wet_vol(j)
        sediment_data%wet_sil(j) = (sil * vol + wetsili) / water_state_data%wet_vol(j)
        sediment_data%wet_cla(j) = (cla * vol + wetclai) / water_state_data%wet_vol(j)
        sediment_data%wet_sag(j) = (sag * vol + wetsagi) / water_state_data%wet_vol(j)
        sediment_data%wet_lag(j) = (lag * vol + wetlagi) / water_state_data%wet_vol(j)

        ! Compute outflow if wetland water volume > 0
        if (water_state_data%wet_vol(j) <= water_state_data%wet_nvol(j)) then
          water_flux_data%wetflwo = 0.
        else
          if (water_state_data%wet_vol(j) <= water_state_data%wet_mxvol(j)) then
            water_flux_data%wetflwo = (water_state_data%wet_vol(j) - water_state_data%wet_nvol(j)) / 10.
            water_state_data%wet_vol(j) = water_state_data%wet_vol(j) - water_flux_data%wetflwo
          else
            water_flux_data%wetflwo = water_state_data%wet_vol(j) - water_state_data%wet_mxvol(j)
            water_state_data%wet_vol(j) = water_state_data%wet_mxvol(j)
          end if
        end if
        water_flux_data%qday= water_flux_data%qday + water_flux_data%wetflwo / cnv
        water_flux_data%qdr(j) = water_flux_data%qdr(j) + water_flux_data%wetflwo / cnv

        ! Compute sediment settling
        if (sediment_data%sed_stl(j) < 1.e-6) sediment_data%sed_stl(j) = 0.0
        inised = sediment_data%wet_sed(j)
        if (sediment_data%wet_sed(j) > sediment_data%wet_nsed(j)) then
          sediment_data%wet_sed(j) = (sediment_data%wet_sed(j) - sediment_data%wet_nsed(j)) * sediment_data%sed_stl(j) + &
            sediment_data%wet_nsed(j)
        end if
        finsed = sediment_data%wet_sed(j)
        setsed = inised - finsed
        setsed = max(0., setsed)

        if (sediment_data%wet_lag(j) >= setsed) then
          sediment_data%wet_lag(j) = sediment_data%wet_lag(j) - setsed
          remsetsed = 0.
        else
          remsetsed = setsed - sediment_data%wet_lag(j)
          sediment_data%wet_lag(j) = 0.
          if (sediment_data%wet_san(j) >= remsetsed) then
            sediment_data%wet_san(j) = sediment_data%wet_san(j) - remsetsed
            remsetsed = 0.
          else
            remsetsed = remsetsed - sediment_data%wet_san(j)
            sediment_data%wet_san(j) = 0.
            if (sediment_data%wet_sag(j) >= remsetsed) then
              sediment_data%wet_sag(j) = sediment_data%wet_sag(j) - remsetsed
              remsetsed = 0.
            else
              remsetsed = remsetsed - sediment_data%wet_sag(j)
              sediment_data%wet_sag(j) = 0.
              if (sediment_data%wet_sil(j) >= remsetsed) then
                sediment_data%wet_sil(j) = sediment_data%wet_sil(j) - remsetsed
                remsetsed = 0.
              else
                remsetsed = remsetsed - sediment_data%wet_sil(j)
                sediment_data%wet_sil(j) = 0.
                if (sediment_data%wet_cla(j) >= remsetsed) then
                  sediment_data%wet_cla(j) = sediment_data%wet_cla(j) - remsetsed
                  remsetsed = 0.
                else
                  remsetsed = remsetsed - sediment_data%wet_cla(j)
                  sediment_data%wet_cla(j) = 0.
                end if
              end if
            end if
          end if
        end if

        ! Compute sediment leaving wetland
        sediment_data%wetsedo = sediment_data%wet_sed(j) * water_flux_data%wetflwo

        wetsano = sediment_data%wet_san(j) * water_flux_data%wetflwo
        wetsilo = sediment_data%wet_sil(j) * water_flux_data%wetflwo
        wetclao = sediment_data%wet_cla(j) * water_flux_data%wetflwo
        wetsago = sediment_data%wet_sag(j) * water_flux_data%wetflwo
        wetlago = sediment_data%wet_lag(j) * water_flux_data%wetflwo

        sediment_data%sedyld(j) = sediment_data%sedyld(j) + sediment_data%wetsedo

        sediment_data%sanyld(j) = sediment_data%sanyld(j) + wetsano
        sediment_data%silyld(j) = sediment_data%silyld(j) + wetsilo
        sediment_data%clayld(j) = sediment_data%clayld(j) + wetclao
        sediment_data%sagyld(j) = sediment_data%sagyld(j) + wetsago
        sediment_data%lagyld(j) = sediment_data%lagyld(j) + wetlago

        ! Net change in amount of sediment in wetland for day
        sediment_data%wetsedc = vol * sed + sediment_data%wetsedi - sediment_data%wetsedo - sediment_data%wet_sed(j) * &
          water_state_data%wet_vol(j)
        ! Determine settling rate for nutrients
        ! Part of equation 29.1.3 in SWAT manual
        if (indices_data%i_mo >= topology_data%ipnd1(j) .and. indices_data%i_mo <= topology_data%ipnd2(j)) then
          iseas = 1
        else
          iseas = 2
        end if
        phosk = 0.
        nitrok = 0.
        phosk = phosphorus_data%psetlw(iseas, j) * wetsa * 10000. / water_state_data%wet_vol(j)
        phosk = min(phosk, 1.)
        nitrok = nitrogen_data%nsetlw(iseas, j) * wetsa * 10000. / water_state_data%wet_vol(j)
        nitrok = min(nitrok, 1.)

        ! Remove nutrients by settling
        ! Other part of equation 29.1.3 in SWAT manual
        phosphorus_data%wet_solp(j) = phosphorus_data%wet_solp(j) * (1. - phosk)
        sediment_data%wet_psed(j) = sediment_data%wet_psed(j) * (1. - phosk)
        phosphorus_data%wet_orgp(j) = phosphorus_data%wet_orgp(j) * (1. - phosk)
        phosphorus_data%wet_solpg(j) = phosphorus_data%wet_solpg(j) * (1. - phosk)
        nitrogen_data%wet_orgn(j) = nitrogen_data%wet_orgn(j) * (1. - nitrok)
        nitrogen_data%wet_no3(j) = nitrogen_data%wet_no3(j) * (1. - nitrok)
        nitrogen_data%wet_no3s(j) = nitrogen_data%wet_no3s(j) * (1. - nitrok)
        nitrogen_data%wet_no3g(j) = nitrogen_data%wet_no3g(j) * (1. - nitrok)

        if (water_state_data%wet_vol(j) < 1.e-6) water_state_data%wet_vol(j) = 0.0
        if (nitrogen_data%wet_orgn(j) < 1.e-6) nitrogen_data%wet_orgn(j) = 0.0
        if (nitrogen_data%wet_no3(j) < 1.e-6) nitrogen_data%wet_no3(j) = 0.0
        if (nitrogen_data%wet_no3s(j) < 1.e-6) nitrogen_data%wet_no3s(j) = 0.0
        if (nitrogen_data%wet_no3g(j) < 1.e-6) nitrogen_data%wet_no3g(j) = 0.0
        if (phosphorus_data%wet_orgp(j) < 1.e-6) phosphorus_data%wet_orgp(j) = 0.0
        if (sediment_data%wet_psed(j) < 1.e-6) sediment_data%wet_psed(j) = 0.0
        if (phosphorus_data%wet_solp(j) < 1.e-6) phosphorus_data%wet_solp(j) = 0.0
        if (phosphorus_data%wet_solpg(j) < 1.e-6) phosphorus_data%wet_solpg(j) = 0.0

        tpco = 0.
        tpco = 1.e+6 * (phosphorus_data%wet_solp(j) + phosphorus_data%wet_orgp(j) + sediment_data%wet_psed(j) + &
          phosphorus_data%wet_solpg(j)) / (water_state_data%wet_vol(j) + water_flux_data%wetflwo)
        chlaco = 0.
        water_quality_data%wet_chla(j) = 0.
        water_quality_data%wet_seci(j) = 0.
        if (tpco > 1.e-4) then
          ! Equation 29.1.6 in SWAT manual
          chlaco = water_quality_data%chlaw(j) * 0.551 * (tpco**0.76)
          water_quality_data%wet_chla(j) = chlaco * (water_state_data%wet_vol(j) + water_flux_data%wetflwo) * 1.e-6
        end if
        if (chlaco > 1.e-4) then
          ! Equation 29.1.8 in SWAT manual
          water_quality_data%wet_seci(j) = water_quality_data%secciw(j) * 6.35 * (chlaco**(-0.473))
        end if

        ! Compute nutrients leaving wetland
        yy = 0.
        yy = water_flux_data%wetflwo / (water_state_data%wet_vol(j) + water_flux_data%wetflwo)
        nitrogen_data%sedorgn(j) = nitrogen_data%sedorgn(j) + nitrogen_data%wet_orgn(j) * yy / topology_data%hru_ha(j)
        nitrogen_data%surqno3(j) = nitrogen_data%surqno3(j) + nitrogen_data%wet_no3(j) * yy / topology_data%hru_ha(j)
        nitrogen_data%latno3(j) = nitrogen_data%latno3(j) + nitrogen_data%wet_no3s(j) * yy / topology_data%hru_ha(j)
        nitrogen_data%no3gw(j) = nitrogen_data%no3gw(j) + nitrogen_data%wet_no3g(j) * yy / topology_data%hru_ha(j)
        phosphorus_data%sedorgp(j) = phosphorus_data%sedorgp(j) + phosphorus_data%wet_orgp(j) * yy / topology_data%hru_ha(j)
        phosphorus_data%sedminps(j) = phosphorus_data%sedminps(j) + sediment_data%wet_psed(j) * yy / topology_data%hru_ha(j)
        phosphorus_data%surqsolp(j) = phosphorus_data%surqsolp(j) + phosphorus_data%wet_solp(j) * yy / topology_data%hru_ha(j)
        phosphorus_data%minpgw(j) = phosphorus_data%minpgw(j) + phosphorus_data%wet_solpg(j) * yy / topology_data%hru_ha(j)

        ! Update nutrient pools in wetlands
        nitrogen_data%wet_orgn(j) = nitrogen_data%wet_orgn(j) * (1. - yy)
        nitrogen_data%wet_no3(j) = nitrogen_data%wet_no3(j) * (1. - yy)
        nitrogen_data%wet_no3s(j) = nitrogen_data%wet_no3s(j) * (1. - yy)
        nitrogen_data%wet_no3g(j) = nitrogen_data%wet_no3g(j) * (1. - yy)
        phosphorus_data%wet_orgp(j) = phosphorus_data%wet_orgp(j) * (1. - yy)
        sediment_data%wet_psed(j) = sediment_data%wet_psed(j) * (1. - yy)
        phosphorus_data%wet_solp(j) = phosphorus_data%wet_solp(j) * (1. - yy)
        phosphorus_data%wet_solpg(j) = phosphorus_data%wet_solpg(j) * (1. - yy)
        water_quality_data%wet_chla(j) = water_quality_data%wet_chla(j) * (1. - yy)

      end if

      ! Add impoundment seepage to shallow aquifer
      ! This will be done in gwmod

      ! Compute seepage depth for HRU water balance
      hydrology_data%twlwet(j) = water_flux_data%wetsep / cnv

    end if

    if (water_flux_data%qdr(j) < 0.) water_flux_data%qdr(j) = 0.
    if (sediment_data%sedyld(j) < 0.) then
      sediment_data%sedyld(j) = 0.0
      sediment_data%sanyld(j) = 0.0
      sediment_data%silyld(j) = 0.0
      sediment_data%clayld(j) = 0.0
      sediment_data%sagyld(j) = 0.0
      sediment_data%lagyld(j) = 0.0
    end if

    return
  end subroutine wetlan
end module swat_wetlan_kernel
