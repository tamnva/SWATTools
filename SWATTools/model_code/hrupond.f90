module swat_hrupond_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_pond_kernel, only: pond
  use parm, only: bacteria_data, hydrology_data, indices_data, nitrogen_data, phosphorus_data, &
    & sediment_data, topology_data, water_flux_data, water_quality_data, water_state_data
  implicit none
  private
  public :: hrupond
contains

  subroutine hrupond

    !> @brief This subroutine routes water and sediment through ponds in the HRUs
    !!
    !! @param[in] bacteria_data%bp1(:)
    !!     1st shape parameter for pond surface area equation
    !! @param[in] bacteria_data%bp2(:)
    !!     2nd shape parameter for the pond surface area equation
    !! @param[in] topology_data%hru_ha(:)
    !!     area of HRU in hectares (units: ha)
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in,out] nitrogen_data%latno3(:)
    !!     amount of NO3-N in lateral flow in HRU for the day (units: kg N/ha)
    !! @param[in,out] phosphorus_data%minpgw(:)
    !!     soluble P loading to reach in groundwater (units: kg P/ha)
    !! @param[in,out] nitrogen_data%no3gw(:)
    !!     nitrate loading to reach in groundwater (units: kg N/ha)
    !! @param[in] hydrology_data%pnd_fr(:)
    !!     fraction of HRU/subbasin area that drains into ponds
    !! @param[in] nitrogen_data%pnd_no3(:)
    !!     amount of nitrate originating from surface runoff in pond at beginning of day (units: kg
    !!     N)
    !! @param[in] nitrogen_data%pnd_no3g(:)
    !!     amount of nitrate originating from groundwater in pond at beginning of day (units: kg N)
    !! @param[in] nitrogen_data%pnd_no3s(:)
    !!     amount of nitrate originating from lateral flow in pond at beginning of day (units: kg N)
    !! @param[in] nitrogen_data%pnd_orgn(:)
    !!     amount of organic N originating from surface runoff in pond at beginning of day (units:
    !!     kg N)
    !! @param[in] phosphorus_data%pnd_orgp(:)
    !!     amount of organic P originating from surface runoff in pond at beginning of day (units:
    !!     kg P)
    !! @param[in] sediment_data%pnd_psed(:)
    !!     amount of mineral P attached to sediment originating from surface runoff in pond at
    !!     beginning of day (units: kg P)
    !! @param[in] phosphorus_data%pnd_solp(:)
    !!     amount of soluble P originating from surface runoff in pond at beginning of day (units:
    !!     kg P)
    !! @param[in] phosphorus_data%pnd_solpg(:)
    !!     amount of soluble P originating from groundwater in pond at beginning of day (units: kg
    !!     P)
    !! @param[in] water_state_data%pnd_vol(:)
    !!     volume of water in pond (units: m^3 H2O)
    !! @param[in] water_flux_data%pndflwo
    !!     volume of water flowing out of pond on day (units: m^3 H2O)
    !! @param[in] sediment_data%pndsedo
    !!     sediment leaving pond during day (units: metric tons)
    !! @param[in] water_flux_data%pndsep
    !!     seepage from pond on day (units: m^3 H2O)
    !! @param[in,out] water_flux_data%qdr(:)
    !!     net water loading from HRU to main channel (units: mm H2O)
    !! @param[in,out] phosphorus_data%sedminpa(:)
    !!     amount of active mineral phosphorus sorbed to sediment in surface runoff in HRU for day
    !!     (units: kg P/ha)
    !! @param[in,out] phosphorus_data%sedminps(:)
    !!     amount of stable mineral phosphorus sorbed to sediment in surface runoff in HRU for day
    !!     (units: kg P/ha)
    !! @param[in,out] nitrogen_data%sedorgn(:)
    !!     amount of organic nitrogen in surface runoff in HRU for the day (units: kg N/ha)
    !! @param[in,out] phosphorus_data%sedorgp(:)
    !!     amount of organic phosphorus in surface runoff in HRU for the day (units: kg P/ha)
    !! @param[in,out] sediment_data%sedyld(:)
    !!     daily soil loss caused by water erosion in HRU (units: metric tons)
    !! @param[in,out] water_state_data%shallst(:)
    !!     depth of water in shallow aquifer (units: mm H2O)
    !! @param[in,out] nitrogen_data%surqno3(:)
    !!     amount of NO3-N in surface runoff in HRU for the day (units: kg N/ha)
    !! @param[in,out] phosphorus_data%surqsolp(:)
    !!     amount of soluble phosphorus in surface runoff in HRU for the day (units: kg P/ha)
    !! @param[out] water_flux_data%pndflwi
    !!     volume of water flowing into pond on day (units: m^3 H2O)
    !! @param[out] sediment_data%pndsedin
    !!     sediment entering pond during day (units: metric tons)
    !! @param[out] hydrology_data%twlpnd
    !!     water lost through seepage from ponds on day in HRU (units: mm H2O)
    !! @par Local definitions
    !! - cnv: conversion factor (mm/ha => m^3)
    !! - j: HRU number
    !! - pndsa: surface area of pond on current day (units: ha)
    !! - xx: fraction of HRU not draining into ponds
    !! - yy: fraction of water leaving pond on day
    !! @par Called routines
    !! - SWAT: pond
    !!


    ! Local variables
    integer(int64) :: j
    real(real64) :: cnv, pndsa, xx, yy, qdayi, latqi

    j = indices_data%ihru

    if (hydrology_data%pnd_fr(j) > 1.e-6) then
      cnv = 0.
      cnv = topology_data%hru_ha(j) * 10.

      ! Calculate area of HRU covered by pond
      pndsa = 0.
      pndsa = topology_data%hru_fr(j) * bacteria_data%bp1(j) * water_state_data%pnd_vol(j) ** bacteria_data%bp2(j)

      ! Calculate water flowing into pond for day
      water_flux_data%pndflwi = water_flux_data%qday + water_flux_data%latq(j)
      water_flux_data%pndflwi = water_flux_data%pndflwi * 10. * topology_data%hru_ha(j) * hydrology_data%pnd_fr(j)
      qdayi = water_flux_data%qday
      latqi = water_flux_data%latq(j)
      water_flux_data%qday = water_flux_data%qday * (1. - hydrology_data%pnd_fr(j))
      water_flux_data%latq(j) = water_flux_data%latq(j) * (1. - hydrology_data%pnd_fr(j))
      water_flux_data%pndloss = qdayi - water_flux_data%qday
      water_flux_data%lpndloss = latqi - water_flux_data%latq(j)
      water_flux_data%qdr(j) = water_flux_data%qdr(j) - water_flux_data%pndloss - water_flux_data%lpndloss

      ! Calculate sediment loading to pond for day
      sediment_data%pndsedin = sediment_data%sedyld(j) * (hydrology_data%pnd_fr(j) - pndsa / topology_data%hru_ha(j))
      sediment_data%pndsanin = sediment_data%sanyld(j) * (hydrology_data%pnd_fr(j) - pndsa / topology_data%hru_ha(j))
      sediment_data%pndsilin = sediment_data%silyld(j) * (hydrology_data%pnd_fr(j) - pndsa / topology_data%hru_ha(j))
      sediment_data%pndclain = sediment_data%clayld(j) * (hydrology_data%pnd_fr(j) - pndsa / topology_data%hru_ha(j))
      sediment_data%pndsagin = sediment_data%sagyld(j) * (hydrology_data%pnd_fr(j) - pndsa / topology_data%hru_ha(j))
      sediment_data%pndlagin = sediment_data%lagyld(j) * (hydrology_data%pnd_fr(j) - pndsa / topology_data%hru_ha(j))

      sediment_data%sedyld(j) = sediment_data%sedyld(j) - sediment_data%sedyld(j) * hydrology_data%pnd_fr(j)
      sediment_data%sanyld(j) = sediment_data%sanyld(j) - sediment_data%sanyld(j) * hydrology_data%pnd_fr(j)
      sediment_data%silyld(j) = sediment_data%silyld(j) - sediment_data%silyld(j) * hydrology_data%pnd_fr(j)
      sediment_data%clayld(j) = sediment_data%clayld(j) - sediment_data%clayld(j) * hydrology_data%pnd_fr(j)
      sediment_data%sagyld(j) = sediment_data%sagyld(j) - sediment_data%sagyld(j) * hydrology_data%pnd_fr(j)
      sediment_data%lagyld(j) = sediment_data%lagyld(j) - sediment_data%lagyld(j) * hydrology_data%pnd_fr(j)

      ! Compute nitrogen and phosphorus levels in pond at beginning
      ! Of day: equation 29.1.1 in SWAT manual
      if (phosphorus_data%pnd_solp(j) < 1.e-6) phosphorus_data%pnd_solp(j) = 0.0
      if (sediment_data%pnd_psed(j) < 1.e-6) sediment_data%pnd_psed(j) = 0.0
      if (phosphorus_data%pnd_orgp(j) < 1.e-6) phosphorus_data%pnd_orgp(j) = 0.0
      if (phosphorus_data%pnd_solpg(j) < 1.e-6) phosphorus_data%pnd_solpg(j) = 0.0
      if (nitrogen_data%pnd_orgn(j) < 1.e-6) nitrogen_data%pnd_orgn(j) = 0.0
      if (nitrogen_data%pnd_no3(j) < 1.e-6) nitrogen_data%pnd_no3(j) = 0.0
      if (nitrogen_data%pnd_no3s(j) < 1.e-6) nitrogen_data%pnd_no3s(j) = 0.0
      if (nitrogen_data%pnd_no3g(j) < 1.e-6) nitrogen_data%pnd_no3g(j) = 0.0
      xx = 0.
      xx = hydrology_data%pnd_fr(j) * topology_data%hru_ha(j)
      phosphorus_data%pnd_solp(j) = phosphorus_data%pnd_solp(j) + (phosphorus_data%surqsolp(j) + phosphorus_data%sedminpa(j)) * xx
      sediment_data%pnd_psed(j) = sediment_data%pnd_psed(j) + phosphorus_data%sedminps(j) * xx
      phosphorus_data%pnd_orgp(j) = phosphorus_data%pnd_orgp(j) + phosphorus_data%sedorgp(j) * xx
      phosphorus_data%pnd_solpg(j) = phosphorus_data%pnd_solpg(j) + phosphorus_data%minpgw(j) * xx
      nitrogen_data%pnd_orgn(j) = nitrogen_data%pnd_orgn(j) + nitrogen_data%sedorgn(j) * xx
      nitrogen_data%pnd_no3(j) = nitrogen_data%pnd_no3(j) + nitrogen_data%surqno3(j) * xx
      nitrogen_data%pnd_no3s(j) = nitrogen_data%pnd_no3s(j) + nitrogen_data%latno3(j) * xx
      nitrogen_data%pnd_no3g(j) = nitrogen_data%pnd_no3g(j) + nitrogen_data%no3gw(j) * xx

      ! Compute amount of nutrients not passing through ponds
      xx = 0.
      xx = 1. - hydrology_data%pnd_fr(j)
      nitrogen_data%sedorgn(j) = nitrogen_data%sedorgn(j) * xx
      nitrogen_data%surqno3(j) = nitrogen_data%surqno3(j) * xx
      nitrogen_data%latno3(j) = nitrogen_data%latno3(j) * xx
      nitrogen_data%no3gw(j) = nitrogen_data%no3gw(j) * xx
      phosphorus_data%sedorgp(j) = phosphorus_data%sedorgp(j) * xx
      phosphorus_data%sedminpa(j) = phosphorus_data%sedminpa(j) * xx
      phosphorus_data%sedminps(j) = phosphorus_data%sedminps(j) * xx
      phosphorus_data%surqsolp(j) = phosphorus_data%surqsolp(j) * xx
      phosphorus_data%minpgw(j) = phosphorus_data%minpgw(j) * xx

      call pond(j)

      ! Compute water leaving pond
      water_flux_data%qdr(j) = water_flux_data%qdr(j) + water_flux_data%pndflwo / cnv

      ! Compute sediment leaving pond
      sediment_data%sedyld(j) = sediment_data%sedyld(j) + sediment_data%pndsedo
      sediment_data%sanyld(j) = sediment_data%sanyld(j) + sediment_data%pndsano
      sediment_data%silyld(j) = sediment_data%silyld(j) + sediment_data%pndsilo
      sediment_data%clayld(j) = sediment_data%clayld(j) + sediment_data%pndclao
      sediment_data%sagyld(j) = sediment_data%sagyld(j) + sediment_data%pndsago
      sediment_data%lagyld(j) = sediment_data%lagyld(j) + sediment_data%pndlago

      ! Compute nutrients leaving pond
      if (water_flux_data%pndflwo > 1.e-5) then
        yy = 0.
        yy = water_flux_data%pndflwo / (water_state_data%pnd_vol(j) + water_flux_data%pndflwo)
        nitrogen_data%sedorgn(j) = nitrogen_data%sedorgn(j) + nitrogen_data%pnd_orgn(j) * yy / topology_data%hru_ha(j)
        nitrogen_data%surqno3(j) = nitrogen_data%surqno3(j) + nitrogen_data%pnd_no3(j) * yy / topology_data%hru_ha(j)
        nitrogen_data%latno3(j) = nitrogen_data%latno3(j) + nitrogen_data%pnd_no3s(j) * yy / topology_data%hru_ha(j)
        nitrogen_data%no3gw(j) = nitrogen_data%no3gw(j) + nitrogen_data%pnd_no3g(j) * yy / topology_data%hru_ha(j)
        phosphorus_data%sedorgp(j) = phosphorus_data%sedorgp(j) + phosphorus_data%pnd_orgp(j) * yy / topology_data%hru_ha(j)
        phosphorus_data%sedminps(j) = phosphorus_data%sedminps(j) + sediment_data%pnd_psed(j) * yy / topology_data%hru_ha(j)
        phosphorus_data%surqsolp(j) = phosphorus_data%surqsolp(j) + phosphorus_data%pnd_solp(j) * yy / topology_data%hru_ha(j)
        phosphorus_data%minpgw(j) = phosphorus_data%minpgw(j) + phosphorus_data%pnd_solpg(j) * yy / topology_data%hru_ha(j)

        ! Adjust nutrient content in pond
        nitrogen_data%pnd_orgn(j) = nitrogen_data%pnd_orgn(j) * (1. - yy)
        nitrogen_data%pnd_no3(j) = nitrogen_data%pnd_no3(j) * (1. - yy)
        nitrogen_data%pnd_no3g(j) = nitrogen_data%pnd_no3g(j) * (1. - yy)
        nitrogen_data%pnd_no3s(j) = nitrogen_data%pnd_no3s(j) * (1. - yy)
        phosphorus_data%pnd_orgp(j) = phosphorus_data%pnd_orgp(j) * (1. - yy)
        sediment_data%pnd_psed(j) = sediment_data%pnd_psed(j) * (1. - yy)
        phosphorus_data%pnd_solp(j) = phosphorus_data%pnd_solp(j) * (1. - yy)
        phosphorus_data%pnd_solpg(j) = phosphorus_data%pnd_solpg(j) * (1. - yy)
        water_quality_data%pnd_chla(j) = water_quality_data%pnd_chla(j) * (1. - yy)
      end if

      ! Add pond seepage to shallow aquifer convert from m^3 to mm
      water_state_data%shallst(j) = water_state_data%shallst(j) + water_flux_data%pndsep / cnv

      ! Compute seepage depth for HRU water balance
      hydrology_data%twlpnd(j) = water_flux_data%pndsep / cnv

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
  end subroutine hrupond
end module swat_hrupond_kernel
