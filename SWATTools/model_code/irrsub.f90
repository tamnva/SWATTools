module swat_irrsub_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_irrigate_kernel, only: irrigate
  use parm, only: hydrology_data, indices_data, management_data, soil_data, topology_data, &
    & water_state_data, weather_data
  implicit none
  private
  public :: irrsub
contains

  subroutine irrsub

    !> @brief This subroutine performs the irrigation operation when the source is
    !!
    !! @details
    !! The shallow or deep aquifer or a source outside the watershed
    !! @param[in] weather_data%aird(:)
    !!     amount of water applied to HRU on current day (units: mm H2O)
    !! @param[in,out] water_state_data%deepst(:)
    !!     depth of water in deep aquifer (units: mm H2O)
    !! @param[in] topology_data%hru_sub(:)
    !!     subbasin in which HRU is located
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] ipot(:)
    !!     number of HRU (in subbasin) that is ponding water--the HRU that the surface runoff from
    !!     current HRU drains into. This variable is used only for rice paddys or closed
    !!     depressional areas
    !! @param[in] management_data%irramt(:)
    !!     depth of irrigation water applied to HRU (units: mm H2O)
    !! @param[in] management_data%irrno(:)
    !!     irrigation source location if IRR=1, IRRNO is the number of the reach if IRR=2, IRRNO is
    !!     the number of the reservoir if IRR=3, IRRNO is the number of the subbasin if IRR=4, IRRNO
    !!     is the number of the subbasin if IRR=5, not used
    !! @param[in] management_data%irrsc(:)
    !!     irrigation source code: 1 divert water from reach 2 divert water from reservoir 3 divert
    !!     water from shallow aquifer 4 divert water from deep aquifer 5 divert water from source
    !!     outside watershed
    !! @param[in] topology_data%nhru
    !!     number of HRUs in watershed
    !! @param[in,out] management_data%nirr(:)
    !!     sequence number of irrigation application within the year
    !! @param[in,out] water_state_data%pot_vol(:)
    !!     current volume of water stored in the depression/impounded area (units: m**3 H2O)
    !! @param[in,out] water_state_data%shallst(:)
    !!     depth of water in shallow aquifer (units: mm H2O)
    !! @param[in] soil_data%sol_sumfc(:)
    !!     amount of water held in the soil profile at field capacity (units: mm H2O)
    !! @param[out] management_data%deepirr(:)
    !!     amount of water removed from deep aquifer for irrigation (units: mm H2O)
    !! @param[out] management_data%shallirr(:)
    !!     amount of water removed from shallow aquifer for irrigation (units: mm H2O)
    !! @par Local definitions
    !! - cnv: conversion factor (mm/ha => m^3)
    !! - j: HRU number
    !! - k: counter
    !! - vmm: maximum amount of water to be applied (units: mm H2O)
    !! - vmma: amount of water in source (units: mm H2O)
    !! - vmmd: amount of water in deep aquifer (units: m^3 H2O)
    !! - vmms: amount of water in shallow aquifer (units: m^3 H2O)
    !! - vmxi: amount of water specified in irrigation operation (units: mm H2O)
    !! - vol: volume of water to be applied in irrigation (units: m^3 H2O)
    !! @par Called routines
    !! - Intrinsic: Min
    !! - SWAT: irrigate
    !!


    ! Local variables
    integer(int64) :: j, k, source_first, source_last
    real(real64) :: vmma, vmm, cnv, vmxi, vol, vmms, vmmd

    j = indices_data%ihru

    ! Determine available amount of water in source
    ! Ie upper limit on water removal on day
    vmma = 0.
    vmms = 0.
    vmmd = 0.
    vmm = 0.
    management_data%irrsc(j) = management_data%irr_sc(j)
    management_data%irrno(j) = management_data%irr_no(j)

    source_first = 1
    source_last = 0
    if (management_data%irrno(j) >= 1 .and. management_data%irrno(j) <= topology_data%msub) then
      if (topology_data%hrutot(management_data%irrno(j)) > 0) then
        source_first = max(1_int64, topology_data%hru1(management_data%irrno(j)))
        source_last = min(topology_data%nhru, source_first + topology_data%hrutot(management_data%irrno(j)) - 1)
      end if
    end if

    select case (management_data%irrsc(j))
    case (3)  ! Shallow aquifer source
      do k = source_first, source_last
        if (topology_data%hru_sub(k) == management_data%irrno(j)) then
          cnv = 0.
          cnv = topology_data%hru_ha(k) * 10.
          if (water_state_data%shallst(k) < 1.e-6) water_state_data%shallst(k) = 0.0
          vmma = vmma + water_state_data%shallst(k) * cnv * management_data%irrefm(j)
        end if
      end do
      vmms = vmma
      cnv = 0.
      cnv = topology_data%hru_ha(j) * 10.
      vmma = vmma / cnv
      vmm = min(soil_data%sol_sumfc(j), vmma)

    case (4)  ! Deep aquifer source
      do k = source_first, source_last
        if (topology_data%hru_sub(k) == management_data%irrno(j)) then
          cnv = 0.
          cnv = topology_data%hru_ha(k) * 10.
          vmma = vmma + water_state_data%deepst(k) * cnv * management_data%irrefm(j)
        end if
      end do
      vmmd = vmma
      cnv = 0.
      cnv = topology_data%hru_ha(j) * 10.
      vmma = vmma / cnv
      vmm = min(soil_data%sol_sumfc(j), vmma)

    case (5)  ! Unlimited source
      vmm = soil_data%sol_sumfc(j)
    end select

    ! If water available from source, proceed with irrigation
    if (vmm > 0.) then
      cnv = 0.
      cnv = topology_data%hru_ha(j) * 10.

      vmxi = 0.
      vmxi = management_data%irramt(j)
      if (vmxi < 1.e-6) vmxi = soil_data%sol_sumfc(j)
      if (vmm > vmxi) vmm = vmxi

      vol = vmm * cnv

      ! Get correct SQ_RTO is this manual or auto
      hydrology_data%sq_rto = management_data%irrsq(j)
      if (management_data%auto_wstr(j) > 0.) then
        hydrology_data%sq_rto = management_data%irr_asq(j)
      end if
      call irrigate(j, vmm)

      ! Subtract irrigation from shallow or deep aquifer
      if (hydrology_data%pot_fr(j) > 1.e-6) then
        vol = 0.
        vol = weather_data%aird(j) * cnv * management_data%irrefm(j)
      end if
      select case (management_data%irrsc(j))
      case (3)  ! Shallow aquifer source
        do k = source_first, source_last
          if (topology_data%hru_sub(k) == management_data%irrno(j)) then
            cnv = 0.
            vmma = 0.
            cnv = topology_data%hru_ha(k) * 10.
            if (vmms > 0.01) vmma = vol * (water_state_data%shallst(k) * cnv / vmms)
            vmma = vmma / cnv
            water_state_data%shallst(k) = water_state_data%shallst(k) - vmma
            if (water_state_data%shallst(k) < 0.) then
              vmma = vmma + water_state_data%shallst(k)
              water_state_data%shallst(k) = 0.
            end if
            management_data%shallirr(k) = management_data%shallirr(k) + vmma
          end if
        end do

      case (4)  ! Deep aquifer source
        do k = source_first, source_last
          if (topology_data%hru_sub(k) == management_data%irrno(j)) then
            cnv = 0.
            vmma = 0.
            cnv = topology_data%hru_ha(k) * 10.
            if (vmmd > 0.01) vmma = vol * (water_state_data%deepst(k) * cnv / vmmd)
            vmma = vmma / cnv
            water_state_data%deepst(k) = water_state_data%deepst(k) - vmma
            if (water_state_data%deepst(k) < 0.) then
              vmma = vmma + water_state_data%deepst(k)
              water_state_data%deepst(k) = 0.
            end if
            management_data%deepirr(k) = management_data%deepirr(k) + vmma
          end if
        end do
      end select

      ! Advance irrigate operation number
      management_data%nirr(j) = management_data%nirr(j) + 1

    end if

    return
  end subroutine irrsub
end module swat_irrsub_kernel
