module swat_autoirr_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_irrigate_kernel, only: irrigate
  use parm, only: control_data, hydrology_data, indices_data, management_data, nitrogen_data, &
    & phosphorus_data, plant_data, soil_data, topology_data, water_state_data, weather_data
  implicit none
  private
  public :: autoirr
contains

  subroutine autoirr

    !> @brief This subroutine performs the auto-irrigation operation
    !!
    !! @param[in] weather_data%aird(:)
    !!     amount of water applied to HRU on current day (units: mm H2O)
    !! @param[in] management_data%auto_wstr(:)
    !!     water stress threshold that triggers irrigation (units: none or mm)
    !! @param[in,out] water_state_data%deepst(:)
    !!     depth of water in deep aquifer (units: mm H2O)
    !! @param[in] topology_data%hru_sub(:)
    !!     subbasin in which HRU is located
    !! @param[in] plant_data%wstrs_id(:)
    !!     water stress identifier: 1 plant water demand 2 soil water deficit
    !! @param[in] indices_data%ihru
    !!     HRU number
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
    !! @param[in,out] water_state_data%shallst(:)
    !!     depth of water in shallow aquifer (units: mm H2O)
    !! @param[in] soil_data%sol_sumfc(:)
    !!     amount of water held in the soil profile at field capacity (units: mm H2O)
    !! @param[in] water_state_data%sol_sw(:)
    !!     amount of water stored in soil profile on any given day (units: mm H2O)
    !! @param[in] plant_data%strsw(:)
    !!     fraction of potential plant growth achieved on the day where the reduction is caused by
    !!     water stress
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
    !! - vmmd: total amount of water in subbasin deep aquifer (units: m^3 H2O)
    !! - vmms: total amount of water in subbasin shallow aquifer (units: m^3 H2O)
    !! - vol: volume of water applied to HRU (units: mm H2O)
    !! @par Called routines
    !! - Intrinsic: Min
    !! - SWAT: irrigate
    !!


    ! Local variables
    integer(int64) :: j, k, source_first, source_last
    real(real64) :: vmma, vmm, cnv, vol, vmms, vmmd

    j = indices_data%ihru

    if ((plant_data%wstrs_id(j) == 3) .or. &
      (plant_data%wstrs_id(j) == 1 .and. plant_data%strsw(j) < management_data%auto_wstr(j)) .or. &
      (plant_data%wstrs_id(j)==2.and.soil_data%sol_sumfc(j)-water_state_data%sol_sw(j)>management_data%auto_wstr(j))) then
      ! Check minimum days between irrigation
      if (management_data%irr_daymin(j) /= management_data%irr_daycur(j)) then
        management_data%irr_daycur(j) = management_data%irr_daycur(j) + 1
      else
        management_data%irr_daycur(j) = 1

        ! Determine available amount of water in source
        ! Ie upper limit on water removal on day
        vmma = 0.
        vmms = 0.
        vmmd = 0.
        vmm = 0.
        select case (management_data%irrsc(j))
        case (3)  ! Shallow aquifer source
          k = management_data%irrno(j)
          if (k >= 1 .and. k <= topology_data%nhru) then
            cnv = topology_data%hru_ha(k) * 10.
            vmma = vmma + water_state_data%shallst(k) * cnv
          end if
          vmms = vmma
          cnv = 0.
          cnv = topology_data%hru_ha(j) * 10.
          vmma = vmma / cnv
          vmm = min(soil_data%sol_sumfc(j), vmma)

        case (4)  ! Deep aquifer source
          k = management_data%irrno(j)
          if (k >= 1 .and. k <= topology_data%nhru) then
            cnv = topology_data%hru_ha(k) * 10.
            vmma = vmma + water_state_data%deepst(k) * cnv
          end if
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
          vmm = min(vmm, management_data%irr_mx(j))
          hydrology_data%sq_rto = management_data%irr_asq(j)
          call irrigate(j, vmm)

          ! Subtract irrigation from shallow or deep aquifer
          vol = 0.
          cnv = 0.
          cnv = topology_data%hru_ha(j) * 10.
          vol = weather_data%aird(j) * cnv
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
                vmma = 0.
                cnv = topology_data%hru_ha(k) * 10.
                if (vmms > 1.e-4) then
                  vmma = vol * (water_state_data%shallst(k) * cnv / vmms)
                end if
                vmma = vmma / cnv
                vmma = vmma / management_data%irr_eff(j)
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
                if (vmmd>1.e-4) vmma = vol * (water_state_data%deepst(k) * cnv / vmmd)
                vmma = vmma / cnv
                vmma = vmma / management_data%irr_eff(k)
                water_state_data%deepst(k) = water_state_data%deepst(k) - vmma
                if (water_state_data%deepst(k) < 0.) then
                  vmma = vmma + water_state_data%deepst(k)
                  water_state_data%deepst(k) = 0.
                end if
                management_data%deepirr(k) = management_data%deepirr(k) + vmma
              end if
            end do
          end select

          if (management_data%imgt == 1) then
            write (143, 1000) topology_data%subnum(j), topology_data%hruno(j), control_data%iyr, indices_data%i_mo, control_data%iida, &
              topology_data%hru_km(j), "         ",  " AUTOIRR", plant_data%phubase(j), plant_data%phuacc(j) &
              , water_state_data%sol_sw(j), plant_data%bio_ms(j), plant_data%sol_rsd(1, j), nitrogen_data%sol_sumno3(j) &
              , phosphorus_data%sol_sumsolp(j), weather_data%aird(j) &
              , management_data%irrsc(j), management_data%irrno(j)
          end if

        end if
      end if
    end if

    1000 format (a5, 1x, a4, 3i6, 1x, e10.5, 1x, 2a15, 7f10.2, 10x, f10.2, 70x, i10, &
      10x, i10)

    return
  end subroutine autoirr
end module swat_autoirr_kernel
