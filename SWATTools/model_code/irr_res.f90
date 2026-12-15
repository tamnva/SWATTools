module swat_irr_res_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_irrigate_kernel, only: irrigate
  use parm, only: control_data, hydrology_data, indices_data, management_data, nitrogen_data, &
    & phosphorus_data, plant_data, soil_data, topology_data, water_state_data, weather_data
  implicit none
  private
  public :: irr_res
contains

  subroutine irr_res

    !> @brief This subroutine performs the irrigation operation when the water
    !!
    !! @details
    !! Source is a reservoir
    !! @param[in] weather_data%aird(:)
    !!     amount of water applied to HRU on current day (units: mm H2O)
    !! @param[in] management_data%auto_wstr(:)
    !!     water stress factor which triggers auto irrigation (units: none or mm)
    !! @param[in] control_data%iida
    !!     day being simulated (current julian date) (units: julian date)
    !! @param[in] plant_data%wstrs_id(:)
    !!     water stress identifier: 1 plant water demand 2 soil water deficit flag |1 = manual 2 =
    !!     auto
    !! @param[in] topology_data%inum1
    !!     reservoir number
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
    !! @param[in] topology_data%nair(:)
    !!     sequence number of auto-irrigation application within the year
    !! @param[in] topology_data%nhru
    !!     number of HRUs in watershed
    !! @param[in,out] management_data%nirr(:)
    !!     sequence number of irrigation application within the year
    !! @param[in] management_data%nro(:)
    !!     sequence number of year in rotation
    !! @param[in] plant_data%phuacc(:)
    !!     fraction of plant heat units accumulated
    !! @param[in,out] water_state_data%pot_vol(:)
    !!     current volume of water stored in the depression/impounded area (units: m**3 H2O)
    !! @param[in,out] water_state_data%res_vol(:)
    !!     reservoir volume (units: m**3)
    !! @param[in] soil_data%sol_sumfc(:)
    !!     amount of water held in the soil profile at field capacity (units: mm H2O)
    !! @param[in] water_state_data%sol_sw(:)
    !!     amount of water stored in soil profile on any given day (units: mm H2O)
    !! @param[in] plant_data%strsw(:)
    !!     fraction of potential plant growth achieved on the day where the reduction is caused by
    !!     water stress
    !! @par Local definitions
    !! - cnv: conversion factor (mm => m^3)
    !! - flag: irrigation flag: 0 no irrigation operation on current day 1 scheduled irrigation 2
    !! - flag: auto irrigation
    !! - jres: reservoir number
    !! - k: HRU number
    !! - vmm: depth of irrigation water over HRU (units: mm H2O)
    !! - vmxi: amount of water specified in irrigation operation (units: mm H2O)
    !! - vol: volume of water applied in irrigation operation (units: m^3 H2O)
    !! @par Called routines
    !! - Intrinsic: abs, Min
    !! - SWAT: irrigate
    !!


    ! Local variables
    integer(int64) :: jres, k, flag
    real(real64) :: cnv, vmm, vol, vmxi

    jres = topology_data%inum1

    do k = 1, topology_data%nhru
      if (management_data%irrsc(k) == 2 .and. management_data%irrno(k) == jres) then

        ! Check for timing of irrigation operation
        flag = management_data%irr_flag(k)
        if (management_data%auto_wstr(k) > 0.) then
          if (plant_data%wstrs_id(k) == 1 .and. plant_data%strsw(k) < management_data%auto_wstr(k)) flag = 2
          if (plant_data%wstrs_id(k) == 2 .and. soil_data%sol_sumfc(k) - water_state_data%sol_sw(k) > &
            management_data%auto_wstr(k)) flag = 2
        end if

        if (flag == 1) then
          hydrology_data%sq_rto = management_data%irrsq(k)
          management_data%irrsc(k) = management_data%irr_sc(k)
          management_data%irrno(k) = management_data%irr_no(k)
        else
          hydrology_data%sq_rto = management_data%irr_asq(k)
          management_data%irrsc(k) = management_data%irr_sca(k)
          management_data%irrno(k) = management_data%irr_noa(k)
        end if

        if (flag > 0) then
          cnv = 0.
          cnv = topology_data%hru_ha(k) * 10.

          ! Compute maximum amount of water available for irrigation
          ! From reach
          vmm = 0.
          vmm = water_state_data%res_vol(jres) / cnv

          ! Check available against set amount in scheduled operation
          if (flag == 1) then
            vmxi = 0.
            vmxi = management_data%irramt(k)
            if (vmxi < 1.e-6) vmxi = soil_data%sol_sumfc(k)
            if (vmm > vmxi) vmm = vmxi
          end if
          if (flag == 2) then
            vmxi = 0.
            vmxi = management_data%irr_mx(k)
            if (vmm > vmxi) vmm = vmxi
          end if

          if (vmm > 0.) then
            vol = vmm * cnv

            call irrigate(k, vmm)

            management_data%irramt(k) = vmm
            if (management_data%imgt == 1) then
              write (143, 1000) topology_data%subnum(k), topology_data%hruno(k), control_data%iyr, indices_data%i_mo, control_data%iida, &
                topology_data%hru_km(k), "         ",  " AUTOIRR", plant_data%phubase(k), plant_data%phuacc(k), &
                water_state_data%sol_sw(k), plant_data%bio_ms(k), plant_data%sol_rsd(1, k), nitrogen_data%sol_sumno3(k), &
                phosphorus_data%sol_sumsolp(k), weather_data%aird(k), management_data%irrsc(k), management_data%irrno(k)
              1000 format (a5, 1x, a4, 3i6, 1x, e10.5, 1x, 2a15, 7f10.2, 10x, f10.2, 70x, &
                i10, 10x, i10)
            end if
            ! Subtract irrigation from reservoir volume
            if (hydrology_data%pot_fr(k) > 1.e-6) then
              vol = 0.
              vol = weather_data%aird(k) * cnv
            end if
            vol = vol / management_data%irr_eff(k)  ! BN inserted to account for irr. efficiency
            water_state_data%res_vol(jres) = water_state_data%res_vol(jres) - vol
            if (water_state_data%res_vol(jres) < 0.) water_state_data%res_vol(jres) = 0.

            ! Advance irrigation operation number
            if (flag == 1) then
              management_data%nirr(k) = management_data%nirr(k) + 1
            end if

          end if
        end if
      end if
    end do

    return
  end subroutine irr_res
end module swat_irr_res_kernel
