module swat_surface_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_alph_kernel, only: alph
  use swat_canopyint_kernel, only: canopyint
  use swat_cfactor_kernel, only: cfactor
  use swat_crackflow_kernel, only: crackflow
  use swat_crackvol_kernel, only: crackvol
  use swat_dailycn_kernel, only: dailycn
  use swat_eiusle_kernel, only: eiusle
  use swat_ovr_sed_kernel, only: ovr_sed
  use swat_pkq_kernel, only: pkq
  use swat_snom_kernel, only: snom
  use swat_surfst_h2o_kernel, only: surfst_h2o
  use swat_tran_kernel, only: tran
  use swat_volq_kernel, only: volq
  use swat_ysed_kernel, only: ysed
  use parm, only: conservation_data, control_data, hydrology_data, indices_data, input_data, &
    & output_data, plant_data, soil_data, topology_data, water_flux_data, water_state_data, &
    & weather_data
  implicit none
  private
  public :: surface
contains

  subroutine surface

    !> @brief This subroutine models surface hydrology at any desired time step
    !!
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] hydrology_data%ovrlnd(:)
    !!     overland flow onto HRU from upstream routing unit (units: mm H2O)
    !! @param[in] hydrology_data%peakr
    !!     peak runoff rate (units: mm/hr)
    !! @param[in,out] weather_data%precipday
    !!     effective precipitation for the day in HRU (units: mm H2O)
    !! @param[in] water_flux_data%qday
    !!     surface runoff loading to main channel for day (units: mm H2O)
    !! @param[in] water_flux_data%surfq(:)
    !!     surface runoff generated in HRU during the day (units: mm H2O)
    !! @par Local definitions
    !! - j: HRU number
    !! @par Called routines
    !! - Intrinsic: Max
    !! - SWAT: canopyint, snom, crackvol, dailycn, volq, crackflow, surfst_h2o,
    !! - SWAT: alph, pkq, tran, eiusle, ysed
    !!

    ! Local variables
    integer(int64) :: ib, ii
    real(real64) :: hruirrday, lid_irr

    integer(int64) :: j, sb, kk
    real(real64) :: irfr, hruvirr, lid_cumirr

    j = indices_data%ihru
    sb = topology_data%hru_sub(j)
    lid_irr = 0.0_real64
    hruirrday = 0.
    conservation_data%irmmdt = 0.
    lid_cumirr=0.

    ! Compute canopy interception
    if (plant_data%idplt(j) > 0) then
      call canopyint()
    end if

    ! Compute snow melt
    call snom()

    ! Output by elevation band to output.snw
    if (output_data%isnow == 1) then
      write(115, 1010) indices_data%i, control_data%iyr, topology_data%subnum(j), topology_data%hruno(j), &
        (water_state_data%snoeb(ib, j), ib = 1, 10)
    end if

    if (output_data%isnow ==1) then
      write (116, 1010) indices_data%i, control_data%iyr, topology_data%subnum(j), topology_data%hruno(j), &
        (weather_data%tavband(ib, j), ib = 1, 10)
    end if

    ! Compute crack volume
    if (control_data%icrk == 1) call crackvol()

    ! Add overland flow from upstream routing unit
    weather_data%precipday = weather_data%precipday + hydrology_data%ovrlnd(j)
    if (control_data%nstep > 0) then
      do ii = 1, control_data%nstep
        weather_data%precipdt(ii+1) = weather_data%precipdt(ii+1) + hydrology_data%ovrlnd_dt(j, ii)
      end do
    end if

    ! Add irrigation from retention-irrigation ponds to soil water
    if (conservation_data%ri_luflg(j)==1) then
      irfr = topology_data%hru_km(j)* (1.-conservation_data%fimp(conservation_data%urblu(j))) / conservation_data%ri_subkm(sb)
      do ii=1, control_data%nstep
        ! Amount irrigated in hru
        hruvirr = conservation_data%ri_totpvol(ii) * irfr  ! M3
        conservation_data%irmmdt(ii) = hruvirr / (topology_data%hru_km(j) &
          * (1.- conservation_data%fimp(conservation_data%urblu(j))) * 1000.)  ! Mm/dt

        ! Add irrigated water to soil water content
        do kk=1, soil_data%sol_nly(j)
          if (conservation_data%irmmdt(ii)<soil_data%sol_ul(kk, j)-water_state_data%sol_st(kk, j)) then
            water_state_data%sol_st(kk, j) = water_state_data%sol_st(kk, j) + conservation_data%irmmdt(ii)
            exit
          else
            water_state_data%sol_st(kk, j) = soil_data%sol_ul(kk, j)
            conservation_data%irmmdt(ii) = conservation_data%irmmdt(ii) - (soil_data%sol_ul(kk, j)-water_state_data%sol_st(kk, j))
          end if
        end do

      end do
    end if

    ! Calculate subdaily curve number value
    call dailycn()

    ! Compute runoff - surfq in mm H2O
    call volq()
    ! Bmp adjustment
    water_flux_data%surfq(j) = water_flux_data%surfq(j) * conservation_data%bmp_flo(j)
    ! Adjust runoff for loss into crack volume
    if (water_flux_data%surfq(j) > 0. .and. control_data%icrk == 1) call crackflow()

    ! Water stored in urban LIDs drains if no rainfall occurs for 4 days. Jaehak 2021
    if (control_data%ievent>0 .and. conservation_data%urblu(j)>0) then
      do kk = 1, conservation_data%nlid(sb)
        if (conservation_data%lid_lunam(sb, kk)==input_data%urbname(conservation_data%urblu(j)).and.conservation_data%cs_onoff(sb, kk)==1) then  ! Cistern
          if (weather_data%hrnopcp(sb, kk) > 96) then  ! Four days
            lid_irr = 0.3 * conservation_data%cs_vol(sb, kk)  ! Assumming 30% of water storage of a cistern in a day, m3
          else
            lid_irr = 0.
          end if

          if (conservation_data%lid_str_last(j, 3) < lid_irr) then
            lid_irr = conservation_data%lid_str_last(j, 3)
            conservation_data%lid_str_last(j, 3) = 0.
          else
            conservation_data%lid_str_last(j, 3) = conservation_data%lid_str_last(j, 3) - lid_irr
          end if

          exit
        end if
      end do
    end if

    ! Add irrigation from cistern to top soil moisture content
    water_state_data%sol_st(1, j) = water_state_data%sol_st(1, j) + lid_irr / (topology_data%hru_ha(j) * 10.)

    water_flux_data%surfq(j) = water_flux_data%surfq(j) + water_flux_data%qird(j)
    water_flux_data%qird(j) = 0.

    ! Calculate amount of surface runoff reaching main channel during day
    ! (qday) and store the remainder
    call surfst_h2o()

    ! Calculate half-hour rainfall
    if (weather_data%precipday > 0.01) call alph(0_int64)

    if (water_flux_data%qday > 0.0001) then
      ! Compute peak rate - peakr in m3/s
      call pkq(0_int64)
    end if

    if (water_flux_data%qday > 0.0001 .and. hydrology_data%peakr > 0.) then
      ! Compute transmission losses for non-HUMUS datasets
      call tran()
      call eiusle()

      ! Calculate sediment erosion by rainfall and overland flow
      call ovr_sed()
    end if

    call cfactor()
    if (water_flux_data%surfq(j) > 1.e-6 .and. hydrology_data%peakr > 1.e-6) call ysed(0_int64)

    if (water_flux_data%qday < 0.) water_flux_data%qday = 0.

    1010 format (2(i4, 1x), a5, a4, 1x, 10f8.1)
    return
  end subroutine surface
end module swat_surface_kernel
