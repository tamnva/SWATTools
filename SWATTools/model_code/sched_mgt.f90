module swat_sched_mgt_kernel
use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_apply_kernel, only: apply
  use swat_burnop_kernel, only: burnop
  use swat_fert_kernel, only: fert
  use swat_graze_kernel, only: graze
  use swat_harvestop_kernel, only: harvestop
  use swat_harvkillop_kernel, only: harvkillop
  use swat_irrsub_kernel, only: irrsub
  use swat_killop_kernel, only: killop
  use swat_newtillmix_kernel, only: newtillmix
  use swat_plantop_kernel, only: plantop
  use parm, only: control_data, indices_data, management_data, nitrogen_data, pesticide_data, &
    & phosphorus_data, plant_data, salinity_data, topology_data, water_state_data
  implicit none
  private
  public :: sched_mgt
contains

  subroutine sched_mgt

    !> @brief Routine purpose.
    !!
    !! @par Local definitions
    !! - management_data%auto_eff(:): fertilizer application efficiency calculated as the amount of
    !! - management_data%auto_eff(:): N applied divided by the amount of N removed at harvest
    !! - management_data%auto_eff(:): pesticide_data%icpst |icpst = 0 do not apply = 1 application
    !! - management_data%auto_eff(:): period
    !! - pesticide_data%ipst_freq: number of days between applications (units: days)
    !! - pesticide_data%iday_pest: current day between applications (units: day)
    !! - pesticide_data%ndcpst: current day within the application period (units: day)
    !! - management_data%irramt(:): depth of irrigation water applied to HRU (units: mm H20)
    !! - salinity_data%irrsalt(:): concentration of salt in irrigation water (units: mg/kg)
    !!

    ! Local variables
    integer(int64) :: igrow, j, ncrp
    real(real64) :: biomass, fr_curb, husc

    j = indices_data%ihru

    select case (management_data%mgtop(management_data%nop(j), j))

    case (1)  ! Plant operation
      plant_data%igro(j) = 1
      plant_data%lai_init = management_data%mgt5op(management_data%nop(j), j)
      plant_data%bio_init = management_data%mgt6op(management_data%nop(j), j)
      plant_data%hi_targ(j) = management_data%mgt7op(management_data%nop(j), j)
      plant_data%bio_targ(j) = management_data%mgt8op(management_data%nop(j), j) * 1000.
      plant_data%cnop = management_data%mgt9op(management_data%nop(j), j)
      management_data%curyr_mat(j) = management_data%mgt3iop(management_data%nop(j), j)
      if (management_data%curyr_mat(j) == 0) plant_data%igrotree(j) = 1

      plant_data%idplt(j) = management_data%mgt1iop(management_data%nop(j), j)

      if (management_data%mgt4op(management_data%nop(j), j) < 700.) management_data%mgt4op(management_data%nop(j), j) = 1700.
      plant_data%phu_plt(j) = management_data%mgt4op(management_data%nop(j), j)

      call plantop()

      if (management_data%imgt == 1) then
        write (143, 1000) topology_data%subnum(j), topology_data%hruno(j), control_data%iyr, indices_data%i_mo, control_data%iida, &
          topology_data%hru_km(j), plant_data%cpnm(plant_data%idplt(j))," PLANT", plant_data%phubase(j), plant_data%phuacc(j), &
          water_state_data%sol_sw(j), plant_data%bio_ms(j), plant_data%sol_rsd(1, j), nitrogen_data%sol_sumno3(j), &
          phosphorus_data%sol_sumsolp(j)
      end if

    case (18)  ! Monsoon planting for tropical growth
      plant_data%igro(j) = 1
      plant_data%lai_init = management_data%mgt5op(management_data%nop(j), j)
      plant_data%bio_init = management_data%mgt6op(management_data%nop(j), j)
      plant_data%ppet(j)%trop = 1
      plant_data%ppet(j)%trig = management_data%mgt7op(management_data%nop(j), j)
      plant_data%bio_targ(j) = management_data%mgt8op(management_data%nop(j), j) * 1000.
      plant_data%cnop = management_data%mgt9op(management_data%nop(j), j)
      plant_data%ppet(j)%ndays_mon = management_data%mgt2iop(management_data%nop(j), j)
      plant_data%ppet(j)%peren = management_data%mgt3iop(management_data%nop(j), j)
      if (management_data%curyr_mat(j) == 0) plant_data%igrotree(j) = 1

      plant_data%idplt(j) = management_data%mgt1iop(management_data%nop(j), j)
      plant_data%ppet(j)%mon_seas = 1
      plant_data%ppet(j)%curday_mon = 0

      if (management_data%mgt4op(management_data%nop(j), j) < 700.) management_data%mgt4op(management_data%nop(j), j) = 1700.
      plant_data%phu_plt(j) = management_data%mgt4op(management_data%nop(j), j)

    case (19)  ! Reset phenology during monsoon season for tropical perennial growth
      plant_data%ppet(j)%mon_seas = 1
      plant_data%ppet(j)%trop = 1
      plant_data%ppet(j)%peren = management_data%mgt3iop(management_data%nop(j), j)
      plant_data%ppet(j)%curday_mon = 0
      plant_data%ppet(j)%trig = management_data%mgt7op(management_data%nop(j), j)
      plant_data%ppet(j)%ndays_mon = management_data%mgt2iop(management_data%nop(j), j)

    case (2)  ! Irrigation operation
      management_data%irr_sc(indices_data%ihru) = management_data%mgt2iop(management_data%nop(j), j)  ! NUBZ
      management_data%irr_no(indices_data%ihru) = management_data%mgt10iop(management_data%nop(j), j)
      management_data%irramt(indices_data%ihru) = management_data%mgt4op(management_data%nop(j), j)
      salinity_data%irrsalt(indices_data%ihru) = management_data%mgt5op(management_data%nop(j), j)
      management_data%irrefm(indices_data%ihru) = management_data%mgt6op(management_data%nop(j), j)
      management_data%irrsq(indices_data%ihru) = management_data%mgt7op(management_data%nop(j), j)
      management_data%irr_flag(indices_data%ihru) = 1

      if (management_data%irrefm(indices_data%ihru) < 1.e-6) management_data%irrefm(indices_data%ihru)=1.0
      if (management_data%irr_sc(j) <= 0) management_data%irr_sc(j) = management_data%irrsc(j)
      if (management_data%irr_no(j) <= 0) management_data%irr_no(j) = management_data%irrno(j)
      if (management_data%irr_no(j) <= 0) management_data%irr_no(j) = topology_data%hru_sub(j)
      if (management_data%irr_sc(indices_data%ihru) > 2) then  ! Reach and res flag ??
        call irrsub()
      end if

      if (management_data%imgt ==1) then
        write (143, 1002) topology_data%subnum(j), topology_data%hruno(j), control_data%iyr, indices_data%i_mo, &
          control_data%iida, topology_data%hru_km(j), "        ", &
          "IRRIGATE", plant_data%phubase(j), plant_data%phuacc(j), water_state_data%sol_sw(j), plant_data%bio_ms(j), &
          plant_data%sol_rsd(1, j), nitrogen_data%sol_sumno3(j), phosphorus_data%sol_sumsolp(j), management_data%irramt(j), &
          management_data%irr_sc(j), management_data%irr_no(j)
        1002 format (a5, 1x, a4, 3i6, 1x, e10.5, 1x, 2a15, 7f10.2, 10x, f10.2, 70x, 2i7)

      end if

    case (3)  ! Fertilizer operation
      management_data%ifrttyp = management_data%mgt1iop(management_data%nop(j), j)
      management_data%frt_kg = management_data%mgt4op(management_data%nop(j), j)
      management_data%frt_surface = management_data%mgt5op(management_data%nop(j), j)
      if (management_data%frt_surface <= 1.e-6) management_data%frt_surface = 0.2

      call fert()

      if (management_data%imgt ==1) then
        write (143, 1004) topology_data%subnum(j), topology_data%hruno(j), control_data%iyr, indices_data%i_mo, control_data%iida, &
          topology_data%hru_km(j), management_data%fertnm(management_data%ifrttyp), &
          "   FERT", plant_data%phubase(j), plant_data%phuacc(j), water_state_data%sol_sw(j), plant_data%bio_ms(j), &
          plant_data%sol_rsd(1, j), nitrogen_data%sol_sumno3(j), phosphorus_data%sol_sumsolp(j), management_data%frt_kg, &
          nitrogen_data%fertno3, nitrogen_data%fertnh3, nitrogen_data%fertorgn, phosphorus_data%fertsolp, phosphorus_data%fertorgp
        1004 format (a5, 1x, a4, 3i6, 1x, e10.5, 1x, 2a15, 7f10.2, 20x, f10.2, 10x, 5f10.2)
      end if

    case (4)  ! Pesticide operation
      pesticide_data%hrupest(indices_data%ihru) = 1
      pesticide_data%ipest = management_data%mgt1iop(management_data%nop(j), j)
      pesticide_data%pst_kg = management_data%mgt4op(management_data%nop(j), j)
      pesticide_data%pst_dep = management_data%mgt5op(management_data%nop(j), j)

      call apply()

      if (management_data%imgt ==1) then
        write (143, 1004) topology_data%subnum(j), topology_data%hruno(j), control_data%iyr, indices_data%i_mo, control_data%iida, &
          topology_data%hru_km(j), pesticide_data%pname(pesticide_data%ipest), &
          "   PEST", plant_data%phubase(j), plant_data%phuacc(j), water_state_data%sol_sw(j), plant_data%bio_ms(j), &
          plant_data%sol_rsd(1, j), nitrogen_data%sol_sumno3(j), phosphorus_data%sol_sumsolp(j), pesticide_data%pst_kg
      end if

    case (5)  ! Harvest and kill operation
      plant_data%cnop = management_data%mgt4op(management_data%nop(j), j)
      plant_data%hi_ovr = management_data%mgt5op(management_data%nop(j), j)
      plant_data%frac_harvk = management_data%mgt6op(management_data%nop(j), j)
      biomass = plant_data%bio_ms(j)

      call harvkillop()

      if (management_data%imgt ==1) then
        write (143, 1001) topology_data%subnum(j), topology_data%hruno(j), control_data%iyr, indices_data%i_mo, control_data%iida, &
          topology_data%hru_km(j), plant_data%cpnm(plant_data%idplt(j)), &
          "HARV/KILL", plant_data%phubase(j), plant_data%phuacc(j), water_state_data%sol_sw(j), biomass, &
          plant_data%sol_rsd(1, j), nitrogen_data%sol_sumno3(j), phosphorus_data%sol_sumsolp(j), plant_data%yield, &
          plant_data%strsn_sum(j), plant_data%strsp_sum(j), plant_data%strstmp_sum(j), plant_data%strsw_sum(j), &
          plant_data%strsa_sum(j)
        ! 1001  format (a5,1x,a4,3i6,2a15,8f10.2,30x,11f10.2)
        1001 format (a5, 1x, a4, 3i6, 1x, e10.5, 1x, 2a15, 8f10.2, 30x, 5f10.2, 14x, &
          6f10.2)
      end if

      plant_data%phubase(j) = 0.
      plant_data%phuacc(j) = 0.

    case (6)  ! Tillage operation
      control_data%idtill = management_data%mgt1iop(management_data%nop(j), j)
      plant_data%cnop = management_data%mgt4op(management_data%nop(j), j)

      call newtillmix(j, 0.0d+00)

      if (management_data%imgt ==1) then
        write (143, 1003) topology_data%subnum(j), topology_data%hruno(j), control_data%iyr, indices_data%i_mo, control_data%iida, &
          topology_data%hru_km(j), management_data%tillnm(control_data%idtill), &
          "TILLAGE", plant_data%phubase(j), plant_data%phuacc(j), water_state_data%sol_sw(j), plant_data%bio_ms(j), &
          plant_data%sol_rsd(1, j), nitrogen_data%sol_sumno3(j), phosphorus_data%sol_sumsolp(j), management_data%effmix(control_data%idtill)
        1003 format (a5, 1x, a4, 3i6, 1x, e10.5, 1x, 2a15, 7f10.2, 30x, f10.2)
      end if

    case (7)  ! Harvest only operation
      plant_data%hi_bms = management_data%mgt5op(management_data%nop(j), j)
      plant_data%hi_rsd = management_data%mgt6op(management_data%nop(j), j)
      plant_data%harveff = management_data%mgt4op(management_data%nop(j), j)
      if (plant_data%harveff <= 0.) plant_data%harveff = 1.0
      call harvestop()

      if (management_data%imgt == 1) then
        write (143, 1001) topology_data%subnum(j), topology_data%hruno(j), control_data%iyr, indices_data%i_mo, control_data%iida, &
          topology_data%hru_km(j), plant_data%cpnm(plant_data%idplt(j)), &
          "HARVEST ONLY", plant_data%phubase(j), plant_data%phuacc(j), water_state_data%sol_sw(j), plant_data%bio_ms(j), &
          plant_data%sol_rsd(1, j), nitrogen_data%sol_sumno3(j), phosphorus_data%sol_sumsolp(j), plant_data%yield, &
          plant_data%strsn_sum(j), plant_data%strsp_sum(j), plant_data%strstmp_sum(j), plant_data%strsw_sum(j), &
          plant_data%strsa_sum(j), plant_data%yieldgrn, plant_data%yieldbms, plant_data%yieldtbr, plant_data%yieldrsd, &
          plant_data%yieldn, plant_data%yieldp
      end if

    case (8)  ! Kill operation
      call killop()

      if (management_data%imgt == 1) then
        write (143, 1000) topology_data%subnum(j), topology_data%hruno(j), control_data%iyr, indices_data%i_mo, control_data%iida, &
          topology_data%hru_km(j), "         ", &
          "    KILL", plant_data%phubase(j), plant_data%phuacc(j), water_state_data%sol_sw(j), plant_data%bio_ms(j), &
          plant_data%sol_rsd(1, j), nitrogen_data%sol_sumno3(j), phosphorus_data%sol_sumsolp(j)
      end if

      plant_data%phubase(j) = 0.
      plant_data%phuacc(j) = 0.

    case (9)  ! Grazing operation
      management_data%manure_id(j) = management_data%mgt2iop(management_data%nop(j), j)
      management_data%grz_days(j) = management_data%mgt1iop(management_data%nop(j), j)
      plant_data%bio_eat(j) = management_data%mgt4op(management_data%nop(j), j)
      plant_data%bio_trmp(j) = management_data%mgt5op(management_data%nop(j), j)
      management_data%manure_kg(j) = management_data%mgt6op(management_data%nop(j), j)
      management_data%ndeat(j) = 0
      management_data%igrz(j) = 1

      if (management_data%manure_kg(j) <= 0.) then
        management_data%manure_kg(j) = 0.95 * management_data%mgt4op(management_data%nop(j), j)
      end if
      call graze()

      if (management_data%imgt == 1) then
        write (143, 1005) topology_data%subnum(j), topology_data%hruno(j), control_data%iyr, indices_data%i_mo, control_data%iida, &
          topology_data%hru_km(j), "         ", &
          "   GRAZE", plant_data%phubase(j), plant_data%phuacc(j), water_state_data%sol_sw(j), plant_data%bio_ms(j), &
          plant_data%sol_rsd(1, j), nitrogen_data%sol_sumno3(j), phosphorus_data%sol_sumsolp(j), management_data%manure_kg(j)
        1005 format (a5, 1x, a4, 3i6, 1x, e10.5, 1x, 2a15, 7f10.2, 20x, f10.2)
      end if

    case (10)  ! Auto irrigation operation
      plant_data%wstrs_id(j) = management_data%mgt1iop(management_data%nop(j), j)
      management_data%auto_wstr(j) = management_data%mgt4op(management_data%nop(j), j)
      management_data%irr_eff(j) = management_data%mgt5op(management_data%nop(j), j)
      management_data%irr_mx(j) = management_data%mgt6op(management_data%nop(j), j)
      management_data%irr_asq(j) = management_data%mgt7op(management_data%nop(j), j)
      management_data%irr_sca(j) = management_data%mgt2iop(management_data%nop(j), j)
      management_data%irr_daymin(j) = management_data%mgt3iop(management_data%nop(j), j)
      management_data%irr_noa(j) = management_data%mgt10iop(management_data%nop(j), j)
      if (management_data%irr_noa(j) <= 0) management_data%irr_noa(j) = management_data%irrno(j)
      if (management_data%irr_noa(j) <= 0) management_data%irr_noa(j) = topology_data%hru_sub(j)
      if (plant_data%wstrs_id(j) <= 0) plant_data%wstrs_id(j) = 1
      if (management_data%irr_daymin(j) <= 0) management_data%irr_daymin(j) = 1
      management_data%irr_daycur(j) = management_data%irr_daymin(j)
      if (management_data%irr_eff(j) > 1.) management_data%irr_eff(j) = 0.
      if (management_data%irr_eff(j) == 0.) management_data%irr_eff(j) = 1.
      if (management_data%irr_mx(j) < 1.e-6) management_data%irr_mx(j) = 25.4
      if (management_data%irr_sca(j) <= 0) management_data%irr_sca(j) = management_data%irrsc(j)
      management_data%irra_flag(indices_data%ihru) = 1
      if (management_data%imgt ==1) then
        write (143, 1010) topology_data%subnum(j), topology_data%hruno(j), control_data%iyr, indices_data%i_mo, &
          control_data%iida, topology_data%hru_km(j), "        ", &
          "SCHED AUTOIRR", plant_data%phubase(j), plant_data%phuacc(j), water_state_data%sol_sw(j), plant_data%bio_ms(j), &
          plant_data%sol_rsd(1, j), nitrogen_data%sol_sumno3(j), phosphorus_data%sol_sumsolp(j)
        1010 format (a5, 1x, a4, 3i6, 1x, e10.5, 1x, 2a15, 7f10.2)
      end if

    case (11)  ! Auto fertilizer operation
      management_data%iafrttyp(j) = management_data%mgt1iop(management_data%nop(j), j)
      plant_data%nstress(j) = management_data%mgt2iop(management_data%nop(j), j)
      management_data%auto_nstrs(j) = management_data%mgt4op(management_data%nop(j), j)
      management_data%auto_napp(j) = management_data%mgt5op(management_data%nop(j), j)
      if (management_data%auto_napp(j) < 1.e-6) management_data%auto_napp(j) = 250.
      management_data%auto_nyr(j) = management_data%mgt6op(management_data%nop(j), j)
      if (management_data%auto_nyr(j) < 1.e-6) management_data%auto_nyr(j) = 350.
      management_data%auto_eff(j) = management_data%mgt7op(management_data%nop(j), j)
      if (management_data%auto_eff(j) <= 0.) management_data%auto_eff(j) = 1.3
      management_data%afrt_surface(j) = management_data%mgt8op(management_data%nop(j), j)
      if (management_data%afrt_surface(j) <= 1.e-6) management_data%afrt_surface(j) = .8
      ! Calculate tnylda for autofertilization
      ncrp = plant_data%idplt(j)
      if (plant_data%tnylda(j) < 1.e-6)plant_data%tnylda(j)=150.*plant_data%cnyld(ncrp)*plant_data%bio_e(ncrp)

    case (12)  ! Street sweeping (only if iurban=2)

      if (husc > 0.) then
        if (igrow == 1) then
          plant_data%phusw(indices_data%ihru) = husc
        else
          plant_data%phusw_nocrop(indices_data%ihru) = husc
        end if
      end if
      management_data%sweepeff = management_data%mgt4op(management_data%nop(j), j)
      fr_curb = management_data%mgt5op(management_data%nop(j), j)

      if (management_data%imgt == 1) then
        write (143, 1000) topology_data%subnum(j), topology_data%hruno(j), control_data%iyr, indices_data%i_mo, control_data%iida, &
          topology_data%hru_km(j), "         ", &
          "STREET SWEEP", plant_data%phubase(j), plant_data%phuacc(j), water_state_data%sol_sw(j), plant_data%bio_ms(j), &
          plant_data%sol_rsd(1, j), nitrogen_data%sol_sumno3(j), phosphorus_data%sol_sumsolp(j)
      end if

    case (13)  ! Release/impound water in rice fields
      management_data%imp_trig(j) = management_data%mgt1iop(management_data%nop(j), j)

      if (management_data%imgt == 1) then
        write (143, 1000) topology_data%subnum(j), topology_data%hruno(j), control_data%iyr, indices_data%i_mo, control_data%iida, &
          topology_data%hru_km(j), "         ","RELEASE/IMPOUND", plant_data%phubase(j), &
          plant_data%phuacc(j), water_state_data%sol_sw(j), plant_data%bio_ms(j), plant_data%sol_rsd(1, j), nitrogen_data%sol_sumno3(j), &
          phosphorus_data%sol_sumsolp(j)
      end if

    case (14)  ! Continuous fertilization operation
      management_data%fert_days(j) = management_data%mgt1iop(management_data%nop(j), j)
      management_data%cfrt_id(j) = management_data%mgt2iop(management_data%nop(j), j)
      management_data%ifrt_freq(j) = management_data%mgt3iop(management_data%nop(j), j)
      management_data%cfrt_kg(j) = management_data%mgt4op(management_data%nop(j), j)
      management_data%icfrt(j) = 1
      management_data%ndcfrt(j) = 1
      management_data%iday_fert(j) = management_data%ifrt_freq(j)

    case (15)  ! Continuous pesticide operation
      pesticide_data%cpst_id(j) = management_data%mgt1iop(management_data%nop(j), j)
      pesticide_data%pest_days(j) = management_data%mgt2iop(management_data%nop(j), j)
      pesticide_data%ipst_freq(j) = management_data%mgt3iop(management_data%nop(j), j)
      pesticide_data%cpst_kg(j) = management_data%mgt4op(management_data%nop(j), j)
      pesticide_data%icpst(j) = 1
      pesticide_data%ndcpst(j) = 0
      pesticide_data%iday_pest(j) = pesticide_data%ipst_freq(j)

    case (16)  ! Burning
      management_data%burn_frlb = management_data%mgt4op(management_data%nop(j), j)
      call burnop()
      if (management_data%imgt == 1) then
        write (143, 1000) topology_data%subnum(j), topology_data%hruno(j), control_data%iyr, indices_data%i_mo, control_data%iida, &
          topology_data%hru_km(j), "         ", &
          "      BURN", plant_data%phubase(j), plant_data%phuacc(j), water_state_data%sol_sw(j), plant_data%bio_ms(j), &
          plant_data%sol_rsd(1, j), nitrogen_data%sol_sumno3(j), phosphorus_data%sol_sumsolp(j)
      end if

    case (17)  ! Skip a year
      management_data%yr_skip(j) = 1

    end select

    if (management_data%mgtop(management_data%nop(j), j) /= 17) then
      management_data%nop(j) = management_data%nop(j) + 1
    end if

    if (management_data%nop(j) > management_data%nopmx(j)) then
      management_data%nop(j) = 1
    end if

    1000 format (a5, 1x, a4, 3i6, 1x, e10.5, 1x, 2a15, 19f10.2)
    return

  end subroutine sched_mgt
end module swat_sched_mgt_kernel
