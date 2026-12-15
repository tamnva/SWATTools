module swat_rewind_init_kernel
use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_curno_kernel, only: curno
  use swat_gcycl_kernel, only: gcycl
  use swat_ttcoef_kernel, only: ttcoef
  use parm, only: bacteria_data, carbon_data, conservation_data, control_data, hydrology_data, &
    & indices_data, input_data, management_data, nitrogen_data, output_data, pesticide_data, &
    & phosphorus_data, plant_data, sediment_data, soil_data, topology_data, water_flux_data, &
    & water_quality_data, water_state_data, watershed_data, weather_data
  implicit none
  private
  public :: rewind_init
contains

  subroutine rewind_init

    !> @brief This subroutine reinitializes values for running different scenarios
    !!
    !!
    ! Local variables
    integer(int64) :: loop_index_idum
    integer(int64) :: j
    real(real64) :: orig_tnylda

    character (len=80) :: titldum
    integer(int64) :: ii

    ! Reset output arrays/variables
    management_data%aairr = 0.
    phosphorus_data%basminpf = 0.
    nitrogen_data%basno3f = 0.
    nitrogen_data%basorgnf = 0.
    phosphorus_data%basorgpf = 0.
    output_data%hruaao = 0.
    pesticide_data%hrupsta = 0.
    pesticide_data%hrupstm = 0.
    pesticide_data%hrupsty = 0.
    output_data%hruyro = 0.
    control_data%iskip = 0
    pesticide_data%wshd_pstdg = 0.
    output_data%rchaao = 0.
    output_data%rchyro = 0.
    input_data%resdata = 0.
    output_data%resouta = 0.
    output_data%resouty = 0.
    bacteria_data%sbactlchlp = 0.
    bacteria_data%sbactlchp = 0.
    bacteria_data%sbactrolp = 0.
    bacteria_data%sbactrop = 0.
    bacteria_data%sbactsedlp = 0.
    bacteria_data%sbactsedp = 0.
    bacteria_data%sdiegrolpq = 0.
    bacteria_data%sdiegrolps = 0.
    bacteria_data%sdiegropq = 0.
    bacteria_data%sdiegrops = 0.
    nitrogen_data%sno3up = 0.
    water_flux_data%spadyev = 0.
    water_flux_data%spadyo = 0.
    water_flux_data%spadyosp = 0.
    water_flux_data%spadyrfv = 0.
    water_flux_data%spadysp = 0.
    output_data%subaao = 0.
    output_data%subyro = 0.
    pesticide_data%wpstaao = 0.
    pesticide_data%wpstmono = 0.
    pesticide_data%wpstyro = 0.
    output_data%wshd_aamon = 0.
    nitrogen_data%wshd_dnit = 0.
    nitrogen_data%wshd_fixn = 0.
    phosphorus_data%wshd_fminp = 0.
    nitrogen_data%wshd_fnh3 = 0.
    nitrogen_data%wshd_fno3 = 0.
    nitrogen_data%wshd_forgn = 0.
    phosphorus_data%wshd_forgp = 0.
    nitrogen_data%wshd_ftotn = 0.
    phosphorus_data%wshd_ftotp = 0.
    nitrogen_data%wshd_hmn = 0.
    phosphorus_data%wshd_hmp = 0.
    nitrogen_data%wshd_nitn = 0.
    plant_data%wshd_nstrs = 0.
    phosphorus_data%wshd_pal = 0.
    phosphorus_data%wshd_pas = 0.
    phosphorus_data%wshd_plch = 0.
    phosphorus_data%wshd_pinlet = 0.
    phosphorus_data%wshd_ptile = 0.
    plant_data%wshd_pstrs = 0.
    plant_data%wshd_astrs = 0.
    phosphorus_data%wshd_pup = 0.
    nitrogen_data%wshd_raino3 = 0.
    nitrogen_data%wshd_rmn = 0.
    phosphorus_data%wshd_rmp = 0.
    nitrogen_data%wshd_rwn = 0.
    plant_data%wshd_tstrs = 0.
    nitrogen_data%wshd_voln = 0.
    plant_data%wshd_wstrs = 0.
    plant_data%wshd_yldn = 0.
    plant_data%wshd_yldp = 0.
    output_data%wshdaao = 0.
    output_data%wshdmono = 0.
    output_data%wshdyro = 0.
    output_data%wtraa = 0.
    output_data%wtryr = 0.
    control_data%fcstcnt = 0
    output_data%fcstaao = 0.

    watershed_data%wshd_sw = 0.
    watershed_data%wshd_sw = input_data%rvar_orig(1)
    watershed_data%wshd_pndv = 0.
    watershed_data%wshd_pndv = input_data%rvar_orig(2)
    watershed_data%wshd_resv = 0.
    watershed_data%wshd_resv = input_data%rvar_orig(3)
    sediment_data%wshd_ressed = 0.
    sediment_data%wshd_ressed = input_data%rvar_orig(4)

    ! Reset watershed variables
    control_data%iyr = 0
    control_data%iyr = input_data%ivar_orig(1)

    ! Summation/counter variables
    watershed_data%dtot = 0.0
    control_data%immo = 0
    control_data%ndmo = 0

    ! Weather variables
    weather_data%ffcst = 0
    weather_data%ifirstpcp = 1
    weather_data%ifirstt = 1
    control_data%ifirsth = 1
    control_data%ifirstpet = 1
    control_data%ifirsts = 1
    control_data%ifirstw = 1
    input_data%npcp = 1
    ! Weather variables changed during real time/forecast simulation
    weather_data%pcpsim = 0
    weather_data%pcpsim = input_data%ivar_orig(2)
    weather_data%tmpsim = 0
    weather_data%tmpsim = input_data%ivar_orig(3)
    weather_data%rhsim = 0
    weather_data%rhsim = input_data%ivar_orig(4)
    weather_data%slrsim = 0
    weather_data%slrsim = input_data%ivar_orig(5)
    weather_data%wndsim = 0
    weather_data%wndsim = input_data%ivar_orig(6)
    weather_data%wgnold = 0.
    weather_data%tmpmx = 0.
    weather_data%tmpmx = weather_data%otmpmx
    weather_data%tmpmn = 0.
    weather_data%tmpmn = weather_data%otmpmn
    weather_data%tmpstdmn = 0.
    weather_data%tmpstdmn = weather_data%otmpstdmn
    weather_data%tmpstdmx = 0.
    weather_data%tmpstdmx = weather_data%otmpstdmx
    weather_data%pcp_stat = 0.
    weather_data%pcp_stat = weather_data%opcp_stat
    weather_data%pr_w = 0.
    weather_data%pr_w = weather_data%opr_w
    control_data%igen = 0
    control_data%igen = control_data%ogen

    ! HRU variables
    water_state_data%snoeb = 0.
    water_state_data%snoeb = water_state_data%orig_snoeb
    water_state_data%sno_hru = 0.
    water_state_data%sno_hru = water_state_data%orig_snohru
    weather_data%snotmp = 0.
    weather_data%snotmpeb = 0.
    weather_data%tmp_hi = 0.
    weather_data%tmp_lo = 0.
    weather_data%tmpavp = 0.

    plant_data%igro = 0
    plant_data%igro = plant_data%orig_igro
    plant_data%laiday = 0.
    plant_data%laiday = plant_data%orig_alai
    plant_data%cht = 0.
    water_state_data%canstor = 0.
    plant_data%pltfr_n = 0.
    plant_data%pltfr_p = 0.
    plant_data%plantn = 0.
    plant_data%plantp = 0.
    plant_data%bio_hv = 0.
    plant_data%bio_aahv = 0.
    plant_data%bio_ms = 0.
    plant_data%bio_ms = plant_data%orig_bioms
    plant_data%phuacc = 0.
    plant_data%phuacc = plant_data%orig_phuacc
    plant_data%phu_plt = 0.
    plant_data%phu_plt = plant_data%orig_phu
    plant_data%tnylda = 0.
    plant_data%tnylda = orig_tnylda
    plant_data%tnyld = 0.
    plant_data%yldkg = 0.
    plant_data%yldn = 0.
    plant_data%hvstiadj = 0.
    plant_data%laimxfr = 0.
    plant_data%olai = 0.
    plant_data%rwt = 0.
    plant_data%plt_et = 0.
    plant_data%plt_pet = 0.

    management_data%icfrt = 0
    management_data%icr = 1
    management_data%iday_fert = 0
    plant_data%idorm = 0
    management_data%igrz = 0
    management_data%irn = 0
    management_data%ncrops = 0
    management_data%ncut = 1
    management_data%ndcfrt = 0
    management_data%ntil = 1
    management_data%nro = 1
    management_data%ndeat = 0

    soil_data%sumix = 0.
    soil_data%sumix = soil_data%orig_sumix

    pesticide_data%plt_pst = 0.
    pesticide_data%plt_pst = pesticide_data%orig_pltpst
    pesticide_data%sol_pst = 0.
    pesticide_data%sol_pst = pesticide_data%orig_solpst
    nitrogen_data%sol_no3 = 0.
    nitrogen_data%sol_no3 = nitrogen_data%orig_solno3
    nitrogen_data%sol_nh3 = 0.
    nitrogen_data%sol_orgn = 0.
    nitrogen_data%sol_orgn = nitrogen_data%orig_solorgn
    ! Armen March 5, 2009
    carbon_data%sol_n = 0.
    carbon_data%sol_mn = 0.
    carbon_data%sol_mp = 0.
    carbon_data%sol_mc = 0.
    ! Armen March 5, 2009
    phosphorus_data%sol_orgp = 0.
    phosphorus_data%sol_orgp = phosphorus_data%orig_solorgp
    phosphorus_data%sol_solp = 0.
    phosphorus_data%sol_solp = phosphorus_data%orig_solsolp
    soil_data%sol_tmp = 0.
    soil_data%sol_tmp = soil_data%orig_soltmp
    plant_data%sol_rsd = 0.
    plant_data%sol_rsd = plant_data%orig_solrsd
    soil_data%sol_cov = 0.
    soil_data%sol_cov = soil_data%orig_solcov
    nitrogen_data%sol_fon = 0.
    nitrogen_data%sol_fon = nitrogen_data%orig_solfon
    phosphorus_data%sol_fop = 0.
    phosphorus_data%sol_fop = phosphorus_data%orig_solfop
    nitrogen_data%sol_aorgn = 0.
    nitrogen_data%sol_aorgn = nitrogen_data%orig_solaorgn
    phosphorus_data%sol_actp = 0.
    phosphorus_data%sol_actp = phosphorus_data%orig_solactp
    phosphorus_data%sol_stap = 0.
    phosphorus_data%sol_stap = phosphorus_data%orig_solstap
    water_state_data%sol_st = 0.
    water_state_data%sol_st = water_state_data%orig_solst
    water_state_data%sol_sw = 0.
    water_state_data%sol_sw = water_state_data%orig_solsw
    water_state_data%volcr = 0.
    water_state_data%volcr = water_state_data%orig_volcr
    water_state_data%bss = 0.
    hydrology_data%newrti = 0.
    pesticide_data%pst_lag = 0.
    water_state_data%surf_bs = 0.
    do j = 1, topology_data%nhru
      call curno(hydrology_data%cn2(j), j)
    end do
    bacteria_data%bactlp_plt = 0.
    bacteria_data%bactp_plt = 0.
    bacteria_data%bactlpq = 0.
    bacteria_data%bactlps = 0.
    bacteria_data%bactpq = 0.
    bacteria_data%bactps = 0.
    pesticide_data%wshd_pstap = 0.
    water_flux_data%rchrg = 0.
    management_data%swtrg = 0
    hydrology_data%cklsp = 0.
    hydrology_data%ovrlnd = 0.
    water_state_data%sci = 0.
    conservation_data%twash = 0.
    pesticide_data%zdb = 0.
    weather_data%aird = 0.

    water_flux_data%gw_q = 0.
    water_state_data%shallst = 0.
    water_state_data%shallst = water_state_data%orig_shallst
    water_state_data%deepst = 0.
    water_state_data%deepst = water_state_data%orig_deepst
    management_data%shallirr = 0.
    management_data%deepirr = 0.

    ! HRU impoundments
    water_state_data%pot_vol = 0.
    water_state_data%pot_vol = water_state_data%orig_potvol
    sediment_data%pot_sed = 0.
    sediment_data%pot_sed = sediment_data%orig_potsed
    nitrogen_data%pot_no3 = 0.
    nitrogen_data%pot_no3 = nitrogen_data%orig_potno3
    sediment_data%pot_san = sediment_data%orig_potsed * 0.
    sediment_data%pot_sil = sediment_data%orig_potsed * 1.
    sediment_data%pot_cla = sediment_data%orig_potsed * 0.
    sediment_data%pot_sag = sediment_data%orig_potsed * 0.
    sediment_data%pot_lag = sediment_data%orig_potsed * 0.
    water_flux_data%potflwi = 0.
    sediment_data%potsedi = 0.
    sediment_data%potsani = 0.
    sediment_data%potsili = 0.
    sediment_data%potclai = 0.
    sediment_data%potsagi = 0.
    sediment_data%potlagi = 0.

    water_state_data%pnd_vol = 0.
    water_state_data%pnd_vol = water_state_data%orig_pndvol
    sediment_data%pnd_sed = 0.
    sediment_data%pnd_sed = sediment_data%orig_pndsed
    sediment_data%pnd_san = sediment_data%orig_pndsed * 0.
    sediment_data%pnd_sil = sediment_data%orig_pndsed * 1.
    sediment_data%pnd_cla = sediment_data%orig_pndsed * 0.
    sediment_data%pnd_sag = sediment_data%orig_pndsed * 0.
    sediment_data%pnd_lag = sediment_data%orig_pndsed * 0.
    nitrogen_data%pnd_no3 = 0.
    nitrogen_data%pnd_no3 = nitrogen_data%orig_pndno3
    phosphorus_data%pnd_solp = 0.
    phosphorus_data%pnd_solp = phosphorus_data%orig_pndsolp
    nitrogen_data%pnd_orgn = 0.
    nitrogen_data%pnd_orgn = nitrogen_data%orig_pndorgn
    phosphorus_data%pnd_orgp = 0.
    phosphorus_data%pnd_orgp = phosphorus_data%orig_pndorgp
    water_quality_data%pnd_chla = 0.
    nitrogen_data%pnd_no3g = 0.
    nitrogen_data%pnd_no3s = 0.
    water_quality_data%pnd_seci = 0.
    sediment_data%pnd_psed = 0.
    phosphorus_data%pnd_solpg = 0.

    water_state_data%wet_vol = 0.
    water_state_data%wet_vol = water_state_data%orig_wetvol
    sediment_data%wet_sed = 0.
    sediment_data%wet_sed = sediment_data%orig_wetsed
    sediment_data%wet_san = sediment_data%orig_wetsed * 0.
    sediment_data%wet_sil = sediment_data%orig_wetsed * 1.
    sediment_data%wet_cla = sediment_data%orig_wetsed * 0.
    sediment_data%wet_sag = sediment_data%orig_wetsed * 0.
    sediment_data%wet_lag = sediment_data%orig_wetsed * 0.
    nitrogen_data%wet_no3 = 0.
    nitrogen_data%wet_no3 = nitrogen_data%orig_wetno3
    nitrogen_data%wet_orgn = 0.
    nitrogen_data%wet_orgn = nitrogen_data%orig_wetorgn
    phosphorus_data%wet_orgp = 0.
    phosphorus_data%wet_orgp = phosphorus_data%orig_wetorgp
    phosphorus_data%wet_solp = 0.
    phosphorus_data%wet_solp = phosphorus_data%orig_wetsolp
    water_quality_data%wet_chla = 0.
    nitrogen_data%wet_no3g = 0.
    nitrogen_data%wet_no3s = 0.
    water_quality_data%wet_seci = 0.
    sediment_data%wet_psed = 0.
    phosphorus_data%wet_solpg = 0.

    ! Reach variables
    hydrology_data%ch_d = 0.
    hydrology_data%ch_d = sediment_data%ch_di
    do j = 1, topology_data%nrch
      hydrology_data%ch_s(2, j) = 0.
      hydrology_data%ch_s(2, j) = hydrology_data%ch_si(j)
      hydrology_data%ch_w(2, j) = 0.
      hydrology_data%ch_w(2, j) = hydrology_data%ch_wi(j)
      call ttcoef(j)
    end do
    water_state_data%rchstor = 0.
    water_state_data%bankst = 0.
    hydrology_data%shyd = 0.
    water_flux_data%flwin = 0.
    water_flux_data%flwout = 0.
    pesticide_data%sedpst_conc = 0.
    pesticide_data%sedpst_conc = pesticide_data%orig_sedpstconc
    pesticide_data%chpst_conc = 0.
    nitrogen_data%ammonian = 0.
    water_quality_data%chlora = 0.
    phosphorus_data%disolvp = 0.
    nitrogen_data%nitraten = 0.
    nitrogen_data%nitriten = 0.
    nitrogen_data%organicn = 0.
    phosphorus_data%organicp = 0.
    sediment_data%sedst = 0.
    water_quality_data%algae = 0.
    water_quality_data%rch_cbod = 0.
    water_quality_data%rch_dox = 0.
    hydrology_data%varoute = 0.
    hydrology_data%hhvaroute = 0.

    ! Reservoir variables
    water_state_data%res_vol = 0.
    water_state_data%res_vol = water_state_data%orig_resvol
    sediment_data%res_sed = 0.
    sediment_data%res_sed = sediment_data%orig_ressed
    sediment_data%res_san = sediment_data%orig_ressed * 0.
    sediment_data%res_sil = sediment_data%orig_ressed * 1.
    sediment_data%res_cla = sediment_data%orig_ressed * 0.
    sediment_data%res_sag = sediment_data%orig_ressed * 0.
    sediment_data%res_lag = sediment_data%orig_ressed * 0.
    sediment_data%res_gra = 0.
    pesticide_data%lkpst_conc = 0.
    pesticide_data%lkpst_conc = pesticide_data%orig_lkpstconc
    pesticide_data%lkspst_conc = 0.
    pesticide_data%lkspst_conc = pesticide_data%orig_lkspstconc
    phosphorus_data%res_solp = 0.
    phosphorus_data%res_solp = phosphorus_data%orig_ressolp
    phosphorus_data%res_orgp = 0.
    phosphorus_data%res_orgp = phosphorus_data%orig_resorgp
    nitrogen_data%res_no3 = 0.
    nitrogen_data%res_no3 = nitrogen_data%orig_resno3
    nitrogen_data%res_no2 = 0.
    nitrogen_data%res_no2 = nitrogen_data%orig_resno2
    nitrogen_data%res_nh3 = 0.
    nitrogen_data%res_nh3 = nitrogen_data%orig_resnh3
    nitrogen_data%res_orgn = 0.
    nitrogen_data%res_orgn = nitrogen_data%orig_resorgn
    water_quality_data%res_chla = 0.
    water_quality_data%res_seci = 0.

    ! Reset random number generator seeds
    control_data%rndseed = 0
    control_data%rnd2 = 0.
    control_data%rnd3 = 0.
    control_data%rnd8 = 0.
    control_data%rnd9 = 0.
    call gcycl()

    ! Rewind daily/hourly files
    control_data%ifirsthr = 1
    control_data%ifirsta = 1
    control_data%ifirstr = 1

    ! Files listed in .fig
    do loop_index_idum = 1, topology_data%mhyd
      indices_data%idum = loop_index_idum
      topology_data%icode = 0
      topology_data%ihout = 0
      topology_data%inum1 = 0
      topology_data%inum2 = 0
      topology_data%inum3 = 0
      hydrology_data%rnum1 = 0.
      topology_data%inum4 = 0
      topology_data%icode = topology_data%icodes(loop_index_idum)
      topology_data%ihout = topology_data%ihouts(loop_index_idum)
      topology_data%inum1 = topology_data%inum1s(loop_index_idum)
      topology_data%inum2 = topology_data%inum2s(loop_index_idum)
      topology_data%inum3 = topology_data%inum3s(loop_index_idum)
      hydrology_data%rnum1 = hydrology_data%rnum1s(loop_index_idum)
      topology_data%inum4 = topology_data%inum4s(loop_index_idum)

      select case (topology_data%icode)
      case (6)  ! Rechour
        rewind (unit=200+topology_data%inum1)
        do ii = 1, 6
          read (200+topology_data%inum1, 5000) titldum
        end do
      case (10)  ! Recday
        rewind (unit=555+topology_data%inum1)
        do ii = 1, 6
          read (555+topology_data%inum1, 5000) titldum
        end do
        ! Case (14) !!saveconc
      case default
      end select
    end do
    indices_data%idum = loop_index_idum

    ! Weather files
    ! Precipitation
    do loop_index_idum = 1, weather_data%nrgage
      indices_data%idum = loop_index_idum
      if (input_data%rfile(loop_index_idum) /= '             ') then
        rewind (unit=100+loop_index_idum)
        do ii = 1, 4
          read (100+loop_index_idum, 5000) titldum
        end do
      end if
    end do
    indices_data%idum = loop_index_idum
    ! Temperature
    do loop_index_idum = 1, weather_data%ntgage
      indices_data%idum = loop_index_idum
      if (input_data%tfile(loop_index_idum) /= '             ') then
        rewind (unit=118+loop_index_idum)
        do ii = 1, 4
          read (118+loop_index_idum, 5000) titldum
        end do
      end if
    end do
    indices_data%idum = loop_index_idum
    ! Solar radiation
    if (input_data%slrfile /= '             ') then
      rewind (unit=137)
      read (137, 5000) titldum
    end if
    ! Relative humidity
    if (weather_data%rhfile /= '             ') then
      rewind (unit=138)
      read (138, 5000) titldum
    end if
    ! Wind speed
    if (weather_data%wndfile /= '             ') then
      rewind (unit=139)
      read (139, 5000) titldum
    end if
    ! PET
    if (input_data%petfile /= '             ') then
      rewind (unit=140)
      read (140, 5000) titldum
    end if

    ! Daily reservoir outflow file
    do loop_index_idum = 1, topology_data%nres
      indices_data%idum = loop_index_idum
      if (topology_data%iresco(loop_index_idum) == 3) then
        rewind (unit=350+loop_index_idum)
        read (350+loop_index_idum, 5000) titldum
      end if
    end do
    indices_data%idum = loop_index_idum

    return
    5000 format (a80)
  end subroutine rewind_init
end module swat_rewind_init_kernel
