module swat_zero2_kernel
use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: bacteria_data, conservation_data, control_data, hydrology_data, input_data, &
    & management_data, nitrogen_data, output_data, pesticide_data, phosphorus_data, plant_data, &
    & salinity_data, sediment_data, soil_data, topology_data, water_flux_data, water_quality_data, &
    & water_state_data, weather_data
  implicit none
  private
  public :: zero2
contains

  subroutine zero2

    !> @brief This subroutine zeros all array values
    !!
    !!
    ! Local variables
    integer(int64) :: irelease
    real(real64) :: fr_curb

    output_data%hrumono = 0.
    output_data%wtrmon = 0.
    output_data%submono = 0.
    output_data%rchmono = 0.
    output_data%resoutm = 0.
    plant_data%yldaa = 0.
    plant_data%bio_aams = 0.
    plant_data%lai_aamx = 0.

    management_data%aairr = 0.
    water_quality_data%algae = 0.
    nitrogen_data%anion_excl = 0.
    hydrology_data%alpha_bnk = 0.
    hydrology_data%alpha_bnke = 0.
    fr_curb = 0.
    bacteria_data%bactlpcnst = 0.
    bacteria_data%bactlpmon = 0.
    bacteria_data%bactlpq = 0.
    bacteria_data%bactlps = 0.
    bacteria_data%bactlpyr = 0.
    bacteria_data%bactpcnst = 0.
    bacteria_data%bactpmon = 0.
    bacteria_data%bactpq = 0.
    bacteria_data%bactps = 0.
    bacteria_data%bactpyr = 0.
    water_state_data%bankst = 0.
    plant_data%bio_aahv = 0.
    soil_data%biomix = 0.
    bacteria_data%bp1 = 0.
    bacteria_data%bp2 = 0.
    hydrology_data%br1 = 0.
    hydrology_data%br2 = 0.
    bacteria_data%bw1 = 0.
    bacteria_data%bw2 = 0.
    hydrology_data%ch_l1 = 0.
    sediment_data%ch_l2 = 0.
    hydrology_data%ch_revap = 0.
    water_quality_data%chlap = 0.
    water_quality_data%chlar = 0.
    water_quality_data%chlaw = 0.
    plant_data%cht = 0.
    hydrology_data%cklsp = 0.
    water_quality_data%cmtl1cnst = 0.
    water_quality_data%cmtl1mon = 0.
    water_quality_data%cmtl1yr = 0.
    water_quality_data%cmtl2cnst = 0.
    water_quality_data%cmtl2mon = 0.
    water_quality_data%cmtl2yr = 0.
    water_quality_data%cmtl3cnst = 0.
    water_quality_data%cmtl3mon = 0.
    water_quality_data%cmtl3yr = 0.
    soil_data%crdep = 0.
    weather_data%elevp = 0
    weather_data%elevt = 0
    nitrogen_data%erorgn = 0.
    phosphorus_data%erorgp = 0.
    conservation_data%fcimp = 0.
    input_data%flocnst = 0.
    hydrology_data%flowfr = 0.
    input_data%floyr = 0.
    water_flux_data%flwin = 0.
    water_flux_data%flwout = 0.
    bacteria_data%fsred = 0.
    phosphorus_data%gwminp = 0.
    nitrogen_data%gwno3 = 0.
    plant_data%harveff = 0.
    hydrology_data%hhvaroute = 0.
    topology_data%hru_sub = 0
    topology_data%hru1 = 0
    topology_data%hru_seq = 0
    topology_data%hrutot = 0
    plant_data%hvstiadj = 0.
    soil_data%hydgrp = ""
    topology_data%icanal = 0
    management_data%iflod1r = 0
    management_data%iflod2r = 0
    weather_data%ihgage = 0
    topology_data%ipnd1 = 0
    topology_data%ipnd2 = 0

    management_data%imp_trig = 0  ! Srini pothole
    nitrogen_data%pot_orgn = 0.
    phosphorus_data%pot_orgp = 0.
    phosphorus_data%pot_mps = 0.
    phosphorus_data%pot_mpa = 0.
    nitrogen_data%pot_no3 = 0.
    phosphorus_data%pot_solp = 0.
    water_flux_data%pot_evap = 0.
    water_flux_data%tile_out = 0.
    sediment_data%tile_sedo = 0.
    nitrogen_data%tile_no3o = 0.
    phosphorus_data%tile_solpo = 0.
    nitrogen_data%tile_orgno = 0.
    phosphorus_data%tile_orgpo = 0.
    phosphorus_data%tile_minpso = 0.
    phosphorus_data%tile_minpao = 0.

    irelease = 0
    management_data%imp_trig = 1
    topology_data%ires1 = 0
    topology_data%ires2 = 0
    topology_data%iresco = 0
    weather_data%isgage = 0
    weather_data%iwgage = 0
    control_data%iyres = 0
    plant_data%laimxfr = 0.
    hydrology_data%ldrain = 0
    pesticide_data%lkpst_conc = 0.
    pesticide_data%lkpst_koc = 0.
    pesticide_data%lkpst_mix = 0.
    pesticide_data%lkpst_rea = 0.
    pesticide_data%lkpst_rsp = 0.
    pesticide_data%lkpst_stl = 0.
    pesticide_data%lkpst_vol = 0.
    pesticide_data%lkspst_act = 0.
    pesticide_data%lkspst_bry = 0.
    pesticide_data%lkspst_conc = 0.
    pesticide_data%lkspst_rea = 0.
    phosphorus_data%minpcnst = 0.
    phosphorus_data%minpmon = 0.
    phosphorus_data%minpyr = 0.
    management_data%mores = 0
    management_data%ndeat = 0
    management_data%ndtargr = 0
    nitrogen_data%nh3cnst = 0.
    nitrogen_data%nh3mon = 0.
    nitrogen_data%nh3yr = 0.
    nitrogen_data%no2cnst = 0.
    nitrogen_data%no2mon = 0.
    nitrogen_data%no2yr = 0.
    nitrogen_data%no3cnst = 0.
    nitrogen_data%no3mon = 0.
    nitrogen_data%no3yr = 0.
    nitrogen_data%nsetlp = 0.
    nitrogen_data%nsetlr = 0.
    nitrogen_data%nsetlw = 0.
    hydrology_data%oflowmn = 0.
    hydrology_data%oflowmx = 0.
    hydrology_data%oflowmn_fps = 0.
    plant_data%olai = 0.
    nitrogen_data%orgncnst = 0.
    nitrogen_data%orgnmon = 0.
    nitrogen_data%orgnyr = 0.
    phosphorus_data%orgpcnst = 0.
    phosphorus_data%orgpmon = 0.
    phosphorus_data%orgpyr = 0.
    pesticide_data%orig_lkpstconc = 0.
    pesticide_data%orig_lkspstconc = 0.
    nitrogen_data%orig_pndno3 = 0.
    nitrogen_data%orig_pndorgn = 0.
    phosphorus_data%orig_pndorgp = 0.
    phosphorus_data%orig_pndsolp = 0.
    nitrogen_data%orig_resnh3 = 0.
    nitrogen_data%orig_resno2 = 0.
    nitrogen_data%orig_resno3 = 0.
    nitrogen_data%orig_resorgn = 0.
    phosphorus_data%orig_resorgp = 0.
    sediment_data%orig_ressed = 0.
    phosphorus_data%orig_ressolp = 0.
    water_state_data%orig_resvol = 0.
    water_state_data%orig_solst = 0.
    water_state_data%orig_solsw = 0.
    soil_data%orig_soltmp = 0.
    water_state_data%orig_volcr = 0.
    nitrogen_data%orig_wetno3 = 0.
    nitrogen_data%orig_wetorgn = 0.
    phosphorus_data%orig_wetorgp = 0.
    phosphorus_data%orig_wetsolp = 0.
    hydrology_data%ovrlnd = 0.
    weather_data%pcf = 1.
    hydrology_data%phi = 0.
    plant_data%plt_et = 0.
    plant_data%plt_pet = 0.
    plant_data%plantn = 0.
    plant_data%plantp = 0.
    plant_data%pltfr_n = 0.
    plant_data%pltfr_p = 0.
    water_quality_data%pnd_chla = 0.
    nitrogen_data%pnd_no3 = 0.
    nitrogen_data%pnd_no3g = 0.
    nitrogen_data%pnd_no3s = 0.
    nitrogen_data%pnd_orgn = 0.
    phosphorus_data%pnd_orgp = 0.
    water_quality_data%pnd_seci = 0.
    sediment_data%pnd_psed = 0.
    phosphorus_data%pnd_solp = 0.
    phosphorus_data%pnd_solpg = 0.
    water_state_data%pot_volx = 0.
    water_state_data%pot_volxmm = 0.
    water_flux_data%potflwi = 0.
    sediment_data%potsedi = 0.
    sediment_data%potsani = 0.
    sediment_data%potsili = 0.
    sediment_data%potclai = 0.
    sediment_data%potsagi = 0.
    sediment_data%potlagi = 0.

    phosphorus_data%psetlp = 0.
    phosphorus_data%psetlr = 0.
    phosphorus_data%psetlw = 0.
    water_state_data%rchstor = 0.
    bacteria_data%rch_bactp = 0.
    bacteria_data%rch_bactlp = 0.
    bacteria_data%res_bactlp = 0.
    bacteria_data%res_bactp = 0.
    water_quality_data%res_chla = 0.
    hydrology_data%res_esa = 0.
    water_state_data%res_evol = 0.
    hydrology_data%res_k = 0.
    nitrogen_data%res_nh3 = 0.
    nitrogen_data%res_no2 = 0.
    nitrogen_data%res_no3 = 0.
    sediment_data%res_nsed = 0.
    nitrogen_data%res_orgn = 0.
    phosphorus_data%res_orgp = 0.
    hydrology_data%res_out = 0.
    hydrology_data%res_psa = 0.
    water_state_data%res_pvol = 0.
    hydrology_data%res_rr = 0.
    water_quality_data%res_seci = 0.
    sediment_data%res_sed = 0.
    phosphorus_data%res_solp = 0.
    topology_data%res_sub = 0
    water_state_data%res_vol = 0.
    input_data%resdata = 0.
    control_data%rnd2 = 0.
    control_data%rnd3 = 0.
    control_data%rnd8 = 0.
    control_data%rnd9 = 0.
    control_data%rndseed = 0
    plant_data%rsdco_pl = 0.
    plant_data%rwt = 0.
    water_state_data%sci = 0.
    water_quality_data%seccip = 0.
    water_quality_data%seccir = 0.
    water_quality_data%secciw = 0.
    sediment_data%sed_stl = 0.
    sediment_data%sed_stlr = 0.
    sediment_data%sedcnst = 0.
    sediment_data%sedmon = 0.
    sediment_data%sedyr = 0.

    sediment_data%sedyld = 0.
    sediment_data%sanyld = 0.
    sediment_data%silyld = 0.
    sediment_data%clayld = 0.
    sediment_data%sagyld = 0.
    sediment_data%lagyld = 0.

    management_data%shallirr = 0.
    hydrology_data%shyd = 0.
    water_state_data%smx = 0.
    weather_data%snotmp = 0.
    weather_data%snotmpeb = 0.
    soil_data%sol_avbd = 0.
    soil_data%sol_avpor = 0.
    soil_data%sol_awc = 0.
    soil_data%sol_fc = 0.
    soil_data%sol_hk = 0.
    water_state_data%sol_st = 0.
    soil_data%sol_sumfc = 0.
    soil_data%sol_sumul = 0.
    water_state_data%sol_sw = 0.
    soil_data%sol_tmp = 0.
    soil_data%sol_ul = 0.
    soil_data%sol_wpmm = 0.
    hydrology_data%starg = 0.
    hydrology_data%starg_fps = 0.
    hydrology_data%sub_tc = 0.
    water_state_data%surf_bs = 0.
    weather_data%tmp_hi = 0.
    weather_data%tmp_lo = 0.
    weather_data%tmpavp = 0.
    conservation_data%twash = 0.
    conservation_data%urblu = 0
    input_data%urbname = ""
    sediment_data%usle_mult = 0.
    input_data%values = 0
    hydrology_data%varoute = 0.
    hydrology_data%vartran = 0.
    water_state_data%volcr = 0.
    weather_data%welev = 0.
    water_quality_data%wet_chla = 0.
    nitrogen_data%wet_no3 = 0.
    nitrogen_data%wet_no3g = 0.
    nitrogen_data%wet_no3s = 0.
    nitrogen_data%wet_orgn = 0.
    phosphorus_data%wet_orgp = 0.
    sediment_data%wet_psed = 0.
    water_quality_data%wet_seci = 0.
    phosphorus_data%wet_solp = 0.
    phosphorus_data%wet_solpg = 0.
    weather_data%wgnold = 0.
    weather_data%wlat = 0.
    pesticide_data%wpstaao = 0.
    pesticide_data%wpstmono = 0.
    pesticide_data%wpstyro = 0.
    hydrology_data%wrt = 0.
    pesticide_data%wshd_pstdg = 0.
    output_data%wshdaao = 0.
    output_data%wshdmono = 0.
    output_data%wshdyro = 0.
    output_data%wtraa = 0.
    output_data%wtryr = 0.
    hydrology_data%wupnd = 0.
    hydrology_data%wuresn = 0.
    hydrology_data%wurtnf = 0.
    plant_data%yldn = 0.
    pesticide_data%zdb = 0.

    ! **salt**
    salinity_data%bmp_salt = 0
    salinity_data%sub_salt = 0.
    ! **salt**

    ! MJW
    phosphorus_data%sol_p_model = 0

    conservation_data%bmp_flag = 0
    ! Surface
    conservation_data%bmp_flo = 1.  ! Surface Flow
    conservation_data%bmp_sed = 1.  ! Sediment
    conservation_data%bmp_pp = 1.  ! Particulate P
    conservation_data%bmp_sp = 1.  ! Soluble P
    conservation_data%bmp_pn =  1.  ! Particulate N
    conservation_data%bmp_sn = 1.  ! Soluble N
    conservation_data%bmp_bac = 1.  ! Bacteria
    ! Subsurface
    conservation_data%bmp_flos = 1.  ! Subsurface Flow
    conservation_data%bmp_seds = 1.  ! Sediment
    conservation_data%bmp_pps = 1.  ! Particulate P
    conservation_data%bmp_sps = 1.  ! Soluble P
    conservation_data%bmp_pns =  1.  ! Particulate N
    conservation_data%bmp_sns = 1.  ! Soluble N
    conservation_data%bmp_bacs = 1.  ! Bacteria
    ! Tile
    conservation_data%bmp_flot = 1.  ! Tile Flow
    conservation_data%bmp_sedt = 1.  ! Sediment
    conservation_data%bmp_ppt = 1.  ! Particulate P
    conservation_data%bmp_spt = 1.  ! Soluble P
    conservation_data%bmp_pnt =  1.  ! Particulate N
    conservation_data%bmp_snt = 1.  ! Soluble N
    conservation_data%bmp_bact = 1.  ! Bacteria

    conservation_data%ro_bmp_flag = 0  ! Flag to turn on or off user BMP

    ! Surface runoff removal efficiency
    conservation_data%ro_bmp_flo = 0.  ! Flow
    conservation_data%ro_bmp_sed = 0.  ! Sediment
    conservation_data%ro_bmp_pp = 0.  ! Particulate P
    conservation_data%ro_bmp_sp = 0.  ! Soluble P
    conservation_data%ro_bmp_pn = 0.  ! Particulate N
    conservation_data%ro_bmp_sn = 0.  ! Soluble N
    conservation_data%ro_bmp_bac = 0.  ! Bacteria
    ! Subsurface - lateral soil and groundwater
    conservation_data%ro_bmp_flos = 0.  ! Flow
    conservation_data%ro_bmp_seds = 0.  ! Sediment
    conservation_data%ro_bmp_pps = 0.  ! Particulate P
    conservation_data%ro_bmp_sps = 0.  ! Soluble P
    conservation_data%ro_bmp_pns = 0.  ! Particulate N
    conservation_data%ro_bmp_sns = 0.  ! Soluble N
    conservation_data%ro_bmp_bacs = 0.  ! Bacteria
    ! Tile flow removal efficiency
    conservation_data%ro_bmp_flot = 0.  ! Flow
    conservation_data%ro_bmp_sedt = 0.  ! Sediment
    conservation_data%ro_bmp_ppt = 0.  ! Particulate P
    conservation_data%ro_bmp_spt = 0.  ! Soluble P
    conservation_data%ro_bmp_pnt = 0.  ! Particulate N
    conservation_data%ro_bmp_snt = 0.  ! Soluble N
    conservation_data%ro_bmp_bact = 0.  ! Bacteria

    phosphorus_data%ssp_store = 0.
    phosphorus_data%psp_store = 0.
    management_data%a_days = 0
    management_data%b_days = 0
    phosphorus_data%sol_ph = 0
    phosphorus_data%sol_cal = 0
    plant_data%bio_init = 0
    plant_data%lai_init = 0

    return
  end subroutine zero2
end module swat_zero2_kernel
