module swat_zero1_kernel
use, intrinsic :: iso_fortran_env, only: real64
  use parm, only: bacteria_data, carbon_data, conservation_data, hydrology_data, input_data, &
    & management_data, nitrogen_data, output_data, pesticide_data, phosphorus_data, plant_data, &
    & sediment_data, septic_data, soil_data, topology_data, water_flux_data, water_quality_data, &
    & water_state_data, weather_data
  implicit none
  private
  public :: zero1
contains

  subroutine zero1

    !> @brief This subroutine initializes the values for some of the arrays
    !!
    !!
    ! Local variables
    real(real64) :: bio_fecal, grwat_veg, plq_rt, rsp_rt, sep_opt, silt, slg_rt, sub_dgra, sub_petco
    real(real64) :: vp

    ! Added for manure Armen Jan 2009
    carbon_data%sol_mc = 0.
    carbon_data%sol_mn = 0.
    carbon_data%sol_mp = 0.
    carbon_data%sol_n = 0.

    ! Added by zhang for CSWAT == 2

    carbon_data%sol_bmc = 0.
    carbon_data%sol_bmn = 0.
    carbon_data%sol_hsc = 0.
    carbon_data%sol_hsn = 0.
    carbon_data%sol_hpc = 0.
    carbon_data%sol_hpn = 0.
    carbon_data%sol_lm = 0.
    carbon_data%sol_lmc = 0.
    carbon_data%sol_lmn = 0.
    carbon_data%sol_ls = 0.
    carbon_data%sol_lsl = 0.
    carbon_data%sol_lsc = 0.
    carbon_data%sol_lsn = 0.
    carbon_data%sol_rnmn = 0.
    carbon_data%sol_lslc = 0.
    carbon_data%sol_lslnc = 0.
    carbon_data%sol_rspc = 0.
    carbon_data%sol_woc = 0.
    carbon_data%sol_won = 0.
    carbon_data%sol_hp = 0.
    carbon_data%sol_hs = 0.
    carbon_data%sol_bm = 0.
    ! Added by zhang for CSWAT == 2

    ! Septic changes 6/07/10  jaehak
    septic_data%bio_amn = 0.
    septic_data%bio_bod = 0.
    bacteria_data%fcoli = 0.
    septic_data%bio_ntr = 0.
    bio_fecal = 0.
    septic_data%bio_ntr = 0.
    septic_data%biom = 0.
    septic_data%rbiom = 0.
    septic_data%bz_perc = 0.
    septic_data%plqm = 0.
    septic_data%failyr = 0
    septic_data%qstemm = 0
    septic_data%i_sep = 0
    septic_data%percp = 0
    septic_data%sep_cap = 0
    septic_data%bz_area = 0
    ! Septic_data%isep_typ = 1
    septic_data%isep_typ = 0
    sep_opt= 1
    septic_data%sep_tsincefail = 0
    septic_data%isep_tfail = 0
    septic_data%coeff_bod_dc = 0
    septic_data%coeff_bod_conv = 0
    septic_data%coeff_fc1 = 0
    septic_data%coeff_fc2 = 0
    septic_data%coeff_fecal = 0
    septic_data%coeff_plq = 0
    septic_data%coeff_mrt = 0
    septic_data%coeff_rsp = 0
    septic_data%coeff_slg1 = 0
    septic_data%coeff_slg2 = 0
    septic_data%coeff_nitr = 0
    septic_data%coeff_denitr = 0
    septic_data%coeff_pdistrb = 0
    septic_data%coeff_psorpmax = 0
    septic_data%coeff_solpslp = 0
    septic_data%coeff_solpintc = 0
    septic_data%sptqs = 0
    septic_data%sptbodconcs = 0
    septic_data%spttssconcs = 0
    septic_data%spttnconcs = 0
    septic_data%sptnh4concs = 0
    septic_data%sptno3concs = 0
    septic_data%sptno2concs = 0
    septic_data%sptorgnconcs = 0
    septic_data%spttpconcs = 0
    septic_data%sptminps = 0
    septic_data%sptorgps = 0
    septic_data%sptfcolis = 0
    septic_data%bz_z = 0
    septic_data%bz_thk = 0
    septic_data%bio_bd = 0
    septic_data%isep_iyr = 0
    septic_data%isep_opt = 0
    septic_data%sep_strm_dist = 0
    septic_data%sep_den = 0
    ! Septic changes 6/07/10  jaehak

    conservation_data%cont_cn = 0.
    conservation_data%cont_p = 0.
    hydrology_data%dep_chan = 0.
    hydrology_data%drain_d = 0.
    hydrology_data%drain_t = 0.
    hydrology_data%drain_g = 0.
    hydrology_data%dr_sub = 0.
    conservation_data%filt_w = 0.
    output_data%fname = '             '  ! CB 8/24/09
    conservation_data%grwat_n = 0.
    conservation_data%grwat_i = 0.
    conservation_data%grwat_l = 0.
    conservation_data%grwat_w = 0.
    conservation_data%grwat_d = 0.
    grwat_veg = 0.
    conservation_data%gwati = 0.
    conservation_data%gwatn = 0.
    conservation_data%gwatl = 0.
    conservation_data%gwatw = 0.
    conservation_data%gwatd = 0.
    conservation_data%gwatveg = 0.
    weather_data%harg_petco = 0.  ! CB 8/24/09
    hydrology_data%hru_slp = 0.
    output_data%hruaao = 0.
    output_data%hruyro = 0.
    conservation_data%icont = 0
    management_data%ida_lup = 0  ! CB 8/24/09
    conservation_data%ifilt = 0
    conservation_data%ngrwat = 0
    management_data%nop = 1
    plant_data%orig_phu = 0.
    plant_data%orig_phuacc = 0.
    pesticide_data%orig_pltpst = 0.
    sediment_data%orig_pndsed = 0.
    water_state_data%orig_pndvol = 0.
    nitrogen_data%orig_potno3 = 0.
    sediment_data%orig_potsed = 0.
    water_state_data%orig_potvol = 0.
    pesticide_data%orig_sedpstconc = 0.
    water_state_data%orig_shallst = 0.
    water_state_data%orig_snoeb = 0.
    water_state_data%orig_snohru = 0.
    phosphorus_data%orig_solactp = 0.
    nitrogen_data%orig_solaorgn = 0.
    soil_data%orig_solcov = 0.
    nitrogen_data%orig_solfon = 0.
    phosphorus_data%orig_solfop = 0.
    nitrogen_data%orig_solno3 = 0.
    nitrogen_data%orig_solorgn = 0.
    phosphorus_data%orig_solorgp = 0.
    pesticide_data%orig_solpst = 0.
    plant_data%orig_solrsd = 0.
    phosphorus_data%orig_solsolp = 0.
    phosphorus_data%orig_solstap = 0.
    soil_data%orig_sumix = 0.
    ! Orig_tnylda = 0.
    sediment_data%orig_wetsed = 0.
    water_state_data%orig_wetvol = 0.
    weather_data%opcp_stat = 0.
    weather_data%opr_w = 0.
    weather_data%otmpmx = 0.
    weather_data%otmpmn = 0.
    weather_data%otmpstdmn = 0.
    weather_data%otmpstdmx = 0.
    weather_data%pcp_stat = 0.
    phosphorus_data%pperco_sub = 0.
    plant_data%phu_plt = 0.
    plant_data%phuacc = 0.
    plant_data%phug = 300.
    plant_data%phu_op = 0.
    plant_data%phutot = 0.
    weather_data%plaps = 0.
    ! Septic changes 1/29/09
    septic_data%plqm = 0.
    plq_rt = 0.
    ! Septic changes 1/29/09
    pesticide_data%plt_pst = 0.
    pesticide_data%pname = ""
    hydrology_data%pnd_esa = 0.
    water_state_data%pnd_evol = 0.
    hydrology_data%pnd_fr = 0.
    hydrology_data%pnd_k = 0.
    sediment_data%pnd_nsed = 0.
    hydrology_data%pnd_psa = 0.
    water_state_data%pnd_pvol = 0.
    sediment_data%pnd_sed = 0.

    sediment_data%pnd_san = 0.
    sediment_data%pnd_sil = 0.
    sediment_data%pnd_cla = 0.
    sediment_data%pnd_sag = 0.
    sediment_data%pnd_lag = 0.

    water_state_data%pnd_vol = 0.
    hydrology_data%pot_fr = 0.
    nitrogen_data%pot_no3 = 0.
    nitrogen_data%pot_no3l = 0.
    phosphorus_data%pot_solpl = 0.
    hydrology_data%pot_k = -1.
    sediment_data%pot_nsed = 0.
    sediment_data%pot_sed = 0.

    sediment_data%pot_san = 0.
    sediment_data%pot_sil = 0.
    sediment_data%pot_cla = 0.
    sediment_data%pot_sag = 0.
    sediment_data%pot_lag = 0.

    water_flux_data%pot_tile = 0.
    water_state_data%pot_vol = 0.
    weather_data%pr_w = 0.
    pesticide_data%pst_enr = 0.
    pesticide_data%pst_kg = 0.
    pesticide_data%pst_dep = 0.
    pesticide_data%pst_lag = 0.
    pesticide_data%pst_wof = 0.
    pesticide_data%pst_wsol = 0.
    weather_data%radinc = 0.
    hydrology_data%rch_dakm = 0.
    water_flux_data%rchrg = 0.
    water_flux_data%rchrg_dp = 0.
    plant_data%rdmx = 0.
    output_data%resouty = 0.
    hydrology_data%revapmn = 0.
    input_data%rfile = ""
    weather_data%rfinc = 0.
    conservation_data%rip_fr = 0.
    water_quality_data%rk1 = 0.
    water_quality_data%rk2 = 0.
    water_quality_data%rk3 = 0.
    water_quality_data%rk4 = 0.
    water_quality_data%rk5 = 0.
    water_quality_data%rk6 = 0.
    hydrology_data%rnum1s = 0.
    ! Septic changes 1/29/09
    rsp_rt = 0.
    slg_rt = 0.
    ! Septic changes 1/29/09
    soil_data%sol_rock = 0.
    water_quality_data%rs1 = 0.
    water_quality_data%rs2 = 0.
    water_quality_data%rs3 = 0.
    water_quality_data%rs4 = 0.
    water_quality_data%rs5 = 0.
    water_quality_data%rs6 = 0.
    water_quality_data%rs7 = 0.
    plant_data%rsdin = 0.
    input_data%rvar_orig = 0.
    pesticide_data%sedpst_act = 0.
    pesticide_data%sedpst_bry = 0.
    pesticide_data%sedpst_conc = 0.
    pesticide_data%sedpst_rea = 0.
    sediment_data%sedst = 0.
    water_state_data%shallst = 0.
    nitrogen_data%shallst_n = 0.
    silt = 0.
    pesticide_data%skoc = 0.
    soil_data%slsoil = 0.
    hydrology_data%slsubbsn = 0.
    input_data%snam = ""
    water_state_data%sno_hru = 0.
    water_state_data%snoeb = 0.
    phosphorus_data%sol_actp = 0.
    soil_data%sol_alb = 0.
    nitrogen_data%sol_aorgn = 0.
    soil_data%sol_bd = 0.
    carbon_data%sol_cbn = 0.
    soil_data%sol_cov = 0.
    soil_data%sol_crk = 0.
    nitrogen_data%sol_fon = 0.
    phosphorus_data%sol_fop = 0.
    soil_data%sol_hum = 0.
    soil_data%sol_k = 0.
    pesticide_data%sol_kp = 0.
    nitrogen_data%sol_nh3 = 0.
    soil_data%sol_nly = 0
    nitrogen_data%sol_no3 = 0.
    nitrogen_data%sol_orgn = 0.
    phosphorus_data%sol_orgp = 0.
    soil_data%sol_por = 0.
    pesticide_data%sol_pst = 0.
    plant_data%sol_rsd = 0.
    phosphorus_data%sol_solp = 0.
    phosphorus_data%sol_stap = 0.
    soil_data%sol_sumwp = 0.
    soil_data%sol_up = 0.
    soil_data%sol_wp = 0.
    soil_data%sol_z = 0.
    soil_data%sol_zmx = 0.
    weather_data%solarav = 0.
    pesticide_data%solpstcnst = 0.
    pesticide_data%solpstmon = 0.
    pesticide_data%solpstyr = 0.
    pesticide_data%srbpstcnst = 0.
    pesticide_data%srbpstmon = 0.
    pesticide_data%srbpstyr = 0.
    conservation_data%strip_n = 0.
    conservation_data%strip_cn = 0.
    conservation_data%strip_c = 0.
    conservation_data%strip_p = 0.
    output_data%rchaao = 0.
    output_data%rchyro = 0.
    output_data%rchmono = 0.
    sediment_data%rch_san = 0.
    sediment_data%rch_sil = 0.
    sediment_data%rch_cla = 0.
    sediment_data%rch_sag = 0.
    sediment_data%rch_lag = 0.
    sediment_data%rch_gra = 0.
    output_data%resouta = 0.
    topology_data%sub_fr = 0.
    topology_data%sub_km = 0.
    sediment_data%sub_dsan = 0.
    sediment_data%sub_dsil = 0.
    sediment_data%sub_dcla = 0.
    sediment_data%sub_dsag = 0.
    sediment_data%sub_dlag = 0.
    sub_dgra = 0.
    sub_petco = 0.  ! CB 8/24/09
    weather_data%sub_smfmx = 0.  ! CB 8/24/09
    weather_data%sub_smfmn = 0.  ! CB 8/24/09
    weather_data%sub_sftmp = 0.  ! CB 8/24/09
    weather_data%sub_smtmp = 0.  ! CB 8/24/09
    weather_data%sub_timp = 0.  ! CB 8/24/09

    output_data%subaao = 0.
    output_data%subyro = 0.
    soil_data%sumix = 0.
    management_data%sweepeff = 0.
    management_data%min_res = 0.
    management_data%swtrg = 0
    plant_data%t_base = 0.
    plant_data%t_opt = 0.
    hydrology_data%t_ov = 0.
    hydrology_data%tconc = 0.
    hydrology_data%tdrain = 0.
    conservation_data%terr_p = 0.
    conservation_data%terr_cn = 0.
    conservation_data%terr_sl = 0.
    input_data%tfile = ""
    conservation_data%thalf = 0.
    management_data%tillnm = ""
    output_data%title = ""
    weather_data%tlaps = 0.
    weather_data%tmp_an = 0.
    weather_data%tmpinc = 0.
    weather_data%tmpmn = 0.
    weather_data%tmpmx = 0.
    weather_data%tmpstdmn = 0.
    weather_data%tmpstdmx = 0.
    nitrogen_data%tnconc = 0.
    nitrogen_data%tno3conc = 0.
    plant_data%tnyld = 0.
    plant_data%tnylda = 0.
    phosphorus_data%tpconc = 0.
    sediment_data%trapeff = 0.
    conservation_data%urbcoef = 0.
    conservation_data%urbcn2 = 0.
    sediment_data%usle_cfac = 0.
    sediment_data%usle_eifac = 0.
    sediment_data%usle_k = 0.
    sediment_data%usle_ls = 0.
    sediment_data%usle_p = 0.
    hydrology_data%vel_chan = 0.
    ! Septic changes 1/29/09
    vp = 0.
    ! Septic changes 1/29/09
    conservation_data%vfsi = 0.  ! CB 8/24/09
    plant_data%vpd2 = 0.
    plant_data%wac21 = 0.
    plant_data%wac22 = 0.
    plant_data%wavp = 0.
    hydrology_data%wet_fr = 0.
    hydrology_data%iwetgw = 0
    hydrology_data%iwetile = 0
    hydrology_data%wet_k = 0.
    hydrology_data%wet_mxsa = 0.
    water_state_data%wet_mxvol = 0.
    hydrology_data%wet_nsa = 0.
    sediment_data%wet_nsed = 0.
    water_state_data%wet_nvol = 0.
    sediment_data%wet_sed = 0.

    sediment_data%wet_san = 0.
    sediment_data%wet_sil = 0.
    sediment_data%wet_cla = 0.
    sediment_data%wet_sag = 0.
    sediment_data%wet_lag = 0.

    water_state_data%wet_vol = 0.
    hydrology_data%wfsh = 0.
    management_data%manure_kg = 0.
    weather_data%wndav = 0.
    pesticide_data%wshd_pstap = 0.

    septic_data%wshd_sepno3 = 0.
    septic_data%wshd_sepnh3 = 0.
    septic_data%wshd_seporgn = 0.
    septic_data%wshd_sepfon = 0.
    septic_data%wshd_seporgp = 0.
    septic_data%wshd_sepfop = 0.
    septic_data%wshd_sepsolp = 0.
    septic_data%wshd_sepbod = 0.
    septic_data%wshd_sepmm = 0.

    plant_data%wsyf = 0.
    hydrology_data%wudeep = 0.
    hydrology_data%wurch = 0.
    hydrology_data%wushal = 0.
    plant_data%yldkg = 0.

    sediment_data%depch = 0.
    sediment_data%depfp = 0.
    sediment_data%depprch = 0.
    sediment_data%depprfp = 0.
    sediment_data%depsanfp = 0.
    sediment_data%depsilfp = 0.
    sediment_data%depclafp = 0.
    sediment_data%depsagfp = 0.
    sediment_data%deplagfp = 0.
    sediment_data%depgrafp = 0.
    sediment_data%depsanch = 0.
    sediment_data%depsilch = 0.
    sediment_data%depclach = 0.
    sediment_data%depsagch = 0.
    sediment_data%deplagch = 0.
    sediment_data%depgrach = 0.

    sediment_data%sanst = 0.
    sediment_data%silst = 0.
    sediment_data%clast = 0.
    sediment_data%sagst = 0.
    sediment_data%lagst = 0.
    sediment_data%grast = 0.

    return
  end subroutine zero1
end module swat_zero1_kernel
