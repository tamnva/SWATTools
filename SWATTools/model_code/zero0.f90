module swat_zero0_kernel
use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: bacteria_data, carbon_data, conservation_data, control_data, hydrology_data, &
    & indices_data, input_data, management_data, nitrogen_data, output_data, pesticide_data, &
    & phosphorus_data, plant_data, salinity_data, sediment_data, septic_data, soil_data, &
    & topology_data, water_flux_data, water_quality_data, water_state_data, weather_data
  implicit none
  private
  public :: zero0
contains

  subroutine zero0

    !> @brief This subroutine initializes the values for some of the arrays
    !!
    !!
    ! Local variables
    integer(int64) :: loop_index_i
    integer(int64) :: ihv_gbm, iop, irr_sq, irreff, nicr
    real(real64) :: dc, dtwt, dz, gee, hdrain, hdrain_bsn, hqd, pnd_d50, stmaxd_bsn, tile_no3

    salinity_data%isalt = 0
    salinity_data%salt_num = 0
    salinity_data%sub_saltmo = 0
    ! Srin co2 (EPA)
    carbon_data%co2_x2 = 0.
    carbon_data%co2_x = 0.

    conservation_data%lid_sw_add = 0.
    conservation_data%lid_farea = 0.
    conservation_data%rg_sarea = 0.
    hydrology_data%co_p = .1

    control_data%ifirstatmo = 1
    indices_data%mo_atmo = 0

    topology_data%ires_nut = 0
    ! Apex command initialize
    input_data%idapa = 0
    input_data%iypa = 0
    input_data%flodaya = 0.
    sediment_data%seddaya = 0.
    nitrogen_data%orgndaya = 0.
    phosphorus_data%orgpdaya = 0.
    nitrogen_data%no3daya = 0.
    phosphorus_data%minpdaya = 0.
    ! Apex command initialize

    nitrogen_data%lat_orgn = 0.
    phosphorus_data%lat_orgp = 0.
    carbon_data%cf = 0.0
    carbon_data%cfh = 0.0
    carbon_data%cfdec = 0.0
    pnd_d50 = 0.0
    output_data%isnow = 0
    management_data%imgt = 0
    input_data%iwtr = 0

    ! Initialize mike van liew variables from .bsn file
    nitrogen_data%anion_excl_bsn = 0.
    nitrogen_data%ch_onco_bsn = 0.
    phosphorus_data%ch_opco_bsn = 0.
    nitrogen_data%hlife_ngw_bsn = 0.
    nitrogen_data%rcn_sub_bsn = 0.
    water_quality_data%bc1_bsn = 0.
    water_quality_data%bc2_bsn = 0.
    water_quality_data%bc3_bsn = 0.
    water_quality_data%bc4_bsn = 0.
    plant_data%decr_min = 0.
    ! Initialize mike van liew variables from .bsn file

    water_state_data%wtab = 0.8
    ! Drainmod tile equations  01/2006
    sediment_data%cumeira = 0.
    sediment_data%cumei = 0.
    management_data%cumrai = 0.
    management_data%cumrt = 0.
    management_data%ranrns_hru = 20.
    ! Drainmod tile equations  01/2006
    management_data%afrt_surface = 0.
    plant_data%alai_min = 0.
    plant_data%lai_init = 0.
    weather_data%aird = 0.
    hydrology_data%alpha_bf = 0.
    hydrology_data%alpha_bfe = 0.
    nitrogen_data%ammonian = 0.
    weather_data%amp_r = 0.
    pesticide_data%ap_ef = 0.
    input_data%atmo_day = 0.
    management_data%auto_eff = 0.
    management_data%auto_nyr = 0.
    management_data%auto_napp = 0.
    management_data%auto_nstrs = -1.
    management_data%auto_wstr = 0.
    bacteria_data%bactkddb = 0.
    bacteria_data%bactlp_plt = 0.
    bacteria_data%bactlpdb = 0.
    bacteria_data%bactp_plt = 0.
    bacteria_data%bactpdb = 0.
    water_quality_data%bc1 = 0.
    water_quality_data%bc2 = 0.
    water_quality_data%bc3 = 0.
    water_quality_data%bc4 = 0.
    plant_data%bio_e = 0.
    plant_data%bio_hv = 0.
    plant_data%bio_init = 0.
    plant_data%bio_leaf = 0.
    plant_data%bio_min = 0.
    plant_data%bio_ms = 0.
    plant_data%bio_n1 = 0.
    plant_data%bio_n2 = 0.
    plant_data%bio_p1 = 0.
    plant_data%bio_p2 = 0.
    plant_data%bio_targ = 0.
    plant_data%blai = 0.
    plant_data%bio_eat = 0.
    plant_data%bio_trmp = 0.
    hydrology_data%brt = 0.
    water_state_data%bss = 0.
    plant_data%canmx = 0.
    water_state_data%canstor = 0.
    water_quality_data%cbodcnst = 0.
    water_quality_data%cbodmon = 0.
    water_quality_data%cbodyr = 0.
    management_data%cfrt_id = 0
    management_data%cfrt_kg = 0.
    hydrology_data%ch_d = 0.
    sediment_data%ch_di = 0.
    hydrology_data%ch_k = 0.
    hydrology_data%ch_li = 0.
    nitrogen_data%ch_onco = 0.
    phosphorus_data%ch_opco = 0.
    nitrogen_data%ch_orgn = 0.
    phosphorus_data%ch_orgp = 0.
    hydrology_data%ch_n = 0.
    hydrology_data%ch_s = 0.
    hydrology_data%ch_si = 0.
    hydrology_data%ch_w = 0.
    hydrology_data%ch_wi = 0.
    hydrology_data%ch_wdr = 0.

    ! Initialization by balaji
    sediment_data%ch_bnk_bd = 0.
    sediment_data%ch_bed_bd = 0.
    sediment_data%ch_bnk_kd = 0.
    sediment_data%ch_bed_kd = 0.
    sediment_data%tc_bnk = 0.
    sediment_data%tc_bed = 0.
    sediment_data%ch_bnk_d50 = 0.
    sediment_data%ch_bed_d50 = 0.
    sediment_data%ch_bed_san = 0.
    sediment_data%ch_bed_sil = 0.
    sediment_data%ch_bed_cla = 0.
    sediment_data%ch_bed_gra = 0.
    sediment_data%ch_bnk_san = 0.
    sediment_data%ch_bnk_sil = 0.
    sediment_data%ch_bnk_cla = 0.
    sediment_data%ch_bnk_gra = 0.
    sediment_data%ch_eqn = 0
    sediment_data%ch_erodmo = 0.  ! CB 12/2/09
    sediment_data%ch_cov1 = 0.
    sediment_data%ch_cov2 = 0.
    water_quality_data%chlacnst = 0.
    water_quality_data%chlamon = 0.
    water_quality_data%chlayr = 0.
    water_quality_data%chlora = 0.
    pesticide_data%chpst_conc = 0.
    pesticide_data%chpst_koc = 0.
    pesticide_data%chpst_mix = 0.
    pesticide_data%chpst_rea = 0.
    pesticide_data%chpst_rsp = 0.
    pesticide_data%chpst_stl = 0.
    pesticide_data%chpst_vol = 0.
    hydrology_data%chside = 0.
    plant_data%chtmx = 0.
    hydrology_data%cncoef_sub = 0.
    hydrology_data%cn1 = 0.
    hydrology_data%cn2 = 0.
    hydrology_data%cn3 = 0.
    plant_data%cnop = 0.
    plant_data%cnyld = 0.
    carbon_data%co2 = 0.
    ! Drainmod tile equations  01/2006
    hydrology_data%conk = 0.
    ! Drainmod tile equations  01/2006
    soil_data%conv_wt = 0.
    pesticide_data%cpst_id = 0
    plant_data%cpnm = ""
    plant_data%cpyld = 0.
    conservation_data%curbden = 0.
    indices_data%curyr = 0
    management_data%curyr_mat = 0
    plant_data%igrotree = 0
    plant_data%cvm = 0.
    weather_data%daylmn = 0.
    hydrology_data%daru_km = 0.
    ! Drainmod tile equations  01/2006
    dc = 0.
    hydrology_data%drain_co_bsn = 0.
    ! Drainmod tile equations  01/2006
    hydrology_data%ddrain = 0.
    hydrology_data%ddrain_bsn = 0.
    pesticide_data%decay_f = 0.
    pesticide_data%decay_s = 0.
    management_data%deepirr = 0.
    water_state_data%deepst = 0.
    hydrology_data%delay = 0.
    hydrology_data%depimp_bsn = 0.
    hydrology_data%dep_imp = 0.
    management_data%deptil = 0.
    sediment_data%det_san = 0.
    sediment_data%det_sil = 0.
    sediment_data%det_cla = 0.
    sediment_data%det_sag = 0.
    sediment_data%det_lag = 0.
    weather_data%dewpt = 0.
    conservation_data%dirtmx = 0.
    hydrology_data%dis_stream = 0.
    phosphorus_data%disolvp = 0.
    water_quality_data%disoxcnst = 0.
    water_quality_data%disoxmon = 0.
    water_quality_data%disoxyr = 0.
    management_data%divmax = 0.
    plant_data%dlai = 0.
    plant_data%dormhr = 0.
    plant_data%dorm_hr = -1.
    plant_data%dorm_flag = 0
    pesticide_data%driftco = 0.
    ! Drainmod tile equations  01/2006
    dtwt = 600.
    dz = 0.
    ! Drainmod tile equations  01/2006
    nitrogen_data%drydep_no3 = 0.
    nitrogen_data%drydep_nh4 = 0.
    water_flux_data%eo_30d = 0.
    management_data%effmix = 0.
    weather_data%elevb = 0.
    weather_data%elevb_fr = 0.
    plant_data%epco = 0.
    hydrology_data%esco = 0.
    water_flux_data%evpnd = 0.
    water_flux_data%evpot = 0.
    water_flux_data%evrsv = 0.
    water_flux_data%evwet = 0.
    weather_data%fcst_reg = 0
    output_data%fcstaao = 0.
    control_data%fcstcnt = 0
    management_data%fertnm = ""
    soil_data%ffc = 0.
    weather_data%ffcst = 0
    conservation_data%filterw = 0.
    conservation_data%fimp = 0.
    conservation_data%fld_fr = 0.
    input_data%flomon = 0.
    management_data%flowmin = 0.
    nitrogen_data%fminn = 0.
    phosphorus_data%fminp = 0.
    nitrogen_data%fnh3n = 0.
    nitrogen_data%forgn = 0.
    phosphorus_data%forgp = 0.
    weather_data%fpcp_stat = 0.
    weather_data%fpr_w = 0.
    plant_data%frac_harvk = 0.
    management_data%frt_kg = 0.
    management_data%frt_surface = 0.
    weather_data%ftmpmn = 0.
    weather_data%ftmpmx = 0.
    weather_data%ftmpstdmn = 0.
    weather_data%ftmpstdmx = 0.
    hydrology_data%gdrain = 0.
    hydrology_data%gdrain_bsn = 0.
    ! Drainmod tile equations  01/2006
    gee = 0.
    ! Drainmod tile equations  01/2006
    plant_data%gsi = 0.
    water_flux_data%gw_delaye = 0.
    water_flux_data%gw_q = 0.
    hydrology_data%gw_revap = 0.
    hydrology_data%gw_spyld = 0.
    water_state_data%gwht = 0.
    hydrology_data%gwq_ru = 0.
    hydrology_data%gwqmn = 0.
    ! Drainmod tile equations  01/2006
    hdrain = 0.
    hdrain_bsn = 0.
    ! Drainmod tile equations  01/2006
    plant_data%hi_ovr = 0.
    plant_data%hi_targ = 0.
    pesticide_data%hlife_f = 0.
    pesticide_data%hlife_s = 0.
    hqd = 0.
    hydrology_data%hqdsave = 0.
    topology_data%hru_dafr = 0.
    topology_data%hru_fr = 0.
    topology_data%hru_ha = 0.
    topology_data%hru_km = 0.
    hydrology_data%hru_rufr = 0.
    topology_data%hrugis = 0
    pesticide_data%hrupest = 0
    pesticide_data%hrupsta = 0.
    pesticide_data%hrupstm = 0.
    pesticide_data%hrupsty = 0.
    hydrology_data%hru_rufr = 0.
    weather_data%huminc = 0.
    plant_data%hvsti = 0.
    hydrology_data%hyd_dakm = 0.
    management_data%iafrttyp = 0
    control_data%iatmodep = 0
    control_data%icalen = 0
    control_data%inutr = 1
    management_data%icfrt = 0
    topology_data%icodes = 0
    pesticide_data%icpst = 0
    management_data%icr = 0
    management_data%icrmx = 0
    management_data%iday_fert = 0
    plant_data%idc = 0
    management_data%idop = 0
    plant_data%idorm = 0
    plant_data%idplt = 0
    management_data%idplrot = 1
    control_data%idtill = 0
    ihv_gbm = 0
    plant_data%wstrs_id = 0
    weather_data%ifirstpcp = 1
    control_data%ifirsthr = 1
    control_data%ifirsta = 1
    control_data%ifirstr = 1
    weather_data%ifirstt = 1
    conservation_data%ifld = 0
    management_data%iflod1 = 0
    management_data%iflod2 = 0
    management_data%ifrt_freq = 0
    management_data%ifrttyp = 0
    weather_data%irelh = 1
    management_data%manure_id = 0
    management_data%no_lup = 1
    plant_data%igro = 0
    management_data%igrz = 0
    topology_data%ihouts = 0
    hydrology_data%ils2 = 0
    hydrology_data%ils2flag = 0
    hydrology_data%ils_nofig = 0
    topology_data%inum1s = 0
    topology_data%inum2s = 0
    topology_data%inum3s = 0
    topology_data%inum4s = 0
    topology_data%inum5s = 0
    topology_data%inum6s = 0
    topology_data%inum7s = 0
    topology_data%inum8s = 1
    iop = 0
    management_data%ioper = 1
    management_data%iopera = 1
    management_data%iopday = 0
    management_data%iopyr = 0
    output_data%ipdhru = 0
    output_data%ipdvab = 0
    output_data%ipdvar = 0
    output_data%ipdvas = 0
    pesticide_data%ipest = 0
    ! Ipot = 0
    topology_data%ireg = 1
    weather_data%irgage = 0
    conservation_data%irip = 0
    topology_data%iroutunit = 0
    management_data%irn = 0
    management_data%irramt = 0.
    irreff = 1.
    management_data%irrefm = 1.
    salinity_data%irrsalt = 0.
    management_data%irrsc = 0
    management_data%irrno = 0
    management_data%irr_sca = 0
    management_data%irr_noa = 0
    management_data%irrsq = 0
    management_data%irrno = 0
    management_data%irrsc = 0
    management_data%irr_sc = 0
    management_data%irr_no = 0
    irr_sq = 0
    management_data%irr_asq = 0
    management_data%irr_sca = 0
    management_data%irr_noa = 0
    topology_data%itb = 0
    output_data%itemp = 0
    weather_data%itgage = 0
    conservation_data%iurban = 0
    input_data%ivar_orig = 0
    management_data%kirr = " "
    plant_data%laiday = 0.
    ! Drainmod tile equations  02/2009
    hydrology_data%latksatf = 0.
    hydrology_data%latksatf_bsn = 0.
    ! Drainmod tile equations  02/2009
    sediment_data%lat_sed = 0.
    hydrology_data%lat_ttime = 0.
    weather_data%latcos = 0.
    weather_data%latsin = 0.
    plant_data%leaf1 = 0.
    plant_data%leaf2 = 0.
    topology_data%mcr = 1
    topology_data%mcrhru = 0
    management_data%mgtop = 0
    management_data%mgt1iop = 0
    management_data%mgt2iop = 0
    management_data%mgt3iop = 0
    management_data%mgt4op = 0.0
    management_data%mgt5op = 0.0
    management_data%mgt6op = 0.0
    management_data%mgt7op = 0.0
    management_data%mgt8op = 0.0
    management_data%mgt9op = 0.0
    management_data%mgt10iop = 0
    input_data%mo_transb = 0
    input_data%mo_transe = 0
    management_data%ncrops = 0
    management_data%ncut = 1
    management_data%ndcfrt = 0
    management_data%fert_days = 0
    management_data%grz_days = 0
    topology_data%nair = 1
    management_data%irr_mx = 0.
    nitrogen_data%latno3 = 0.
    nicr = 0
    control_data%ndmo = 0
    management_data%ndtarg = 0
    hydrology_data%newrti = 0.
    nitrogen_data%nitraten = 0.
    nitrogen_data%nitriten = 0.
    management_data%nmgt = 0
    pesticide_data%nope = 0
    management_data%nopmx = 0
    input_data%npcp = 1
    topology_data%npno = 0
    management_data%nro = 1
    management_data%nrot = 0
    management_data%ntil = 1
    plant_data%orig_alai = 0.
    plant_data%orig_bioms = 0.
    water_state_data%orig_deepst = 0.
    plant_data%orig_igro = 0
    nitrogen_data%organicn = 0.
    phosphorus_data%organicp = 0.
    nitrogen_data%orgn_con = 0.
    phosphorus_data%orgp_con = 0.
    hydrology_data%ov_n = 0.
    ! Drainmod tile equations  01/2006
    hydrology_data%pc = 0.
    hydrology_data%pc_bsn = 0.
    ! Drainmod tile equations  01/2006
    plant_data%phubase = 0.
    plant_data%pltnfr = 0.
    plant_data%pltpfr = 0.
    water_flux_data%pot_seep = 0.
    ! ----------------------- !Moriasi 4/8/2014
    sediment_data%prf = 0.
    hydrology_data%prf_bsn = 0.
    sediment_data%spcon_bsn = 0.
    sediment_data%spexp_bsn = 0.
    sediment_data%r2adj = 0.
    sediment_data%r2adj_bsn = 0.
    ! ----------------------- !Moriasi 4/8/2014
    ! Drainmod tile equations   06/2006
    management_data%ranrns = 0.
    ! Drainmod tile equations   06/2006
    water_flux_data%qird = 0.
    nitrogen_data%rammo_sub = 0.
    water_quality_data%rch_cbod = 0.
    water_quality_data%rch_dox = 0.
    nitrogen_data%rchrg_n = 0.
    nitrogen_data%rcn_sub = 0.
    nitrogen_data%rcn_sub_bsn = 0.
    pesticide_data%reccnstps = '             '
    pesticide_data%recmonps = '             '
    nitrogen_data%rammo_mo = 0.
    nitrogen_data%rcn_mo = 0.
    nitrogen_data%drydep_nh4_mo = 0.
    nitrogen_data%drydep_no3_mo = 0.
    nitrogen_data%rammo_d = 0.
    nitrogen_data%rcn_d = 0.
    nitrogen_data%drydep_nh4_d = 0.
    nitrogen_data%drydep_no3_d = 0.
    ! Routing 5/3/2010 gsm per jga
    indices_data%idum = 0
    topology_data%mhyd1 = 0
    hydrology_data%irtun = 0

    ! Drainmod tile equations  01/2006
    hydrology_data%sdrain = 0.
    hydrology_data%sdrain_bsn = 0.
    hydrology_data%sstmaxd = 0.
    hydrology_data%sstmaxd_bsn = 0.
    hydrology_data%re = 0.
    hydrology_data%re_bsn = 0.
    hydrology_data%drain_co = 0.

    ! New water table depth parameters D. Moriasi 4/8/2014
    water_state_data%sol_swpwt = 0.
    water_state_data%sol_stpwt = 0.
    water_state_data%vwt = 0.
    water_state_data%wat_tbl = 0.
    ! Drainmod tile equations  01/2006
    plant_data%rsr1 = 0.
    plant_data%rsr2 = 0.
    plant_data%rsr1 = 0.
    plant_data%rsr2 = 0.
    sediment_data%sed_con = 0.
    septic_data%sepcrk = 0.
    hydrology_data%sq_rto = 0.
    soil_data%sol_clay = 0.
    ! Drainmod tile equations  01/2006
    hydrology_data%stmaxd = 0.
    stmaxd_bsn = 0.
    ! Drainmod tile equations  01/2006
    salinity_data%sol_ec = 0.
    soil_data%sol_sand = 0.
    soil_data%sol_silt = 0.
    soil_data%sol_clay = 0.
    ! Added for Srini in output.mgt nitrogen and phosphorus nutrients per JGA by gsm 9/8/2011
    nitrogen_data%sol_sumno3 = 0.
    phosphorus_data%sol_sumsolp = 0.
    plant_data%strsw = 1.
    plant_data%strsw_sum = 0.
    plant_data%strstmp_sum = 0.
    plant_data%strsn_sum = 0.
    plant_data%strsp_sum = 0.
    plant_data%strsa_sum = 0.
    soil_data%stsol_rd = 0.
    nitrogen_data%soln_con = 0.
    phosphorus_data%solp_con = 0.
    topology_data%subed = 0
    hydrology_data%sub_elev = 0.
    hydrology_data%subfr_nowtr = 0.
    water_flux_data%sub_lat = 0.
    water_flux_data%sub_latq = 0.
    water_flux_data%sub_tileq = 0.
    water_flux_data%sub_vaptile = 0.
    nitrogen_data%sub_latno3 = 0.
    weather_data%sub_smtmp = 0.
    nitrogen_data%sub_tileno3 = 0.
    water_flux_data%sub_gwq_d = 0.
    hydrology_data%alpha_bf_d = 0.
    water_flux_data%gw_qdeep = 0.
    topology_data%subgis = 0
    hydrology_data%tb_adj = 0.
    hydrology_data%tdrain = 0.
    hydrology_data%tdrain_bsn = 0.
    tile_no3 = 0.
    water_flux_data%tileq = 0.
    hydrology_data%tile_ttime = 0.
    hydrology_data%uh = 0.
    conservation_data%vfsratio = 0.
    conservation_data%vfscon = 0.
    conservation_data%vfsi = 0.
    conservation_data%vfsch = 0.
    water_state_data%wt_shall = 0.
    output_data%wshd_aamon = 0.
    management_data%yr_skip = 0

    ! Initialize flood routing variables
    do loop_index_i=1, 4
      indices_data%i = loop_index_i
      hydrology_data%ihx(loop_index_i) = loop_index_i
    end do
    indices_data%i = loop_index_i
    hydrology_data%qhy = 0.
    hydrology_data%nhy = 1
    hydrology_data%rchx = 0.
    hydrology_data%rcss = 0.
    hydrology_data%qcap = 0.
    hydrology_data%chxa = 0.
    hydrology_data%chxp = 0.
    return
  end subroutine zero0
end module swat_zero0_kernel
