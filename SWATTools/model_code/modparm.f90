module parm
  use, intrinsic :: iso_fortran_env, only: int64, real64
  implicit none
  private :: real64

  type :: precip_pet_moving_average  ! For tropical plant growth
    integer(int64) :: trop = 0  ! |1=tropical growth ï¿½ moisture driven
    integer(int64) :: peren = 0  ! |0=annual crop; 1=perennial
    integer(int64) :: mce = 0  ! |my current element -day in the p/pet arrays
    integer(int64) :: mon_seas = 0  ! |0=not monsoon season; 1=in monsoon
    integer(int64) :: ndays_mon = 0  ! |number of days in the monsoon period
    integer(int64) :: curday_mon = 0  ! |current day into the monsoon period
    integer(int64) :: ndays = 30  ! |number of days for precip/pet moving average
    real(real64) :: trig = 0.5  ! Mm/mm |precip/pet ratio to trigger plant/restart
    real(real64) :: precip_sum = 0.  ! Mm    |sum of precip during moving average period
    real(real64) :: pet_sum = 0.  ! Mm    |sum of pet during moving average period
    real(real64), dimension (:), allocatable :: precip  ! Mm    |precip dimensioned by ndays
    real(real64), dimension (:), allocatable :: pet  ! Mm    |pet dimensioned by ndays
    real(real64) :: rto = 0  ! |sum of precip/sum of pet
  end type precip_pet_moving_average

  ! Each object owns the shared data for one process or model responsibility.
  ! Arrays retain their existing dimensions and are allocated by the model kernels.

  ! Atmospheric forcing, weather generation, snow climate parameters and forecasts.
  type :: weather_type
    ! Srin wtmp
    real(real64), dimension (:), allocatable :: tmp_win1, tmp_win2, tmp_sum1, tmp_sum2, tmp_spr1, &
      tmp_spr2, tmp_fal1, tmp_fal2
    real(real64) :: wtmp
    real(real64), dimension (12) :: pcpmm
    real(real64), dimension (:), allocatable :: alph_e
    real(real64) :: sftmp, smtmp, smfmx, smfmn
    real(real64) :: albday
    real(real64) :: timp
    real(real64) :: precipday
    real(real64) :: vpd
    real(real64) :: al5
    real(real64) :: snocovmx, snocov1, snocov2
    real(real64) :: sno50cov
    real(real64) :: petmeas
    integer(int64) :: mfcst
    integer(int64) :: ffcst
    integer(int64) :: wndsim
    integer(int64) :: nrgage, ntgage, nrgfil, ntgfil, nrtot, nttot
    integer(int64) :: tmpsim
    integer(int64) :: slrsim
    integer(int64) :: rhsim
    integer(int64) :: nstot, nhtot, nwtot
    integer(int64) :: pcpsim
    character(len=13) :: wndfile, rhfile
    real(real64), dimension (:), allocatable :: precip_in
    real(real64), dimension (:, :), allocatable :: sub_smfmx, sub_smfmn

    ! Mrg = max number of rainfall/temperature gages
    integer(int64), dimension (:), allocatable :: ifirstt, ifirstpcp
    integer(int64), dimension (:), allocatable :: elevp, elevt

    ! Mfcst = max number of forecast regions
    real(real64), dimension (:, :), allocatable :: ftmpstdmn, ftmpmn, ftmpmx
    real(real64), dimension (:, :), allocatable :: ftmpstdmx
    real(real64), dimension (:, :, :), allocatable :: fpr_w, fpcp_stat
    real(real64), dimension (:), allocatable :: harg_petco
    real(real64), dimension (:), allocatable :: wlat, sub_pet
    real(real64), dimension (:), allocatable :: welev
    real(real64), dimension (:), allocatable :: sub_wtmp
    real(real64), dimension (:), allocatable :: daylmn
    real(real64), dimension (:), allocatable :: latcos, latsin
    real(real64), dimension (:), allocatable :: tlaps, plaps, tmp_an, sub_precip
    real(real64), dimension (:), allocatable :: pcpdays
    real(real64), dimension (:, :), allocatable :: sub_smtmp, sub_timp, sub_sftmp
    real(real64), dimension (:, :), allocatable :: sub_hhwtmp
    real(real64), dimension (:, :), allocatable :: rfinc, tmpinc, radinc, huminc
    real(real64), dimension (:, :), allocatable :: wndav, elevb, elevb_fr
    real(real64), dimension (:, :), allocatable :: dewpt
    real(real64), dimension (:, :), allocatable :: amp_r, solarav, tmpstdmx
    real(real64), dimension (:, :), allocatable :: tmpstdmn, pcf, tmpmn, tmpmx
    real(real64), dimension (:, :), allocatable :: otmpstdmn, otmpmn, otmpmx
    real(real64), dimension (:, :), allocatable :: otmpstdmx
    real(real64), dimension (:, :, :), allocatable :: pr_w, pcp_stat
    real(real64), dimension (:, :, :), allocatable :: opr_w, opcp_stat
    integer(int64), dimension (:), allocatable :: isgage, ihgage, iwgage
    integer(int64), dimension (:), allocatable :: irgage, itgage
    integer(int64), dimension (:), allocatable :: fcst_reg, irelh
    real(real64), dimension (:), allocatable :: tmpavp
    real(real64), dimension (:), allocatable :: tmpav
    real(real64), dimension (:), allocatable :: hru_ra
    real(real64), dimension (:), allocatable :: tmx, tmn, tmp_hi, tmp_lo
    real(real64), dimension (:), allocatable :: aird
    real(real64), dimension (:), allocatable :: u10, rhd
    real(real64), dimension (:), allocatable :: snotmp
    real(real64), dimension (:), allocatable :: dayl
    real(real64), dimension (:, :), allocatable :: wgncur, wgnold
    real(real64), dimension (:, :), allocatable :: pcpband, tavband
    real(real64), dimension (:, :), allocatable :: tmnband
    real(real64), dimension (:, :), allocatable :: snotmpeb
    real(real64), dimension (:, :), allocatable :: tmxband
    real(real64), dimension (:, :), allocatable :: rainsub, frad
    real(real64), dimension (:), allocatable :: precipdt

    ! Additional reach variables , added by Ann van Griensven
    real(real64), dimension (:), allocatable :: wattemp
    real(real64), dimension(:, :), allocatable :: sub_atmp
    real(real64), dimension(:, :), allocatable :: hrnopcp
  end type weather_type
  type(weather_type) :: weather_data

  ! Water stored in snow, soil, aquifers, channels and impoundments.
  type :: water_state_type
    real(real64) :: sw_excess
    real(real64) :: wtabelo, wt_shall
    real(real64) :: bsprev, bssprev
    real(real64) :: reswtr
    real(real64) :: snoprev, swprev, shallstp, deepstp

    ! Delcare mike van liew variables
    ! Drainmod tile equations  01/2006
    real(real64), dimension (:), allocatable :: wat_tbl, sol_swpwt
    real(real64), dimension (:, :), allocatable :: vwt
    real(real64), dimension (:), allocatable :: bankst
    real(real64), dimension (:), allocatable :: rchstor
    real(real64), dimension (:), allocatable :: sub_sw
    real(real64), dimension (:), allocatable :: sub_snom
    real(real64), dimension (:, :), allocatable :: sol_stpwt
    real(real64), dimension (:, :), allocatable :: volcr
    real(real64), dimension (:, :), allocatable :: sol_st
    real(real64), dimension (:, :), allocatable :: orig_solst
    real(real64), dimension (:, :), allocatable :: orig_volcr
    real(real64), dimension (:), allocatable :: res_evol, res_pvol, res_vol
    real(real64), dimension (:), allocatable :: orig_resvol
    real(real64), dimension (:), allocatable :: pot_volmm, pot_volxmm  ! NUBZ
    real(real64), dimension (:), allocatable :: pot_vol
    real(real64), dimension (:), allocatable :: pot_volx
    real(real64), dimension (:), allocatable :: pnd_pvol
    real(real64), dimension (:), allocatable :: pnd_evol, pnd_vol
    real(real64), dimension (:), allocatable :: wet_nvol
    real(real64), dimension (:), allocatable :: wet_mxvol, wet_vol
    real(real64), dimension (:), allocatable :: smx, sci
    real(real64), dimension (:), allocatable :: sol_sw
    real(real64), dimension (:), allocatable :: sno_hru
    real(real64), dimension (:), allocatable :: canstor
    real(real64), dimension (:), allocatable :: gwht
    real(real64), dimension (:), allocatable :: deepst, shallst
    real(real64), dimension (:), allocatable :: orig_snohru, orig_potvol
    real(real64), dimension (:), allocatable :: orig_shallst, orig_deepst
    real(real64), dimension (:), allocatable :: orig_pndvol
    real(real64), dimension (:), allocatable :: orig_wetvol
    real(real64), dimension (:), allocatable :: orig_solsw
    real(real64), dimension (:), allocatable :: wtab, wtab_mn, wtab_mx
    real(real64), dimension (:, :), allocatable :: snoeb
    real(real64), dimension (:, :), allocatable :: bss, surf_bs
    real(real64), dimension (:, :), allocatable :: orig_snoeb
    real(real64), dimension (:), allocatable :: hhstor
    real(real64), dimension (:, :), allocatable :: sol_watp
  end type water_state_type
  type(water_state_type) :: water_state_data

  ! Runoff, evapotranspiration, drainage and other water movements.
  type :: water_flux_type
    real(real64), dimension (:), allocatable :: qdayout
    real(real64) :: tloss, inflpcp, snomlt, snofall, qtile, latlyr
    real(real64) :: pndloss, wetloss, potloss, lpndloss, lwetloss
    real(real64) :: qdfr, sdti
    real(real64) :: rtevp, rttlc, resflwi
    real(real64) :: resflwo, respcp, resev, ressep
    real(real64) :: canev
    real(real64) :: wetpcp, pndpcp, wetsep
    real(real64) :: pndsep, wetev, pndev, pndflwi, wetflwi
    real(real64) :: pndflwo, wetflwo
    real(real64) :: evrch, evlai, pet_day, ep_day
    real(real64) :: snoev
    real(real64) :: es_day
    real(real64) :: ep_max
    real(real64) :: spadyo, spadyev, spadysp, spadyrfv
    real(real64) :: spadyosp
    real(real64) :: qday
    real(real64) :: etday
    real(real64) :: gwseep, revapday
    real(real64) :: qdbank, potpcpmm, potevmm, potsepmm, potflwo
    real(real64) :: trnsrch

    ! New pothole variables
    real(real64), dimension (:), allocatable :: spill_hru, tile_out, hru_in
    real(real64), dimension (:), allocatable :: spill_precip, pot_seep
    real(real64), dimension (:), allocatable :: pot_evap

    ! Mch = max number of channels
    real(real64), dimension (:), allocatable :: flwin, flwout
    real(real64), dimension (:), allocatable :: sub_qd
    real(real64), dimension (:), allocatable :: sub_tran
    real(real64), dimension (:), allocatable :: sub_subp, sub_etday
    real(real64), dimension (:), allocatable :: sub_wyld, sub_surfq
    real(real64), dimension (:), allocatable :: qird
    real(real64), dimension (:), allocatable :: sub_gwq, sub_sep
    real(real64), dimension (:), allocatable :: sub_lat
    real(real64), dimension (:), allocatable :: sub_latq, sub_gwq_d, sub_tileq
    real(real64), dimension (:), allocatable :: sub_vaptile

    ! Drains
    real(real64) :: vap_tile
    real(real64), dimension (:, :), allocatable :: sub_hhqd
    real(real64), dimension (:), allocatable :: evrsv
    real(real64), dimension (:), allocatable :: pot_tilemm
    real(real64), dimension (:), allocatable :: pot_tile
    real(real64), dimension (:), allocatable :: potflwi
    real(real64), dimension (:), allocatable :: evpot
    real(real64), dimension (:), allocatable :: evpnd, evwet
    real(real64), dimension (:), allocatable :: subp
    real(real64), dimension (:), allocatable :: gw_q
    real(real64), dimension (:), allocatable :: gw_qdeep
    real(real64), dimension (:), allocatable :: gw_delaye, rchrg_dp
    real(real64), dimension (:), allocatable :: rchrg
    real(real64), dimension (:), allocatable :: rchrg_src
    real(real64), dimension (:), allocatable :: qdr
    real(real64), dimension (:), allocatable :: latq
    real(real64), dimension (:), allocatable :: tileq
    real(real64), dimension (:), allocatable :: surfq
    real(real64), dimension (:, :), allocatable :: rfqeo_30d, eo_30d
    real(real64), dimension (:), allocatable :: hsdti
    real(real64), dimension (:), allocatable :: hhqday
    real(real64), dimension(:, :), allocatable :: sub_subp_dt
    real(real64), dimension(:), allocatable :: hrtevp, hrttlc

    ! Subdaily reservoir modeling by Jaehak Jeong
    real(real64), dimension(:), allocatable :: hhresflwi, hhresflwo
  end type water_flux_type
  type(water_flux_type) :: water_flux_data

  ! Hydraulic and routing parameters, geometry, and routing work arrays.
  type :: hydrology_type
    real(real64) :: prf_bsn
    real(real64), dimension (:), allocatable :: co_p, surlag

    ! Arrays for Landscape Transport Capacity 5/28/2009 nadia
    real(real64), dimension (:), allocatable :: l_k1, l_k2, l_lambda, l_beta
    real(real64), dimension (:), allocatable :: l_gama, l_harea, l_vleng
    real(real64), dimension (:), allocatable :: l_vslope, l_ktc

    ! New arrays for routing units
    real(real64), dimension (:, :), allocatable :: hru_rufr, daru_km, ru_k
    real(real64), dimension (:, :), allocatable :: ru_c, ru_eiq, ru_ovsl, ru_a
    real(real64), dimension (:, :), allocatable :: ru_ovs, ru_ktc
    real(real64), dimension (:), allocatable :: gwq_ru
    integer(int64), dimension (:), allocatable :: ils2, ils2flag
    integer(int64) :: iru, mru, mhyd_bsn, ils_nofig
    integer(int64), dimension (:), allocatable :: irtun
    real(real64) :: peakr
    real(real64) :: sq_rto
    real(real64) :: crk
    real(real64) :: rtwtr, ressa
    real(real64) :: rttime, rchdep
    real(real64) :: volcrmin
    real(real64) :: surlag_bsn
    real(real64) :: adj_pkr
    real(real64) :: rchwtr
    real(real64) :: rcharea
    real(real64) :: lyrtile, lyrtilex
    real(real64) :: rnum1
    real(real64) :: cncoef
    real(real64) :: tb_adj, cn_froz
    real(real64) :: depimp_bsn, ddrain_bsn, tdrain_bsn, gdrain_bsn
    real(real64) :: re_bsn, sdrain_bsn, sstmaxd_bsn
    real(real64) :: drain_co_bsn, pc_bsn, latksatf_bsn

    ! Drainmod tile equations  01/2006
    integer(int64) :: ismax, itdrn, iwtdn
    real(real64), dimension (:), allocatable :: ch_wi, ch_d
    real(real64), dimension (:), allocatable :: alpha_bnk, alpha_bnke
    real(real64), dimension (:), allocatable :: ch_li, ch_si
    real(real64), dimension (:), allocatable :: ch_wdr
    real(real64), dimension (:), allocatable :: chside
    real(real64), dimension (:, :), allocatable :: wurch

    ! Msub = max number of subbasins
    real(real64), dimension (:), allocatable :: ch_revap, dep_chan
    real(real64), dimension (:), allocatable :: subfr_nowtr
    real(real64), dimension (:), allocatable :: cncoef_sub, dr_sub
    real(real64), dimension (:), allocatable :: wcklsp
    real(real64), dimension (:), allocatable :: sub_tc
    real(real64), dimension (:), allocatable :: sub_elev
    real(real64), dimension (:), allocatable :: wnan
    real(real64), dimension (:, :), allocatable :: ch_k
    real(real64), dimension (:, :), allocatable :: ch_w, ch_s, ch_n
    real(real64), dimension (:, :), allocatable :: uh, hqdsave

    ! Drainmod tile equations  01/2006
    real(real64), dimension (:, :), allocatable :: conk
    real(real64), dimension (:), allocatable :: br1, res_k
    real(real64), dimension (:), allocatable :: res_psa
    real(real64), dimension (:), allocatable :: br2, res_rr
    real(real64), dimension (:), allocatable :: wurtnf
    real(real64), dimension (:), allocatable :: res_esa
    real(real64), dimension (:), allocatable :: oflowmn_fps, starg_fps
    real(real64), dimension (:), allocatable :: weirc, weirk, weirw
    real(real64), dimension (:), allocatable :: acoef, bcoef, ccoef
    real(real64), dimension (:, :), allocatable :: starg, oflowmx, oflowmn
    real(real64), dimension (:, :), allocatable :: wuresn
    real(real64), dimension (:, :, :), allocatable :: res_out

    ! Mhyd = max number of hydrograph nodes
    real(real64), dimension (:), allocatable :: rnum1s, hyd_dakm
    real(real64), dimension (:, :), allocatable :: varoute, shyd, vartran
    real(real64), dimension (:, :, :), allocatable :: hhvaroute
    real(real64), dimension (:), allocatable :: pot_fr, potsa
    real(real64), dimension (:), allocatable :: wfsh
    real(real64), dimension (:), allocatable :: newrti
    real(real64), dimension (:), allocatable :: dis_stream
    real(real64), dimension (:), allocatable :: pot_k
    real(real64), dimension (:), allocatable :: esco, slsubbsn, hru_slp
    real(real64), dimension (:), allocatable :: rch_dakm, cn1
    real(real64), dimension (:), allocatable :: cn2, lat_ttime, flowfr
    real(real64), dimension (:), allocatable :: tile_ttime
    real(real64), dimension (:), allocatable :: ov_n
    real(real64), dimension (:), allocatable :: cn3
    real(real64), dimension (:), allocatable :: twlpnd, twlwet  ! Srini pond/wet infiltration to shallow gw storage
    real(real64), dimension (:), allocatable :: pnd_fr, pnd_psa, pnd_k
    real(real64), dimension (:), allocatable :: pnd_esa
    real(real64), dimension (:), allocatable :: dep_imp
    real(real64), dimension (:), allocatable :: wet_fr, wet_nsa, wet_k
    integer(int64), dimension (:), allocatable :: iwetgw, iwetile
    real(real64), dimension (:), allocatable :: wet_mxsa
    real(real64), dimension (:), allocatable :: cnday
    real(real64), dimension (:), allocatable :: tconc, hru_rmx
    real(real64), dimension (:), allocatable :: t_ov
    real(real64), dimension (:), allocatable :: ovrlnd, ch_l1
    real(real64), dimension (:), allocatable :: delay
    real(real64), dimension (:), allocatable :: alpha_bf, alpha_bfe, gw_spyld
    real(real64), dimension (:), allocatable :: alpha_bf_d, alpha_bfe_d
    real(real64), dimension (:), allocatable :: gw_revap
    real(real64), dimension (:), allocatable :: revapmn
    real(real64), dimension (:), allocatable :: cklsp
    real(real64), dimension (:), allocatable :: gwqmn, tdrain
    real(real64), dimension (:), allocatable :: ddrain, gdrain, brt

    ! Drainmod tile equations  01/2006
    real(real64), dimension (:), allocatable :: ddrain_hru, re, sdrain, sstmaxd
    real(real64), dimension (:), allocatable :: stmaxd, drain_co, pc, latksatf
    real(real64), dimension (:, :), allocatable :: wrt
    real(real64), dimension (:, :), allocatable :: wupnd, phi
    real(real64), dimension (:, :), allocatable :: wat_phi
    real(real64), dimension (:, :), allocatable :: wushal, wudeep
    real(real64), dimension (:, :), allocatable :: drain_d, drain_t, drain_g
    real(real64), dimension (:, :), allocatable :: drain_idep
    integer(int64), dimension (:), allocatable :: ldrain
    integer(int64), dimension (:, :), allocatable :: itdrain, iydrain
    real(real64), dimension (:), allocatable :: hrtwtr, hdepth
    real(real64), dimension (:), allocatable :: hrchwtr
    real(real64), dimension (:), allocatable :: hharea
    real(real64), dimension (:), allocatable :: vel_chan
    real(real64) :: iabstr
    real(real64), dimension (:, :), allocatable :: ovrlnd_dt
    real(real64), dimension (:, :, :), allocatable :: hhsurf_bs
    integer(int64) :: iuh
    real(real64) :: uhalpha, abstinit, abstmax
    real(real64), dimension(:), allocatable :: rhy, init_abstrc
    real(real64), dimension(:), allocatable :: dratio
    real(real64), dimension(:, :, :), allocatable :: rchhr

    ! Tillage_factor: = 1.6 in 30 days after tillage practices occur; otherwise 1.0;
    ! By Zhang for C/N cycling
    ! Flood routing variables by Jaehak Jeong 2017
    real(real64) :: dthy
    integer(int64), dimension(4) :: ihx
    integer(int64), dimension(:), allocatable :: nhy
    real(real64), dimension(:), allocatable :: rchx, rcss, qcap, chxa, chxp
    real(real64), dimension(:, :, :), allocatable :: qhy
  end type hydrology_type
  type(hydrology_type) :: hydrology_data

  ! Nitrate, ammonium, organic nitrogen and associated transformations.
  type :: nitrogen_type
    real(real64), dimension (:), allocatable :: cdn, nperco
    real(real64), dimension (:), allocatable :: cmn, sdnco

    ! Septic variables for output.std
    real(real64) :: fixco, nfixmx
    real(real64) :: wshd_ftotn, wshd_fnh3, wshd_fno3, wshd_forgn
    real(real64) :: wshd_fixn
    real(real64) :: wshd_hmn, wshd_rwn, wshd_rmn, wshd_dnit
    real(real64) :: wshd_voln, wshd_nitn
    real(real64) :: wshd_raino3, basno3f, basorgnf
    real(real64) :: basno3i, basorgni
    real(real64) :: fixn
    real(real64) :: fertn, cfertn
    real(real64) :: fertno3, fertnh3, fertorgn
    real(real64) :: grazn
    real(real64) :: nperco_bsn
    real(real64) :: uno3d, rcn
    real(real64) :: sno3up, n_updis, nactfr
    real(real64) :: no3pcp
    real(real64) :: auton, hmntl, rwntl, rmn2tl
    real(real64) :: wdntl, cmn_bsn
    real(real64) :: resorgno, resno3o, resno2o
    real(real64) :: resnh3o
    real(real64) :: cdn_bsn, sdnco_bsn

    ! Declare mike van liew variables
    real(real64) :: hlife_ngw_bsn, ch_onco_bsn
    real(real64) :: rcn_sub_bsn
    real(real64) :: anion_excl_bsn
    real(real64), dimension (:), allocatable :: orgndaya
    real(real64), dimension (:), allocatable :: no3daya

    ! Change per JGA 9/8/2011 gsm for output.mgt
    real(real64), dimension (:), allocatable :: sol_sumno3
    real(real64), dimension (:), allocatable :: pot_orgn, pot_orgni
    real(real64), dimension (:), allocatable :: pot_no3i
    real(real64), dimension (:), allocatable :: tile_no3o
    real(real64), dimension (:), allocatable :: tile_orgno
    real(real64), dimension (:), allocatable :: ch_onco
    real(real64), dimension (:), allocatable :: ch_orgn
    real(real64), dimension (:), allocatable :: organicn
    real(real64), dimension (:), allocatable :: nitraten, nitriten
    real(real64), dimension (:), allocatable :: ammonian
    real(real64), dimension (:), allocatable :: sub_gwno3
    real(real64), dimension (:), allocatable :: sub_orgn
    real(real64), dimension (:), allocatable :: rcn_sub, rammo_sub
    real(real64), dimension (:), allocatable :: sub_no3, sub_latno3
    real(real64), dimension (:), allocatable :: sub_tileno3
    real(real64), dimension (:), allocatable :: sub_yorgn

    ! Mlyr = max number of soil layers
    real(real64), dimension (:, :), allocatable :: sol_aorgn, sol_fon
    real(real64), dimension (:, :), allocatable :: sol_nh3
    real(real64), dimension (:, :), allocatable :: sol_orgn
    real(real64), dimension (:, :), allocatable :: sol_no3
    real(real64), dimension (:, :), allocatable :: orig_solno3, orig_solorgn
    real(real64), dimension (:, :), allocatable :: orig_solfon
    real(real64), dimension (:, :), allocatable :: orig_solaorgn
    real(real64), dimension (:), allocatable :: theta_n, con_nirr
    real(real64), dimension (:), allocatable :: res_orgn, res_no3
    real(real64), dimension (:), allocatable :: res_no2, res_nh3
    real(real64), dimension (:), allocatable :: orig_resno3, orig_resno2
    real(real64), dimension (:), allocatable :: orig_resnh3, orig_resorgn
    real(real64), dimension (:, :), allocatable :: nsetlr

    ! Mfdb = maximum number of fertilizer in database
    real(real64), dimension (:), allocatable :: forgn, fminn
    real(real64), dimension (:), allocatable :: fnh3n
    real(real64), dimension (:), allocatable :: tnconc, tno3conc
    real(real64), dimension (:), allocatable :: pot_no3l, gwno3
    real(real64), dimension (:), allocatable :: pot_no3
    real(real64), dimension (:), allocatable :: orgn_con
    real(real64), dimension (:), allocatable :: soln_con
    real(real64), dimension (:), allocatable :: n_reduc, n_lag, n_ln, n_lnco
    real(real64), dimension (:), allocatable :: erorgn
    real(real64), dimension (:), allocatable :: pnd_no3s
    real(real64), dimension (:), allocatable :: pnd_no3
    real(real64), dimension (:), allocatable :: pnd_orgn
    real(real64), dimension (:), allocatable :: wet_orgn
    real(real64), dimension (:), allocatable :: anano3
    real(real64), dimension (:), allocatable :: wet_no3
    real(real64), dimension (:), allocatable :: wet_no3s
    real(real64), dimension (:), allocatable :: pnd_no3g
    real(real64), dimension (:), allocatable :: anion_excl
    real(real64), dimension (:), allocatable :: wet_no3g
    real(real64), dimension (:), allocatable :: percn
    real(real64), dimension (:), allocatable :: tauton
    real(real64), dimension (:), allocatable :: tfertn, tgrazn
    real(real64), dimension (:), allocatable :: latno3, no3gw, nplnt
    real(real64), dimension (:), allocatable :: tileno3
    real(real64), dimension (:), allocatable :: sedorgn
    real(real64), dimension (:), allocatable :: surqno3
    real(real64), dimension (:), allocatable :: tcfrtn
    real(real64), dimension (:), allocatable :: drydep_no3, drydep_nh4
    real(real64), dimension (:), allocatable :: orig_pndno3
    real(real64), dimension (:), allocatable :: orig_pndorgn
    real(real64), dimension (:), allocatable :: orig_wetno3
    real(real64), dimension (:), allocatable :: orig_wetorgn
    real(real64), dimension (:), allocatable :: orig_potno3
    real(real64), dimension (:), allocatable :: shallst_n, gw_nloss, rchrg_n
    real(real64), dimension (:, :), allocatable :: rcn_mo, rammo_mo
    real(real64), dimension (:, :), allocatable :: drydep_no3_mo, drydep_nh4_mo
    real(real64), dimension (:), allocatable :: rcn_d, rammo_d
    real(real64), dimension (:), allocatable :: drydep_no3_d, drydep_nh4_d
    real(real64), dimension (:, :), allocatable :: nsetlw
    real(real64), dimension (:, :), allocatable :: nsetlp
    real(real64), dimension (:, :, :), allocatable :: orgnmon
    real(real64), dimension (:, :, :), allocatable :: no3mon, nh3mon
    real(real64), dimension (:, :, :), allocatable :: no2mon
    real(real64), dimension (:, :), allocatable :: orgnyr
    real(real64), dimension (:, :), allocatable :: no3yr, nh3yr, no2yr
    real(real64), dimension (:), allocatable :: orgncnst
    real(real64), dimension (:), allocatable :: no3cnst
    real(real64), dimension (:), allocatable :: nh3cnst, no2cnst
    real(real64), dimension (:), allocatable :: horgn, hnh4
    real(real64), dimension (:), allocatable :: hno2, hno3

    ! Additional nutrient variables by jeong for montana bitterroot
    real(real64), dimension(:), allocatable :: lat_orgn
  end type nitrogen_type
  type(nitrogen_type) :: nitrogen_data

  ! Dissolved and particulate phosphorus and associated transformations.
  type :: phosphorus_type
    real(real64), dimension (:), allocatable :: phoskd, psp
    real(real64) :: percop
    real(real64) :: wshd_fminp
    real(real64) :: wshd_forgp, wshd_ftotp
    real(real64) :: wshd_pup
    real(real64) :: wshd_hmp
    real(real64) :: wshd_rmp, wshd_pas, wshd_pal
    real(real64) :: wshd_plch
    real(real64) :: wshd_pinlet, wshd_ptile
    real(real64) :: basminpf, basorgpf
    real(real64) :: basminpi
    real(real64) :: basorgpi
    real(real64) :: cfertp
    real(real64) :: fertsolp
    real(real64) :: fertorgp
    real(real64) :: fertp, grazp
    real(real64) :: pperco_bsn, phoskd_bsn
    real(real64) :: p_updis
    real(real64) :: psp_bsn
    real(real64) :: autop, hmptl
    real(real64) :: rmptl, rmp1tl, roctl
    real(real64) :: ressolpo, resorgpo
    real(real64) :: ch_opco_bsn
    real(real64), dimension (:), allocatable :: orgpdaya, minpdaya
    real(real64), dimension (:), allocatable :: sol_sumsolp
    real(real64), dimension (:), allocatable :: pot_solp, pot_solpi
    real(real64), dimension (:), allocatable :: pot_orgp, pot_orgpi
    real(real64), dimension (:), allocatable :: pot_mps, pot_mpsi
    real(real64), dimension (:), allocatable :: pot_mpa, pot_mpai
    real(real64), dimension (:), allocatable :: tile_solpo
    real(real64), dimension (:), allocatable :: tile_orgpo, tile_minpso
    real(real64), dimension (:), allocatable :: tile_minpao
    real(real64), dimension (:), allocatable :: ch_opco
    real(real64), dimension (:), allocatable :: ch_orgp
    real(real64), dimension (:), allocatable :: disolvp
    real(real64), dimension (:), allocatable :: organicp
    real(real64), dimension (:), allocatable :: sub_minp
    real(real64), dimension (:), allocatable :: sub_gwsolp
    real(real64), dimension (:), allocatable :: sub_orgp
    real(real64), dimension (:), allocatable :: sub_minpa, sub_minps
    real(real64), dimension (:), allocatable :: sub_tilep
    real(real64), dimension (:), allocatable :: sub_solp
    real(real64), dimension (:), allocatable :: sub_yorgp
    real(real64), dimension (:, :), allocatable :: pperco_sub
    real(real64), dimension (:, :), allocatable :: sol_actp, sol_stap
    real(real64), dimension (:, :), allocatable :: sol_solp
    real(real64), dimension (:, :), allocatable :: sol_orgp
    real(real64), dimension (:, :), allocatable :: sol_fop
    real(real64), dimension (:, :), allocatable :: orig_solsolp, orig_solorgp
    real(real64), dimension (:, :), allocatable :: orig_solfop
    real(real64), dimension (:, :), allocatable :: orig_solactp, orig_solstap
    real(real64), dimension (:), allocatable :: theta_p
    real(real64), dimension (:), allocatable :: con_pirr
    real(real64), dimension (:), allocatable :: res_orgp
    real(real64), dimension (:), allocatable :: res_solp
    real(real64), dimension (:), allocatable :: orig_ressolp, orig_resorgp
    real(real64), dimension (:, :), allocatable :: psetlr
    real(real64), dimension (:), allocatable :: forgp
    real(real64), dimension (:), allocatable :: fminp
    real(real64), dimension (:), allocatable :: tpconc
    real(real64), dimension (:), allocatable :: pot_solpl
    real(real64), dimension (:), allocatable :: orgp_con
    real(real64), dimension (:), allocatable :: solp_con
    real(real64), dimension (:), allocatable :: erorgp
    real(real64), dimension (:), allocatable :: gwminp
    real(real64), dimension (:), allocatable :: pnd_solp
    real(real64), dimension (:), allocatable :: pnd_orgp
    real(real64), dimension (:), allocatable :: wet_orgp

    ! Drainmod tile equations  08/2006
    real(real64), dimension (:), allocatable :: wet_solp
    real(real64), dimension (:), allocatable :: pnd_solpg
    real(real64), dimension (:), allocatable :: surqsolp
    real(real64), dimension (:), allocatable :: wet_solpg
    real(real64), dimension (:), allocatable :: tautop
    real(real64), dimension (:), allocatable :: tfertp, tgrazp
    real(real64), dimension (:), allocatable :: minpgw
    real(real64), dimension (:), allocatable :: tilep
    real(real64), dimension (:), allocatable :: sedminpa, sedminps
    real(real64), dimension (:), allocatable :: sedorgp
    real(real64), dimension (:), allocatable :: tcfrtp
    real(real64), dimension (:), allocatable :: orig_pndsolp
    real(real64), dimension (:), allocatable :: orig_pndorgp
    real(real64), dimension (:), allocatable :: orig_wetsolp
    real(real64), dimension (:), allocatable :: orig_wetorgp
    real(real64), dimension (:, :), allocatable :: psetlp
    real(real64), dimension (:, :), allocatable :: psetlw
    real(real64), dimension (:, :, :), allocatable :: orgpmon
    real(real64), dimension (:, :, :), allocatable :: minpmon
    real(real64), dimension (:, :), allocatable :: orgpyr
    real(real64), dimension (:, :), allocatable :: minpyr
    real(real64), dimension (:), allocatable :: orgpcnst, minpcnst
    real(real64), dimension (:), allocatable :: horgp, hsolp
    real(real64), dimension(:), allocatable :: lat_orgp
    real(real64), dimension (:, :), allocatable :: sol_solp_pre
    real(real64), dimension (:, :), allocatable :: psp_store, ssp_store
    real(real64), dimension (:, :), allocatable :: sol_cal, sol_ph
    integer(int64) :: sol_p_model
  end type phosphorus_type
  type(phosphorus_type) :: phosphorus_data

  ! Pesticide properties, storage, transport and application.
  type :: pesticide_type
    real(real64) :: pst_kg
    integer(int64) :: ipest
    real(real64) :: reactw
    real(real64) :: resuspst, setlpst
    real(real64) :: volatpst
    real(real64) :: respesti
    real(real64) :: bury, difus, reactb, solpesto
    real(real64) :: sorpesto, solpesti, sorpesti
    real(real64) :: pest_sol
    integer(int64) :: mpdb
    integer(int64) :: irtpest
    integer(int64) :: mpst
    real(real64), dimension (:, :), allocatable :: wpstdayo, wpstmono, wpstyro
    real(real64), dimension (:, :), allocatable :: wpstaao
    real(real64), dimension (:, :, :), allocatable :: hrupstd, hrupsta, hrupstm
    real(real64), dimension (:, :, :), allocatable :: hrupsty
    real(real64), dimension (:), allocatable :: drift
    real(real64), dimension (:), allocatable :: chpst_conc, chpst_rea, chpst_vol
    real(real64), dimension (:), allocatable :: chpst_koc, chpst_stl, chpst_rsp
    real(real64), dimension (:), allocatable :: chpst_mix, sedpst_conc
    real(real64), dimension (:), allocatable :: sedpst_rea, sedpst_bry
    real(real64), dimension (:), allocatable :: sedpst_act
    real(real64), dimension (:), allocatable :: orig_sedpstconc
    real(real64), dimension (:), allocatable :: sub_solpst
    real(real64), dimension (:), allocatable :: sub_sorpst
    real(real64), dimension (:, :), allocatable :: sub_pst

    ! Drainmod tile equations  01/2006
    real(real64), dimension (:, :, :), allocatable :: sol_pst, sol_kp
    real(real64), dimension (:, :, :), allocatable :: orig_solpst
    real(real64), dimension (:), allocatable :: lkpst_conc
    real(real64), dimension (:), allocatable :: lkpst_rea, lkpst_vol
    real(real64), dimension (:), allocatable :: lkpst_koc
    real(real64), dimension (:), allocatable :: lkpst_stl, lkpst_rsp, lkpst_mix
    real(real64), dimension (:), allocatable :: lkspst_conc, lkspst_rea
    real(real64), dimension (:), allocatable :: lkspst_bry, lkspst_act
    real(real64), dimension (:), allocatable :: orig_lkpstconc, orig_lkspstconc

    ! Mpdb = max number of pesticides in the database
    real(real64), dimension (:), allocatable :: skoc, ap_ef, decay_f
    real(real64), dimension (:), allocatable :: hlife_f, hlife_s, decay_s
    real(real64), dimension (:), allocatable :: pst_wsol, pst_wof
    integer(int64), dimension (:), allocatable :: nope, pstflg
    real(real64) :: pst_dep
    character(len=10), dimension (:), allocatable :: recmonps
    character(len=10), dimension (:), allocatable :: reccnstps
    real(real64), dimension (:), allocatable :: driftco
    real(real64), dimension (:), allocatable :: cpst_id
    real(real64), dimension (:), allocatable :: cpst_kg
    integer(int64), dimension (:), allocatable :: ipst_freq
    integer(int64), dimension (:), allocatable :: pest_days
    real(real64), dimension (:), allocatable :: pstsol
    real(real64), dimension (:), allocatable :: lat_pst
    real(real64), dimension (:, :), allocatable :: zdb, pst_surq, pst_enr
    real(real64), dimension (:, :), allocatable :: plt_pst, pst_sed
    real(real64), dimension (:),   allocatable :: rstpbsb
    real(real64), dimension (:, :), allocatable :: orig_pltpst
    real(real64), dimension (:, :, :), allocatable :: pst_lag
    integer(int64), dimension (:), allocatable :: hrupest
    integer(int64), dimension (:), allocatable :: ncpest, icpst, ndcpst
    integer(int64), dimension (:), allocatable :: iday_pest
    real(real64), dimension (:), allocatable :: wshd_pstap, wshd_pstdg
    character(len=17), dimension (300) :: pname

    ! Measured input files
    real(real64), dimension (:, :, :), allocatable :: solpstmon, srbpstmon
    real(real64), dimension (:, :), allocatable :: solpstyr
    real(real64), dimension (:, :), allocatable :: srbpstyr
    real(real64), dimension (:), allocatable :: solpstcnst, srbpstcnst
    real(real64), dimension (:), allocatable :: hsolpst, hsorpst

    ! Modifications to Pesticide and Water routing routines by Balaji Narasimhan
    real(real64), dimension (:), allocatable :: lkpst_mass, lkspst_mass
  end type pesticide_type
  type(pesticide_type) :: pesticide_data

  ! Bacterial populations, transport, die-off and biofilm.
  type :: bacteria_type
    ! Arrays for Biofilm variables
    real(real64), dimension (:), allocatable :: biofilm_mumax, biofilm_kinv
    real(real64), dimension (:), allocatable :: biofilm_klw, biofilm_kla
    real(real64), dimension (:), allocatable :: biofilm_cdet, biofilm_bm
    real(real64) :: wdpq
    real(real64) :: wof_p
    real(real64) :: wgpq
    real(real64) :: wdlpq
    real(real64) :: wglpq, wdps
    real(real64) :: wgps
    real(real64) :: wdlps, wglps
    real(real64) :: wdprch
    real(real64) :: bactkdq, wdpf
    real(real64) :: thbact, wpq20, wlpq20, wps20, wlps20, bactrop, bactsedp
    real(real64) :: bactlchp, bactlchlp, wgpf
    real(real64) :: bactrolp, bactsedlp, wdlpf
    real(real64) :: sdiegropq, sdiegrolpq, sdiegrops, sdiegrolps
    real(real64) :: sbactrop, sbactrolp, sbactsedp, sbactsedlp, wof_lp
    real(real64) :: sbactlchp, sbactlchlp
    real(real64) :: wglpf
    real(real64) :: wdlprch, wdpres
    real(real64) :: wdlpres
    real(real64) :: wp20p_plt, bactminp, bactminlp
    real(real64) :: wp20lp_plt, bact_swf, bactmx, bactmin
    real(real64), dimension (:), allocatable :: fcoli
    real(real64), dimension (:), allocatable :: rch_bactp
    real(real64), dimension (:), allocatable :: rch_bactlp
    real(real64), dimension (:), allocatable :: sub_bactp, sub_bactlp
    real(real64), dimension (:), allocatable :: res_bactp, res_bactlp
    real(real64), dimension (:), allocatable :: bactpdb
    real(real64), dimension (:), allocatable :: bactlpdb, bactkddb
    real(real64), dimension (:), allocatable :: fsred
    real(real64), dimension (:), allocatable :: bp1, bp2
    real(real64), dimension (:), allocatable :: bw1, bw2, bactpq
    real(real64), dimension (:), allocatable :: bactp_plt, bactlp_plt
    real(real64), dimension (:), allocatable :: bactlpq
    real(real64), dimension (:), allocatable :: bactps, bactlps
    real(real64), dimension (:, :, :), allocatable :: bactpmon, bactlpmon
    real(real64), dimension (:, :), allocatable :: bactpyr, bactlpyr
    real(real64), dimension (:), allocatable :: bactpcnst
    real(real64), dimension (:), allocatable :: bactlpcnst
    real(real64), dimension (:), allocatable :: hbactp, hbactlp
  end type bacteria_type
  type(bacteria_type) :: bacteria_data

  ! Soil organic matter, coupled carbon and nitrogen pools, and carbon budgets.
  type :: carbon_type
    ! Srin - co2 (EPA)
    real(real64) :: co2_x2, co2_x

    ! Carbon outputs for .hru file
    real(real64), dimension (:), allocatable :: cmup_kgh, cmtot_kgh
    real(real64), dimension (:), allocatable :: co2
    real(real64), dimension (:, :), allocatable :: sol_cbn
    real(real64), dimension (:, :), allocatable :: sol_mc, sol_mn, sol_mp

    ! Sj, june 07 modifications to carbon balance routines
    real(real64), dimension (:, :), allocatable :: sol_n
    integer(int64) :: cswat

    ! Sj & armen changes for SWAT-C
    real(real64), dimension (:), allocatable :: cf, cfh, cfdec

    ! By Zhang for C/N cycling
    ! SOM-residue C/N state variables -- currently included
    real(real64), dimension(:, :), allocatable :: sol_bmc, sol_bmn, sol_hsc, sol_hsn, sol_hpc, sol_hpn, &
      sol_lm, sol_lmc, sol_lmn, sol_ls, sol_lsl, sol_lsc, sol_lsn, sol_rnmn, sol_lslc, sol_lslnc, &
      sol_rspc, sol_woc, sol_won, sol_hp, sol_hs, sol_bm

    ! HSC mass of C present in slow humus (kg ha-1)
    ! HSN mass of N present in slow humus (kg ha-1)
    ! HPC mass of C present in passive humus (kg ha-1)
    ! HPN mass of N present in passive humus (kg ha-1)
    ! LM mass of metabolic litter (kg ha-1)
    ! LMC mass of C in metabolic litter (kg ha-1)
    ! LMN mass of N in metabolic litter (kg ha-1)
    ! LS mass of structural litter (kg ha-1)
    ! LSC mass of C in structural litter (kg ha-1)
    ! LSL mass of lignin in structural litter (kg ha-1)
    ! LSN mass of N in structural litter (kg ha-1)
    ! SOM-residue C/N state variables -- may need to be included
    real(real64), dimension(:, :), allocatable :: sol_cac, sol_cec

    ! Daily updated soil layer associated percolaton and lateral flow Carbon loss
    real(real64), dimension(:, :), allocatable :: sol_percc
    real(real64), dimension(:, :), allocatable :: sol_latc

    ! Daily carbon change by different means (entire soil profile for each HRU)
    real(real64), dimension(:), allocatable :: sedc_d, surfqc_d, latc_d, percc_d, foc_d, nppc_d, &
      rsdc_d, grainc_d, stoverc_d, soc_d, rspc_d, emitc_d

    ! Emitc_d include biomass_c eaten by grazing, burnt
    ! Daily carbon change by different means (entire soil profile for each Subbasin)
    ! Only defined the variables, but not used them in the code
    real(real64), dimension(:), allocatable :: sub_sedc_d, sub_surfqc_d, sub_latc_d, sub_percc_d, &
      sub_foc_d, sub_nppc_d, sub_rsdc_d, sub_grainc_d, sub_stoverc_d, sub_emitc_d, sub_soc_d, &
      sub_rspc_d

    ! Monthly carbon change by different means (entire soil profile for each HRU)
    real(real64), dimension(:), allocatable :: sedc_m, surfqc_m, latc_m, percc_m, foc_m, nppc_m, &
      rsdc_m, grainc_m, stoverc_m, emitc_m, soc_m, rspc_m

    ! Yearly carbon change by different means (entire soil profile for each HRU)
    real(real64), dimension(:), allocatable :: sedc_a, surfqc_a, latc_a, percc_a, foc_a, nppc_a, &
      rsdc_a, grainc_a, stoverc_a, emitc_a, soc_a, rspc_a

    ! Tillage factor on SOM decomposition
    integer(int64), dimension(:), allocatable :: tillage_switch
    real(real64), dimension(:), allocatable :: tillage_depth
    integer(int64), dimension(:), allocatable :: tillage_days
    real(real64), dimension(:), allocatable :: tillage_factor
  end type carbon_type
  type(carbon_type) :: carbon_data

  ! Erosion, sediment transport, deposition and particle size classes.
  type :: sediment_type
    real(real64) :: r2adj_bsn
    real(real64) :: wshd_pndsed
    real(real64) :: ressedc
    real(real64) :: wshd_ressed
    real(real64) :: pndsedin
    real(real64) :: sedrch
    real(real64) :: ressedi, ressedo
    real(real64) :: usle
    real(real64) :: enratio
    real(real64) :: pndsedo, wetsedo
    real(real64) :: wetsedi
    real(real64) :: usle_ei, pndsedc
    real(real64) :: wetsedc
    real(real64) :: spcon_bsn, spexp_bsn
    real(real64) :: potsedo
    real(real64) :: rch_san, rch_sil, rch_cla, rch_sag, rch_lag, rch_gra
    integer(int64) :: ised_det
    real(real64), dimension (:), allocatable :: seddaya
    real(real64), dimension (:), allocatable :: pot_sedin
    real(real64), dimension (:), allocatable :: tile_sedo
    real(real64), dimension (:), allocatable :: sedst

    ! Sediment parameters added by Balaji for the new routines
    real(real64), dimension (:), allocatable :: ch_bnk_san, ch_bnk_sil
    real(real64), dimension (:), allocatable :: ch_bnk_cla, ch_bnk_gra
    real(real64), dimension (:), allocatable :: ch_bed_san, ch_bed_sil
    real(real64), dimension (:), allocatable :: ch_bed_cla, ch_bed_gra
    real(real64), dimension (:), allocatable :: depfp, depsanfp, depsilfp
    real(real64), dimension (:), allocatable :: depclafp, depsagfp, deplagfp
    real(real64), dimension (:), allocatable :: depch, depsanch, depsilch
    real(real64), dimension (:), allocatable :: depclach, depsagch, deplagch
    real(real64), dimension (:), allocatable :: depgrach, depgrafp, grast
    real(real64), dimension (:), allocatable :: depprch, depprfp, prf, r2adj
    real(real64), dimension (:), allocatable :: spcon, spexp
    real(real64), dimension (:), allocatable :: sanst, silst, clast, sagst, lagst
    real(real64), dimension (:), allocatable :: pot_san, pot_sil, pot_cla
    real(real64), dimension (:), allocatable :: pot_sag, pot_lag
    real(real64), dimension (:), allocatable :: potsani, potsili, potclai
    real(real64), dimension (:), allocatable :: potsagi, potlagi
    real(real64), dimension (:), allocatable :: sanyld, silyld, clayld, sagyld
    real(real64), dimension (:), allocatable :: lagyld, grayld
    real(real64), dimension (:), allocatable :: res_san, res_sil, res_cla
    real(real64), dimension (:), allocatable :: res_sag, res_lag, res_gra
    real(real64), dimension (:), allocatable :: pnd_san, pnd_sil, pnd_cla
    real(real64), dimension (:), allocatable :: pnd_sag, pnd_lag
    real(real64), dimension (:), allocatable :: wet_san, wet_sil, wet_cla
    real(real64), dimension (:), allocatable :: wet_lag, wet_sag
    real(real64) :: ressano, ressilo, resclao, ressago, reslago, resgrao
    real(real64) :: ressani, ressili, resclai, ressagi, reslagi, resgrai
    real(real64) :: potsano, potsilo, potclao, potsago, potlago
    real(real64) :: pndsanin, pndsilin, pndclain, pndsagin, pndlagin
    real(real64) :: pndsano, pndsilo, pndclao, pndsago, pndlago
    real(real64), dimension (:), allocatable :: ch_di, ch_erod, ch_l2, ch_cov
    real(real64), dimension (:), allocatable :: ch_cov1, ch_cov2, ch_bnk_bd
    real(real64), dimension (:), allocatable :: ch_bed_bd, ch_bnk_kd, ch_bed_kd
    real(real64), dimension (:), allocatable :: ch_bnk_d50, ch_bed_d50
    real(real64), dimension (:), allocatable :: tc_bed, tc_bnk
    integer(int64), dimension (:), allocatable :: ch_eqn
    real(real64), dimension (:), allocatable :: sub_sedpa, sub_sedps
    real(real64), dimension (:), allocatable :: sub_sedy
    real(real64), dimension (:), allocatable :: sub_dsan, sub_dsil, sub_dcla
    real(real64), dimension (:), allocatable :: sub_dsag, sub_dlag
    real(real64), dimension (:, :), allocatable :: ch_erodmo
    real(real64), dimension (:, :), allocatable :: hsdsave

    ! Mres = max number of reservoirs
    real(real64), dimension (:), allocatable :: velsetlr, velsetlp
    real(real64), dimension (:), allocatable :: res_sed
    real(real64), dimension (:), allocatable :: sed_stlr
    real(real64), dimension (:), allocatable :: res_nsed
    real(real64), dimension (:), allocatable :: orig_ressed
    real(real64), dimension (:), allocatable :: potsedi
    real(real64), dimension (:), allocatable :: pot_nsed
    real(real64), dimension (:), allocatable :: pot_sed
    real(real64), dimension (:), allocatable :: sed_con
    real(real64), dimension (:), allocatable :: usle_ls
    real(real64), dimension (:), allocatable :: usle_p
    real(real64), dimension (:), allocatable :: lat_sed
    real(real64), dimension (:), allocatable :: sed_stl
    real(real64), dimension (:), allocatable :: pnd_sed, pnd_nsed
    real(real64), dimension (:), allocatable :: wet_sed, wet_nsed
    real(real64), dimension (:), allocatable :: usle_k
    real(real64), dimension (:), allocatable :: usle_cfac, usle_eifac
    real(real64), dimension (:), allocatable :: usle_mult

    ! Drainmod tile equations  08/2006
    real(real64), dimension (:), allocatable :: cumei, cumeira
    real(real64), dimension (:), allocatable :: trapeff
    real(real64), dimension (:), allocatable :: sedyld
    real(real64), dimension (:), allocatable :: pnd_psed
    real(real64), dimension (:), allocatable :: wet_psed
    real(real64), dimension (:), allocatable :: orig_pndsed
    real(real64), dimension (:), allocatable :: orig_wetsed
    real(real64), dimension (:), allocatable :: orig_potsed
    real(real64), dimension (:), allocatable :: det_san, det_sil, det_cla
    real(real64), dimension (:), allocatable :: det_sag, det_lag
    real(real64), dimension (:, :, :), allocatable :: sedmon
    real(real64), dimension (:, :), allocatable :: sedyr
    real(real64), dimension (:), allocatable :: sedcnst
    real(real64), dimension (:), allocatable :: hsedyld, hsedst
    real(real64), dimension (:), allocatable :: ubntss
    real(real64), dimension (:, :), allocatable :: sub_ubntss

    ! Subdaily erosion modeling by Jaehak Jeong
    integer(int64) :: sed_ch
    real(real64) :: eros_spl, rill_mult, eros_expo, sedprev, c_factor
    real(real64) :: sig_g, ch_d50
    real(real64), dimension(:, :), allocatable :: hhsedy
    real(real64), dimension(:, :), allocatable :: sub_hhsedy
    real(real64), dimension(:), allocatable :: hhressedi, hhressedo
  end type sediment_type
  type(sediment_type) :: sediment_data

  ! Crop properties, plant growth, stress and harvest.
  type :: plant_type
    type (precip_pet_moving_average), dimension(:), allocatable :: ppet  ! Dimensioned by subbasin

    ! Change per JGA 8/31/2011 gsm for output.mgt
    real(real64) :: yield
    real(real64) :: yieldgrn, yieldbms, yieldtbr, yieldn, yieldp
    real(real64) :: hi_bms, hi_rsd, yieldrsd
    real(real64) :: rsd_covco
    real(real64) :: wshd_yldn, wshd_yldp
    real(real64) :: wshd_wstrs, wshd_nstrs, wshd_pstrs, wshd_tstrs
    real(real64) :: wshd_astrs
    real(real64) :: bioday
    real(real64) :: rsdco
    real(real64) :: dorm_hr
    real(real64) :: decr_min
    integer(int64) :: igropt
    real(real64), dimension (:), allocatable :: hi_targ, bio_targ, tnyld
    real(real64), dimension (:), allocatable :: strsw_sum, strstmp_sum
    real(real64), dimension (:), allocatable :: strsn_sum, strsp_sum
    real(real64), dimension (:), allocatable :: strsa_sum
    real(real64), dimension (:, :), allocatable :: yldkg, bio_hv
    real(real64), dimension (:), allocatable :: phutot
    real(real64), dimension (:, :), allocatable :: sol_rsd
    real(real64), dimension (:, :), allocatable :: orig_solrsd
    real(real64), dimension (:), allocatable :: phusw, phusw_nocrop
    real(real64), dimension (:, :), allocatable :: phu_op

    ! Mcrdb = maximum number of crops in database
    real(real64), dimension (:), allocatable :: wac21, wac22, cnyld, rsdco_pl
    real(real64), dimension (:), allocatable :: wsyf, leaf1, leaf2, alai_min
    real(real64), dimension (:), allocatable :: t_base, t_opt, hvsti, bio_e
    real(real64), dimension (:), allocatable :: vpd2, gsi, chtmx, wavp, cvm
    real(real64), dimension (:), allocatable :: blai, dlai, rdmx, cpyld, bio_leaf
    real(real64), dimension (:), allocatable :: bio_n1, bio_n2, bio_p1, bio_p2
    real(real64), dimension (:), allocatable :: bmx_trees, ext_coef, bm_dieoff
    real(real64), dimension (:), allocatable :: rsr1, rsr2
    real(real64), dimension (:, :), allocatable :: pltnfr, pltpfr
    integer(int64), dimension (:), allocatable :: idc, mat_yrs
    real(real64), dimension (:), allocatable :: phuacc
    real(real64), dimension (:), allocatable :: epco
    real(real64), dimension (:), allocatable :: canmx
    real(real64), dimension (:), allocatable :: yldanu
    real(real64), dimension (:), allocatable :: bio_ms, strsw
    real(real64), dimension (:), allocatable :: yldaa
    real(real64), dimension (:), allocatable :: strsa
    real(real64), dimension (:), allocatable :: rsdin
    real(real64), dimension (:), allocatable :: rwt, olai
    real(real64), dimension (:), allocatable :: cht
    real(real64), dimension (:), allocatable :: lai_aamx
    real(real64), dimension (:), allocatable :: bio_eat, bio_trmp  ! NUBZ
    integer(int64), dimension (:), allocatable :: idplt, wstrs_id
    real(real64), dimension (:, :), allocatable :: bio_aahv
    real(real64), dimension (:), allocatable :: bio_min
    real(real64), dimension (:), allocatable :: pplnt
    real(real64), dimension (:), allocatable :: strsn
    real(real64), dimension (:), allocatable :: strsp, strstmp
    real(real64), dimension (:), allocatable :: phubase, bio_yrms, hvstiadj
    real(real64), dimension (:), allocatable :: laimxfr, laiday
    real(real64), dimension (:), allocatable :: plantn, plt_et
    real(real64), dimension (:), allocatable :: plt_pet, plantp, bio_aams
    real(real64), dimension (:), allocatable :: bio_aamx, lai_yrmx, dormhr
    real(real64), dimension (:), allocatable :: orig_alai, orig_bioms, pltfr_n
    real(real64), dimension (:), allocatable :: orig_phuacc, pltfr_p
    real(real64), dimension (:), allocatable :: orig_phu, phu_plt
    real(real64), dimension (:), allocatable :: tnylda
    real(real64), dimension (:, :), allocatable :: yldn
    real(real64), dimension (:, :), allocatable :: cropno_upd, hi_upd, laimx_upd
    real(real64), dimension (:, :, :), allocatable :: phug
    integer(int64), dimension (:), allocatable :: igro
    integer(int64), dimension (:), allocatable :: nstress
    integer(int64), dimension (:), allocatable :: igrotree
    integer(int64), dimension (:), allocatable :: idorm
    integer(int64), dimension (:), allocatable :: orig_igro
    character(len=4) :: cpnm(10000)
    real(real64), dimension (:), allocatable :: rtfr
    integer(int64) :: dorm_flag
    real(real64), dimension (:), allocatable :: harv_min
    real(real64) :: bio_init, lai_init, cnop, hi_ovr, harveff, frac_harvk
  end type plant_type
  type(plant_type) :: plant_data

  ! Soil profile properties and layer geometry.
  type :: soil_type
    real(real64) :: ffcb
    real(real64) :: sol_rd
    real(real64) :: smxco
    real(real64), dimension (:), allocatable :: sub_sumfc
    real(real64), dimension (:), allocatable :: sub_bd
    real(real64), dimension (:, :), allocatable :: sol_tmp
    real(real64), dimension (:, :), allocatable :: sol_awc, sol_prk
    real(real64), dimension (:, :), allocatable :: conv_wt
    real(real64), dimension (:, :), allocatable :: sol_ul, sol_fc, crdep
    real(real64), dimension (:, :), allocatable :: sol_z, sol_up, sol_bd
    real(real64), dimension (:, :), allocatable :: flat, sol_hk, sol_clay

    ! Added 1/27/09 when making septic changes
    real(real64), dimension (:, :), allocatable :: sol_por, sol_wp
    real(real64), dimension (:, :), allocatable :: sol_hum, sol_wpmm
    real(real64), dimension (:, :), allocatable :: sol_k
    real(real64), dimension (:, :), allocatable :: sol_silt, sol_sand, sol_rock
    real(real64), dimension (:, :), allocatable :: orig_soltmp
    real(real64), dimension (:), allocatable :: sumix
    real(real64), dimension (:), allocatable :: biomix
    real(real64), dimension (:), allocatable :: sol_zmx
    real(real64), dimension (:), allocatable :: slsoil, sol_cov
    real(real64), dimension (:), allocatable :: sol_sumul
    real(real64), dimension (:), allocatable :: sol_alb
    real(real64), dimension (:), allocatable :: sol_sumfc
    real(real64), dimension (:), allocatable :: sol_avpor
    real(real64), dimension (:), allocatable :: ffc
    real(real64), dimension (:), allocatable :: sol_avbd
    real(real64), dimension (:), allocatable :: sol_crk
    real(real64), dimension (:), allocatable :: sol_cnsw
    real(real64), dimension (:), allocatable :: sol_sumwp
    real(real64), dimension (:), allocatable :: orig_sumix
    real(real64), dimension (:), allocatable :: orig_solcov
    integer(int64), dimension (:), allocatable :: sol_nly
    character(len=1), dimension (:), allocatable :: hydgrp

    ! Sj, dec 07 dynamic bulk density
    real(real64), dimension (:, :), allocatable :: sol_bdp
    real(real64), dimension (:), allocatable :: stsol_rd
  end type soil_type
  type(soil_type) :: soil_data

  ! Septic inputs, biozone properties and septic system outputs.
  type :: septic_type
    ! Septic variables for output.std
    real(real64) :: wshd_sepno3, wshd_sepnh3, wshd_seporgn, wshd_sepfon
    real(real64) :: wshd_seporgp, wshd_sepfop, wshd_sepsolp, wshd_sepbod
    real(real64) :: wshd_sepmm
    integer(int64), dimension (:), allocatable :: isep_hru
    real(real64) :: sepday
    real(real64) :: sepcrk, sepcrktot
    integer(int64) :: i_subhw
    character(len=13) :: septdb

    ! Apex/command output files
    ! Septic inputs
    ! Septic change added iseptic 1/28/09 gsm
    integer(int64) :: msdb, iseptic
    real(real64), dimension (:), allocatable :: sptqs, percp
    real(real64), dimension (:), allocatable :: sptbodconcs, spttssconcs
    real(real64), dimension (:), allocatable :: spttnconcs, sptnh4concs
    real(real64), dimension (:), allocatable :: sptno3concs, sptno2concs
    real(real64), dimension (:), allocatable :: sptorgnconcs, spttpconcs
    real(real64), dimension (:), allocatable :: sptminps, sptorgps
    real(real64), dimension (:), allocatable :: sptfcolis, failyr, qstemm

    ! Septic changes added 1/28/09 gsm
    real(real64), dimension (:), allocatable :: bio_amn, bio_bod, biom, rbiom
    real(real64), dimension (:), allocatable :: bio_ntr, bz_perc
    real(real64), dimension (:), allocatable :: plqm, sep_cap, bz_area
    real(real64), dimension (:), allocatable :: bz_z, bz_thk, bio_bd

    ! Carbon outputs for .hru file
    real(real64), dimension (:), allocatable :: coeff_bod_dc, coeff_bod_conv
    real(real64), dimension (:), allocatable :: coeff_fc1, coeff_fc2
    real(real64), dimension (:), allocatable :: coeff_fecal, coeff_plq
    real(real64), dimension (:), allocatable :: coeff_mrt, coeff_rsp
    real(real64), dimension (:), allocatable :: coeff_slg1, coeff_slg2
    real(real64), dimension (:), allocatable :: coeff_nitr, coeff_denitr
    real(real64), dimension (:), allocatable :: coeff_pdistrb, coeff_solpslp
    real(real64), dimension (:), allocatable :: coeff_solpintc, coeff_psorpmax

    ! Septic system by Jaehak Jeong
    integer(int64), dimension (:), allocatable :: i_sep, isep_typ
    integer(int64), dimension (:), allocatable :: isep_opt, sep_tsincefail
    integer(int64), dimension (:), allocatable :: isep_tfail, isep_iyr
    integer(int64), dimension (:), allocatable :: sep_strm_dist, sep_den
    real(real64), dimension (:), allocatable :: sepbtm
  end type septic_type
  type(septic_type) :: septic_data

  ! Management schedules, irrigation and agricultural operations.
  type :: management_type
    real(real64) :: burn_frlb

    ! Drainmod tile equations  01/2006
    integer(int64) :: imgt, ifrttyp
    integer(int64) :: mnr, mcut, mgr
    integer(int64) :: iopera
    integer(int64) :: iops
    integer(int64) :: mapp
    integer(int64), dimension(100) :: ida_lup
    integer(int64) :: no_lup, no_up
    integer(int64), dimension (:), allocatable :: mores
    integer(int64), dimension (:), allocatable :: iflod1r, iflod2r, ndtargr
    real(real64), dimension (:), allocatable :: irramt
    integer(int64), dimension (:), allocatable :: nop
    integer(int64), dimension (:), allocatable :: yr_skip, isweep
    integer(int64), dimension (:), allocatable :: icrmx, nopmx

    ! New management scehduling variables
    integer(int64), dimension (:, :), allocatable :: mgtop, idop
    integer(int64), dimension (:, :), allocatable :: mgt1iop, mgt2iop, mgt3iop
    real(real64), dimension (:, :), allocatable :: mgt4op, mgt5op, mgt6op
    real(real64), dimension (:, :), allocatable :: mgt7op, mgt8op, mgt9op
    real(real64), dimension (:, :), allocatable :: mgt10iop
    character(len=8), dimension (200) :: fertnm

    ! Mapp = max number of applications
    real(real64) :: sweepeff, frt_kg

    ! Added pst_dep to statement below 3/31/08 gsm
    ! Burn 3/5/09
    ! Mnr = max number years of rotation
    ! Burn 3/5/09
    ! Mtil = max number tillages in database
    ! Drainmod tile equations   06/2006
    real(real64), dimension (:), allocatable :: ranrns_hru
    integer(int64), dimension (:), allocatable :: itill

    ! Drainmod tile equations   06/2006
    real(real64), dimension (:), allocatable :: effmix, deptil, ranrns
    character(len=8), dimension (550) :: tillnm
    integer(int64), dimension (:), allocatable :: ioper
    real(real64), dimension (:), allocatable :: flowmin, divmax
    real(real64), dimension (:), allocatable :: auto_eff
    real(real64), dimension (:), allocatable :: aairr
    real(real64), dimension (:), allocatable :: shallirr, deepirr
    real(real64), dimension (:), allocatable :: irr_mx, auto_wstr
    real(real64), dimension (:), allocatable :: cfrt_id, cfrt_kg
    real(real64), dimension (:), allocatable :: irr_asq, irr_eff
    real(real64), dimension (:), allocatable :: irrsq, irrefm
    integer(int64), dimension (:), allocatable :: ifrt_freq, irr_noa
    integer(int64), dimension (:), allocatable :: irr_sc, irr_no, irr_daymin, irr_daycur
    integer(int64), dimension (:), allocatable :: imp_trig, fert_days, irr_sca
    real(real64), dimension (:), allocatable :: cumrt, cumrai
    real(real64), dimension (:), allocatable :: afrt_surface
    real(real64) :: frt_surface
    real(real64), dimension (:), allocatable :: auto_nyr, auto_napp
    real(real64), dimension (:), allocatable :: manure_kg, auto_nstrs
    real(real64), dimension (:, :), allocatable :: fire_cn
    integer(int64), dimension (:), allocatable :: nrelease, swtrg
    integer(int64), dimension (:), allocatable :: nro, nrot, nfert
    integer(int64), dimension (:), allocatable :: nirr, iflod1, iflod2, ndtarg
    integer(int64), dimension (:), allocatable :: iafrttyp

    ! Burn
    integer(int64), dimension (:), allocatable :: grz_days
    integer(int64), dimension (:), allocatable :: nmgt, icr, ncut, nsweep, nafert
    integer(int64), dimension (:), allocatable :: irn, irrno
    integer(int64), dimension (:), allocatable :: igrz, ndeat, ngr, ncf
    integer(int64), dimension (:), allocatable :: iday_fert, icfrt
    integer(int64), dimension (:), allocatable :: ndcfrt
    integer(int64), dimension (:), allocatable :: ntil, irrsc
    integer(int64), dimension (:), allocatable :: iwatable, curyr_mat
    integer(int64), dimension (:), allocatable :: irr_flag
    integer(int64), dimension (:), allocatable :: irra_flag
    integer(int64), dimension (:, :), allocatable :: ncrops
    integer(int64), dimension (:), allocatable :: manure_id

    ! Gsm added for sdr (drainage) 7/24/08
    integer(int64), dimension (:, :), allocatable :: mgt_sdr, idplrot
    integer(int64), dimension (:, :), allocatable :: iopday, iopyr, mgt_ops
    character(len=1), dimension (:), allocatable :: kirr

    ! Armen Jan 08
    real(real64), dimension (:, :), allocatable :: tillagef
    real(real64) :: bf_flg
    integer(int64), dimension (:, :), allocatable :: a_days, b_days
    real(real64), dimension (:), allocatable :: fstap, min_res
  end type management_type
  type(management_type) :: management_data

  ! Conservation practices, urban BMPs and low-impact development.
  type :: conservation_type
    real(real64) :: vcrit, res_stlr_co
    character(len=13) :: dpd_file, wpd_file, rib_file, sfb_file, lid_file

    ! Mudb = maximum number of land types in urban database
    real(real64), dimension (:), allocatable :: fimp, curbden, urbcoef, dirtmx
    real(real64), dimension (:), allocatable :: thalf
    real(real64), dimension (:), allocatable :: fcimp, urbcn2

    ! Mhru = maximum number of hydrologic response units
    real(real64), dimension (:), allocatable :: grwat_n, grwat_i, grwat_l
    real(real64), dimension (:), allocatable :: grwat_w, grwat_d
    real(real64), dimension (:), allocatable :: grwat_s, grwat_spcon
    real(real64), dimension (:), allocatable :: tc_gwat
    integer(int64), dimension (:), allocatable :: ngrwat
    real(real64), dimension (:), allocatable :: filterw
    real(real64), dimension (:), allocatable :: twash
    real(real64), dimension (:), allocatable :: fld_fr
    real(real64), dimension (:), allocatable :: rip_fr
    real(real64), dimension (:, :), allocatable :: gwati, gwatn, gwatl
    real(real64), dimension (:, :), allocatable :: gwatw, gwatd, gwatveg
    real(real64), dimension (:, :), allocatable :: gwata, gwats, gwatspcon
    real(real64), dimension (:, :), allocatable :: terr_p, terr_cn, terr_sl
    real(real64), dimension (:, :), allocatable :: cont_cn, cont_p, filt_w
    real(real64), dimension (:, :), allocatable :: strip_n, strip_cn, strip_c
    real(real64), dimension (:, :), allocatable :: strip_p
    integer(int64), dimension (:), allocatable :: urblu
    integer(int64), dimension (:), allocatable :: iurban
    integer(int64), dimension (:), allocatable :: irip, ifld
    integer(int64), dimension (:, :), allocatable :: iterr, iyterr
    integer(int64), dimension (:, :), allocatable :: icont, iycont
    integer(int64), dimension (:, :), allocatable :: ifilt, iyfilt
    integer(int64), dimension (:, :), allocatable :: istrip, iystrip

    ! Additional buffer and filter strip variables Mike White
    real(real64), dimension (:), allocatable :: vfscon, vfsratio, vfsch, vfsi
    real(real64), dimension (:, :), allocatable :: filter_i, filter_ratio
    real(real64), dimension (:, :), allocatable :: filter_con, filter_ch
    integer(int64) :: urban_flag
    real(real64), dimension (:), allocatable :: ubnrunoff
    real(real64), dimension (:, :), allocatable :: sub_ubnrunoff

    ! Bmp modeling by jaehak jeong
    character(len=4), dimension(:), allocatable :: lu_nodrain
    integer(int64), dimension(:), allocatable :: bmpdrain
    real(real64), dimension(:), allocatable :: sub_cn2, sub_ha_urb, bmp_recharge

    ! Sed-fil
    real(real64), dimension(:), allocatable :: sub_ha_imp, subdr_km, subdr_ickm
    real(real64), dimension(:, :), allocatable :: sf_im, sf_iy, sp_sa, sp_pvol, sp_pd, sp_sedi, &
      sp_sede, ft_sa, ft_fsa, ft_dep, ft_h, ft_pd, ft_k, ft_dp, ft_dc, ft_por, tss_den, ft_alp, sf_fr, &
      sp_qi, sp_k, ft_qpnd, sp_dp, ft_qsw, ft_qin, ft_qout, ft_sedpnd, sp_bpw, ft_bpw, ft_sed_cumul, &
      sp_sed_cumul
    integer(int64), dimension(:), allocatable :: num_sf
    integer(int64), dimension(:, :), allocatable :: sf_typ, sf_dim, ft_qfg, sp_qfg, sf_ptp, ft_fc
    real(real64) :: sfsedmean, sfsedstdev  ! Jaehak effluent probability method for urban bmp 2017

    ! Detention pond
    integer(int64), dimension(:), allocatable :: dtp_subnum, dtp_imo, dtp_iyr, dtp_numweir, dtp_numstage, &
      dtp_stagdis, dtp_reltype, dtp_onoff
    integer(int64), dimension(:, :), allocatable :: dtp_weirtype, dtp_weirdim
    real(real64), dimension(:), allocatable :: dtp_evrsv, dtp_inflvol, dtp_totwrwid, dtp_lwratio, &
      dtp_wdep, dtp_totdep, dtp_watdepact, dtp_outflow, dtp_totrel, dtp_backoff, dtp_seep_sa, &
      dtp_evap_sa, dtp_pet_day, dtp_pcpvol, dtp_seepvol, dtp_evapvol, dtp_flowin, dtp_backup_length, &
      dtp_intcept, dtp_expont, dtp_coef1, dtp_coef2, dtp_coef3, dtp_dummy1, dtp_dummy2, dtp_dummy3, &
      dtp_ivol, dtp_ised
    integer(int64), dimension (:, :), allocatable :: so_res_flag, ro_bmp_flag
    real(real64), dimension (:, :), allocatable :: so_res
    real(real64), dimension (:, :), allocatable :: ro_bmp_flo, ro_bmp_sed
    real(real64), dimension (:, :), allocatable :: ro_bmp_bac
    real(real64), dimension (:, :), allocatable :: ro_bmp_pp, ro_bmp_sp
    real(real64), dimension (:, :), allocatable :: ro_bmp_pn, ro_bmp_sn
    real(real64), dimension (:, :), allocatable :: ro_bmp_flos, ro_bmp_seds
    real(real64), dimension (:, :), allocatable :: ro_bmp_bacs
    real(real64), dimension (:, :), allocatable :: ro_bmp_pps, ro_bmp_sps
    real(real64), dimension (:, :), allocatable :: ro_bmp_pns, ro_bmp_sns
    real(real64), dimension (:, :), allocatable :: ro_bmp_flot, ro_bmp_sedt
    real(real64), dimension (:, :), allocatable :: ro_bmp_bact
    real(real64), dimension (:, :), allocatable :: ro_bmp_ppt, ro_bmp_spt
    real(real64), dimension (:, :), allocatable :: ro_bmp_pnt, ro_bmp_snt
    real(real64), dimension (:), allocatable :: bmp_flo, bmp_sed, bmp_bac
    real(real64), dimension (:), allocatable :: bmp_pp, bmp_sp
    real(real64), dimension (:), allocatable :: bmp_pn, bmp_sn, bmp_flag

    ! **salt**
    real(real64), dimension (:), allocatable :: bmp_flos, bmp_seds, bmp_bacs
    real(real64), dimension (:), allocatable :: bmp_pps, bmp_sps
    real(real64), dimension (:), allocatable :: bmp_pns, bmp_sns
    real(real64), dimension (:), allocatable :: bmp_flot, bmp_sedt, bmp_bact
    real(real64), dimension (:), allocatable :: bmp_ppt, bmp_spt
    real(real64), dimension (:), allocatable :: bmp_pnt, bmp_snt
    real(real64), dimension(:, :), allocatable :: dtp_wdratio, dtp_depweir, dtp_diaweir, dtp_retperd, &
      dtp_pcpret, dtp_cdis, dtp_flowrate, dtp_wrwid, dtp_addon

    ! Added for manure Armen Jan 2009
    ! Retention irrigation
    real(real64), dimension(:), allocatable :: ri_subkm, ri_totpvol, irmmdt
    real(real64), dimension(:, :), allocatable :: ri_sed, ri_fr, ri_dim, ri_im, ri_iy, ri_sa, ri_vol, &
      ri_qi, ri_k, ri_dd, ri_evrsv, ri_dep, ri_ndt, ri_pmpvol, ri_sed_cumul, ri_qloss, ri_pumpv, &
      ri_sedi
    character(len=4), dimension(:, :), allocatable :: ri_nirr
    integer(int64), dimension(:), allocatable :: num_ri, ri_luflg, num_noirr

    ! Wet pond
    integer(int64), dimension(:), allocatable :: wtp_subnum, wtp_onoff, wtp_imo, wtp_iyr, wtp_dim, &
      wtp_stagdis, wtp_sdtype, nlid
    real(real64), dimension(:), allocatable :: wtp_pvol, wtp_pdepth, wtp_lenwdth, wtp_extdepth, &
      wtp_hydeff, wtp_evrsv, wtp_sdintc, wtp_sdexp, wtp_sdc1, wtp_sdc2, wtp_sdc3, wtp_pdia, wtp_plen, &
      wtp_pmann, wtp_ploss, wtp_k, wtp_dp, wtp_sedi, wtp_sede, wtp_qi, wtp_sdslope

    ! Van Genuchten equation's coefficients
    real(real64) :: lid_vgcl, lid_vgcm, lid_qsurf_total, lid_farea_sum

    ! Soil water content and amount of accumulated infiltration
    real(real64), dimension(:, :), allocatable :: lid_cuminf_last, lid_sw_last, interval_last, &
      lid_f_last, lid_cumr_last, lid_str_last, lid_farea, lid_qsurf, lid_sw_add, lid_cumqperc_last, &
      lid_cumirr_last, lid_excum_last, lid_str_curday, lid_qsurf_curday  ! Nbs

    ! Green Roof
    integer(int64), dimension(:, :), allocatable :: gr_onoff, gr_imo, gr_iyr
    real(real64), dimension(:, :), allocatable :: gr_farea, gr_solop, gr_etcoef, gr_fc, gr_wp, gr_ksat, &
      gr_por, gr_hydeff, gr_soldpt, gr_dummy1, gr_dummy2, gr_dummy3, gr_dummy4, gr_dummy5

    ! Rain Gerden
    integer(int64), dimension(:, :), allocatable :: rg_onoff, rg_imo, rg_iyr
    real(real64), dimension(:, :), allocatable :: rg_farea, rg_solop, rg_etcoef, rg_fc, rg_wp, rg_ksat, &
      rg_por, rg_hydeff, rg_soldpt, rg_dimop, rg_sarea, rg_vol, rg_sth, rg_sdia, rg_bdia, rg_sts, &
      rg_orifice, rg_oheight, rg_odia, rg_dummy1, rg_dummy2, rg_dummy3, rg_dummy4, rg_dummy5

    ! CiStern
    integer(int64), dimension(:, :), allocatable :: cs_onoff, cs_imo, cs_iyr, cs_grcon
    real(real64), dimension(:, :), allocatable :: cs_farea, cs_vol, cs_rdepth, cs_dummy1, cs_dummy2, &
      cs_dummy3, cs_dummy4, cs_dummy5

    ! Porous paVement
    integer(int64), dimension(:, :), allocatable :: pv_onoff, pv_imo, pv_iyr, pv_solop
    real(real64), dimension(:, :), allocatable :: pv_grvdep, pv_grvpor, pv_farea, pv_drcoef, pv_fc, &
      pv_wp, pv_ksat, pv_por, pv_hydeff, pv_soldpt, pv_dummy1, pv_dummy2, pv_dummy3, pv_dummy4, &
      pv_dummy5

    ! LID general
    integer(int64), dimension(:, :), allocatable :: lid_onoff
    character(len=5), dimension(:, :), allocatable :: lid_lunam
  end type conservation_type
  type(conservation_type) :: conservation_data

  ! Salt concentrations, transport and salinity options.
  type :: salinity_type
    integer(int64) :: isalt

    ! Added 1/27/09 when making septic changes
    real(real64), dimension (:, :), allocatable :: sol_ec
    real(real64), dimension (:), allocatable :: irrsalt

    ! **salt**
    integer(int64), dimension(:), allocatable :: bmp_salt
    real(real64), dimension(:, :), allocatable :: sub_salt, salt_flag, sub_saltmo
    real(real64), dimension(:, :, :), allocatable :: sro_salt, slt_salt
    real(real64), dimension(:, :, :), allocatable :: gw_salt, tile_salt
    real(real64), dimension(:), allocatable :: saltdr
    real(real64) :: ec_int, ec_slp
    integer(int64) :: salt_num
  end type salinity_type
  type(salinity_type) :: salinity_data

  ! Dissolved oxygen, algae, oxygen demand and other water quality variables.
  type :: water_quality_type
    real(real64) :: soxy
    real(real64) :: ai0, ai1, ai2, ai3, ai4, ai5, ai6, rhoq, tfact
    real(real64) :: mumax, lambda0, lambda1, lambda2, k_l, k_n, k_p, p_n
    real(real64) :: reschlao
    real(real64) :: chla_subco
    real(real64) :: bc1_bsn, bc2_bsn, bc3_bsn, bc4_bsn
    integer(int64) :: lao
    real(real64), dimension (:), allocatable :: rch_dox
    real(real64), dimension (:), allocatable :: algae
    real(real64), dimension (:), allocatable :: chlora
    real(real64), dimension (:), allocatable :: rch_cbod
    real(real64), dimension (:), allocatable :: rs1, rs2, rs3, rs4, rs5
    real(real64), dimension (:), allocatable :: rs6, rs7, rk1, rk2, rk3, rk4, rk5
    real(real64), dimension (:), allocatable :: rk6, bc1, bc2, bc3, bc4
    real(real64), dimension (:), allocatable :: sub_chl
    real(real64), dimension (:), allocatable :: sub_cbod, sub_dox
    real(real64), dimension (:), allocatable :: chlar
    real(real64), dimension (:), allocatable :: res_chla, res_seci
    real(real64), dimension (:), allocatable :: seccir
    real(real64), dimension (:), allocatable :: pnd_seci
    real(real64), dimension (:), allocatable :: pnd_chla
    real(real64), dimension (:), allocatable :: secciw
    real(real64), dimension (:), allocatable :: chlaw
    real(real64), dimension (:), allocatable :: wet_chla
    real(real64), dimension (:), allocatable :: wet_seci
    real(real64), dimension (:), allocatable :: doxq
    real(real64), dimension (:), allocatable :: cbodu, chl_a
    real(real64), dimension (:), allocatable :: chlap
    real(real64), dimension (:), allocatable :: seccip
    real(real64), dimension (:, :, :), allocatable :: cmtl1mon, cmtl2mon, cmtl3mon
    real(real64), dimension (:, :, :), allocatable :: chlamon, disoxmon, cbodmon
    real(real64), dimension (:, :), allocatable :: cmtl1yr
    real(real64), dimension (:, :), allocatable :: cmtl2yr, cmtl3yr, chlayr
    real(real64), dimension (:, :), allocatable :: disoxyr, cbodyr
    real(real64), dimension (:), allocatable :: cmtl1cnst, cmtl2cnst
    real(real64), dimension (:), allocatable :: cmtl3cnst, chlacnst, disoxcnst
    real(real64), dimension (:), allocatable :: cbodcnst
    real(real64), dimension (:), allocatable :: halgae
    real(real64), dimension (:), allocatable :: hbod
    real(real64), dimension (:), allocatable :: hdisox, hchla
  end type water_quality_type
  type(water_quality_type) :: water_quality_data

  ! Reporting controls, headings and mixed-constituent output buffers.
  type :: output_type
    real(real64) :: wshd_pndfr
    real(real64) :: wshd_wetfr, wshd_resfr, wshd_resha, wshd_pndha
    integer(int64) :: mstdo
    integer(int64) :: itotb, itots, itoth, isto, isol
    integer(int64) :: iprint
    character(len=80) :: prog

    ! Output files
    ! Added for binary files 3/25/09 gsm
    integer(int64) :: ia_b, ihumus, itemp, isnow
    integer(int64), dimension (:), allocatable :: icolb, icolr, icolrsv, icols
    integer(int64), dimension (:), allocatable :: ipdvar, ipdvab, ipdvas, ipdhru
    real(real64), dimension (:), allocatable :: wshddayo, wshdmono, wshdyro
    real(real64), dimension (:), allocatable :: wshdaao, fcstaao
    real(real64), dimension (:, :), allocatable :: rchmono, rchyro
    real(real64), dimension (:, :), allocatable :: rchaao, rchdy, hrumono, hruyro
    real(real64), dimension (:, :), allocatable :: hruaao, submono, subyro, subaao
    real(real64), dimension (:, :), allocatable :: resoutm, resouty, resouta
    real(real64), dimension (:, :), allocatable :: wshd_aamon
    real(real64), dimension (:, :), allocatable :: wtrmon, wtryr, wtraa

    ! Adding qtile to output.hru write 3/2/2010 gsm  increased heds(70) to heds(71)
    character(len=13) :: heds(79), hedb(24), hedr(58), hedrsv(41)
    character(len=13) :: hedwtr(40)
    character(len=4) :: title(60)
    character(len=17), dimension(100) :: fname
    real(real64), dimension (:), allocatable :: hhtime
    integer(int64) :: nsave
  end type output_type
  type(output_type) :: output_data

  ! Simulation controls, calendar and scenario state.
  type :: control_type
    integer(int64) :: icalen
    integer(int64) :: idlast, mo_atmo1
    integer(int64) :: ifirstatmo, iyr_atmo, iyr_atmo1
    integer(int64) :: myr
    integer(int64) :: isproj, nbyr, immo
    integer(int64) :: icfac
    integer(int64) :: icrk
    integer(int64) :: iclb
    integer(int64) :: ipet, nyskip, ideg, ievent
    integer(int64) :: id1, idaf, idal, leapyr, mo_chk
    integer(int64) :: ifirsts, ifirsth, ifirstw
    integer(int64) :: ilog, iyr, itotr, iwq, inutr, iskip, scenario, ifirstpet
    integer(int64) :: iprp, nd_30, iphr
    integer(int64) :: fcstyr, fcstday, fcstcycles, ogen
    integer(int64) :: igen, iida
    integer(int64) :: fcstcnt, icn, idtill, motot
    integer(int64), dimension(100) :: iyr_lup
    integer(int64) :: nostep

    ! Routing 5/3/2010 gsm per jga
    ! Date
    character(len=8) :: date
    character(len=10) :: time
    character(len=5) :: zone
    integer(int64), dimension (:), allocatable :: ifirstr, ifirsthr
    integer(int64), dimension (:), allocatable :: ndays
    integer(int64), dimension (:), allocatable :: ndays_noleap, ndays_leap
    integer(int64), dimension (:), allocatable :: ifirsta
    integer(int64), dimension (:), allocatable :: iyres

    ! Drainmod tile equations  01/2006
    real(real64), dimension (:), allocatable :: rnd2, rnd3
    real(real64), dimension (:), allocatable :: rnd8, rnd9
    integer(int64), dimension (:, :), allocatable :: rndseed
    integer(int64), dimension (:), allocatable :: ndmo

    ! Hourly time step (by AVG)
    integer(int64) :: idt, nstep

    ! Input Uncertainty, added by Ann van Griensven
    integer(int64) :: nauto, iatmodep
  end type control_type
  type(control_type) :: control_data

  ! Model dimensions, identifiers and connectivity.
  type :: topology_type
    integer(int64) :: isub_sav
    integer(int64) :: irch
    integer(int64) :: mhru1
    integer(int64), dimension (:), allocatable :: mhyd1
    real(real64) :: da_km
    real(real64) :: da_ha
    integer(int64) :: mrg, mch, mcr, mcrdb, mfdb, mhru, mhyd
    integer(int64) :: msubo, mrcho, isubwq
    integer(int64) :: nhru, nrch, nres, irte
    integer(int64) :: icode, ihout, inum1, inum2, inum3, inum4
    integer(int64) :: inum5, inum6, inum7, inum8
    integer(int64) :: mrech
    integer(int64) :: npmx
    integer(int64) :: iroutunit, ires_nut

    ! Drainmod tile equations  01/2006
    integer(int64) :: mtil, mvaro, mrecd, idist, mudb, mrecm, mrecc
    integer(int64) :: mrecy
    integer(int64) :: subtot
    integer(int64) :: msub, mhruo, mres, mlyr
    integer(int64) :: mtran
    integer(int64), dimension (:), allocatable :: idg
    integer(int64), dimension (:), allocatable :: icanal
    integer(int64), dimension (:), allocatable :: itb
    real(real64), dimension (:), allocatable :: sub_fr
    real(real64), dimension (:), allocatable :: sub_km
    integer(int64), dimension (:), allocatable :: hrutot, hru1, ireg
    integer(int64), dimension (:), allocatable :: subgis
    integer(int64), dimension (:), allocatable :: ires1, ires2, res_sub
    integer(int64), dimension (:), allocatable :: iresco
    integer(int64), dimension (:), allocatable :: icodes, ihouts, inum1s
    integer(int64), dimension (:), allocatable :: inum2s, inum3s, inum4s
    integer(int64), dimension (:), allocatable :: inum5s, inum6s, inum7s, inum8s
    integer(int64), dimension (:), allocatable :: subed
    character(len=5), dimension (:), allocatable :: subnum
    character(len=4), dimension (:), allocatable :: hruno
    real(real64), dimension (:), allocatable :: hru_fr
    real(real64), dimension (:), allocatable :: hru_km
    real(real64), dimension (:), allocatable :: hru_ha, hru_dafr
    integer(int64), dimension (:), allocatable :: nair, ipnd1, ipnd2
    integer(int64), dimension (:), allocatable :: hru_sub
    integer(int64), dimension (:), allocatable :: hru_seq
    integer(int64), dimension (:), allocatable :: hrugis
    integer(int64), dimension (:), allocatable :: npno, mcrhru
  end type topology_type
  type(topology_type) :: topology_data

  ! Input files and mixed-constituent inputs.
  type :: input_type
    ! Current working direcory from project - Chris George
    character(len=255) :: cwd
    integer(int64) :: iwtr
    integer(int64) :: matmo
    integer(int64) :: icst
    character(len=13) :: slrfile, petfile, calfile
    character(len=13) :: atmofile, lucfile
    integer(int64), dimension (:), allocatable :: values

    ! Apex/command output files
    integer(int64) :: mapex
    real(real64), dimension (:), allocatable :: flodaya
    integer(int64), dimension (:), allocatable :: idapa, iypa
    integer(int64), dimension (:), allocatable :: mo_transb, mo_transe
    integer(int64), dimension (:), allocatable :: ih_tran
    real(real64), dimension (:), allocatable :: atmo_day
    real(real64), dimension (:), allocatable :: resdata
    integer(int64), dimension (:), allocatable :: npcp
    character(len=13), dimension (18) :: rfile, tfile
    character(len=4), dimension (1000) :: urbname
    character(len=16), dimension (:), allocatable :: snam
    real(real64), dimension (:, :, :), allocatable :: flomon
    real(real64), dimension (:, :), allocatable :: floyr
    real(real64), dimension (:), allocatable :: flocnst

    ! Store initial values
    integer(int64), dimension (:), allocatable :: ivar_orig
    real(real64), dimension (:), allocatable :: rvar_orig
  end type input_type
  type(input_type) :: input_data

  ! Watershed summary values and mixed-process basin parameters.
  type :: watershed_type
    real(real64) :: wshd_sw, wshd_snob, wshd_pndv
    real(real64) :: wshd_resv
    real(real64) :: dtot
    real(real64) :: voltot
    real(real64) :: msk_x
    real(real64) :: uobw, ubw, uobn, uobp
    real(real64) :: rexp, rcor
    real(real64) :: msk_co1, msk_co2
  end type watershed_type
  type(watershed_type) :: watershed_data

  ! Shared loop indices and counters used by the legacy kernels.
  type :: indices_type
    integer(int64) :: isub, idum
    integer(int64) :: mo_atmo
    integer(int64) :: mo, i_mo
    integer(int64) :: ihru
    integer(int64) :: curyr, iihru
    integer(int64) :: i
    integer(int64) :: iscen
  end type indices_type
  type(indices_type) :: indices_data

end module parm
