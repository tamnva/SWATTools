module swat_zero_urbn_kernel
  use parm, only: conservation_data, hydrology_data, management_data, sediment_data, &
    & water_state_data, weather_data
  implicit none
  private
  public :: zero_urbn
contains

  subroutine zero_urbn

    !> @brief This subroutine zeros all array values used in urban modeling
    !!
    !!
    conservation_data%urban_flag = 0
    water_state_data%sci = 0.

    hydrology_data%hhsurf_bs = 0.
    management_data%bf_flg = 0.
    conservation_data%ubnrunoff = 0.
    sediment_data%ubntss = 0.
    hydrology_data%abstinit = 0.
    hydrology_data%iabstr = 0.

    ! Subdaily sediment modeling by J.Jeong
    sediment_data%hhsedy=0.
    sediment_data%eros_spl = 0.
    sediment_data%rill_mult = 0.
    sediment_data%eros_expo = 0.
    sediment_data%sig_g = 0.
    sediment_data%ch_d50 = 0.
    hydrology_data%rhy = 0.
    hydrology_data%dratio = 0.
    sediment_data%c_factor = 0.
    hydrology_data%iuh = 1
    hydrology_data%uhalpha = 1.
    hydrology_data%rchhr = 0.
    hydrology_data%init_abstrc = 0

    ! Subdaily bmp modeling
    conservation_data%lu_nodrain = "    "
    conservation_data%bmpdrain = 0
    ! Sed-fil
    conservation_data%num_sf = 0
    conservation_data%sf_fr = 0.
    conservation_data%sf_dim = 0
    conservation_data%sf_typ = 0.
    conservation_data%sf_im = 0.
    conservation_data%sf_iy = 0.
    conservation_data%sp_sa = 0.
    conservation_data%sp_pvol = 0.
    conservation_data%sp_qi = 0.
    conservation_data%sp_pd = 0.
    conservation_data%sp_bpw = 0.
    conservation_data%sp_k = 0.
    conservation_data%sp_sedi = 0.
    conservation_data%sp_sede = 0.
    conservation_data%sp_dp = 0.
    conservation_data%ft_sa = 0.
    conservation_data%ft_fsa = 0.
    conservation_data%ft_dep = 0.
    conservation_data%ft_h = 0.
    conservation_data%ft_pd = 0.
    conservation_data%ft_bpw = 0.
    conservation_data%ft_k = 0.
    conservation_data%ft_dp = 0.
    conservation_data%ft_dc = 0.
    conservation_data%ft_por = 0.4
    conservation_data%tss_den = 0.
    conservation_data%ft_alp = 0.
    conservation_data%sub_ha_imp = 0.
    conservation_data%sub_ha_urb = 0.
    conservation_data%ft_qpnd = 0.
    conservation_data%ft_qsw = 0.
    conservation_data%ft_qin = 0.
    conservation_data%ft_qout = 0.
    conservation_data%ft_sedpnd = 0.
    conservation_data%ft_sed_cumul = 0.
    conservation_data%sp_sed_cumul = 0.
    conservation_data%ft_qfg = 0
    conservation_data%sp_qfg = 0
    conservation_data%sf_ptp = 0
    conservation_data%ft_fc = 0
    ! Detention pond
    conservation_data%dtp_subnum = 0
    conservation_data%dtp_imo = 0
    conservation_data%dtp_iyr = 0
    conservation_data%dtp_numweir = 0
    conservation_data%dtp_numstage = 0
    conservation_data%dtp_stagdis = 0
    conservation_data%dtp_reltype = 0
    conservation_data%dtp_onoff = 0
    conservation_data%dtp_evrsv = 0.
    conservation_data%dtp_inflvol = 0.
    conservation_data%dtp_totwrwid = 0.
    conservation_data%dtp_lwratio = 0.
    conservation_data%dtp_wdep = 0.
    conservation_data%dtp_totdep = 0.
    conservation_data%dtp_watdepact = 0.
    conservation_data%dtp_outflow = 0.
    conservation_data%dtp_totrel = 0.
    conservation_data%dtp_backoff = 0.
    conservation_data%dtp_seep_sa = 0.
    conservation_data%dtp_evap_sa = 0.
    conservation_data%dtp_pet_day = 0.
    conservation_data%dtp_pcpvol = 0.
    conservation_data%dtp_seepvol = 0.
    conservation_data%dtp_evapvol = 0.
    conservation_data%dtp_flowin = 0.
    conservation_data%dtp_backup_length = 0.
    conservation_data%dtp_intcept = 0.
    conservation_data%dtp_expont = 0.
    conservation_data%dtp_coef1 = 0.
    conservation_data%dtp_coef2 = 0.
    conservation_data%dtp_coef3 = 0.
    conservation_data%dtp_dummy1 = 0.
    conservation_data%dtp_dummy2 = 0.
    conservation_data%dtp_dummy3 = 0.
    conservation_data%dtp_wdratio = 0.
    conservation_data%dtp_depweir = 0.
    conservation_data%dtp_diaweir = 0.
    conservation_data%dtp_retperd = 0.
    conservation_data%dtp_pcpret = 0.
    conservation_data%dtp_cdis = 1.
    conservation_data%dtp_wrwid = 0.
    conservation_data%dtp_weirtype = 0.
    conservation_data%dtp_weirdim = 0.
    conservation_data%dtp_addon = 0.
    conservation_data%dtp_ivol = 0.
    conservation_data%dtp_ised = 0.
    conservation_data%dtp_flowrate = 0.
    ! Retention-irrigation
    conservation_data%ri_luflg(:) = 0
    conservation_data%ri_sed = 0.
    conservation_data%ri_sed = 0.
    conservation_data%ri_fr = 0.
    conservation_data%ri_dim = 0.
    conservation_data%ri_im = 0.
    conservation_data%ri_iy = 0.
    conservation_data%ri_sa = 0.
    conservation_data%ri_vol = 0.
    conservation_data%ri_qi = 0.
    conservation_data%ri_sedi = 0.
    conservation_data%ri_k = 0.
    conservation_data%ri_dd = 0.
    conservation_data%ri_evrsv = 0.
    conservation_data%ri_nirr = "    "
    conservation_data%ri_dep = 0.
    conservation_data%ri_ndt = 0.
    conservation_data%ri_subkm = 0.
    conservation_data%num_ri = 0
    weather_data%hrnopcp = 100.
    conservation_data%ri_sed_cumul = 0.
    conservation_data%irmmdt = 0.
    conservation_data%subdr_km = 0.
    conservation_data%subdr_ickm = 0.
    conservation_data%num_noirr = 0
    conservation_data%ri_qloss = 0
    conservation_data%ri_pumpv = 0

    ! Wet pond
    conservation_data%wtp_subnum = 0
    conservation_data%wtp_onoff = 0
    conservation_data%wtp_imo = 0
    conservation_data%wtp_iyr = 0
    conservation_data%wtp_dim = 0
    conservation_data%wtp_stagdis = 0
    conservation_data%wtp_sdtype = 0
    conservation_data%wtp_pvol = 0.
    conservation_data%wtp_pdepth = 0.
    conservation_data%wtp_sdslope = 0.
    conservation_data%wtp_lenwdth = 0.
    conservation_data%wtp_extdepth = 0.
    conservation_data%wtp_hydeff = 0.
    conservation_data%wtp_evrsv = 0.
    conservation_data%wtp_sdintc = 0.
    conservation_data%wtp_sdexp = 0.
    conservation_data%wtp_sdc1 = 0.
    conservation_data%wtp_sdc2 = 0.
    conservation_data%wtp_sdc3 = 0.
    conservation_data%wtp_pdia = 0.
    conservation_data%wtp_plen = 0.
    conservation_data%wtp_pmann = 0.
    conservation_data%wtp_ploss = 0.
    conservation_data%sub_cn2 = 0.
    conservation_data%wtp_dp = 0.
    conservation_data%wtp_sedi = 0.
    conservation_data%wtp_sede = 0.
    conservation_data%wtp_qi = 0.
    hydrology_data%ovrlnd_dt = 0.
    conservation_data%bmp_recharge = 0.
    conservation_data%sfsedmean = 0.
    conservation_data%sfsedstdev = 0.

    return
  end subroutine zero_urbn
end module swat_zero_urbn_kernel
