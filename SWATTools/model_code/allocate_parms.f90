module swat_allocate_parms_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use swat_zero_urbn_kernel, only: zero_urbn
  use swat_zero0_kernel, only: zero0
  use swat_zero1_kernel, only: zero1
  use swat_zero2_kernel, only: zero2
  use swat_zeroini_kernel, only: zeroini
  use parm, only: bacteria_data, carbon_data, conservation_data, control_data, hydrology_data, &
    & indices_data, input_data, management_data, nitrogen_data, output_data, pesticide_data, &
    & phosphorus_data, plant_data, salinity_data, sediment_data, septic_data, soil_data, &
    & topology_data, water_flux_data, water_quality_data, water_state_data, weather_data
  implicit none
  private
  public :: allocate_parms
contains

  subroutine allocate_parms
    !> @brief This subroutine allocates array sizes
    !!
    !! @param[in] management_data%mapp
    !!     max number of applications
    !! @param[in] topology_data%mch
    !!     max number of channels
    !! @param[in] topology_data%mcr
    !!     max number of crops grown per year
    !! @param[in] topology_data%mcrdb
    !!     max nunber of crops in crop.dat
    !! @param[in] management_data%mcut
    !!     max number of cuttings per year
    !! @param[in] topology_data%mfdb
    !!     max number of fertilizers in fert.dat
    !! @param[in] management_data%mgr
    !!     max number of grazings per year
    !! @param[in] topology_data%mhru
    !!     max number of HRUs
    !! @param[in] topology_data%mhyd
    !!     max number of hydrographs
    !! @param[in] topology_data%mlyr
    !!     max number of soil layers
    !! @param[in] management_data%mnr
    !!     max number of years of rotation
    !! @param[in] pesticide_data%mpst
    !!     max number of pesticides used in wshed
    !! @param[in] pesticide_data%mpdb
    !!     max number of pesticides in pest.dat
    !! @param[in] topology_data%mrecc
    !!     max number of reccnst files
    !! @param[in] topology_data%mrecd
    !!     max number of recday files
    !! @param[in] topology_data%mrech
    !!     max number of rechour files
    !! @param[in] topology_data%mrecm
    !!     max number of recmon files
    !! @param[in] topology_data%mrecy
    !!     max number of recyear files
    !! @param[in] topology_data%mres
    !!     max number of reservoirs
    !! @param[in] topology_data%mrg
    !!     max number of rainfall/temp gages
    !! @param[in] control_data%nstep
    !!     max number of time steps per day
    !! @param[in] topology_data%msub
    !!     max number of subbasins
    !! @param[in] topology_data%mtil
    !!     max number of tillage types in till.dat
    !! @param[in] topology_data%mudb
    !!     max number of urban land types in urban.dat
    !! @param[in] control_data%myr
    !!     max number of years of simulation
    !! @param[out] topology_data%mhruo
    !!     max number of variables in output.hru
    !! @param[out] topology_data%mrcho
    !!     max number of variables in reach file
    !! @param[out] output_data%mstdo
    !!     max number of variables summarized in output.std
    !! @param[out] topology_data%msubo
    !!     max number of variables in output.sub
    !! @param[out] topology_data%mvaro
    !!     max number of variables routed through the reach
    !!

    ! Local variables
    integer(int64) :: loop_index_ihru
    integer(int64) :: imho, itempa, mxsubch

    allocate (weather_data%alph_e(topology_data%mhru))
    allocate (hydrology_data%co_p(topology_data%mhru))

    ! Initialize variables
    topology_data%mvaro = 45  ! Salty dog +1
    topology_data%mhruo = 79
    topology_data%mrcho = 74  ! Modified from 62 for salt - srini   +1 salty dog
    topology_data%msubo = 24
    output_data%mstdo = 113
    control_data%motot = 1200  ! 100 year limit

    ! Ppet arrays for tropical growth
    allocate (plant_data%ppet(topology_data%mhru))
    do loop_index_ihru = 1, topology_data%mhru
      indices_data%ihru = loop_index_ihru
      allocate (plant_data%ppet(loop_index_ihru)%precip(plant_data%ppet(loop_index_ihru)%ndays))
      allocate (plant_data%ppet(loop_index_ihru)%pet(plant_data%ppet(loop_index_ihru)%ndays))
      plant_data%ppet(loop_index_ihru)%precip = 0.
      plant_data%ppet(loop_index_ihru)%pet = 0.
    end do
    indices_data%ihru = loop_index_ihru

    ! Srini 11_1_22
    allocate (weather_data%tmp_win1(topology_data%mhru))
    allocate (weather_data%tmp_win2(topology_data%mhru))
    allocate (weather_data%tmp_sum1(topology_data%mhru))
    allocate (weather_data%tmp_sum2(topology_data%mhru))
    allocate (weather_data%tmp_spr1(topology_data%mhru))
    allocate (weather_data%tmp_spr2(topology_data%mhru))
    allocate (weather_data%tmp_fal1(topology_data%mhru))
    allocate (weather_data%tmp_fal2(topology_data%mhru))

    allocate (phosphorus_data%tilep(topology_data%mhru))
    allocate (hydrology_data%surlag(topology_data%mhru))
    allocate (nitrogen_data%cdn(topology_data%mhru))
    allocate (nitrogen_data%cmn(topology_data%mhru))
    allocate (nitrogen_data%nperco(topology_data%mhru))
    allocate (phosphorus_data%phoskd(topology_data%mhru))
    allocate (phosphorus_data%psp(topology_data%mhru))
    allocate (nitrogen_data%sdnco(topology_data%mhru))
    ! Drains
    allocate (hydrology_data%wnan(topology_data%mlyr))


    ! Arrays for Landscape Transport Capacity
    allocate (hydrology_data%l_k1(topology_data%msub))
    allocate (hydrology_data%l_k2(topology_data%msub))
    allocate (hydrology_data%l_lambda(topology_data%msub))
    allocate (hydrology_data%l_beta(topology_data%msub))
    allocate (hydrology_data%l_gama(topology_data%msub))
    allocate (hydrology_data%l_harea(topology_data%msub))
    allocate (hydrology_data%l_vleng(topology_data%msub))
    allocate (hydrology_data%l_vslope(topology_data%msub))
    allocate (hydrology_data%l_ktc(topology_data%msub))

    ! Arrays for Biofilm in reach
    allocate (bacteria_data%biofilm_mumax(topology_data%mch))
    allocate (bacteria_data%biofilm_kinv(topology_data%mch))
    allocate (bacteria_data%biofilm_klw(topology_data%mch))
    allocate (bacteria_data%biofilm_kla(topology_data%mch))
    allocate (bacteria_data%biofilm_cdet(topology_data%mch))
    allocate (bacteria_data%biofilm_bm(topology_data%mch))

    mxsubch = max(topology_data%msub+1, topology_data%mch+1)
    itempa = max(topology_data%mhru, topology_data%mch)

    ! New arrays for routing units
    allocate (hydrology_data%hru_rufr(hydrology_data%mru, topology_data%mhru))
    allocate (hydrology_data%daru_km(topology_data%msub, hydrology_data%mru))
    allocate (hydrology_data%ru_k(topology_data%msub, hydrology_data%mru))
    allocate (hydrology_data%ru_c(topology_data%msub, hydrology_data%mru))
    allocate (hydrology_data%ru_eiq(topology_data%msub, hydrology_data%mru))
    allocate (hydrology_data%ru_ovs(topology_data%msub, hydrology_data%mru))
    allocate (hydrology_data%ru_ovsl(topology_data%msub, hydrology_data%mru))
    allocate (hydrology_data%ru_a(topology_data%msub, hydrology_data%mru))
    allocate (hydrology_data%ru_ktc(topology_data%msub, hydrology_data%mru))
    allocate (hydrology_data%gwq_ru(topology_data%mhru))
    allocate (topology_data%mhyd1(topology_data%msub))
    allocate (hydrology_data%ils2(topology_data%mhru))
    allocate (hydrology_data%ils2flag(topology_data%msub))
    allocate (hydrology_data%irtun(topology_data%msub))
    allocate (control_data%ifirsthr(topology_data%mrech))

    ! Arrays which contain data related to the number of recday commands
    allocate (control_data%ifirstr(topology_data%mrecd))

    ! Arrays which contain data related to the date
    allocate (input_data%values(8))

    ! Arrays which contain data related to rainfall/temperature gages
    ! Test for JRW
    allocate (weather_data%elevp(topology_data%mrg))
    allocate (weather_data%elevt(topology_data%mrg))
    allocate (weather_data%ifirstpcp(topology_data%mrg))
    allocate (weather_data%ifirstt(topology_data%mrg))

    ! Apex/command variables
    allocate (control_data%ifirsta(input_data%mapex))
    allocate (input_data%iypa(input_data%mapex))
    allocate (input_data%idapa(input_data%mapex))
    allocate (input_data%flodaya(input_data%mapex))
    allocate (sediment_data%seddaya(input_data%mapex))
    allocate (nitrogen_data%orgndaya(input_data%mapex))
    allocate (phosphorus_data%orgpdaya(input_data%mapex))
    allocate (nitrogen_data%no3daya(input_data%mapex))
    allocate (phosphorus_data%minpdaya(input_data%mapex))

    ! Septic inputs
    allocate (septic_data%isep_hru(topology_data%mhru))
    allocate (septic_data%sptqs(septic_data%msdb+1))
    allocate (septic_data%sptbodconcs(septic_data%msdb+1))
    allocate (septic_data%spttssconcs(septic_data%msdb+1))
    allocate (septic_data%spttnconcs(septic_data%msdb+1))
    allocate (septic_data%sptnh4concs(septic_data%msdb+1))
    allocate (septic_data%sptno3concs(septic_data%msdb+1))
    allocate (septic_data%sptno2concs(septic_data%msdb+1))
    allocate (septic_data%sptorgnconcs(septic_data%msdb+1))
    allocate (septic_data%spttpconcs(septic_data%msdb+1))
    allocate (septic_data%sptminps(septic_data%msdb+1))
    allocate (septic_data%sptorgps(septic_data%msdb+1))
    allocate (septic_data%sptfcolis(septic_data%msdb+1))
    ! Pothole changes for srini
    allocate (water_flux_data%spill_hru(topology_data%mhru))
    allocate (water_flux_data%spill_precip(topology_data%mhru))
    allocate (water_flux_data%tile_out(topology_data%mhru))
    allocate (water_flux_data%pot_seep(topology_data%mhru))
    allocate (sediment_data%pot_sedin(topology_data%mhru))
    allocate (water_flux_data%pot_evap(topology_data%mhru))
    allocate (water_flux_data%hru_in(topology_data%mhru))
    allocate (phosphorus_data%pot_solp(topology_data%mhru))
    allocate (phosphorus_data%pot_solpi(topology_data%mhru))
    allocate (phosphorus_data%pot_orgp(topology_data%mhru))
    allocate (phosphorus_data%pot_orgpi(topology_data%mhru))
    allocate (nitrogen_data%pot_orgn(topology_data%mhru))
    allocate (nitrogen_data%pot_orgni(topology_data%mhru))
    allocate (phosphorus_data%pot_mps(topology_data%mhru))
    allocate (phosphorus_data%pot_mpsi(topology_data%mhru))
    allocate (phosphorus_data%pot_mpa(topology_data%mhru))
    allocate (phosphorus_data%pot_mpai(topology_data%mhru))
    allocate (nitrogen_data%pot_no3i(topology_data%mhru))
    allocate (weather_data%precip_in(topology_data%mhru))
    allocate (sediment_data%tile_sedo(topology_data%mhru))
    allocate (nitrogen_data%tile_no3o(topology_data%mhru))
    allocate (phosphorus_data%tile_solpo(topology_data%mhru))
    allocate (nitrogen_data%tile_orgno(topology_data%mhru))
    allocate (phosphorus_data%tile_orgpo(topology_data%mhru))
    allocate (phosphorus_data%tile_minpso(topology_data%mhru))
    allocate (phosphorus_data%tile_minpao(topology_data%mhru))
    ! Septic changes added 1/28/09 gsm
    allocate (septic_data%percp(topology_data%mhru))
    allocate (septic_data%i_sep(topology_data%mhru))
    allocate (septic_data%sep_tsincefail(topology_data%mhru))
    allocate (septic_data%isep_tfail(topology_data%mhru))
    allocate (septic_data%failyr(topology_data%mhru))
    allocate (septic_data%qstemm(topology_data%mhru))
    allocate (septic_data%sep_cap(topology_data%mhru))
    allocate (septic_data%bz_area(topology_data%mhru))
    allocate (septic_data%bio_amn(topology_data%mhru))
    allocate (septic_data%bio_bod(topology_data%mhru))
    allocate (septic_data%biom(topology_data%mhru))
    allocate (septic_data%rbiom(topology_data%mhru))
    allocate (bacteria_data%fcoli(topology_data%mhru))
    allocate (septic_data%bio_ntr(topology_data%mhru))
    allocate (septic_data%bz_perc(topology_data%mhru))
    allocate (septic_data%bz_z(topology_data%mhru))
    allocate (septic_data%bz_thk(topology_data%mhru))
    allocate (septic_data%bio_bd(topology_data%mhru))
    ! Carbon outputs for .hru file
    allocate (carbon_data%cmup_kgh(topology_data%mhru))
    allocate (carbon_data%cmtot_kgh(topology_data%mhru))
    ! Carbon outputs for .hru file
    allocate (septic_data%coeff_bod_dc(topology_data%mhru))
    allocate (septic_data%coeff_bod_conv(topology_data%mhru))
    allocate (septic_data%coeff_fc1(topology_data%mhru))
    allocate (septic_data%coeff_fc2(topology_data%mhru))
    allocate (septic_data%coeff_fecal(topology_data%mhru))
    allocate (septic_data%coeff_plq(topology_data%mhru))
    allocate (septic_data%coeff_mrt(topology_data%mhru))
    allocate (septic_data%coeff_rsp(topology_data%mhru))
    allocate (septic_data%coeff_slg1(topology_data%mhru))
    allocate (septic_data%coeff_slg2(topology_data%mhru))
    allocate (septic_data%coeff_nitr(topology_data%mhru))
    allocate (septic_data%coeff_denitr(topology_data%mhru))
    allocate (septic_data%isep_typ(topology_data%mhru))
    allocate (septic_data%isep_opt(topology_data%mhru))
    allocate (septic_data%plqm(topology_data%mhru))
    allocate (septic_data%coeff_pdistrb(topology_data%mhru))
    allocate (septic_data%coeff_psorpmax(topology_data%mhru))
    allocate (septic_data%coeff_solpslp(topology_data%mhru))
    allocate (septic_data%coeff_solpintc(topology_data%mhru))
    allocate (septic_data%isep_iyr(topology_data%mhru))
    allocate (septic_data%sep_strm_dist(topology_data%mhru))
    allocate (septic_data%sep_den(topology_data%mhru))

    ! Septic changes added 1/28/09 gsm
    allocate (water_flux_data%qird(topology_data%mhru))

    ! Arrays which contain data related to channels
    allocate (water_quality_data%algae(topology_data%mch))
    allocate (hydrology_data%alpha_bnk(mxsubch))
    allocate (hydrology_data%alpha_bnke(mxsubch))
    allocate (nitrogen_data%ammonian(topology_data%mch))
    allocate (water_state_data%bankst(topology_data%mch))
    allocate (water_quality_data%bc1(topology_data%mch))
    allocate (water_quality_data%bc2(topology_data%mch))
    allocate (water_quality_data%bc3(topology_data%mch))
    allocate (water_quality_data%bc4(topology_data%mch))
    allocate (sediment_data%ch_bnk_bd(topology_data%mch))
    allocate (sediment_data%ch_cov(topology_data%mch))
    allocate (sediment_data%ch_cov1(topology_data%mch))
    allocate (sediment_data%ch_cov2(topology_data%mch))
    allocate (sediment_data%ch_bnk_d50(topology_data%mch))
    allocate (sediment_data%ch_eqn(topology_data%mch))
    allocate (hydrology_data%ch_li(topology_data%mch))
    allocate (nitrogen_data%ch_onco(topology_data%mch))
    allocate (phosphorus_data%ch_opco(topology_data%mch))
    allocate (nitrogen_data%ch_orgn(topology_data%mch))
    allocate (phosphorus_data%ch_orgp(topology_data%mch))
    allocate (hydrology_data%ch_si(topology_data%mch))
    allocate (hydrology_data%ch_wdr(topology_data%mch))
    allocate (hydrology_data%ch_wi(topology_data%mch))
    allocate (sediment_data%ch_erodmo(topology_data%mch, 12))
    allocate (water_quality_data%chlora(topology_data%mch))
    allocate (pesticide_data%chpst_conc(topology_data%mch))
    allocate (pesticide_data%chpst_koc(topology_data%mch))
    allocate (pesticide_data%chpst_mix(topology_data%mch))
    allocate (pesticide_data%chpst_rea(topology_data%mch))
    allocate (pesticide_data%chpst_rsp(topology_data%mch))
    allocate (pesticide_data%chpst_stl(topology_data%mch))
    allocate (pesticide_data%chpst_vol(topology_data%mch))
    allocate (hydrology_data%dep_chan(topology_data%mch))
    allocate (phosphorus_data%disolvp(topology_data%mch))
    allocate (pesticide_data%drift(topology_data%mch))
    allocate (water_flux_data%flwin(topology_data%mch))
    allocate (water_flux_data%flwout(topology_data%mch))
    allocate (topology_data%icanal(topology_data%mch))
    allocate (nitrogen_data%nitraten(topology_data%mch))
    allocate (nitrogen_data%nitriten(topology_data%mch))
    allocate (nitrogen_data%organicn(topology_data%mch))
    allocate (phosphorus_data%organicp(topology_data%mch))
    allocate (pesticide_data%orig_sedpstconc(topology_data%mch))
    allocate (bacteria_data%rch_bactlp(topology_data%mch))
    allocate (bacteria_data%rch_bactp(topology_data%mch))
    allocate (water_quality_data%rch_cbod(topology_data%mch))
    allocate (water_quality_data%rch_dox(topology_data%mch))
    allocate (water_state_data%rchstor(topology_data%mch))
    allocate (water_quality_data%rk1(topology_data%mch))
    allocate (water_quality_data%rk2(topology_data%mch))
    allocate (water_quality_data%rk3(topology_data%mch))
    allocate (water_quality_data%rk4(topology_data%mch))
    allocate (water_quality_data%rk5(topology_data%mch))
    allocate (water_quality_data%rk6(topology_data%mch))
    allocate (water_quality_data%rs1(topology_data%mch))
    allocate (water_quality_data%rs2(topology_data%mch))
    allocate (water_quality_data%rs3(topology_data%mch))
    allocate (water_quality_data%rs4(topology_data%mch))
    allocate (water_quality_data%rs5(topology_data%mch))
    allocate (water_quality_data%rs6(topology_data%mch))
    allocate (water_quality_data%rs7(topology_data%mch))
    allocate (pesticide_data%sedpst_act(topology_data%mch))
    allocate (pesticide_data%sedpst_bry(topology_data%mch))
    allocate (pesticide_data%sedpst_conc(topology_data%mch))
    allocate (pesticide_data%sedpst_rea(topology_data%mch))
    allocate (sediment_data%sedst(topology_data%mch))
    allocate (hydrology_data%vel_chan(topology_data%mch))

    allocate (hydrology_data%wurch(12, mxsubch))

    ! Arrays for channel added by Balaji for the new routines
    allocate (sediment_data%ch_bnk_san(topology_data%mch))
    allocate (sediment_data%ch_bnk_sil(topology_data%mch))
    allocate (sediment_data%ch_bnk_cla(topology_data%mch))
    allocate (sediment_data%ch_bnk_gra(topology_data%mch))
    allocate (sediment_data%ch_bed_san(topology_data%mch))
    allocate (sediment_data%ch_bed_sil(topology_data%mch))
    allocate (sediment_data%ch_bed_cla(topology_data%mch))
    allocate (sediment_data%ch_bed_gra(topology_data%mch))
    allocate (sediment_data%ch_bed_bd(topology_data%mch))
    allocate (sediment_data%ch_bed_d50(topology_data%mch))
    allocate (sediment_data%ch_bnk_kd(topology_data%mch))
    allocate (sediment_data%ch_bed_kd(topology_data%mch))
    allocate (sediment_data%tc_bnk(topology_data%mch))
    allocate (sediment_data%tc_bed(topology_data%mch))
    allocate (sediment_data%depfp(topology_data%mch))
    allocate (sediment_data%depprfp(topology_data%mch))
    allocate (sediment_data%depsanfp(topology_data%mch))
    allocate (sediment_data%depsilfp(topology_data%mch))
    allocate (sediment_data%depclafp(topology_data%mch))
    allocate (sediment_data%depsagfp(topology_data%mch))
    allocate (sediment_data%deplagfp(topology_data%mch))
    allocate (sediment_data%depgrafp(topology_data%mch))
    allocate (sediment_data%depch(topology_data%mch))
    allocate (sediment_data%depprch(topology_data%mch))
    allocate (sediment_data%depsanch(topology_data%mch))
    allocate (sediment_data%depsilch(topology_data%mch))
    allocate (sediment_data%depclach(topology_data%mch))
    allocate (sediment_data%depsagch(topology_data%mch))
    allocate (sediment_data%deplagch(topology_data%mch))
    allocate (sediment_data%depgrach(topology_data%mch))
    allocate (sediment_data%sanst(topology_data%mch))
    allocate (sediment_data%silst(topology_data%mch))
    allocate (sediment_data%clast(topology_data%mch))
    allocate (sediment_data%sagst(topology_data%mch))
    allocate (sediment_data%lagst(topology_data%mch))
    allocate (sediment_data%grast(topology_data%mch))

    ! Arrays which contain data related to reach output
    allocate (output_data%icolr(topology_data%mrcho))
    ! Increased ipdvar(42) to 45 to add Total N/Total P/NO3conc(mg/l)
    ! Increased ipdvar(46) to 56 to add salt - srini
    ! Increased ipdvar(56) to 58 to add sar and ec - Katrin
    allocate (output_data%ipdvar(58))
    allocate (output_data%rchaao(topology_data%mrcho, mxsubch))
    allocate (output_data%rchdy(topology_data%mrcho, mxsubch))
    allocate (output_data%rchmono(topology_data%mrcho, mxsubch))
    allocate (output_data%rchyro(topology_data%mrcho, mxsubch))

    ! Arrays which contain data related to subbasins
    allocate (phosphorus_data%sub_tilep(topology_data%msub))
    allocate (hydrology_data%ch_revap(mxsubch))
    allocate (hydrology_data%cncoef_sub(topology_data%msub))
    allocate (carbon_data%co2(topology_data%msub))
    allocate (weather_data%daylmn(topology_data%msub))
    allocate (nitrogen_data%drydep_no3(topology_data%msub))
    allocate (nitrogen_data%drydep_nh4(topology_data%msub))

    ! Atmospheric deposition by month
    allocate (nitrogen_data%rcn_mo(control_data%motot, topology_data%msub))
    allocate (nitrogen_data%rammo_mo(control_data%motot, topology_data%msub))
    allocate (nitrogen_data%drydep_no3_mo(control_data%motot, topology_data%msub))
    allocate (nitrogen_data%drydep_nh4_mo(control_data%motot, topology_data%msub))
    ! Atmospheric deposition by day
    allocate (nitrogen_data%rcn_d(topology_data%msub))
    allocate (nitrogen_data%rammo_d(topology_data%msub))
    allocate (nitrogen_data%drydep_no3_d(topology_data%msub))
    allocate (nitrogen_data%drydep_nh4_d(topology_data%msub))

    allocate (weather_data%fcst_reg(topology_data%msub))
    allocate (weather_data%harg_petco(topology_data%msub))
    allocate (hydrology_data%hqdsave(topology_data%msub, control_data%nstep*4))  ! Was 49, changed for urban -> changed to 2d array J.Jeong 4/17/2009
    allocate (sediment_data%hsdsave(topology_data%msub, control_data%nstep*4))  ! J.Jeong 4/22/2009
    allocate (topology_data%hru1(topology_data%msub))
    allocate (topology_data%hrutot(topology_data%msub))
    allocate (weather_data%ihgage(topology_data%msub))
    allocate (topology_data%ireg(topology_data%msub))
    allocate (weather_data%irelh(topology_data%msub))
    allocate (weather_data%irgage(topology_data%msub))
    allocate (weather_data%isgage(topology_data%msub))
    allocate (topology_data%itb(topology_data%msub))
    allocate (weather_data%itgage(topology_data%msub))
    allocate (weather_data%iwgage(topology_data%msub))
    allocate (weather_data%latcos(topology_data%msub))
    allocate (weather_data%latsin(topology_data%msub))
    allocate (weather_data%pcpdays(topology_data%msub))
    allocate (plant_data%phutot(topology_data%msub))
    allocate (weather_data%plaps(topology_data%msub))
    allocate (nitrogen_data%rammo_sub(topology_data%msub))
    allocate (input_data%atmo_day(topology_data%msub))
    allocate (nitrogen_data%rcn_sub(topology_data%msub))
    allocate (bacteria_data%sub_bactlp(topology_data%msub))
    allocate (bacteria_data%sub_bactp(topology_data%msub))
    allocate (soil_data%sub_bd(topology_data%msub))
    allocate (water_quality_data%sub_cbod(topology_data%msub))
    allocate (water_quality_data%sub_chl(topology_data%msub))
    allocate (sediment_data%sub_dsan(topology_data%msub))
    allocate (sediment_data%sub_dsil(topology_data%msub))
    allocate (sediment_data%sub_dcla(topology_data%msub))
    allocate (sediment_data%sub_dsag(topology_data%msub))
    allocate (sediment_data%sub_dlag(topology_data%msub))
    allocate (water_quality_data%sub_dox(topology_data%msub))
    allocate (hydrology_data%sub_elev(topology_data%msub))
    allocate (water_flux_data%sub_etday(topology_data%msub))
    allocate (topology_data%sub_fr(topology_data%msub))
    allocate (nitrogen_data%sub_gwno3(topology_data%msub))
    allocate (phosphorus_data%sub_gwsolp(topology_data%msub))
    allocate (water_flux_data%sub_gwq(topology_data%msub))
    allocate (water_flux_data%sub_gwq_d(topology_data%msub))
    allocate (topology_data%sub_km(topology_data%msub))
    allocate (water_flux_data%sub_lat(topology_data%msub))
    allocate (water_flux_data%sub_latq(topology_data%msub))
    allocate (water_flux_data%sub_tileq(topology_data%msub))
    allocate (water_flux_data%sub_vaptile(topology_data%msub))
    allocate (nitrogen_data%sub_latno3(topology_data%msub))
    allocate (phosphorus_data%sub_minp(topology_data%msub))
    allocate (phosphorus_data%sub_minpa(topology_data%msub))
    allocate (phosphorus_data%sub_minps(topology_data%msub))
    allocate (nitrogen_data%sub_no3(topology_data%msub))
    allocate (nitrogen_data%sub_orgn(topology_data%msub))
    allocate (phosphorus_data%sub_orgp(topology_data%msub))

    allocate (weather_data%sub_precip(topology_data%msub))
    allocate (water_flux_data%sub_qd(topology_data%msub))
    allocate (sediment_data%sub_sedpa(topology_data%msub))
    allocate (sediment_data%sub_sedps(topology_data%msub))
    allocate (sediment_data%sub_sedy(topology_data%msub))
    allocate (water_flux_data%sub_sep(topology_data%msub))
    allocate (nitrogen_data%sub_tileno3(topology_data%msub))
    allocate (water_state_data%sub_snom(topology_data%msub))
    allocate (phosphorus_data%sub_solp(topology_data%msub))
    allocate (pesticide_data%sub_solpst(topology_data%msub))
    allocate (pesticide_data%sub_sorpst(topology_data%msub))
    allocate (water_flux_data%sub_subp(topology_data%msub))
    allocate (soil_data%sub_sumfc(topology_data%msub))
    allocate (water_flux_data%sub_surfq(topology_data%msub))
    allocate (water_state_data%sub_sw(topology_data%msub))
    allocate (hydrology_data%sub_tc(topology_data%msub))
    allocate (water_flux_data%sub_tran(topology_data%msub))
    allocate (weather_data%sub_wtmp(topology_data%msub))
    allocate (water_flux_data%sub_wyld(topology_data%msub))
    allocate (nitrogen_data%sub_yorgn(topology_data%msub))
    allocate (phosphorus_data%sub_yorgp(topology_data%msub))
    allocate (hydrology_data%subfr_nowtr(topology_data%msub))
    allocate (topology_data%subgis(topology_data%msub))
    allocate (weather_data%tlaps(topology_data%msub))
    allocate (weather_data%tmp_an(topology_data%msub))
    allocate (hydrology_data%wcklsp(topology_data%msub))
    allocate (weather_data%welev(topology_data%msub))
    allocate (weather_data%wlat(topology_data%msub))

    allocate (pesticide_data%sub_pst(pesticide_data%mpst, topology_data%msub))

    allocate (weather_data%huminc(topology_data%msub, 12))
    allocate (weather_data%radinc(topology_data%msub, 12))
    allocate (weather_data%rfinc(topology_data%msub, 12))
    allocate (weather_data%tmpinc(topology_data%msub, 12))

    allocate (weather_data%sub_sftmp(10, topology_data%msub))
    allocate (weather_data%sub_smtmp(10, topology_data%msub))
    allocate (weather_data%sub_smfmx(10, topology_data%msub))
    allocate (weather_data%sub_smfmn(10, topology_data%msub))
    allocate (weather_data%sub_timp(10, topology_data%msub))
    allocate (water_flux_data%sub_hhqd(topology_data%msub, control_data%nstep))  ! 24 changed to nstep 4 urban modeling  Oct. 19,2007
    allocate (weather_data%sub_hhwtmp(topology_data%msub, control_data%nstep))  ! 24 changed to nstep 4 urban modeling  Oct. 19,2007
    allocate (hydrology_data%uh(topology_data%msub, control_data%nstep*3+1))  ! Was 49 changed to nstep  OCt22, 2007

    allocate (hydrology_data%ch_k(2, mxsubch))
    allocate (hydrology_data%ch_n(2, mxsubch))
    allocate (hydrology_data%ch_s(2, mxsubch))
    allocate (hydrology_data%ch_w(2, mxsubch))
    allocate (sediment_data%ch_l2(mxsubch))
    allocate (hydrology_data%ch_d(mxsubch))
    allocate (hydrology_data%chside(mxsubch))
    allocate (sediment_data%ch_di(mxsubch))
    allocate (weather_data%sub_pet(mxsubch))
    allocate (weather_data%elevb(10, topology_data%msub))
    allocate (weather_data%elevb_fr(10, topology_data%msub))
    allocate (weather_data%amp_r(12, topology_data%msub))
    allocate (weather_data%dewpt(12, topology_data%msub))
    allocate (weather_data%pcf(12, topology_data%msub))
    allocate (weather_data%solarav(12, topology_data%msub))
    allocate (weather_data%tmpmn(12, topology_data%msub))
    allocate (weather_data%tmpmx(12, topology_data%msub))
    allocate (weather_data%tmpstdmn(12, topology_data%msub))
    allocate (weather_data%tmpstdmx(12, topology_data%msub))
    allocate (weather_data%wndav(12, topology_data%msub))

    allocate (weather_data%pcp_stat(12, 3, topology_data%msub))
    allocate (weather_data%pr_w(3, 12, topology_data%msub))

    ! Arrays which contain data related to forecast parameters
    allocate (weather_data%ftmpmn(12, topology_data%msub))
    allocate (weather_data%ftmpmx(12, topology_data%msub))
    allocate (weather_data%ftmpstdmn(12, topology_data%msub))
    allocate (weather_data%ftmpstdmx(12, topology_data%msub))
    allocate (weather_data%fpcp_stat(12, 3, topology_data%msub))
    allocate (weather_data%fpr_w(3, 12, topology_data%msub))
    allocate (weather_data%otmpmn(12, topology_data%msub))
    allocate (weather_data%otmpmx(12, topology_data%msub))
    allocate (weather_data%otmpstdmn(12, topology_data%msub))
    allocate (weather_data%otmpstdmx(12, topology_data%msub))
    allocate (weather_data%opcp_stat(12, 3, topology_data%msub))
    allocate (weather_data%opr_w(3, 12, topology_data%msub))

    ! Arrays which contain data related to subbasin output
    allocate (output_data%submono(topology_data%msubo, topology_data%msub))
    allocate (output_data%subaao(topology_data%msubo, topology_data%msub))
    allocate (output_data%subyro(topology_data%msubo, topology_data%msub))
    allocate (output_data%ipdvab(topology_data%msubo))
    allocate (output_data%icolb(topology_data%msubo))

    ! Arrays which contain data related to soil layers, HRUs
    ! Drainmod tile equations  01/2006
    allocate (water_state_data%vwt(topology_data%mlyr, topology_data%mhru))
    allocate (water_state_data%wat_tbl(topology_data%mhru))
    allocate (water_state_data%sol_swpwt(topology_data%mhru))
    allocate (hydrology_data%conk(topology_data%mlyr, topology_data%mhru))
    allocate (sediment_data%r2adj(topology_data%mhru))
    allocate (water_state_data%sol_stpwt(topology_data%mlyr, topology_data%mhru))  ! Moriasi 4/8/2014
    ! Drainmod tile equations  01/2006
    allocate (soil_data%conv_wt(topology_data%mlyr, topology_data%mhru))
    allocate (soil_data%crdep(topology_data%mlyr, topology_data%mhru))
    allocate (soil_data%flat(topology_data%mlyr, topology_data%mhru))
    allocate (phosphorus_data%orig_solactp(topology_data%mlyr, topology_data%mhru))
    allocate (nitrogen_data%orig_solaorgn(topology_data%mlyr, topology_data%mhru))
    allocate (nitrogen_data%orig_solfon(topology_data%mlyr, topology_data%mhru))
    allocate (phosphorus_data%orig_solfop(topology_data%mlyr, topology_data%mhru))
    allocate (nitrogen_data%orig_solno3(topology_data%mlyr, topology_data%mhru))
    allocate (nitrogen_data%orig_solorgn(topology_data%mlyr, topology_data%mhru))
    allocate (phosphorus_data%orig_solorgp(topology_data%mlyr, topology_data%mhru))
    allocate (plant_data%orig_solrsd(topology_data%mlyr, topology_data%mhru))
    allocate (phosphorus_data%orig_solsolp(topology_data%mlyr, topology_data%mhru))
    allocate (water_state_data%orig_solst(topology_data%mlyr, topology_data%mhru))
    allocate (phosphorus_data%orig_solstap(topology_data%mlyr, topology_data%mhru))
    allocate (soil_data%orig_soltmp(topology_data%mlyr, topology_data%mhru))
    allocate (water_state_data%orig_volcr(topology_data%mlyr, topology_data%mhru))
    allocate (phosphorus_data%pperco_sub(topology_data%mlyr, topology_data%mhru))
    allocate (phosphorus_data%sol_actp(topology_data%mlyr, topology_data%mhru))
    allocate (nitrogen_data%sol_aorgn(topology_data%mlyr, topology_data%mhru))
    allocate (soil_data%sol_awc(topology_data%mlyr, topology_data%mhru))
    allocate (soil_data%sol_bd(topology_data%mlyr, topology_data%mhru))
    allocate (carbon_data%sol_cbn(topology_data%mlyr, topology_data%mhru))
    allocate (soil_data%sol_clay(topology_data%mlyr, topology_data%mhru))
    ! Added 1/27/09 when making septic changes
    allocate (salinity_data%sol_ec(topology_data%mlyr, topology_data%mhru))
    ! Added 1/27/09 when making septic changes
    allocate (soil_data%sol_fc(topology_data%mlyr, topology_data%mhru))
    allocate (nitrogen_data%sol_fon(topology_data%mlyr, topology_data%mhru))
    allocate (phosphorus_data%sol_fop(topology_data%mlyr, topology_data%mhru))
    allocate (soil_data%sol_hk(topology_data%mlyr, topology_data%mhru))
    allocate (soil_data%sol_hum(topology_data%mlyr, topology_data%mhru))
    allocate (soil_data%sol_k(topology_data%mlyr, topology_data%mhru))
    allocate (nitrogen_data%sol_nh3(topology_data%mlyr, topology_data%mhru))
    allocate (nitrogen_data%sol_no3(topology_data%mlyr, topology_data%mhru))
    allocate (nitrogen_data%sol_orgn(topology_data%mlyr, topology_data%mhru))
    allocate (phosphorus_data%sol_orgp(topology_data%mlyr, topology_data%mhru))
    allocate (soil_data%sol_por(topology_data%mlyr, topology_data%mhru))
    allocate (soil_data%sol_prk(topology_data%mlyr, topology_data%mhru))
    allocate (soil_data%sol_rock(topology_data%mlyr, topology_data%mhru))
    allocate (plant_data%sol_rsd(topology_data%mlyr, topology_data%mhru))
    allocate (soil_data%sol_sand(topology_data%mlyr, topology_data%mhru))
    allocate (soil_data%sol_silt(topology_data%mlyr, topology_data%mhru))
    allocate (phosphorus_data%sol_solp(topology_data%mlyr, topology_data%mhru))
    allocate (water_state_data%sol_st(topology_data%mlyr, topology_data%mhru))
    allocate (phosphorus_data%sol_stap(topology_data%mlyr, topology_data%mhru))
    allocate (soil_data%sol_tmp(topology_data%mlyr, topology_data%mhru))
    allocate (soil_data%sol_ul(topology_data%mlyr, topology_data%mhru))
    allocate (soil_data%sol_up(topology_data%mlyr, topology_data%mhru))
    allocate (soil_data%sol_wp(topology_data%mlyr, topology_data%mhru))
    allocate (soil_data%sol_wpmm(topology_data%mlyr, topology_data%mhru))
    allocate (soil_data%sol_z(topology_data%mlyr, topology_data%mhru))
    allocate (water_state_data%volcr(topology_data%mlyr, topology_data%mhru))

    ! Arrays which contain data related to soil layers, HRUs, pesticides
    allocate (pesticide_data%orig_solpst(pesticide_data%mpst, topology_data%mhru, topology_data%mlyr))
    allocate (pesticide_data%sol_kp(pesticide_data%mpst, topology_data%mhru, topology_data%mlyr))
    allocate (pesticide_data%sol_pst(pesticide_data%mpst, topology_data%mhru, topology_data%mlyr))

    ! Arrays which contain data related to transfer command
    allocate (input_data%mo_transb(100))
    allocate (input_data%mo_transe(100))
    allocate (input_data%ih_tran(100))

    ! Arrays which contain data related to reservoirs
    allocate (hydrology_data%br1(topology_data%mres))
    allocate (hydrology_data%br2(topology_data%mres))
    allocate (water_quality_data%chlar(topology_data%mres))
    allocate (water_flux_data%evrsv(topology_data%mres))
    allocate (management_data%iflod1r(topology_data%mres))
    allocate (management_data%iflod2r(topology_data%mres))
    allocate (topology_data%ires1(topology_data%mres))
    allocate (topology_data%ires2(topology_data%mres))
    allocate (topology_data%iresco(topology_data%mres))
    allocate (control_data%iyres(topology_data%mres))
    allocate (pesticide_data%lkpst_conc(topology_data%mres))
    allocate (pesticide_data%lkpst_koc(topology_data%mres))
    allocate (pesticide_data%lkpst_mix(topology_data%mres))
    allocate (pesticide_data%lkpst_rea(topology_data%mres))
    allocate (pesticide_data%lkpst_rsp(topology_data%mres))
    allocate (pesticide_data%lkpst_stl(topology_data%mres))
    allocate (pesticide_data%lkpst_vol(topology_data%mres))
    allocate (pesticide_data%lkspst_act(topology_data%mres))
    allocate (pesticide_data%lkspst_bry(topology_data%mres))
    allocate (pesticide_data%lkspst_conc(topology_data%mres))
    allocate (pesticide_data%lkspst_rea(topology_data%mres))
    allocate (nitrogen_data%theta_n(topology_data%mres))
    allocate (phosphorus_data%theta_p(topology_data%mres))
    allocate (nitrogen_data%con_nirr(topology_data%mres))
    allocate (phosphorus_data%con_pirr(topology_data%mres))
    allocate (management_data%mores(topology_data%mres))
    allocate (management_data%ndtargr(topology_data%mres))
    allocate (hydrology_data%oflowmn_fps(topology_data%mres))
    allocate (pesticide_data%orig_lkpstconc(topology_data%mres))
    allocate (pesticide_data%orig_lkspstconc(topology_data%mres))
    allocate (nitrogen_data%orig_resnh3(topology_data%mres))
    allocate (nitrogen_data%orig_resno2(topology_data%mres))
    allocate (nitrogen_data%orig_resno3(topology_data%mres))
    allocate (nitrogen_data%orig_resorgn(topology_data%mres))
    allocate (phosphorus_data%orig_resorgp(topology_data%mres))
    allocate (sediment_data%orig_ressed(topology_data%mres))
    allocate (phosphorus_data%orig_ressolp(topology_data%mres))
    allocate (water_state_data%orig_resvol(topology_data%mres))
    allocate (bacteria_data%res_bactlp(topology_data%mres))
    allocate (bacteria_data%res_bactp(topology_data%mres))
    allocate (water_quality_data%res_chla(topology_data%mres))
    allocate (hydrology_data%res_esa(topology_data%mres))
    allocate (water_state_data%res_evol(topology_data%mres))
    allocate (hydrology_data%res_k(topology_data%mres))
    allocate (nitrogen_data%res_nh3(topology_data%mres))
    allocate (nitrogen_data%res_no2(topology_data%mres))
    allocate (nitrogen_data%res_no3(topology_data%mres))
    allocate (sediment_data%res_nsed(topology_data%mres))
    allocate (nitrogen_data%res_orgn(topology_data%mres))
    allocate (phosphorus_data%res_orgp(topology_data%mres))
    allocate (hydrology_data%res_psa(topology_data%mres))
    allocate (water_state_data%res_pvol(topology_data%mres))
    allocate (hydrology_data%res_rr(topology_data%mres))
    allocate (water_quality_data%res_seci(topology_data%mres))
    allocate (sediment_data%res_sed(topology_data%mres))

    allocate (sediment_data%res_san(topology_data%mres))
    allocate (sediment_data%res_sil(topology_data%mres))
    allocate (sediment_data%res_cla(topology_data%mres))
    allocate (sediment_data%res_sag(topology_data%mres))
    allocate (sediment_data%res_lag(topology_data%mres))
    allocate (sediment_data%res_gra(topology_data%mres))

    allocate (phosphorus_data%res_solp(topology_data%mres))
    allocate (topology_data%res_sub(topology_data%mres))
    allocate (water_state_data%res_vol(topology_data%mres))
    allocate (water_quality_data%seccir(topology_data%mres))
    allocate (sediment_data%sed_stlr(topology_data%mres))
    allocate (hydrology_data%starg_fps(topology_data%mres))
    allocate (hydrology_data%weirc(topology_data%mres))
    allocate (hydrology_data%weirk(topology_data%mres))
    allocate (hydrology_data%weirw(topology_data%mres))
    allocate (hydrology_data%acoef(topology_data%mres))
    allocate (hydrology_data%bcoef(topology_data%mres))
    allocate (hydrology_data%ccoef(topology_data%mres))
    allocate (hydrology_data%wurtnf(topology_data%mres))
    allocate (pesticide_data%lkpst_mass(topology_data%mres))
    allocate (pesticide_data%lkspst_mass(topology_data%mres))

    allocate (nitrogen_data%nsetlr(2, topology_data%mres))
    allocate (phosphorus_data%psetlr(2, topology_data%mres))
    allocate (hydrology_data%oflowmx(12, topology_data%mres))
    allocate (hydrology_data%oflowmn(12, topology_data%mres))
    allocate (hydrology_data%starg(12, topology_data%mres))
    allocate (hydrology_data%wuresn(12, topology_data%mres))

    ! Added per JGA for Srini by gsm 9/8/2011
    ! Arrays for mangement output (output.mgt)
    allocate (nitrogen_data%sol_sumno3(topology_data%mhru))
    allocate (phosphorus_data%sol_sumsolp(topology_data%mhru))
    allocate (plant_data%strsw_sum(topology_data%mhru))
    allocate (plant_data%strstmp_sum(topology_data%mhru))
    allocate (plant_data%strsn_sum(topology_data%mhru))
    allocate (plant_data%strsp_sum(topology_data%mhru))
    allocate (plant_data%strsa_sum(topology_data%mhru))
    allocate (sediment_data%velsetlr(topology_data%mres))

    ! Arrays for reservoir output
    allocate (output_data%icolrsv(41))
    allocate (output_data%resoutm(41, topology_data%mres))
    allocate (output_data%resouta(41, topology_data%mres))
    allocate (output_data%resouty(41, topology_data%mres))

    allocate (input_data%resdata(7))

    ! Arrays which contain data related to reservoirs, year
    allocate (hydrology_data%res_out(topology_data%mres, 12, control_data%myr))

    ! Arrays which contain data related to pesticides in database
    allocate (pesticide_data%ap_ef(pesticide_data%mpdb))
    allocate (pesticide_data%decay_f(pesticide_data%mpdb))
    allocate (pesticide_data%decay_s(pesticide_data%mpdb))
    allocate (pesticide_data%hlife_f(pesticide_data%mpdb))
    allocate (pesticide_data%hlife_s(pesticide_data%mpdb))
    allocate (pesticide_data%nope(pesticide_data%mpdb))
    allocate (pesticide_data%pst_wof(pesticide_data%mpdb))
    allocate (pesticide_data%pst_wsol(pesticide_data%mpdb))
    allocate (pesticide_data%skoc(pesticide_data%mpdb))

    ! Arrays which contain data related to landcover/landuse in database
    allocate (plant_data%alai_min(topology_data%mcrdb))
    allocate (plant_data%bio_e(topology_data%mcrdb))
    allocate (plant_data%bio_leaf(topology_data%mcrdb))
    allocate (plant_data%bio_n1(topology_data%mcrdb))
    allocate (plant_data%bio_n2(topology_data%mcrdb))
    allocate (plant_data%bio_p1(topology_data%mcrdb))
    allocate (plant_data%bio_p2(topology_data%mcrdb))
    allocate (plant_data%blai(topology_data%mcrdb))
    allocate (plant_data%bm_dieoff(topology_data%mcrdb))
    allocate (plant_data%bmx_trees(topology_data%mcrdb))
    allocate (plant_data%chtmx(topology_data%mcrdb))
    allocate (plant_data%cnyld(topology_data%mcrdb))
    allocate (plant_data%cpyld(topology_data%mcrdb))
    allocate (plant_data%cvm(topology_data%mcrdb))
    allocate (plant_data%dlai(topology_data%mcrdb))
    allocate (plant_data%ext_coef(topology_data%mcrdb))
    allocate (plant_data%gsi(topology_data%mcrdb))
    allocate (plant_data%hvsti(topology_data%mcrdb))
    allocate (plant_data%idc(topology_data%mcrdb))
    allocate (plant_data%leaf1(topology_data%mcrdb))
    allocate (plant_data%leaf2(topology_data%mcrdb))
    allocate (plant_data%mat_yrs(topology_data%mcrdb))
    allocate (plant_data%rdmx(topology_data%mcrdb))
    allocate (plant_data%rsdco_pl(topology_data%mcrdb))
    allocate (plant_data%rsr1(topology_data%mcrdb))
    allocate (plant_data%rsr2(topology_data%mcrdb))
    allocate (plant_data%t_base(topology_data%mcrdb))
    allocate (plant_data%t_opt(topology_data%mcrdb))
    allocate (plant_data%vpd2(topology_data%mcrdb))
    allocate (plant_data%wac21(topology_data%mcrdb))
    allocate (plant_data%wac22(topology_data%mcrdb))
    allocate (plant_data%wavp(topology_data%mcrdb))
    allocate (plant_data%wsyf(topology_data%mcrdb))

    allocate (plant_data%pltnfr(3, topology_data%mcrdb))
    allocate (plant_data%pltpfr(3, topology_data%mcrdb))

    ! Arrays which contain data related to fertilizers in database
    allocate (bacteria_data%bactkddb(topology_data%mfdb))
    allocate (bacteria_data%bactlpdb(topology_data%mfdb))
    allocate (bacteria_data%bactpdb(topology_data%mfdb))
    allocate (nitrogen_data%fminn(topology_data%mfdb))
    allocate (phosphorus_data%fminp(topology_data%mfdb))
    allocate (nitrogen_data%fnh3n(topology_data%mfdb))
    allocate (nitrogen_data%forgn(topology_data%mfdb))
    allocate (phosphorus_data%forgp(topology_data%mfdb))

    ! Arrays which contain data related to urban land types in database
    allocate (conservation_data%curbden(topology_data%mudb))
    allocate (conservation_data%dirtmx(topology_data%mudb))
    allocate (conservation_data%fcimp(topology_data%mudb))
    allocate (conservation_data%fimp(topology_data%mudb))
    allocate (conservation_data%thalf(topology_data%mudb))
    allocate (nitrogen_data%tnconc(topology_data%mudb))
    allocate (nitrogen_data%tno3conc(topology_data%mudb))
    allocate (phosphorus_data%tpconc(topology_data%mudb))
    allocate (conservation_data%urbcoef(topology_data%mudb))
    allocate (conservation_data%urbcn2(topology_data%mudb))

    ! Arrays which contain data related to years of rotation,
    ! Applications, and HRUs
    allocate (management_data%auto_wstr(topology_data%mhru))
    allocate (management_data%irr_daymin(topology_data%mhru))
    allocate (management_data%irr_daycur(topology_data%mhru))

    allocate (management_data%cfrt_id(topology_data%mhru))
    allocate (management_data%cfrt_kg(topology_data%mhru))
    allocate (pesticide_data%cpst_id(topology_data%mhru))
    allocate (pesticide_data%cpst_kg(topology_data%mhru))

    allocate (plant_data%wstrs_id(topology_data%mhru))
    allocate (management_data%ifrt_freq(topology_data%mhru))
    allocate (pesticide_data%ipst_freq(topology_data%mhru))

    allocate (management_data%imp_trig(topology_data%mhru))
    allocate (management_data%irr_asq(topology_data%mhru))
    allocate (management_data%irr_mx(topology_data%mhru))
    allocate (management_data%irrsq(topology_data%mhru))
    allocate (management_data%irr_eff(topology_data%mhru))
    allocate (management_data%irrefm(topology_data%mhru))
    allocate (salinity_data%irrsalt(topology_data%mhru))

    allocate (management_data%irr_sc(topology_data%mhru))
    allocate (management_data%irr_no(topology_data%mhru))
    allocate (management_data%irr_sca(topology_data%mhru))
    allocate (management_data%irr_noa(topology_data%mhru))
    allocate (management_data%fert_days(topology_data%mhru))
    allocate (pesticide_data%pest_days(topology_data%mhru))

    ! Burn 3/5/09

    ! Changes pesticide incorporation in soil 3/31/08 gsm

    ! Arrays which contain data related to years of rotation,
    ! Crops grown per year, and HRUs

    allocate (plant_data%bio_aahv(topology_data%mcr, topology_data%mhru))
    allocate (plant_data%bio_hv(topology_data%mcr, topology_data%mhru))

    allocate (plant_data%hi_targ(topology_data%mhru))
    allocate (plant_data%idplt(topology_data%mhru))
    allocate (topology_data%mcrhru(topology_data%mhru))
    allocate (management_data%idplrot(topology_data%mcr, topology_data%mhru))
    allocate (management_data%ncrops(topology_data%mcr, topology_data%mhru))
    allocate (plant_data%orig_phu(topology_data%mhru))

    allocate (plant_data%phu_plt(topology_data%mhru))
    allocate (plant_data%nstress(topology_data%mhru))
    allocate (plant_data%igrotree(topology_data%mhru))
    allocate (plant_data%tnyld(topology_data%mhru))
    allocate (plant_data%tnylda(topology_data%mhru))
    allocate (plant_data%yldkg(topology_data%mcr, topology_data%mhru))
    allocate (plant_data%yldn(topology_data%mcr, topology_data%mhru))

    ! Arrays which contain data related to years of rotation,
    ! Grazings per year, and HRUs
    allocate (plant_data%bio_eat(topology_data%mhru))
    allocate (plant_data%bio_trmp(topology_data%mhru))
    allocate (management_data%grz_days(topology_data%mhru))
    allocate (management_data%manure_id(topology_data%mhru))
    allocate (plant_data%phug(management_data%mnr, management_data%mgr, topology_data%mhru))
    allocate (management_data%manure_kg(topology_data%mhru))

    ! Arrays which contain data related to years of rotation,
    ! Cuttings per year, and HRUs

    ! Arrays which contain data related to tillages in the database
    allocate (management_data%deptil(topology_data%mtil))
    allocate (management_data%effmix(topology_data%mtil))
    ! Drainmod tile equations   06/2006
    allocate (management_data%ranrns(topology_data%mtil))
    allocate (management_data%ranrns_hru(topology_data%mhru))
    ! Drainmod tile equations   06/2006

    ! Arrays which contain data related to hydrograph nodes
    allocate (hydrology_data%hyd_dakm(topology_data%mhyd))
    allocate (topology_data%icodes(topology_data%mhyd))
    allocate (topology_data%ihouts(topology_data%mhyd))
    allocate (topology_data%inum1s(topology_data%mhyd))
    allocate (topology_data%inum2s(topology_data%mhyd))
    allocate (topology_data%inum3s(topology_data%mhyd))
    allocate (topology_data%inum4s(topology_data%mhyd))
    allocate (topology_data%inum5s(topology_data%mhyd))
    allocate (topology_data%inum6s(topology_data%mhyd))
    allocate (topology_data%inum7s(topology_data%mhyd))
    allocate (topology_data%inum8s(topology_data%mhyd))
    allocate (pesticide_data%reccnstps(topology_data%mhyd))
    allocate (pesticide_data%recmonps(topology_data%mhyd))
    allocate (hydrology_data%rnum1s(topology_data%mhyd))
    allocate (topology_data%subed(topology_data%mhyd))
    allocate (topology_data%subnum(topology_data%mhru))
    allocate (topology_data%hruno(topology_data%mhru))

    allocate (hydrology_data%shyd(8, topology_data%mhyd))
    allocate (hydrology_data%varoute(topology_data%mvaro, topology_data%mhyd))
    allocate (hydrology_data%vartran(topology_data%mvaro, topology_data%mhyd))
    allocate (hydrology_data%hhvaroute(topology_data%mvaro, topology_data%mhyd, control_data%nstep))  ! From 24 to nstep for urban

    ! Arrays which contain data related to HRUs
    allocate (management_data%aairr(topology_data%mhru))
    allocate (management_data%afrt_surface(topology_data%mhru))
    allocate (weather_data%aird(topology_data%mhru))
    allocate (hydrology_data%alpha_bf(topology_data%mhru))
    allocate (hydrology_data%alpha_bf_d(topology_data%mhru))
    allocate (hydrology_data%alpha_bfe(topology_data%mhru))
    allocate (hydrology_data%alpha_bfe_d(topology_data%mhru))
    allocate (nitrogen_data%anano3(topology_data%mhru))
    allocate (nitrogen_data%anion_excl(topology_data%mhru))
    allocate (management_data%auto_eff(topology_data%mhru))
    allocate (management_data%auto_nyr(topology_data%mhru))
    allocate (management_data%auto_napp(topology_data%mhru))
    allocate (management_data%auto_nstrs(topology_data%mhru))
    allocate (bacteria_data%bactlp_plt(topology_data%mhru))
    allocate (bacteria_data%bactlpq(topology_data%mhru))
    allocate (bacteria_data%bactlps(topology_data%mhru))
    allocate (bacteria_data%bactp_plt(topology_data%mhru))
    allocate (bacteria_data%bactpq(topology_data%mhru))
    allocate (bacteria_data%bactps(topology_data%mhru))
    allocate (plant_data%bio_aams(topology_data%mhru))
    allocate (plant_data%bio_min(topology_data%mhru))
    allocate (plant_data%bio_ms(topology_data%mhru))
    allocate (plant_data%bio_yrms(topology_data%mhru))
    allocate (soil_data%biomix(topology_data%mhru))
    allocate (bacteria_data%bp1(topology_data%mhru))
    allocate (bacteria_data%bp2(topology_data%mhru))
    allocate (hydrology_data%brt(topology_data%mhru))
    allocate (bacteria_data%bw1(topology_data%mhru))
    allocate (bacteria_data%bw2(topology_data%mhru))
    allocate (plant_data%canmx(topology_data%mhru))
    allocate (water_state_data%canstor(topology_data%mhru))
    allocate (water_quality_data%cbodu(topology_data%mhru))
    allocate (hydrology_data%ch_l1(topology_data%mhru))
    allocate (water_quality_data%chl_a(topology_data%mhru))
    allocate (water_quality_data%chlap(topology_data%mhru))
    allocate (water_quality_data%chlaw(topology_data%mhru))
    allocate (plant_data%cht(topology_data%mhru))
    allocate (hydrology_data%cklsp(topology_data%mhru))
    allocate (hydrology_data%cn1(topology_data%mhru))
    allocate (hydrology_data%cn2(topology_data%mhru))
    allocate (hydrology_data%cn3(topology_data%mhru))
    allocate (hydrology_data%cnday(topology_data%mhru))
    ! Drainmod tile equations  01/2006
    allocate (conservation_data%cont_cn(21, topology_data%mhru))
    allocate (sediment_data%cumei(topology_data%mhru))
    allocate (sediment_data%cumeira(topology_data%mhru))
    allocate (management_data%cumrt(topology_data%mhru))
    allocate (management_data%cumrai(topology_data%mhru))
    ! Drainmod tile equations  01/2006
    allocate (conservation_data%cont_p(21, topology_data%mhru))
    allocate (plant_data%cropno_upd(21, topology_data%mhru))
    allocate (management_data%curyr_mat(topology_data%mhru))
    allocate (weather_data%dayl(topology_data%mhru))
    allocate (sediment_data%det_san(topology_data%mhru))
    allocate (sediment_data%det_sil(topology_data%mhru))
    allocate (sediment_data%det_cla(topology_data%mhru))
    allocate (sediment_data%det_sag(topology_data%mhru))
    allocate (sediment_data%det_lag(topology_data%mhru))
    ! Drainmod tile equations  01/2006
    allocate (hydrology_data%drain_co(topology_data%mhru))
    allocate (hydrology_data%ddrain_hru(topology_data%mhru))
    ! Drainmod tile equations  01/2006
    allocate (hydrology_data%ddrain(topology_data%mhru))
    allocate (management_data%deepirr(topology_data%mhru))
    allocate (water_state_data%deepst(topology_data%mhru))
    allocate (hydrology_data%delay(topology_data%mhru))
    allocate (hydrology_data%dep_imp(topology_data%mhru))
    allocate (hydrology_data%dis_stream(topology_data%mhru))
    allocate (management_data%divmax(topology_data%mhru))
    allocate (plant_data%dormhr(topology_data%mhru))
    allocate (water_quality_data%doxq(topology_data%mhru))
    allocate (hydrology_data%drain_d(21, topology_data%mhru))
    allocate (hydrology_data%drain_idep(21, topology_data%mhru))
    allocate (hydrology_data%drain_t(21, topology_data%mhru))
    allocate (hydrology_data%drain_g(21, topology_data%mhru))
    allocate (pesticide_data%driftco(topology_data%mhru))
    allocate (hydrology_data%dr_sub(topology_data%mhru))
    allocate (plant_data%epco(topology_data%mhru))
    allocate (hydrology_data%esco(topology_data%mhru))
    allocate (nitrogen_data%erorgn(topology_data%mhru))
    allocate (phosphorus_data%erorgp(topology_data%mhru))
    allocate (water_flux_data%evpot(topology_data%mhru))
    allocate (water_flux_data%evpnd(topology_data%mhru))
    allocate (water_flux_data%evwet(topology_data%mhru))
    allocate (soil_data%ffc(topology_data%mhru))
    allocate (conservation_data%filterw(topology_data%mhru))
    allocate (conservation_data%filt_w(21, topology_data%mhru))
    allocate (management_data%fire_cn(21, topology_data%mhru))
    allocate (conservation_data%fld_fr(topology_data%mhru))
    allocate (hydrology_data%flowfr(topology_data%mhru))
    allocate (management_data%flowmin(topology_data%mhru))
    allocate (bacteria_data%fsred(topology_data%mhru))
    allocate (hydrology_data%gdrain(topology_data%mhru))
    allocate (conservation_data%grwat_n(topology_data%mhru))
    allocate (conservation_data%grwat_i(topology_data%mhru))
    allocate (conservation_data%grwat_l(topology_data%mhru))
    allocate (conservation_data%grwat_w(topology_data%mhru))
    allocate (conservation_data%grwat_d(topology_data%mhru))
    allocate (conservation_data%grwat_s(topology_data%mhru))
    allocate (conservation_data%grwat_spcon(topology_data%mhru))
    allocate (conservation_data%gwati(21, topology_data%mhru))
    allocate (conservation_data%gwatn(21, topology_data%mhru))
    allocate (conservation_data%gwatl(21, topology_data%mhru))
    allocate (conservation_data%gwatw(21, topology_data%mhru))
    allocate (conservation_data%gwatd(21, topology_data%mhru))
    allocate (conservation_data%gwatveg(21, topology_data%mhru))
    allocate (conservation_data%gwats(21, topology_data%mhru))
    allocate (conservation_data%gwatspcon(21, topology_data%mhru))
    allocate (conservation_data%gwata(21, topology_data%mhru))
    allocate (water_flux_data%gw_delaye(topology_data%mhru))
    allocate (nitrogen_data%gw_nloss(topology_data%mhru))
    allocate (water_flux_data%gw_q(topology_data%mhru))
    allocate (water_flux_data%gw_qdeep(topology_data%mhru))
    allocate (hydrology_data%gw_revap(topology_data%mhru))
    allocate (hydrology_data%gw_spyld(topology_data%mhru))
    allocate (water_state_data%gwht(topology_data%mhru))
    allocate (phosphorus_data%gwminp(topology_data%mhru))
    allocate (nitrogen_data%gwno3(topology_data%mhru))
    allocate (hydrology_data%gwqmn(topology_data%mhru))
    allocate (plant_data%hi_upd(21, topology_data%mhru))
    allocate (topology_data%hru_dafr(topology_data%mhru))
    allocate (topology_data%hru_fr(topology_data%mhru))
    allocate (topology_data%hru_ha(topology_data%mhru))
    allocate (topology_data%hru_km(topology_data%mhru))
    allocate (weather_data%hru_ra(topology_data%mhru))
    allocate (hydrology_data%hru_rmx(topology_data%mhru))
    allocate (hydrology_data%hru_slp(topology_data%mhru))
    allocate (topology_data%hru_sub(topology_data%mhru))
    allocate (topology_data%hru_seq(topology_data%mhru))
    allocate (topology_data%hrugis(topology_data%mhru))
    allocate (pesticide_data%hrupest(topology_data%mhru))
    allocate (plant_data%hvstiadj(topology_data%mhru))
    allocate (management_data%iafrttyp(topology_data%mhru))
    allocate (conservation_data%icont(20, topology_data%mhru))
    allocate (management_data%icfrt(topology_data%mhru))
    allocate (pesticide_data%icpst(topology_data%mhru))
    allocate (management_data%icr(topology_data%mhru))
    allocate (management_data%icrmx(topology_data%mhru))
    allocate (management_data%iday_fert(topology_data%mhru))
    allocate (pesticide_data%iday_pest(topology_data%mhru))
    allocate (plant_data%idorm(topology_data%mhru))
    allocate (conservation_data%ifilt(20, topology_data%mhru))
    allocate (conservation_data%ifld(topology_data%mhru))
    allocate (management_data%iflod1(topology_data%mhru))
    allocate (management_data%iflod2(topology_data%mhru))
    allocate (plant_data%igro(topology_data%mhru))
    allocate (management_data%igrz(topology_data%mhru))
    allocate (management_data%iopday(management_data%iopera, topology_data%mhru))
    allocate (management_data%iopyr(management_data%iopera, topology_data%mhru))
    allocate (management_data%mgt_ops(management_data%iopera, topology_data%mhru))
    allocate (management_data%ioper(topology_data%mhru))
    allocate (management_data%mgt_sdr(management_data%iopera, topology_data%mhru))
    allocate (management_data%mgtop(management_data%iopera, topology_data%mhru))
    allocate (management_data%idop(management_data%iopera, topology_data%mhru))
    allocate (plant_data%phu_op(management_data%iopera, topology_data%mhru))
    allocate (management_data%mgt1iop(management_data%iopera, topology_data%mhru))
    allocate (management_data%mgt2iop(management_data%iopera, topology_data%mhru))
    allocate (management_data%mgt3iop(management_data%iopera, topology_data%mhru))
    allocate (management_data%mgt4op(management_data%iopera, topology_data%mhru))
    allocate (management_data%mgt5op(management_data%iopera, topology_data%mhru))
    allocate (management_data%mgt6op(management_data%iopera, topology_data%mhru))
    allocate (management_data%mgt7op(management_data%iopera, topology_data%mhru))
    allocate (management_data%mgt8op(management_data%iopera, topology_data%mhru))
    allocate (management_data%mgt9op(management_data%iopera, topology_data%mhru))
    allocate (management_data%mgt10iop(management_data%iopera, topology_data%mhru))
    allocate (management_data%nopmx(topology_data%mhru))
    allocate (management_data%irramt(topology_data%mhru))
    allocate (management_data%yr_skip(topology_data%mhru))
    allocate (management_data%isweep(topology_data%mhru))
    allocate (plant_data%phusw(topology_data%mhru))
    allocate (plant_data%phusw_nocrop(topology_data%mhru))
    allocate (plant_data%bio_targ(topology_data%mhru))
    allocate (management_data%irr_flag(topology_data%mhru))
    allocate (management_data%irra_flag(topology_data%mhru))
    imho = max(topology_data%mhru, 20)
    allocate (output_data%ipdhru(imho))
    allocate (topology_data%ipnd1(topology_data%mhru))
    allocate (topology_data%ipnd2(topology_data%mhru))
    allocate (conservation_data%irip(topology_data%mhru))
    allocate (management_data%irn(topology_data%mhru))
    allocate (management_data%irrno(topology_data%mhru))
    allocate (management_data%irrsc(topology_data%mhru))
    allocate (conservation_data%istrip(20, topology_data%mhru))
    allocate (hydrology_data%itdrain(20, topology_data%mhru))
    allocate (conservation_data%iterr(20, topology_data%mhru))
    allocate (conservation_data%iurban(topology_data%mhru))
    allocate (management_data%iwatable(topology_data%mhru))
    allocate (conservation_data%iycont(20, topology_data%mhru))
    allocate (conservation_data%iyfilt(20, topology_data%mhru))
    allocate (hydrology_data%iydrain(20, topology_data%mhru))
    allocate (conservation_data%iystrip(20, topology_data%mhru))
    allocate (conservation_data%iyterr(20, topology_data%mhru))
    allocate (plant_data%lai_aamx(topology_data%mhru))
    allocate (plant_data%lai_yrmx(topology_data%mhru))
    allocate (plant_data%laiday(topology_data%mhru))
    allocate (plant_data%laimxfr(topology_data%mhru))
    allocate (hydrology_data%latksatf(topology_data%mhru))
    allocate (plant_data%laimx_upd(21, topology_data%mhru))
    allocate (sediment_data%lat_sed(topology_data%mhru))
    allocate (hydrology_data%lat_ttime(topology_data%mhru))
    allocate (nitrogen_data%latno3(topology_data%mhru))
    allocate (water_flux_data%latq(topology_data%mhru))
    allocate (hydrology_data%ldrain(topology_data%mhru))
    allocate (phosphorus_data%minpgw(topology_data%mhru))
    allocate (management_data%nafert(topology_data%mhru))
    allocate (topology_data%nair(topology_data%mhru))
    allocate (management_data%ncf(topology_data%mhru))
    allocate (pesticide_data%ncpest(topology_data%mhru))
    allocate (management_data%ncut(topology_data%mhru))
    allocate (management_data%ndeat(topology_data%mhru))
    allocate (management_data%ndcfrt(topology_data%mhru))
    allocate (pesticide_data%ndcpst(topology_data%mhru))
    allocate (management_data%ndtarg(topology_data%mhru))
    allocate (hydrology_data%newrti(topology_data%mhru))
    allocate (management_data%nfert(topology_data%mhru))
    allocate (management_data%ngr(topology_data%mhru))
    allocate (conservation_data%ngrwat(topology_data%mhru))
    allocate (management_data%nirr(topology_data%mhru))
    allocate (management_data%nmgt(topology_data%mhru))
    allocate (management_data%nop(topology_data%mhru))
    allocate (nitrogen_data%no3gw(topology_data%mhru))
    allocate (input_data%npcp(topology_data%mhru))
    allocate (nitrogen_data%nplnt(topology_data%mhru))
    allocate (management_data%nrelease(topology_data%mhru))
    allocate (management_data%nro(topology_data%mhru))
    allocate (management_data%nrot(topology_data%mhru))
    allocate (management_data%nsweep(topology_data%mhru))
    allocate (management_data%ntil(topology_data%mhru))
    allocate (plant_data%olai(topology_data%mhru))
    allocate (nitrogen_data%orgn_con(topology_data%mhru))
    allocate (phosphorus_data%orgp_con(topology_data%mhru))
    allocate (plant_data%orig_alai(topology_data%mhru))
    allocate (plant_data%orig_bioms(topology_data%mhru))
    allocate (water_state_data%orig_deepst(topology_data%mhru))
    allocate (plant_data%orig_igro(topology_data%mhru))
    allocate (plant_data%orig_phuacc(topology_data%mhru))
    allocate (nitrogen_data%orig_pndno3(topology_data%mhru))
    allocate (nitrogen_data%orig_pndorgn(topology_data%mhru))
    allocate (phosphorus_data%orig_pndorgp(topology_data%mhru))
    allocate (sediment_data%orig_pndsed(topology_data%mhru))
    allocate (phosphorus_data%orig_pndsolp(topology_data%mhru))
    allocate (water_state_data%orig_pndvol(topology_data%mhru))
    allocate (nitrogen_data%orig_potno3(topology_data%mhru))
    allocate (sediment_data%orig_potsed(topology_data%mhru))
    allocate (water_state_data%orig_potvol(topology_data%mhru))
    allocate (water_state_data%orig_shallst(topology_data%mhru))
    allocate (water_state_data%orig_snohru(topology_data%mhru))
    allocate (soil_data%orig_solcov(topology_data%mhru))
    allocate (water_state_data%orig_solsw(topology_data%mhru))
    allocate (soil_data%orig_sumix(topology_data%mhru))
    allocate (nitrogen_data%orig_wetno3(topology_data%mhru))
    allocate (nitrogen_data%orig_wetorgn(topology_data%mhru))
    allocate (phosphorus_data%orig_wetorgp(topology_data%mhru))
    allocate (sediment_data%orig_wetsed(topology_data%mhru))
    allocate (phosphorus_data%orig_wetsolp(topology_data%mhru))
    allocate (water_state_data%orig_wetvol(topology_data%mhru))
    allocate (hydrology_data%ov_n(topology_data%mhru))
    allocate (hydrology_data%ovrlnd(topology_data%mhru))
    ! Drainmod tile equations  01/2006
    allocate (hydrology_data%pc(topology_data%mhru))
    ! Drainmod tile equations  01/2006
    allocate (nitrogen_data%percn(topology_data%mhru))
    allocate (plant_data%phuacc(topology_data%mhru))
    allocate (plant_data%phubase(topology_data%mhru))
    allocate (plant_data%plantn(topology_data%mhru))
    allocate (plant_data%plantp(topology_data%mhru))
    allocate (plant_data%plt_et(topology_data%mhru))
    allocate (plant_data%plt_pet(topology_data%mhru))
    allocate (plant_data%pltfr_n(topology_data%mhru))
    allocate (plant_data%pltfr_p(topology_data%mhru))
    allocate (water_quality_data%pnd_chla(topology_data%mhru))
    allocate (hydrology_data%pnd_esa(topology_data%mhru))
    allocate (water_state_data%pnd_evol(topology_data%mhru))
    allocate (hydrology_data%pnd_fr(topology_data%mhru))
    allocate (hydrology_data%pnd_k(topology_data%mhru))
    allocate (nitrogen_data%pnd_no3(topology_data%mhru))
    allocate (nitrogen_data%pnd_no3g(topology_data%mhru))
    allocate (nitrogen_data%pnd_no3s(topology_data%mhru))
    allocate (sediment_data%pnd_nsed(topology_data%mhru))
    allocate (nitrogen_data%pnd_orgn(topology_data%mhru))
    allocate (phosphorus_data%pnd_orgp(topology_data%mhru))
    allocate (hydrology_data%pnd_psa(topology_data%mhru))
    allocate (sediment_data%pnd_psed(topology_data%mhru))
    allocate (water_state_data%pnd_pvol(topology_data%mhru))
    allocate (water_quality_data%pnd_seci(topology_data%mhru))
    allocate (sediment_data%pnd_sed(topology_data%mhru))

    allocate (sediment_data%pnd_san(topology_data%mhru))
    allocate (sediment_data%pnd_sil(topology_data%mhru))
    allocate (sediment_data%pnd_cla(topology_data%mhru))
    allocate (sediment_data%pnd_sag(topology_data%mhru))
    allocate (sediment_data%pnd_lag(topology_data%mhru))

    allocate (hydrology_data%twlpnd(topology_data%mhru))  ! Srini pond/wet infiltration to shallow gw storage
    allocate (hydrology_data%twlwet(topology_data%mhru))  ! Srini pond/wet infiltration to shallow gw storage

    allocate (phosphorus_data%pnd_solp(topology_data%mhru))
    allocate (phosphorus_data%pnd_solpg(topology_data%mhru))
    allocate (water_state_data%pnd_vol(topology_data%mhru))
    allocate (hydrology_data%pot_fr(topology_data%mhru))
    allocate (nitrogen_data%pot_no3(topology_data%mhru))
    allocate (nitrogen_data%pot_no3l(topology_data%mhru))
    allocate (hydrology_data%pot_k(topology_data%mhru))
    allocate (phosphorus_data%pot_solpl(topology_data%mhru))
    allocate (sediment_data%pot_nsed(topology_data%mhru))
    allocate (sediment_data%pot_sed(topology_data%mhru))
    allocate (sediment_data%pot_san(topology_data%mhru))
    allocate (sediment_data%pot_sil(topology_data%mhru))
    allocate (sediment_data%pot_cla(topology_data%mhru))
    allocate (sediment_data%pot_sag(topology_data%mhru))
    allocate (sediment_data%pot_lag(topology_data%mhru))
    allocate (nitrogen_data%n_reduc(topology_data%mhru))
    allocate (nitrogen_data%n_lag(topology_data%mhru))
    allocate (nitrogen_data%n_ln(topology_data%mhru))
    allocate (nitrogen_data%n_lnco(topology_data%mhru))

    allocate (water_flux_data%pot_tile(topology_data%mhru))
    allocate (water_state_data%pot_vol(topology_data%mhru))
    allocate (water_state_data%pot_volx(topology_data%mhru))
    allocate (water_flux_data%pot_tilemm(topology_data%mhru))  ! NUBZ
    allocate (water_state_data%pot_volmm(topology_data%mhru))
    allocate (water_state_data%pot_volxmm(topology_data%mhru))
    allocate (water_flux_data%potflwi(topology_data%mhru))
    allocate (hydrology_data%potsa(topology_data%mhru))
    allocate (sediment_data%potsedi(topology_data%mhru))

    allocate (sediment_data%potsani(topology_data%mhru))
    allocate (sediment_data%potsili(topology_data%mhru))
    allocate (sediment_data%potclai(topology_data%mhru))
    allocate (sediment_data%potsagi(topology_data%mhru))
    allocate (sediment_data%potlagi(topology_data%mhru))

    allocate (plant_data%pplnt(topology_data%mhru))
    allocate (sediment_data%prf(topology_data%mch))  ! Moriasi 4/8/14
    allocate (sediment_data%spcon(topology_data%mch))
    allocate (sediment_data%spexp(topology_data%mch))
    allocate (water_flux_data%qdr(topology_data%mhru))
    allocate (water_flux_data%qdayout(topology_data%mhru))
    allocate (hydrology_data%rch_dakm(mxsubch))
    allocate (water_flux_data%rchrg(topology_data%mhru))
    allocate (nitrogen_data%rchrg_n(topology_data%mhru))  ! Amount of nitrate getting to the shallow aquifer
    allocate (water_flux_data%rchrg_dp(topology_data%mhru))
    allocate (hydrology_data%re(topology_data%mhru))
    allocate (hydrology_data%revapmn(topology_data%mhru))
    allocate (weather_data%rhd(topology_data%mhru))
    allocate (conservation_data%rip_fr(topology_data%mhru))
    allocate (control_data%rnd2(topology_data%mhru))
    allocate (control_data%rnd3(topology_data%mhru))
    allocate (control_data%rnd8(topology_data%mhru))
    allocate (control_data%rnd9(topology_data%mhru))
    allocate (plant_data%rsdin(topology_data%mhru))
    allocate (plant_data%rwt(topology_data%mhru))
    allocate (water_state_data%sci(topology_data%mhru))
    ! Drainmod tile equations  01/2006
    allocate (hydrology_data%sdrain(topology_data%mhru))
    allocate (hydrology_data%sstmaxd(topology_data%mhru))
    ! Drainmod tile equations  01/2006
    allocate (water_quality_data%seccip(topology_data%mhru))
    allocate (water_quality_data%secciw(topology_data%mhru))
    allocate (sediment_data%sed_stl(topology_data%mhru))
    allocate (phosphorus_data%sedminpa(topology_data%mhru))
    allocate (phosphorus_data%sedminps(topology_data%mhru))
    allocate (nitrogen_data%sedorgn(topology_data%mhru))
    allocate (phosphorus_data%sedorgp(topology_data%mhru))
    allocate (sediment_data%sedyld(topology_data%mhru))

    allocate (sediment_data%sanyld(topology_data%mhru))
    allocate (sediment_data%silyld(topology_data%mhru))
    allocate (sediment_data%clayld(topology_data%mhru))
    allocate (sediment_data%sagyld(topology_data%mhru))
    allocate (sediment_data%lagyld(topology_data%mhru))
    allocate (sediment_data%grayld(topology_data%mhru))
    allocate (sediment_data%sed_con(topology_data%mhru))
    allocate (septic_data%sepbtm(topology_data%mhru))
    allocate (management_data%shallirr(topology_data%mhru))
    allocate (water_flux_data%rchrg_src(topology_data%mhru))
    allocate (water_state_data%shallst(topology_data%mhru))
    allocate (nitrogen_data%shallst_n(topology_data%mhru))
    allocate (soil_data%slsoil(topology_data%mhru))
    allocate (hydrology_data%slsubbsn(topology_data%mhru))
    allocate (water_state_data%smx(topology_data%mhru))
    allocate (water_state_data%sno_hru(topology_data%mhru))
    allocate (weather_data%snotmp(topology_data%mhru))
    allocate (nitrogen_data%soln_con(topology_data%mhru))
    allocate (phosphorus_data%solp_con(topology_data%mhru))
    allocate (soil_data%sol_alb(topology_data%mhru))
    allocate (soil_data%sol_avbd(topology_data%mhru))
    allocate (soil_data%sol_avpor(topology_data%mhru))
    allocate (soil_data%sol_cnsw(topology_data%mhru))
    allocate (soil_data%sol_cov(topology_data%mhru))
    allocate (soil_data%sol_crk(topology_data%mhru))
    allocate (soil_data%sol_nly(topology_data%mhru))
    allocate (soil_data%sol_sumfc(topology_data%mhru))
    allocate (soil_data%sol_sumul(topology_data%mhru))
    allocate (soil_data%sol_sumwp(topology_data%mhru))
    allocate (water_state_data%sol_sw(topology_data%mhru))
    allocate (soil_data%sol_zmx(topology_data%mhru))
    allocate (conservation_data%strip_n(21, topology_data%mhru))
    ! Drainmod tile equations  01/2006
    allocate (conservation_data%strip_cn(21, topology_data%mhru))
    allocate (conservation_data%strip_c(21, topology_data%mhru))
    allocate (conservation_data%strip_p(21, topology_data%mhru))
    allocate (hydrology_data%stmaxd(topology_data%mhru))
    allocate (management_data%itill(topology_data%mhru))
    allocate (plant_data%strsa(topology_data%mhru))
    allocate (plant_data%strsn(topology_data%mhru))
    allocate (plant_data%strsp(topology_data%mhru))
    allocate (plant_data%strstmp(topology_data%mhru))
    allocate (plant_data%strsw(topology_data%mhru))
    allocate (soil_data%stsol_rd(topology_data%mhru))
    allocate (water_flux_data%subp(topology_data%mhru))
    allocate (soil_data%sumix(topology_data%mhru))
    allocate (water_flux_data%surfq(topology_data%mhru))
    allocate (nitrogen_data%surqno3(topology_data%mhru))
    allocate (phosphorus_data%surqsolp(topology_data%mhru))
    allocate (management_data%swtrg(topology_data%mhru))
    allocate (hydrology_data%t_ov(topology_data%mhru))
    allocate (nitrogen_data%tauton(topology_data%mhru))
    allocate (phosphorus_data%tautop(topology_data%mhru))
    allocate (nitrogen_data%tcfrtn(topology_data%mhru))
    allocate (phosphorus_data%tcfrtp(topology_data%mhru))
    allocate (hydrology_data%tconc(topology_data%mhru))
    allocate (hydrology_data%tdrain(topology_data%mhru))
    allocate (conservation_data%tc_gwat(topology_data%mhru))
    allocate (conservation_data%terr_cn(21, topology_data%mhru))
    allocate (conservation_data%terr_p(21, topology_data%mhru))
    allocate (conservation_data%terr_sl(21, topology_data%mhru))
    allocate (nitrogen_data%tfertn(topology_data%mhru))
    allocate (phosphorus_data%tfertp(topology_data%mhru))
    allocate (nitrogen_data%tgrazn(topology_data%mhru))
    allocate (phosphorus_data%tgrazp(topology_data%mhru))
    allocate (hydrology_data%tile_ttime(topology_data%mhru))
    allocate (water_flux_data%tileq(topology_data%mhru))
    allocate (nitrogen_data%tileno3(topology_data%mhru))
    allocate (weather_data%tmn(topology_data%mhru))
    allocate (weather_data%tmpav(itempa))
    allocate (weather_data%tmp_hi(topology_data%mhru))
    allocate (weather_data%tmp_lo(topology_data%mhru))
    allocate (weather_data%tmpavp(topology_data%mhru))
    allocate (weather_data%tmx(topology_data%mhru))
    allocate (sediment_data%trapeff(topology_data%mhru))
    allocate (conservation_data%twash(topology_data%mhru))
    allocate (weather_data%u10(topology_data%mhru))
    allocate (conservation_data%urblu(topology_data%mhru))
    allocate (sediment_data%usle_cfac(topology_data%mhru))
    allocate (sediment_data%usle_eifac(topology_data%mhru))
    allocate (sediment_data%usle_k(topology_data%mhru))
    allocate (sediment_data%usle_mult(topology_data%mhru))
    allocate (sediment_data%usle_ls(topology_data%mhru))
    allocate (sediment_data%usle_p(topology_data%mhru))
    allocate (sediment_data%velsetlp(topology_data%mhru))
    allocate (water_state_data%wtab(topology_data%mhru))
    allocate (water_state_data%wtab_mn(topology_data%mhru))
    allocate (water_state_data%wtab_mx(topology_data%mhru))
    allocate (water_quality_data%wet_chla(topology_data%mhru))
    allocate (hydrology_data%wet_fr(topology_data%mhru))
    allocate (hydrology_data%iwetgw(topology_data%mhru))
    allocate (hydrology_data%iwetile(topology_data%mhru))
    allocate (hydrology_data%wet_k(topology_data%mhru))
    allocate (hydrology_data%wet_mxsa(topology_data%mhru))
    allocate (water_state_data%wet_mxvol(topology_data%mhru))
    allocate (nitrogen_data%wet_no3(topology_data%mhru))
    allocate (nitrogen_data%wet_no3g(topology_data%mhru))
    allocate (nitrogen_data%wet_no3s(topology_data%mhru))
    allocate (hydrology_data%wet_nsa(topology_data%mhru))
    allocate (sediment_data%wet_nsed(topology_data%mhru))
    allocate (water_state_data%wet_nvol(topology_data%mhru))
    allocate (nitrogen_data%wet_orgn(topology_data%mhru))
    allocate (phosphorus_data%wet_orgp(topology_data%mhru))
    allocate (sediment_data%wet_psed(topology_data%mhru))
    allocate (water_quality_data%wet_seci(topology_data%mhru))
    allocate (sediment_data%wet_sed(topology_data%mhru))
    allocate (phosphorus_data%wet_solp(topology_data%mhru))
    allocate (phosphorus_data%wet_solpg(topology_data%mhru))
    allocate (water_state_data%wet_vol(topology_data%mhru))
    allocate (hydrology_data%wfsh(topology_data%mhru))
    allocate (plant_data%yldaa(topology_data%mhru))
    allocate (plant_data%yldanu(topology_data%mhru))

    allocate (sediment_data%wet_san(topology_data%mhru))
    allocate (sediment_data%wet_sil(topology_data%mhru))
    allocate (sediment_data%wet_cla(topology_data%mhru))
    allocate (sediment_data%wet_sag(topology_data%mhru))
    allocate (sediment_data%wet_lag(topology_data%mhru))

    allocate (weather_data%frad(topology_data%mhru, control_data%nstep))

    allocate (pesticide_data%rstpbsb(control_data%nstep))
    allocate (weather_data%rainsub(topology_data%mhru, control_data%nstep))
    allocate (weather_data%precipdt(control_data%nstep+1))

    allocate (water_state_data%bss(4, topology_data%mhru))
    allocate (nitrogen_data%nsetlp(2, topology_data%mhru))
    allocate (nitrogen_data%nsetlw(2, topology_data%mhru))
    allocate (phosphorus_data%psetlp(2, topology_data%mhru))
    allocate (phosphorus_data%psetlw(2, topology_data%mhru))
    allocate (hydrology_data%wrt(2, topology_data%mhru))
    allocate (weather_data%wgncur(3, topology_data%mhru))
    allocate (weather_data%wgnold(3, topology_data%mhru))
    allocate (water_state_data%surf_bs(17, topology_data%mhru))
    allocate (control_data%rndseed(10, topology_data%mhru))
    allocate (weather_data%pcpband(10, topology_data%mhru))
    allocate (water_state_data%snoeb(10, topology_data%mhru))
    allocate (water_state_data%orig_snoeb(10, topology_data%mhru))
    allocate (weather_data%snotmpeb(10, topology_data%mhru))
    allocate (weather_data%tavband(10, topology_data%mhru))
    allocate (weather_data%tmnband(10, topology_data%mhru))
    allocate (weather_data%tmxband(10, topology_data%mhru))
    allocate (hydrology_data%wudeep(12, topology_data%mhru))
    allocate (hydrology_data%wupnd(12, topology_data%mhru))
    allocate (hydrology_data%wushal(12, topology_data%mhru))
    allocate (hydrology_data%phi(13, topology_data%mch))
    allocate (hydrology_data%wat_phi(13, topology_data%mhru))
    allocate (water_flux_data%rfqeo_30d(30, topology_data%mhru))
    allocate (water_flux_data%eo_30d(30, topology_data%mhru))

    ! Arrays which contain data related to pesticides, HRUs
    allocate (pesticide_data%orig_pltpst(pesticide_data%mpst, topology_data%mhru))
    allocate (pesticide_data%plt_pst(pesticide_data%mpst, topology_data%mhru))
    allocate (pesticide_data%pst_enr(pesticide_data%mpst, topology_data%mhru))
    allocate (pesticide_data%pst_sed(pesticide_data%mpst, topology_data%mhru))
    allocate (pesticide_data%pst_surq(pesticide_data%mpst, topology_data%mhru))
    allocate (pesticide_data%zdb(pesticide_data%mpst, topology_data%mhru))

    allocate (pesticide_data%pst_lag(pesticide_data%mpst, 3, topology_data%mhru))

    ! Arrays which contain data related to HRU output
    allocate (pesticide_data%hrupsta(pesticide_data%mpst, 4, topology_data%mhru))
    allocate (pesticide_data%hrupstd(pesticide_data%mpst, 4, topology_data%mhru))
    allocate (pesticide_data%hrupstm(pesticide_data%mpst, 4, topology_data%mhru))
    allocate (pesticide_data%hrupsty(pesticide_data%mpst, 4, topology_data%mhru))
    allocate (output_data%icols(topology_data%mhruo))
    allocate (output_data%ipdvas(topology_data%mhruo))
    allocate (output_data%hrumono(74, topology_data%mhru))
    allocate (output_data%hruyro(74, topology_data%mhru))
    allocate (output_data%hruaao(74, topology_data%mhru))
    allocate (output_data%wtrmon(40, topology_data%mhru))
    allocate (output_data%wtryr(40, topology_data%mhru))
    allocate (output_data%wtraa(40, topology_data%mhru))

    ! Arrays which contain data related to pesticides
    allocate (pesticide_data%lat_pst(pesticide_data%mpst))
    allocate (topology_data%npno(pesticide_data%mpst))
    allocate (pesticide_data%pstsol(pesticide_data%mpst))
    allocate (pesticide_data%wshd_pstap(pesticide_data%mpst))
    allocate (pesticide_data%wshd_pstdg(pesticide_data%mpst))

    ! Arrays which contain data related to years
    allocate (input_data%flocnst(topology_data%mrecc))
    allocate (sediment_data%sedcnst(topology_data%mrecc))
    allocate (nitrogen_data%orgncnst(topology_data%mrecc))
    allocate (phosphorus_data%orgpcnst(topology_data%mrecc))
    allocate (nitrogen_data%no3cnst(topology_data%mrecc))
    allocate (phosphorus_data%minpcnst(topology_data%mrecc))
    allocate (nitrogen_data%nh3cnst(topology_data%mrecc))
    allocate (nitrogen_data%no2cnst(topology_data%mrecc))
    allocate (bacteria_data%bactpcnst(topology_data%mrecc))
    allocate (bacteria_data%bactlpcnst(topology_data%mrecc))
    allocate (water_quality_data%cmtl1cnst(topology_data%mrecc))
    allocate (water_quality_data%cmtl2cnst(topology_data%mrecc))
    allocate (water_quality_data%cmtl3cnst(topology_data%mrecc))
    allocate (water_quality_data%chlacnst(topology_data%mrecc))
    allocate (water_quality_data%disoxcnst(topology_data%mrecc))
    allocate (water_quality_data%cbodcnst(topology_data%mrecc))
    allocate (pesticide_data%solpstcnst(topology_data%mrecc))
    allocate (pesticide_data%srbpstcnst(topology_data%mrecc))

    allocate (input_data%floyr(topology_data%mrecy, control_data%myr))
    allocate (sediment_data%sedyr(topology_data%mrecy, control_data%myr))
    allocate (nitrogen_data%orgnyr(topology_data%mrecy, control_data%myr))
    allocate (phosphorus_data%orgpyr(topology_data%mrecy, control_data%myr))
    allocate (nitrogen_data%no3yr(topology_data%mrecy, control_data%myr))
    allocate (phosphorus_data%minpyr(topology_data%mrecy, control_data%myr))
    allocate (nitrogen_data%nh3yr(topology_data%mrecy, control_data%myr))
    allocate (nitrogen_data%no2yr(topology_data%mrecy, control_data%myr))
    allocate (bacteria_data%bactpyr(topology_data%mrecy, control_data%myr))
    allocate (bacteria_data%bactlpyr(topology_data%mrecy, control_data%myr))
    allocate (water_quality_data%cmtl1yr(topology_data%mrecy, control_data%myr))
    allocate (water_quality_data%cmtl2yr(topology_data%mrecy, control_data%myr))
    allocate (water_quality_data%cmtl3yr(topology_data%mrecy, control_data%myr))
    allocate (water_quality_data%chlayr(topology_data%mrecy, control_data%myr))
    allocate (water_quality_data%disoxyr(topology_data%mrecy, control_data%myr))
    allocate (water_quality_data%cbodyr(topology_data%mrecy, control_data%myr))
    allocate (pesticide_data%solpstyr(topology_data%mrecy, control_data%myr))
    allocate (pesticide_data%srbpstyr(topology_data%mrecy, control_data%myr))

    allocate (input_data%flomon(topology_data%mrecm, control_data%myr, 12))
    allocate (sediment_data%sedmon(topology_data%mrecm, control_data%myr, 12))
    allocate (nitrogen_data%orgnmon(topology_data%mrecm, control_data%myr, 12))
    allocate (phosphorus_data%orgpmon(topology_data%mrecm, control_data%myr, 12))
    allocate (nitrogen_data%no3mon(topology_data%mrecm, control_data%myr, 12))
    allocate (phosphorus_data%minpmon(topology_data%mrecm, control_data%myr, 12))
    allocate (nitrogen_data%nh3mon(topology_data%mrecm, control_data%myr, 12))
    allocate (nitrogen_data%no2mon(topology_data%mrecm, control_data%myr, 12))
    allocate (bacteria_data%bactpmon(topology_data%mrecm, control_data%myr, 12))
    allocate (bacteria_data%bactlpmon(topology_data%mrecm, control_data%myr, 12))
    allocate (water_quality_data%cmtl1mon(topology_data%mrecm, control_data%myr, 12))
    allocate (water_quality_data%cmtl2mon(topology_data%mrecm, control_data%myr, 12))
    allocate (water_quality_data%cmtl3mon(topology_data%mrecm, control_data%myr, 12))
    allocate (water_quality_data%chlamon(topology_data%mrecm, control_data%myr, 12))
    allocate (water_quality_data%disoxmon(topology_data%mrecm, control_data%myr, 12))
    allocate (water_quality_data%cbodmon(topology_data%mrecm, control_data%myr, 12))
    allocate (pesticide_data%solpstmon(topology_data%mrecm, control_data%myr, 12))
    allocate (pesticide_data%srbpstmon(topology_data%mrecm, control_data%myr, 12))

    ! Arrays
    allocate (control_data%ndays(13))
    allocate (control_data%ndays_leap(13))
    allocate (control_data%ndays_noleap(13))
    allocate (topology_data%idg(9))
    allocate (control_data%ndmo(12))
    allocate (water_quality_data%halgae(control_data%nstep))
    allocate (bacteria_data%hbactlp(control_data%nstep))
    allocate (bacteria_data%hbactp(control_data%nstep))
    allocate (water_quality_data%hbod(control_data%nstep))
    allocate (water_quality_data%hchla(control_data%nstep))
    allocate (hydrology_data%hdepth(control_data%nstep))  ! Changed as per nstep  !nstep Mar 19,2008
    allocate (water_quality_data%hdisox(control_data%nstep))
    allocate (hydrology_data%hharea(control_data%nstep))  ! Changed as per nstep  !nstep Mar 19,2008
    allocate (water_flux_data%hhqday(control_data%nstep))  ! Changed as  nstep  Oct. 18, 2007
    allocate (water_state_data%hhstor(control_data%nstep))  ! Changed as per nstep   !nstep Mar 19,2008
    allocate (output_data%hhtime(control_data%nstep))  ! Changed as per nstep   !nstep Mar 19,2008
    allocate (nitrogen_data%hnh4(control_data%nstep))
    allocate (nitrogen_data%hno2(control_data%nstep))
    allocate (nitrogen_data%hno3(control_data%nstep))
    allocate (nitrogen_data%horgn(control_data%nstep))
    allocate (phosphorus_data%horgp(control_data%nstep))
    allocate (hydrology_data%hrchwtr(control_data%nstep))  ! Changed as per nstep  !nstep Mar 19,2008
    allocate (hydrology_data%hrtwtr(control_data%nstep))  ! Changed as per nstep  !nstep Mar 19,2008
    allocate (water_flux_data%hsdti(control_data%nstep))  ! Changed as per nstep  !nstep Mar 19,2008
    allocate (sediment_data%hsedst(control_data%nstep))
    allocate (sediment_data%hsedyld(control_data%nstep))
    allocate (phosphorus_data%hsolp(control_data%nstep))
    allocate (pesticide_data%hsolpst(control_data%nstep))
    allocate (pesticide_data%hsorpst(control_data%nstep))
    allocate (output_data%wshdaao(output_data%mstdo))
    allocate (output_data%wshddayo(output_data%mstdo))
    allocate (output_data%wshdmono(output_data%mstdo))
    allocate (output_data%wshdyro(output_data%mstdo))
    allocate (output_data%fcstaao(16))

    allocate (pesticide_data%wpstaao(pesticide_data%mpst, 5))
    allocate (pesticide_data%wpstmono(pesticide_data%mpst, 5))
    allocate (pesticide_data%wpstyro(pesticide_data%mpst, 5))
    allocate (pesticide_data%wpstdayo(pesticide_data%mpst, 5))

    allocate (output_data%wshd_aamon(12, 8))

    ! Arrays that store initial values
    allocate (input_data%ivar_orig(10))
    allocate (input_data%rvar_orig(10))
    allocate (weather_data%wattemp(topology_data%mch))
    ! Sj, june 07 modifications to carbon balance routines
    allocate (carbon_data%sol_n(topology_data%mlyr, topology_data%mhru))
    ! Sj, june 07 end

    ! Sj dec 07 modification tillage
    allocate (soil_data%sol_bdp(topology_data%mlyr, topology_data%mhru))
    ! Sj dec 07 end

    ! Armen Jan 2008
    allocate (management_data%tillagef(topology_data%mlyr, topology_data%mhru))
    ! Test rtfr
    allocate (plant_data%rtfr(topology_data%mlyr))

    ! Added for manure Armen Jan 2009
    allocate (carbon_data%sol_mc(topology_data%mlyr, topology_data%mhru))
    allocate (carbon_data%sol_mn(topology_data%mlyr, topology_data%mhru))
    allocate (carbon_data%sol_mp(topology_data%mlyr, topology_data%mhru))

    ! Armen Jan 2008 end
    ! Sj aug 09 SWAT-C MC stuff
    allocate (carbon_data%cf(topology_data%mhru))
    allocate (carbon_data%cfh(topology_data%mhru))
    allocate (carbon_data%cfdec(topology_data%mhru))
    ! Sj aug 09 end
    allocate (hydrology_data%hhsurf_bs(2, topology_data%mhru, control_data%nstep))  ! Nstep changed to nstep  OCt. 18,2007
    allocate (conservation_data%ubnrunoff(control_data%nstep), sediment_data%ubntss(control_data%nstep))
    allocate (conservation_data%sub_ubnrunoff(topology_data%msub, control_data%nstep), sediment_data%sub_ubntss(topology_data%msub, control_data%nstep))

    ! Arrays for subdaily erosion modeling by Jaehak Jeong
    allocate (sediment_data%hhsedy(topology_data%mhru, control_data%nstep), hydrology_data%rhy(control_data%nstep), hydrology_data%ovrlnd_dt(topology_data%mhru, control_data%nstep))
    allocate (input_data%snam(topology_data%mhru), soil_data%hydgrp(topology_data%mhru), management_data%kirr(topology_data%mhru))
    allocate (hydrology_data%dratio(topology_data%msub), hydrology_data%init_abstrc(topology_data%mhru))
    allocate (water_flux_data%sub_subp_dt(topology_data%msub, control_data%nstep), sediment_data%sub_hhsedy(topology_data%msub, control_data%nstep))
    allocate (weather_data%sub_atmp(topology_data%msub, control_data%nstep), conservation_data%bmp_recharge(topology_data%msub))
    allocate (hydrology_data%rchhr(topology_data%mrcho, topology_data%mch, control_data%nstep), water_flux_data%hrtevp(control_data%nstep), water_flux_data%hrttlc(control_data%nstep))
    allocate (water_flux_data%hhresflwi(control_data%nstep), water_flux_data%hhresflwo(control_data%nstep), sediment_data%hhressedi(control_data%nstep), &
      sediment_data%hhressedo(control_data%nstep))
    ! Arrays for bmp simulation by jaehak jeong
    allocate (conservation_data%lu_nodrain(30), conservation_data%bmpdrain(topology_data%mhru))
    allocate (conservation_data%subdr_km(topology_data%mhyd), conservation_data%subdr_ickm(topology_data%mhyd), conservation_data%sub_cn2(topology_data%msub))
    ! Sedimentation-filtration
    allocate (conservation_data%num_sf(topology_data%msub), conservation_data%sf_fr(topology_data%msub, 10), conservation_data%sf_dim(topology_data%msub, 10), &
      conservation_data%sf_typ(topology_data%msub, 10), conservation_data%sf_im(topology_data%msub, 10), conservation_data%sf_iy(topology_data%msub, 10), conservation_data%sp_sa(topology_data%msub, 10), &
      conservation_data%sp_pvol(topology_data%msub, 10), conservation_data%sp_pd(topology_data%msub, 10), conservation_data%sp_sedi(topology_data%msub, 10), &
      conservation_data%sp_sede(topology_data%msub, 10), conservation_data%ft_sa(topology_data%msub, 10), conservation_data%ft_fsa(topology_data%msub, 10), &
      conservation_data%ft_dep(topology_data%msub, 10), conservation_data%ft_h(topology_data%msub, 10), conservation_data%ft_pd(topology_data%msub, 10), &
      conservation_data%ft_k(topology_data%msub, 10), conservation_data%ft_dp(topology_data%msub, 10), conservation_data%ft_dc(topology_data%msub, 10), &
      conservation_data%ft_por(topology_data%msub, 10), conservation_data%tss_den(topology_data%msub, 10), conservation_data%ft_alp(topology_data%msub, 10), &
      conservation_data%sp_qi(topology_data%msub, 10), conservation_data%sp_k(topology_data%msub, 10), conservation_data%sp_bpw(topology_data%msub, 10), &
      conservation_data%ft_bpw(topology_data%msub, 10), conservation_data%sp_dp(topology_data%msub, 10), conservation_data%ft_sed_cumul(topology_data%msub, 10), &
      conservation_data%sp_sed_cumul(topology_data%msub, 10), conservation_data%ft_qfg(topology_data%msub, 10), conservation_data%sp_qfg(topology_data%msub, 10))
    allocate (conservation_data%sub_ha_imp(topology_data%msub), conservation_data%ft_qpnd(topology_data%msub, 10), conservation_data%ft_qsw(topology_data%msub, 10), &
      conservation_data%ft_qin(topology_data%msub, 10), conservation_data%ft_qout(topology_data%msub, 10), conservation_data%ft_sedpnd(topology_data%msub, 10), &
      conservation_data%sf_ptp(topology_data%msub, 10), conservation_data%ft_fc(topology_data%msub, 10), conservation_data%sub_ha_urb(topology_data%msub))
    ! Additional var by Ann
    ! Filter Strip variable allocation MJW
    allocate (conservation_data%vfscon(topology_data%mhru))
    allocate (conservation_data%vfsratio(topology_data%mhru))
    allocate (conservation_data%vfsch(topology_data%mhru))
    allocate (conservation_data%vfsi(topology_data%mhru))
    allocate (conservation_data%filter_i(21, topology_data%mhru))
    allocate (conservation_data%filter_ratio(21, topology_data%mhru))
    allocate (conservation_data%filter_con(21, topology_data%mhru))
    allocate (conservation_data%filter_ch(21, topology_data%mhru))

    ! Detention pond
    allocate(conservation_data%dtp_subnum(topology_data%mhyd), conservation_data%dtp_imo(topology_data%mhyd), conservation_data%dtp_iyr(topology_data%mhyd), &
      conservation_data%dtp_numweir(topology_data%mhyd), conservation_data%dtp_numstage(topology_data%mhyd), &
      conservation_data%dtp_stagdis(topology_data%mhyd), conservation_data%dtp_reltype(topology_data%mhyd), conservation_data%dtp_onoff(topology_data%mhyd))

    allocate(conservation_data%dtp_evrsv(topology_data%msub), &
      conservation_data%dtp_inflvol(topology_data%msub), conservation_data%dtp_totwrwid(topology_data%msub), conservation_data%dtp_lwratio(topology_data%msub), &
      conservation_data%dtp_wdep(topology_data%msub), conservation_data%dtp_totdep(topology_data%msub), conservation_data%dtp_watdepact(topology_data%msub), &
      conservation_data%dtp_outflow(topology_data%msub), conservation_data%dtp_totrel(topology_data%msub), conservation_data%dtp_backoff(topology_data%msub), &
      conservation_data%dtp_seep_sa(topology_data%msub), conservation_data%dtp_evap_sa(topology_data%msub), conservation_data%dtp_pet_day(topology_data%msub), &
      conservation_data%dtp_pcpvol(topology_data%msub), conservation_data%dtp_seepvol(topology_data%msub), conservation_data%dtp_evapvol(topology_data%msub), &
      conservation_data%dtp_flowin(topology_data%msub), conservation_data%dtp_backup_length(topology_data%msub), conservation_data%dtp_intcept(topology_data%msub), &
      conservation_data%dtp_expont(topology_data%msub), conservation_data%dtp_coef1(topology_data%msub), conservation_data%dtp_coef2(topology_data%msub), &
      conservation_data%dtp_coef3(topology_data%msub), conservation_data%dtp_dummy1(topology_data%msub), conservation_data%dtp_dummy2(topology_data%msub), &
      conservation_data%dtp_dummy3(topology_data%msub), conservation_data%dtp_ivol(topology_data%msub), conservation_data%dtp_ised(topology_data%msub))

    allocate(conservation_data%dtp_wdratio(topology_data%msub, 10), conservation_data%dtp_depweir(topology_data%msub, 10), &
      conservation_data%dtp_diaweir(topology_data%msub, 10), conservation_data%dtp_retperd(topology_data%msub, 10), conservation_data%dtp_pcpret(topology_data%msub, 10), &
      conservation_data%dtp_cdis(topology_data%msub, 10), conservation_data%dtp_flowrate(topology_data%msub, 10), &
      conservation_data%dtp_wrwid(topology_data%msub, 10), conservation_data%dtp_weirtype(topology_data%msub, 10), conservation_data%dtp_weirdim(topology_data%msub, 10), &
      conservation_data%dtp_addon(topology_data%msub, 10))
    ! Additional var by jeong for nutrient speciation
    allocate (nitrogen_data%lat_orgn(topology_data%mhru))
    allocate (phosphorus_data%lat_orgp(topology_data%mhru))

    ! Variables for soil P and additional operations mjw
    allocate (water_state_data%sol_watp(topology_data%mlyr, topology_data%mhru))
    allocate (management_data%a_days(topology_data%mlyr, topology_data%mhru))
    allocate (management_data%b_days(topology_data%mlyr, topology_data%mhru))
    allocate (phosphorus_data%psp_store(topology_data%mlyr, topology_data%mhru))
    allocate (phosphorus_data%ssp_store(topology_data%mlyr, topology_data%mhru))
    allocate (phosphorus_data%sol_cal(topology_data%mlyr, topology_data%mhru))
    allocate (phosphorus_data%sol_ph(topology_data%mlyr, topology_data%mhru))
    allocate (plant_data%harv_min(topology_data%mhru))
    allocate (management_data%fstap(topology_data%mfdb))
    allocate (management_data%min_res(topology_data%mhru))
    allocate (conservation_data%so_res(20, topology_data%mhru))
    allocate (conservation_data%so_res_flag(20, topology_data%mhru))
    allocate (conservation_data%ro_bmp_flag(21, topology_data%mhru))
    allocate (conservation_data%ro_bmp_flo(21, topology_data%mhru))
    allocate (conservation_data%ro_bmp_sed(21, topology_data%mhru))
    allocate (conservation_data%ro_bmp_pp(21, topology_data%mhru))
    allocate (conservation_data%ro_bmp_sp(21, topology_data%mhru))
    allocate (conservation_data%ro_bmp_pn(21, topology_data%mhru))
    allocate (conservation_data%ro_bmp_sn(21, topology_data%mhru))
    allocate (conservation_data%ro_bmp_bac(21, topology_data%mhru))

    allocate (conservation_data%ro_bmp_flos(21, topology_data%mhru))
    allocate (conservation_data%ro_bmp_seds(21, topology_data%mhru))
    allocate (conservation_data%ro_bmp_pps(21, topology_data%mhru))
    allocate (conservation_data%ro_bmp_sps(21, topology_data%mhru))
    allocate (conservation_data%ro_bmp_pns(21, topology_data%mhru))
    allocate (conservation_data%ro_bmp_sns(21, topology_data%mhru))
    allocate (conservation_data%ro_bmp_bacs(21, topology_data%mhru))

    allocate (conservation_data%ro_bmp_flot(21, topology_data%mhru))
    allocate (conservation_data%ro_bmp_sedt(21, topology_data%mhru))
    allocate (conservation_data%ro_bmp_ppt(21, topology_data%mhru))
    allocate (conservation_data%ro_bmp_spt(21, topology_data%mhru))
    allocate (conservation_data%ro_bmp_pnt(21, topology_data%mhru))
    allocate (conservation_data%ro_bmp_snt(21, topology_data%mhru))
    allocate (conservation_data%ro_bmp_bact(21, topology_data%mhru))

    allocate (conservation_data%bmp_flag(topology_data%mhru))

    allocate (conservation_data%bmp_flo(topology_data%mhru))
    allocate (conservation_data%bmp_sed(topology_data%mhru))
    allocate (conservation_data%bmp_pp(topology_data%mhru))
    allocate (conservation_data%bmp_sp(topology_data%mhru))
    allocate (conservation_data%bmp_pn(topology_data%mhru))
    allocate (conservation_data%bmp_sn(topology_data%mhru))
    allocate (conservation_data%bmp_bac(topology_data%mhru))

    ! **salt**
    allocate (salinity_data%bmp_salt(topology_data%mhru))
    allocate (salinity_data%sub_salt(10, topology_data%msub))
    allocate (salinity_data%salt_flag(20, topology_data%mhru))
    allocate (salinity_data%sro_salt(20, topology_data%mhru, 10))
    allocate (salinity_data%slt_salt(20, topology_data%mhru, 10))
    allocate (salinity_data%gw_salt(20, topology_data%mhru, 10))
    allocate (salinity_data%tile_salt(20, topology_data%mhru, 10))
    allocate (salinity_data%sub_saltmo(topology_data%mch, 12))
    allocate (salinity_data%saltdr(topology_data%mch))
    ! **salt**

    allocate (conservation_data%bmp_flos(topology_data%mhru))
    allocate (conservation_data%bmp_seds(topology_data%mhru))
    allocate (conservation_data%bmp_pps(topology_data%mhru))
    allocate (conservation_data%bmp_sps(topology_data%mhru))
    allocate (conservation_data%bmp_pns(topology_data%mhru))
    allocate (conservation_data%bmp_sns(topology_data%mhru))
    allocate (conservation_data%bmp_bacs(topology_data%mhru))

    allocate (conservation_data%bmp_flot(topology_data%mhru))
    allocate (conservation_data%bmp_sedt(topology_data%mhru))
    allocate (conservation_data%bmp_ppt(topology_data%mhru))
    allocate (conservation_data%bmp_spt(topology_data%mhru))
    allocate (conservation_data%bmp_pnt(topology_data%mhru))
    allocate (conservation_data%bmp_snt(topology_data%mhru))
    allocate (conservation_data%bmp_bact(topology_data%mhru))

    ! Retention irrigation
    allocate(conservation_data%ri_sed(topology_data%msub, 10), conservation_data%ri_fr(topology_data%msub, 10), conservation_data%ri_dim(topology_data%msub, 10), &
      conservation_data%ri_im(topology_data%msub, 10), conservation_data%ri_iy(topology_data%msub, 10), conservation_data%ri_sa(topology_data%msub, 10), conservation_data%ri_vol(topology_data%msub, 10), &
      conservation_data%ri_qi(topology_data%msub, 10), conservation_data%ri_k(topology_data%msub, 10), conservation_data%ri_dd(topology_data%msub, 10), conservation_data%ri_evrsv(topology_data%msub, 10), &
      conservation_data%ri_dep(topology_data%msub, 10), conservation_data%ri_ndt(topology_data%msub, 10), conservation_data%ri_nirr(topology_data%msub, 30), &
      conservation_data%num_noirr(topology_data%msub), conservation_data%ri_totpvol(control_data%nstep), conservation_data%ri_luflg(topology_data%mhru), &
      conservation_data%ri_subkm(topology_data%msub), conservation_data%ri_sed_cumul(topology_data%msub, 10), conservation_data%irmmdt(control_data%nstep), &
      conservation_data%ri_pumpv(topology_data%msub, 10), conservation_data%ri_sedi(topology_data%msub, 10))
    allocate(conservation_data%num_ri(topology_data%msub), conservation_data%ri_pmpvol(10, control_data%nstep), weather_data%hrnopcp(topology_data%msub, 0:control_data%nstep), &
      conservation_data%ri_qloss(10, control_data%nstep))

    ! Wet pond
    allocate(conservation_data%wtp_subnum(topology_data%mhyd), conservation_data%wtp_onoff(topology_data%mhyd), conservation_data%wtp_imo(topology_data%mhyd), &
      conservation_data%wtp_iyr(topology_data%mhyd), conservation_data%wtp_dim(topology_data%mhyd), conservation_data%wtp_stagdis(topology_data%mhyd), conservation_data%wtp_sdtype(topology_data%mhyd), &
      conservation_data%wtp_pvol(topology_data%mhyd), conservation_data%wtp_pdepth(topology_data%mhyd), conservation_data%wtp_sdslope(topology_data%mhyd), &
      conservation_data%wtp_lenwdth(topology_data%mhyd), conservation_data%wtp_extdepth(topology_data%mhyd), conservation_data%wtp_hydeff(topology_data%mhyd), &
      conservation_data%wtp_evrsv(topology_data%mhyd), conservation_data%wtp_sdintc(topology_data%mhyd), conservation_data%wtp_sdexp(topology_data%mhyd), conservation_data%wtp_sdc1(topology_data%mhyd), &
      conservation_data%wtp_sdc2(topology_data%mhyd), conservation_data%wtp_sdc3(topology_data%mhyd), conservation_data%wtp_pdia(topology_data%mhyd), conservation_data%wtp_plen(topology_data%mhyd), &
      conservation_data%wtp_pmann(topology_data%mhyd), conservation_data%wtp_ploss(topology_data%mhyd), conservation_data%wtp_k(topology_data%mhyd), &
      conservation_data%wtp_dp(topology_data%mhyd), conservation_data%wtp_sedi(topology_data%mhyd), conservation_data%wtp_sede(topology_data%mhyd), conservation_data%wtp_qi(topology_data%mhyd))

    ! LID simulations
    ! Common variable
    ! Van Genuchten equation's coefficients
    allocate(conservation_data%lid_cuminf_last(topology_data%mhru, 4), conservation_data%lid_sw_last(topology_data%mhru, 4), &
      conservation_data%interval_last(topology_data%mhru, 4), conservation_data%lid_f_last(topology_data%mhru, 4), conservation_data%lid_cumr_last(topology_data%mhru, 4), &
      conservation_data%lid_str_last(topology_data%mhru, 4), conservation_data%lid_farea(topology_data%mhru, 4), conservation_data%lid_qsurf(topology_data%mhru, 4), &
      conservation_data%lid_sw_add(topology_data%mhru, 4), conservation_data%lid_cumqperc_last(topology_data%mhru, 4), &
      conservation_data%lid_cumirr_last(topology_data%mhru, 4), conservation_data%lid_excum_last(topology_data%mhru, 4), &
      conservation_data%lid_str_curday(topology_data%mhru, 4), conservation_data%lid_qsurf_curday(topology_data%mhru, 4))  ! Nbs

    ! Green Roof
    allocate(conservation_data%gr_onoff(topology_data%msub, topology_data%mudb), conservation_data%gr_imo(topology_data%msub, topology_data%mudb), conservation_data%gr_iyr(topology_data%msub, topology_data%mudb), &
      conservation_data%gr_farea(topology_data%msub, topology_data%mudb), conservation_data%gr_solop(topology_data%msub, topology_data%mudb), conservation_data%gr_etcoef(topology_data%msub, topology_data%mudb), &
      conservation_data%gr_fc(topology_data%msub, topology_data%mudb), conservation_data%gr_wp(topology_data%msub, topology_data%mudb), conservation_data%gr_ksat(topology_data%msub, topology_data%mudb), &
      conservation_data%gr_por(topology_data%msub, topology_data%mudb), conservation_data%gr_hydeff(topology_data%msub, topology_data%mudb), conservation_data%gr_soldpt(topology_data%msub, topology_data%mudb), &
      conservation_data%gr_dummy1(topology_data%msub, topology_data%mudb), conservation_data%gr_dummy2(topology_data%msub, topology_data%mudb), conservation_data%gr_dummy3(topology_data%msub, topology_data%mudb), &
      conservation_data%gr_dummy4(topology_data%msub, topology_data%mudb), conservation_data%gr_dummy5(topology_data%msub, topology_data%mudb), conservation_data%nlid(topology_data%msub))

    ! Rain Garden
    allocate(conservation_data%rg_onoff(topology_data%msub, topology_data%mudb), conservation_data%rg_imo(topology_data%msub, topology_data%mudb), conservation_data%rg_iyr(topology_data%msub, topology_data%mudb), &
      conservation_data%rg_farea(topology_data%msub, topology_data%mudb), conservation_data%rg_solop(topology_data%msub, topology_data%mudb), conservation_data%rg_etcoef(topology_data%msub, topology_data%mudb), &
      conservation_data%rg_fc(topology_data%msub, topology_data%mudb), conservation_data%rg_wp(topology_data%msub, topology_data%mudb), conservation_data%rg_ksat(topology_data%msub, topology_data%mudb), &
      conservation_data%rg_por(topology_data%msub, topology_data%mudb), conservation_data%rg_hydeff(topology_data%msub, topology_data%mudb), conservation_data%rg_soldpt(topology_data%msub, topology_data%mudb), &
      conservation_data%rg_dimop(topology_data%msub, topology_data%mudb), conservation_data%rg_sarea(topology_data%msub, topology_data%mudb), conservation_data%rg_vol(topology_data%msub, topology_data%mudb), &
      conservation_data%rg_sth(topology_data%msub, topology_data%mudb), conservation_data%rg_sdia(topology_data%msub, topology_data%mudb), conservation_data%rg_bdia(topology_data%msub, topology_data%mudb), &
      conservation_data%rg_sts(topology_data%msub, topology_data%mudb), conservation_data%rg_orifice(topology_data%msub, topology_data%mudb), conservation_data%rg_oheight(topology_data%msub, topology_data%mudb), &
      conservation_data%rg_odia(topology_data%msub, topology_data%mudb), conservation_data%rg_dummy1(topology_data%msub, topology_data%mudb), conservation_data%rg_dummy2(topology_data%msub, topology_data%mudb), &
      conservation_data%rg_dummy3(topology_data%msub, topology_data%mudb), conservation_data%rg_dummy4(topology_data%msub, topology_data%mudb), conservation_data%rg_dummy5(topology_data%msub, topology_data%mudb))

    ! CiStern
    allocate(conservation_data%cs_onoff(topology_data%msub, topology_data%mudb), conservation_data%cs_imo(topology_data%msub, topology_data%mudb), conservation_data%cs_iyr(topology_data%msub, topology_data%mudb), &
      conservation_data%cs_grcon(topology_data%msub, topology_data%mudb), conservation_data%cs_farea(topology_data%msub, topology_data%mudb), conservation_data%cs_vol(topology_data%msub, topology_data%mudb), &
      conservation_data%cs_rdepth(topology_data%msub, topology_data%mudb), conservation_data%cs_dummy1(topology_data%msub, topology_data%mudb), conservation_data%cs_dummy2(topology_data%msub, topology_data%mudb), &
      conservation_data%cs_dummy3(topology_data%msub, topology_data%mudb), conservation_data%cs_dummy4(topology_data%msub, topology_data%mudb), conservation_data%cs_dummy5(topology_data%msub, topology_data%mudb))

    ! Poropus paVement
    allocate(conservation_data%pv_onoff(topology_data%msub, topology_data%mudb), conservation_data%pv_imo(topology_data%msub, topology_data%mudb), conservation_data%pv_iyr(topology_data%msub, topology_data%mudb), &
      conservation_data%pv_grvdep(topology_data%msub, topology_data%mudb), conservation_data%pv_grvpor(topology_data%msub, topology_data%mudb), conservation_data%pv_farea(topology_data%msub, topology_data%mudb), &
      conservation_data%pv_solop(topology_data%msub, topology_data%mudb), conservation_data%pv_drcoef(topology_data%msub, topology_data%mudb), conservation_data%pv_fc(topology_data%msub, topology_data%mudb), &
      conservation_data%pv_wp(topology_data%msub, topology_data%mudb), conservation_data%pv_ksat(topology_data%msub, topology_data%mudb), conservation_data%pv_por(topology_data%msub, topology_data%mudb), &
      conservation_data%pv_hydeff(topology_data%msub, topology_data%mudb), conservation_data%pv_soldpt(topology_data%msub, topology_data%mudb), conservation_data%pv_dummy1(topology_data%msub, topology_data%mudb), &
      conservation_data%pv_dummy2(topology_data%msub, topology_data%mudb), conservation_data%pv_dummy3(topology_data%msub, topology_data%mudb), conservation_data%pv_dummy4(topology_data%msub, topology_data%mudb), &
      conservation_data%pv_dummy5(topology_data%msub, topology_data%mudb))

    ! LID general
    allocate(conservation_data%lid_onoff(topology_data%msub, topology_data%mudb), conservation_data%lid_lunam(topology_data%msub, topology_data%mudb))

    ! By Zhang for C/N cycling
    ! ============================
    allocate(carbon_data%sol_cac(topology_data%mlyr, topology_data%mhru))
    allocate(carbon_data%sol_cec(topology_data%mlyr, topology_data%mhru))
    allocate(carbon_data%sol_bmc(topology_data%mlyr, topology_data%mhru))
    allocate(carbon_data%sol_bmn(topology_data%mlyr, topology_data%mhru))
    allocate(carbon_data%sol_hsc(topology_data%mlyr, topology_data%mhru))
    allocate(carbon_data%sol_hsn(topology_data%mlyr, topology_data%mhru))
    allocate(carbon_data%sol_hpc(topology_data%mlyr, topology_data%mhru))
    allocate(carbon_data%sol_hpn(topology_data%mlyr, topology_data%mhru))
    allocate(carbon_data%sol_lm(topology_data%mlyr, topology_data%mhru))
    allocate(carbon_data%sol_lmc(topology_data%mlyr, topology_data%mhru))
    allocate(carbon_data%sol_lmn(topology_data%mlyr, topology_data%mhru))
    allocate(carbon_data%sol_ls(topology_data%mlyr, topology_data%mhru))
    allocate(carbon_data%sol_lsc(topology_data%mlyr, topology_data%mhru))
    allocate(carbon_data%sol_lsn(topology_data%mlyr, topology_data%mhru))
    allocate(carbon_data%sol_lsl(topology_data%mlyr, topology_data%mhru))
    allocate(carbon_data%sol_rnmn(topology_data%mlyr, topology_data%mhru))
    allocate(carbon_data%sol_lslc(topology_data%mlyr, topology_data%mhru))
    allocate(carbon_data%sol_lslnc(topology_data%mlyr, topology_data%mhru))
    allocate(carbon_data%sol_rspc(topology_data%mlyr, topology_data%mhru))
    allocate(carbon_data%sol_woc(topology_data%mlyr, topology_data%mhru))
    allocate(carbon_data%sol_won(topology_data%mlyr, topology_data%mhru))
    allocate(carbon_data%sol_hp(topology_data%mlyr, topology_data%mhru))
    allocate(carbon_data%sol_hs(topology_data%mlyr, topology_data%mhru))
    allocate(carbon_data%sol_bm(topology_data%mlyr, topology_data%mhru))

    ! Daily update
    allocate(carbon_data%sol_percc(topology_data%mlyr, topology_data%mhru))
    allocate(carbon_data%sol_latc(topology_data%mlyr, topology_data%mhru))

    ! For print out at daily, monthly, and annual scale
    allocate(carbon_data%sedc_d(topology_data%mhru))
    allocate(carbon_data%surfqc_d(topology_data%mhru))
    allocate(carbon_data%latc_d(topology_data%mhru))
    allocate(carbon_data%percc_d(topology_data%mhru))
    allocate(carbon_data%foc_d(topology_data%mhru))
    allocate(carbon_data%nppc_d(topology_data%mhru))
    allocate(carbon_data%rsdc_d(topology_data%mhru))
    allocate(carbon_data%grainc_d(topology_data%mhru))
    allocate(carbon_data%stoverc_d(topology_data%mhru))
    allocate(carbon_data%emitc_d(topology_data%mhru))
    allocate(carbon_data%soc_d(topology_data%mhru))
    allocate(carbon_data%rspc_d(topology_data%mhru))

    allocate(carbon_data%sub_sedc_d(topology_data%msub))
    allocate(carbon_data%sub_surfqc_d(topology_data%msub))
    allocate(carbon_data%sub_latc_d(topology_data%msub))
    allocate(carbon_data%sub_percc_d(topology_data%msub))
    allocate(carbon_data%sub_foc_d(topology_data%msub))
    allocate(carbon_data%sub_nppc_d(topology_data%msub))
    allocate(carbon_data%sub_rsdc_d(topology_data%msub))
    allocate(carbon_data%sub_grainc_d(topology_data%msub))
    allocate(carbon_data%sub_stoverc_d(topology_data%msub))
    allocate(carbon_data%sub_emitc_d(topology_data%msub))
    allocate(carbon_data%sub_soc_d(topology_data%msub))
    allocate(carbon_data%sub_rspc_d(topology_data%mhru))

    allocate(carbon_data%sedc_m(topology_data%mhru))
    allocate(carbon_data%surfqc_m(topology_data%mhru))
    allocate(carbon_data%latc_m(topology_data%mhru))
    allocate(carbon_data%percc_m(topology_data%mhru))
    allocate(carbon_data%foc_m(topology_data%mhru))
    allocate(carbon_data%nppc_m(topology_data%mhru))
    allocate(carbon_data%rsdc_m(topology_data%mhru))
    allocate(carbon_data%grainc_m(topology_data%mhru))
    allocate(carbon_data%stoverc_m(topology_data%mhru))
    allocate(carbon_data%emitc_m(topology_data%mhru))
    allocate(carbon_data%soc_m(topology_data%mhru))
    allocate(carbon_data%rspc_m(topology_data%mhru))

    allocate(carbon_data%sedc_a(topology_data%mhru))
    allocate(carbon_data%surfqc_a(topology_data%mhru))
    allocate(carbon_data%latc_a(topology_data%mhru))
    allocate(carbon_data%percc_a(topology_data%mhru))
    allocate(carbon_data%foc_a(topology_data%mhru))
    allocate(carbon_data%nppc_a(topology_data%mhru))
    allocate(carbon_data%rsdc_a(topology_data%mhru))
    allocate(carbon_data%grainc_a(topology_data%mhru))
    allocate(carbon_data%stoverc_a(topology_data%mhru))
    allocate(carbon_data%emitc_a(topology_data%mhru))
    allocate(carbon_data%soc_a(topology_data%mhru))
    allocate(carbon_data%rspc_a(topology_data%mhru))

    ! Tillage factor on SOM decomposition
    allocate(carbon_data%tillage_switch(topology_data%mhru))
    allocate(carbon_data%tillage_depth(topology_data%mhru))
    allocate(carbon_data%tillage_days(topology_data%mhru))
    allocate(carbon_data%tillage_factor(topology_data%mhru))
    carbon_data%tillage_switch = 0
    carbon_data%tillage_depth = 0.
    carbon_data%tillage_days = 0
    carbon_data%tillage_factor = 0.
    ! By Zhang for C/N cycling
    ! ============================

    ! FLOOD ROUTING
    allocate(hydrology_data%qhy(control_data%nstep+1, topology_data%mhyd, 4), hydrology_data%nhy(4*topology_data%msub))
    allocate(hydrology_data%rchx(topology_data%msub), hydrology_data%rcss(topology_data%msub), hydrology_data%qcap(topology_data%msub), hydrology_data%chxa(topology_data%msub), hydrology_data%chxp(topology_data%msub))

    call zero0()
    call zero1()
    call zero2()
    call zeroini()
    call zero_urbn()

    return
  end subroutine allocate_parms
end module swat_allocate_parms_kernel
