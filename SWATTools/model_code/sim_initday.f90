module swat_sim_initday_kernel
use, intrinsic :: iso_fortran_env, only: real64
  use parm, only: bacteria_data, carbon_data, conservation_data, control_data, hydrology_data, &
    & indices_data, management_data, nitrogen_data, output_data, pesticide_data, phosphorus_data, &
    & plant_data, salinity_data, sediment_data, septic_data, soil_data, water_flux_data, &
    & water_quality_data, water_state_data, weather_data
  implicit none
  private
  public :: sim_initday
contains

  subroutine sim_initday

    !> @brief This subroutine initialized arrays at the beginning of the day
    !!
    !! @param[in] indices_data%i_mo
    !!     current month being simulated
    !! @param[out] weather_data%dayl(:)
    !!     day length for the day in HRU (units: hr)
    !! @param[out] soil_data%flat(:,:)
    !!     lateral flow storage array (units: mm H2O)
    !! @param[out] weather_data%frad(:,:)
    !!     fraction of solar radiation occuring during hour in day in HRU
    !! @param[out] weather_data%hru_ra(:)
    !!     solar radiation for the day in HRU (units: MJ/m^2)
    !! @param[out] hydrology_data%hru_rmx(:)
    !!     maximum possible radiation for the day in HRU (units: MJ/m^2)
    !! @param[out] control_data%mo_chk
    !!     check for month being simulated; when mo_chk differs from mo, monthly output is printed
    !! @param[out] pesticide_data%pst_sed(:,:)
    !!     pesticide loading from HRU sorbed onto sediment (units: kg/ha)
    !! @param[out] pesticide_data%pst_surq(:,:)
    !!     pesticide loading from HRU in the water phase (units: kg/ha)
    !! @param[out] weather_data%rainsub(:,:)
    !!     precipitation for the time step during the day in HRU (units: mm H2O)
    !! @param[out] output_data%rchdy(:,:)
    !!     daily reach output array (units: varies)
    !! @param[out] weather_data%rhd(:)
    !!     relative humidity for the day in HRU
    !! @param[out] pesticide_data%hrupstd(:,:,:)
    !!     HRU daily pesticide output array (units: varies)
    !! @param[out] soil_data%sol_cnsw(:)
    !!     amount of water stored in soil profile on day (value used to calculated CN number for
    !!     day) (units: mm H2O)
    !! @param[out] soil_data%sol_prk(:,:)
    !!     percolation storage array (units: mm H2O)
    !! @param[out] plant_data%strsw(:)
    !!     fraction of potential plant growth achieved on the day where the reduction is caused by
    !!     water stress
    !! @param[out] bacteria_data%sub_bactlp(:)
    !!     less persistent bacteria loading on day from subbasin (units: # bact/ha)
    !! @param[out] bacteria_data%sub_bactp(:)
    !!     persistent bacteria loading on day from subbasin (units: # bact/ha)
    !! @param[out] soil_data%sub_bd(:)
    !!     average bulk density for subbasin (units: Mg/m^3)
    !! @param[out] water_quality_data%sub_cbod(:)
    !!     carbonaceous biological oxygen demand loading on day from subbasin (units: kg cbod)
    !! @param[out] water_quality_data%sub_chl(:)
    !!     chlorophyll-a loading on day from subbasin (units: kg chl-a)
    !! @param[out] water_quality_data%sub_dox(:)
    !!     dissolved oxygen loading on day from subbasin (units: kg O2)
    !! @param[out] water_flux_data%sub_etday(:)
    !!     actual evapotranspiration on day in subbasin (units: mm H2O)
    !! @param[out] water_flux_data%sub_gwq(:)
    !!     groundwater loading on day in subbasin (units: mm H2O)
    !! @param[out] nitrogen_data%sub_latno3(:)
    !!     NO3 in lateral flow on day in subbasin (units: kg N/ha)
    !! @param[out] nitrogen_data%sub_no3(:)
    !!     NO3 in surface runoff on day in subbasin (units: kg N/ha)
    !! @param[out] nitrogen_data%sub_orgn(:)
    !!     organic nitrogen in soil of subbasin (units: kg N/ha)
    !! @param[out] phosphorus_data%sub_orgp(:)
    !!     organic phosphorus in soil of subbasin (units: kg P/ha)
    !! @param[out] weather_data%sub_precip(:)
    !!     water reaching ground surface on day in subbasin (units: mm H2O)
    !! @param[out] pesticide_data%sub_pst(:,:)
    !!     pesticide in soil of subbasin (units: kg/ha)
    !! @param[out] water_flux_data%sub_qd(:)
    !!     surface runoff loading on day in subbasin (units: mm H2O)
    !! @param[out] sediment_data%sub_sedy(:)
    !!     sediment loading on day from subbasin (units: metric tons)
    !! @param[out] water_flux_data%sub_sep(:)
    !!     percolation out of soil profile on day in subbasin (units: mm H2O)
    !! @param[out] water_state_data%sub_snom(:)
    !!     snow melt for day in subbasin (units: mm H2O)
    !! @param[out] phosphorus_data%sub_solp(:)
    !!     soluble P in surface runoff on day in subbasin (units: kg P/ha)
    !! @param[out] pesticide_data%sub_solpst(:)
    !!     soluble pesticide loading on day in subbasin (units: mg pst)
    !! @param[out] pesticide_data%sub_sorpst(:)
    !!     sorbed pesticide loading on day in subbasin (units: mg pst)
    !! @param[out] water_flux_data%sub_subp(:)
    !!     precipitation for day in subbasin (units: mm H2O)
    !! @param[out] soil_data%sub_sumfc(:)
    !!     amount of water in soil at field capacity in subbasin (units: mm H2O)
    !! @param[out] water_flux_data%sub_surfq(:)
    !!     surface runoff generated on day in subbasin (units: mm H2O)
    !! @param[out] water_state_data%sub_sw(:)
    !!     amount of water in soil on day in subbasin (units: mm H2O)
    !! @param[out] nitrogen_data%sub_tileno3
    !!     NO3 in tile flow on day in subbasin (units: kg N/ha)
    !! @param[out] water_flux_data%sub_tran(:)
    !!     transmission losses on day in subbasin (units: mm H2O)
    !! @param[out] water_flux_data%sub_wyld(:)
    !!     water yield on day in subbasin (units: mm H2O)
    !! @param[out] nitrogen_data%sub_yorgn(:)
    !!     organic N loading on day in subbasin (units: kg N/ha)
    !! @param[out] phosphorus_data%sub_yorgp(:)
    !!     organic P loading on day in subbasin (units: kg P/ha)
    !! @param[out] water_flux_data%subp(:)
    !!     precipitation for the day in HRU (units: mm H2O)
    !! @param[out] weather_data%tmn(:)
    !!     minimum temperature for the day in HRU (units: deg C)
    !! @param[out] weather_data%tmpav(:)
    !!     average temperature for the day in HRU (units: deg C)
    !! @param[out] weather_data%tmx(:)
    !!     maximum temperature for the day in HRU (units: deg C)
    !! @param[out] weather_data%u10(:)
    !!     wind speed for the day in HRU hydrology_data%wcklsp(:) | (units: m/s)
    !! @param[out] pesticide_data%wpstdayo(:,:)
    !!     watershed daily pesticide output array (units: varies)
    !! @param[out] output_data%wshddayo(:)
    !!     watershed daily output array (units: varies)
    !!

    ! Local variables
    real(real64) :: sub_dgra, sub_emit_c_d, sub_nepc_d, sub_stover_c_d

    ! Initialize variables at beginning of day
    phosphorus_data%tilep= 0.
    phosphorus_data%sub_tilep = 0.
    water_quality_data%cbodu = 0.
    water_quality_data%chl_a = 0.
    hydrology_data%cnday = 0.
    weather_data%dayl = 0.
    water_quality_data%doxq = 0.
    pesticide_data%drift = 0.
    soil_data%flat = 0.
    weather_data%frad = 0.
    weather_data%hru_ra = 0.
    hydrology_data%hru_rmx = 0.
    pesticide_data%hrupstd = 0.
    management_data%irr_flag = 0
    nitrogen_data%latno3 = 0.
    water_flux_data%latq = 0.
    phosphorus_data%minpgw = 0.
    nitrogen_data%no3gw = 0.
    nitrogen_data%nplnt = 0.
    weather_data%pcpband = 0.
    nitrogen_data%percn = 0.
    weather_data%petmeas = 0.
    hydrology_data%potsa = 0.
    plant_data%pplnt = 0.
    pesticide_data%pst_sed = 0.
    pesticide_data%pst_surq = 0.
    water_flux_data%qdr = 0.
    weather_data%rainsub = 0.
    output_data%rchdy = 0.
    water_flux_data%rchrg_src = 0.  ! CB 8/24/09
    weather_data%rhd = 0.
    phosphorus_data%sedminpa = 0.
    phosphorus_data%sedminps = 0.
    nitrogen_data%sedorgn = 0.
    phosphorus_data%sedorgp = 0.

    sediment_data%sedyld = 0.
    sediment_data%sanyld = 0.
    sediment_data%silyld = 0.
    sediment_data%clayld = 0.
    sediment_data%sagyld = 0.
    sediment_data%lagyld = 0.
    sediment_data%grayld = 0.

    septic_data%sepbtm = 0.
    soil_data%sol_cnsw = 0.
    soil_data%sol_prk = 0.
    plant_data%strsa = 1.
    plant_data%strsn = 1.
    plant_data%strsp = 1.
    plant_data%strstmp = 1.
    ! NUBZ    strsw = 1.
    bacteria_data%sub_bactlp = 0.
    bacteria_data%sub_bactp = 0.
    soil_data%sub_bd = 0.
    water_quality_data%sub_cbod = 0.
    water_quality_data%sub_chl = 0.
    water_quality_data%sub_dox = 0.
    water_flux_data%sub_etday = 0.
    nitrogen_data%sub_gwno3 = 0.
    phosphorus_data%sub_gwsolp = 0.
    water_flux_data%sub_gwq = 0.
    water_flux_data%sub_hhqd = 0.
    weather_data%sub_hhwtmp = 0.
    nitrogen_data%sub_latno3 = 0.
    water_flux_data%sub_latq = 0.
    water_flux_data%sub_tileq = 0.
    phosphorus_data%sub_minp = 0.
    phosphorus_data%sub_minpa = 0.
    phosphorus_data%sub_minps = 0.
    nitrogen_data%sub_no3 = 0.
    nitrogen_data%sub_orgn = 0.
    phosphorus_data%sub_orgp = 0.
    weather_data%sub_pet = 0.
    weather_data%sub_precip = 0.
    pesticide_data%sub_pst = 0.
    water_flux_data%sub_qd = 0.
    sediment_data%sub_sedpa = 0.
    sediment_data%sub_sedps = 0.
    salinity_data%sub_salt = 0.  ! Salt Srini

    sediment_data%sub_sedy = 0.
    sediment_data%sub_dsan = 0.
    sediment_data%sub_dsil = 0.
    sediment_data%sub_dcla = 0.
    sediment_data%sub_dsag = 0.
    sediment_data%sub_dlag = 0.
    sub_dgra = 0.

    water_flux_data%sub_sep = 0.
    water_state_data%sub_snom = 0.
    phosphorus_data%sub_solp = 0.
    pesticide_data%sub_solpst = 0.
    pesticide_data%sub_sorpst = 0.
    water_flux_data%sub_subp = 0.
    soil_data%sub_sumfc = 0.
    water_flux_data%sub_surfq = 0.
    water_state_data%sub_sw = 0.
    nitrogen_data%sub_tileno3 = 0.
    water_flux_data%sub_vaptile = 0.
    water_flux_data%sub_tran = 0.
    weather_data%sub_wtmp = 0.
    water_flux_data%sub_wyld = 0.
    water_flux_data%sub_gwq_d = 0.
    nitrogen_data%sub_yorgn = 0.
    phosphorus_data%sub_yorgp = 0.
    water_flux_data%subp = 0.
    water_flux_data%surfq = 0.
    nitrogen_data%surqno3 = 0.
    phosphorus_data%surqsolp = 0.
    weather_data%tavband = 0.
    nitrogen_data%tileno3 = 0.  ! CB 8/24/09
    weather_data%tmn = 0.
    weather_data%tmnband = 0.
    weather_data%tmpav = 0.
    weather_data%tmx = 0.
    weather_data%tmxband = 0.
    weather_data%u10 = 0.
    hydrology_data%wcklsp = 0.
    pesticide_data%wpstdayo = 0.
    output_data%wshddayo = 0.

    control_data%mo_chk = indices_data%i_mo
    ! ----------------------------------------------------
    ! Added by J.Jeong for urban modeling 4/29/2008
    conservation_data%ubnrunoff = 0.
    sediment_data%ubntss = 0.
    conservation_data%sub_ubnrunoff = 0.
    sediment_data%sub_ubntss = 0.
    water_flux_data%latq = 0.
    water_flux_data%sub_subp_dt = 0.
    sediment_data%sub_hhsedy = 0.
    weather_data%sub_atmp = 0.
    hydrology_data%rchhr = 0.
    ! -----------------------------------------------------

    ! Add by zhang
    ! ==========================
    carbon_data%sedc_d = 0.
    carbon_data%surfqc_d =0.
    carbon_data%latc_d = 0.
    carbon_data%percc_d = 0.
    carbon_data%foc_d = 0.
    carbon_data%nppc_d = 0.
    carbon_data%rsdc_d = 0.
    carbon_data%grainc_d = 0.
    carbon_data%stoverc_d = 0.
    carbon_data%emitc_d = 0.
    carbon_data%soc_d = 0.
    carbon_data%rspc_d = 0.

    carbon_data%sub_sedc_d =0.
    carbon_data%sub_surfqc_d=0.
    carbon_data%sub_latc_d=0.
    carbon_data%sub_percc_d=0.
    carbon_data%sub_foc_d=0.
    sub_nepc_d=0.
    carbon_data%sub_rsdc_d=0.
    carbon_data%sub_grainc_d=0.
    sub_stover_c_d=0.
    sub_emit_c_d=0.
    carbon_data%sub_soc_d	=0.
    carbon_data%sub_rspc_d =0.
    ! Add by zhang
    ! ==========================
    conservation_data%lid_str_curday = 0.  ! Lid storage initialization
    conservation_data%lid_sw_add = 0.
    conservation_data%lid_qsurf_curday = 0.

    return
  end subroutine sim_initday
end module swat_sim_initday_kernel
