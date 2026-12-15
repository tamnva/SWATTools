module swat_storeinitial_kernel
  use parm, only: control_data, input_data, nitrogen_data, pesticide_data, phosphorus_data, &
    & plant_data, sediment_data, soil_data, water_state_data, watershed_data, weather_data
  implicit none
  private
  public :: storeinitial
contains

  subroutine storeinitial

    !> @brief This subroutine saves initial values for variables that must be reset to Rerun the simulation for different real time weather scenarios
    !!
    !!
    input_data%ivar_orig(1) = control_data%iyr
    input_data%ivar_orig(2) = weather_data%pcpsim
    input_data%ivar_orig(3) = weather_data%tmpsim
    input_data%ivar_orig(4) = weather_data%rhsim
    input_data%ivar_orig(5) = weather_data%slrsim
    input_data%ivar_orig(6) = weather_data%wndsim
    weather_data%otmpmx = weather_data%tmpmx
    weather_data%otmpmn = weather_data%tmpmn
    weather_data%otmpstdmx = weather_data%tmpstdmx
    weather_data%otmpstdmn = weather_data%tmpstdmn
    weather_data%opcp_stat = weather_data%pcp_stat
    weather_data%opr_w = weather_data%pr_w
    control_data%ogen = control_data%igen

    input_data%rvar_orig(1) = watershed_data%wshd_sw
    input_data%rvar_orig(2) = watershed_data%wshd_pndv
    input_data%rvar_orig(3) = watershed_data%wshd_resv
    input_data%rvar_orig(4) = sediment_data%wshd_ressed

    ! Arrays
    water_state_data%orig_snoeb = water_state_data%snoeb
    water_state_data%orig_snohru = water_state_data%sno_hru

    plant_data%orig_igro = plant_data%igro
    plant_data%orig_alai = plant_data%laiday
    plant_data%orig_bioms = plant_data%bio_ms
    plant_data%orig_phu = plant_data%phu_plt
    plant_data%orig_phuacc = plant_data%phuacc
    ! Orig_tnylda = tnylda

    soil_data%orig_sumix = soil_data%sumix

    pesticide_data%orig_pltpst = pesticide_data%plt_pst
    pesticide_data%orig_solpst = pesticide_data%sol_pst
    nitrogen_data%orig_solno3 = nitrogen_data%sol_no3
    nitrogen_data%orig_solorgn = nitrogen_data%sol_orgn
    phosphorus_data%orig_solorgp = phosphorus_data%sol_orgp
    phosphorus_data%orig_solsolp = phosphorus_data%sol_solp
    soil_data%orig_soltmp = soil_data%sol_tmp
    plant_data%orig_solrsd = plant_data%sol_rsd
    soil_data%orig_solcov = soil_data%sol_cov
    phosphorus_data%orig_solfop = phosphorus_data%sol_fop
    nitrogen_data%orig_solfon = nitrogen_data%sol_fon
    nitrogen_data%orig_solaorgn = nitrogen_data%sol_aorgn
    phosphorus_data%orig_solactp = phosphorus_data%sol_actp
    phosphorus_data%orig_solstap = phosphorus_data%sol_stap
    water_state_data%orig_solst = water_state_data%sol_st
    water_state_data%orig_solsw = water_state_data%sol_sw
    water_state_data%orig_volcr = water_state_data%volcr

    water_state_data%orig_shallst = water_state_data%shallst
    water_state_data%orig_deepst = water_state_data%deepst

    water_state_data%orig_potvol = water_state_data%pot_vol
    sediment_data%orig_potsed = sediment_data%pot_sed
    nitrogen_data%orig_potno3 = nitrogen_data%pot_no3
    water_state_data%orig_pndvol = water_state_data%pnd_vol
    sediment_data%orig_pndsed = sediment_data%pnd_sed
    nitrogen_data%orig_pndno3 = nitrogen_data%pnd_no3
    phosphorus_data%orig_pndsolp = phosphorus_data%pnd_solp
    phosphorus_data%orig_pndorgp = phosphorus_data%pnd_orgp
    nitrogen_data%orig_pndorgn = nitrogen_data%pnd_orgn
    water_state_data%orig_wetvol = water_state_data%wet_vol
    sediment_data%orig_wetsed = sediment_data%wet_sed
    nitrogen_data%orig_wetno3 = nitrogen_data%wet_no3
    nitrogen_data%orig_wetorgn = nitrogen_data%wet_orgn
    phosphorus_data%orig_wetorgp = phosphorus_data%wet_orgp
    phosphorus_data%orig_wetsolp = phosphorus_data%wet_solp

    pesticide_data%orig_sedpstconc = pesticide_data%sedpst_conc

    water_state_data%orig_resvol = water_state_data%res_vol
    sediment_data%orig_ressed = sediment_data%res_sed
    pesticide_data%orig_lkpstconc = pesticide_data%lkpst_conc
    pesticide_data%orig_lkspstconc = pesticide_data%lkspst_conc
    phosphorus_data%orig_ressolp = phosphorus_data%res_solp
    phosphorus_data%orig_resorgp = phosphorus_data%res_orgp
    nitrogen_data%orig_resno3 = nitrogen_data%res_no3
    nitrogen_data%orig_resno2 = nitrogen_data%res_no2
    nitrogen_data%orig_resnh3 = nitrogen_data%res_nh3
    nitrogen_data%orig_resorgn = nitrogen_data%res_orgn

    return
  end subroutine storeinitial
end module swat_storeinitial_kernel
