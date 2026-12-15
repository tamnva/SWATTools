module swat_sim_inityr_kernel
  use parm, only: carbon_data, control_data, indices_data, management_data, nitrogen_data, &
    & output_data, pesticide_data, phosphorus_data, plant_data, topology_data
  implicit none
  private
  public :: sim_inityr
contains

  subroutine sim_inityr

    !> @brief This subroutine initializes variables at the beginning of the year
    !!
    !! @param[in] indices_data%curyr
    !!     current year in simulation (sequence)
    !! @param[in] control_data%iskip
    !!     flag for calculations performed only for the first year of simulation
    !! @param[in] control_data%nyskip
    !!     number of years to not print output
    !! @param[out] nitrogen_data%anano3(:)
    !!     total amount of NO3 applied during the year in auto-fertilization (units: kg N/ha)
    !! @param[out] plant_data%bio_aams(:)
    !!     average annual biomass in the HRU (units: metric tons)
    !! @param[out] plant_data%bio_yrms(:)
    !!     annual biomass (dry weight) in the HRU (units: metric tons/ha)
    !! @param[out] output_data%hrumono(:,:)
    !!     HRU monthly output data array (units: varies)
    !! @param[out] plant_data%lai_aamx(:)
    !!     maximum leaf area index for the entire period of simulation in the HRU
    !! @param[out] plant_data%lai_yrmx(:)
    !!     maximum leaf area index for the year in the HRU
    !! @param[out] management_data%nafert(:)
    !!     sequence number of auto-fert application within the year
    !! @param[out] topology_data%nair(:)
    !!     sequence number of auto-irrigation application within the year
    !! @param[out] management_data%ncf(:)
    !!     sequence number of continuous fertilization operation within the year
    !! @param[out] management_data%nfert(:)
    !!     sequence number of fertilizer application within the year
    !! @param[out] management_data%ngr(:)
    !!     sequence number of grazing operation within the year
    !! @param[out] management_data%nirr(:)
    !!     sequence number of irrigation application within the year
    !! @param[out] management_data%nrelease(:)
    !!     sequence number of impound/release operation within the year
    !! @param[out] management_data%nsweep(:)
    !!     sequence number of street sweeping operation within the year
    !! @param[out] plant_data%phubase(:)
    !!     base zero total heat units (used when no land cover is growing) (units: heat units)
    !! @param[out] output_data%rchmono(:,:)
    !!     reach monthly output array (units: varies)
    !! @param[out] output_data%resoutm(:,:)
    !!     reservoir monthly output array (units: varies)
    !! @param[out] output_data%submono(:,:)
    !!     subbasin monthly output array (units: varies)
    !! @param[out] output_data%wtrmon(:,:)
    !!     HRU monthly output data array for impoundments (units: varies)
    !! @param[out] plant_data%yldaa(:)
    !!     average annual yield in the HRU (units: metric tons)
    !! @param[out] plant_data%yldanu(:)
    !!     annual yield (dry weight) in the HRU (units: metric tons/ha)
    !!


    ! Initialize variables/arrays at beginning of every year
    pesticide_data%ncpest = 1
    management_data%nfert = 1
    management_data%nrelease = 1
    management_data%nsweep= 1
    management_data%nirr = 1
    management_data%ngr = 1
    management_data%ncf = 1
    topology_data%nair = 1
    management_data%nafert = 1
    plant_data%yldanu = 0.
    plant_data%bio_yrms = 0.
    plant_data%lai_yrmx = 0.
    nitrogen_data%anano3 = 0.
    nitrogen_data%tauton = 0.
    phosphorus_data%tautop = 0.
    nitrogen_data%tcfrtn = 0.
    phosphorus_data%tcfrtp = 0.
    nitrogen_data%tfertn = 0.
    phosphorus_data%tfertp = 0.
    nitrogen_data%tgrazn = 0.
    phosphorus_data%tgrazp = 0.

    if (control_data%iskip == 0) then
      ! Initialize arrays which store printout data
      if (indices_data%curyr > control_data%nyskip) then
        output_data%hrumono = 0.
        output_data%wtrmon = 0.
        output_data%submono = 0.
        output_data%rchmono = 0.
        output_data%resoutm = 0.
        plant_data%yldaa = 0.
        plant_data%bio_aams = 0.
        plant_data%lai_aamx = 0.
        control_data%iskip = 1
      end if
    end if

    ! Add by zhang
    ! ================
    carbon_data%sedc_m = 0.
    carbon_data%surfqc_m =0.
    carbon_data%latc_m = 0.
    carbon_data%percc_m = 0.
    carbon_data%foc_m = 0.
    carbon_data%nppc_m = 0.
    carbon_data%rsdc_m = 0.
    carbon_data%grainc_m = 0.
    carbon_data%stoverc_m = 0.
    carbon_data%emitc_m = 0.
    carbon_data%soc_m = 0.
    carbon_data%rspc_m = 0.

    carbon_data%sedc_a = 0.
    carbon_data%surfqc_a =0.
    carbon_data%latc_a = 0.
    carbon_data%percc_a = 0.
    carbon_data%foc_a = 0.
    carbon_data%nppc_a = 0.
    carbon_data%rsdc_a = 0.
    carbon_data%grainc_a = 0.
    carbon_data%stoverc_a = 0.
    carbon_data%emitc_a = 0.
    carbon_data%soc_a = 0.
    carbon_data%rspc_a = 0.
    ! Add by zhang
    ! ================

    return
  end subroutine sim_inityr
end module swat_sim_inityr_kernel
