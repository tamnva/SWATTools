module swat_impndday_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, hydrology_data, indices_data, input_data, management_data, &
    & nitrogen_data, phosphorus_data, plant_data, sediment_data, topology_data, water_flux_data, &
    & water_quality_data, water_state_data
  implicit none
  private
  public :: impndday
contains

  subroutine impndday

    !> @brief This subroutine writes daily HRU output to the output.wtr file
    !!
    !! @param[in] plant_data%cpnm(:)
    !!     four character code to represent crop name (units: NA)
    !! @param[in] water_flux_data%ep_day
    !!     actual amount of transpiration that occurs on day in HRU (units: mm H2O)
    !! @param[in] water_flux_data%es_day
    !!     actual amount of evaporation (from soil) that occurs on day in HRU (units: mm H2O)
    !! @param[in] topology_data%hru_km(:)
    !!     area of HRU in square kilometers (units: km^2)
    !! @param[in] topology_data%hru_ha(:)
    !!     area of HRU in hectares (units: ha)
    !! @param[in] topology_data%hrugis(:)
    !!     GIS code printed to output files(output.hru,.rch)
    !! @param[in] management_data%icr(:)
    !!     sequence number of crop grown within the current year
    !! @param[in] control_data%iida
    !!     current day of simulation (units: julian date)
    !! @param[in] plant_data%idplt(:,:,:)
    !!     land cover code from crop.dat
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] topology_data%inum1
    !!     subbasin number
    !! @param[in] ipot(:)
    !!     number of HRU (in subbasin) that is ponding water--the HRU that the surface runoff from
    !!     current HRU drains into. This variable is used only for rice paddys or closed
    !!     depressional areas
    !! @param[in] management_data%nmgt(:)
    !!     management code (for GIS output only)
    !! @param[in] management_data%nro(:)
    !!     sequence number of year in rotation
    !! @param[in] water_quality_data%pnd_chla(:)
    !!     amount of chlorophyll-a in pond at end of day (units: kg chl_a)
    !! @param[in] hydrology_data%pnd_fr(:)
    !!     fraction of HRU/subbasin area that drains into ponds
    !! @param[in] nitrogen_data%pnd_no3(:)
    !!     amount of nitrate originating from surface runoff in pond at end of day (units: kg N)
    !! @param[in] nitrogen_data%pnd_no3g(:)
    !!     amount of nitrate originating from groundwater in pond at end of day (units: kg N)
    !! @param[in] nitrogen_data%pnd_no3s(:)
    !!     amount of nitrate originating from lateral flow in pond at end of day (units: kg N)
    !! @param[in] nitrogen_data%pnd_orgn(:)
    !!     amount of organic N originating from surface runoff in pond at end of day (units: kg N)
    !! @param[in] phosphorus_data%pnd_orgp(:)
    !!     amount of organic P originating from surface runoff in pond at end of day (units: kg P)
    !! @param[in] sediment_data%pnd_psed(:)
    !!     amount of mineral P attached to sediment originating from surface runoff in pond at end
    !!     of day (units: kg P)
    !! @param[in] water_quality_data%pnd_seci(:)
    !!     secchi-disk depth of pond (units: m)
    !! @param[in] phosphorus_data%pnd_solp(:)
    !!     amount of soluble P originating from surface runoff in pond at end of day (units: kg P)
    !! @param[in] phosphorus_data%pnd_solpg(:)
    !!     amount of soluble P originating from groundwater in pond at end of day (units: kg P)
    !! @param[in] water_state_data%pnd_vol(:)
    !!     volume of water in pond (units: m^3 H2O)
    !! @param[in] water_flux_data%pndev
    !!     evaporation from pond on day (units: m^3 H2O)
    !! @param[in] water_flux_data%pndflwi
    !!     volume of water flowing into pond on day (units: m^3 H2O)
    !! @param[in] water_flux_data%pndflwo
    !!     volume of water flowing out of pond on day (units: m^3 H2O)
    !! @param[in] water_flux_data%pndpcp
    !!     precipitation on pond during day (units: m^3 H2O)
    !! @param[in] sediment_data%pndsedin
    !!     sediment entering pond during day (units: metric tons)
    !! @param[in] sediment_data%pndsedo
    !!     sediment leaving pond during day (units: metric tons)
    !! @param[in] water_flux_data%pndsep
    !!     seepage from pond on day (units: m^3 H2O)
    !! @param[in] water_state_data%pot_vol(:)
    !!     current volume of water stored in the depression/impounded area (units: m**3 H2O)
    !! @param[in] water_flux_data%potevmm
    !!     volume of water evaporated from pothole expressed as depth over HRU (units: mm H2O)
    !! @param[in] water_flux_data%potflwi(:)
    !!     water entering pothole on day (units: m^3 H2O)
    !! @param[in] water_flux_data%potflwo
    !!     discharge from pothole expressed as depth over HRU (units: mm H2O)
    !! @param[in] water_flux_data%potpcpmm
    !!     precipitation falling on pothole water body expressed as depth over HRU (units: mm H2O)
    !! @param[in] hydrology_data%potsa(:)
    !!     surface area of impounded water body (units: ha)
    !! @param[in] sediment_data%potsedi(:)
    !!     sediment entering pothole on day (units: metric tons)
    !! @param[in] sediment_data%potsedo
    !!     sediment leaving pothole on day (units: metric tons)
    !! @param[in] water_flux_data%potsepmm
    !!     seepage from pothole expressed as depth over HRU (units: mm H2O)
    !! @param[in] water_flux_data%qday
    !!     surface runoff loading to main channel for day in HRU (units: mm H2O)
    !! @param[in] water_flux_data%tloss
    !!     amount of water removed from surface runoff via transmission losses on day in HRU (units:
    !!     mm H2O)
    !! @param[in] water_quality_data%wet_chla(:)
    !!     amount of chlorophyll-a in wetland at end of day (units: kg chla)
    !! @param[in] hydrology_data%wet_fr(:)
    !!     fraction of HRU/subbasin area that drains into wetlands
    !! @param[in] nitrogen_data%wet_no3(:)
    !!     amount of nitrate originating from surface runoff in wetland at end of day (units: kg N)
    !! @param[in] nitrogen_data%wet_no3g(:)
    !!     amount of nitrate originating from groundwater in wetland at end of day (units: kg N)
    !! @param[in] nitrogen_data%wet_no3s(:)
    !!     amount of nitrate originating from lateral flow in wetland at end of day (units: kg N)
    !! @param[in] nitrogen_data%wet_orgn(:)
    !!     amount of organic N originating from surface runoff in wetland at end of day (units: kg
    !!     N)
    !! @param[in] phosphorus_data%wet_orgp(:)
    !!     amount of organic P originating from surface runoff in wetland at end of day (units: kg
    !!     P)
    !! @param[in] sediment_data%wet_psed(:)
    !!     amount of mineral P attached to sediment originating from surface runoff in wetland at
    !!     end of day (units: kg P)
    !! @param[in] water_quality_data%wet_seci(:)
    !!     secchi-disk depth in wetland at end of day (units: m)
    !! @param[in] phosphorus_data%wet_solp(:)
    !!     amount of soluble P originating from surface runoff in wetland at end of day (units: kg
    !!     P)
    !! @param[in] phosphorus_data%wet_solpg(:)
    !!     amount of soluble P originating from groundwater in wetland at end of day (units: kg P)
    !! @param[in] water_state_data%wet_vol(:)
    !!     volume of water in wetlands (units: m^3 H2O)
    !! @param[in] water_flux_data%wetev
    !!     evaporation from wetland for day (units: m^3 H2O)
    !! @param[in] water_flux_data%wetflwi
    !!     volume of water flowing in wetland on day (units: m^3 H2O)
    !! @param[in] water_flux_data%wetflwo
    !!     volume of water flowing out wetland on day (units: m^3 H2O)
    !! @param[in] water_flux_data%wetpcp
    !!     precipitation on wetland for day (units: m^3 H2O)
    !! @param[in] sediment_data%wetsedi
    !!     sediment loading to wetland for day (units: metric tons)
    !! @param[in] sediment_data%wetsedo
    !!     sediment loading from wetland for day (units: metric tons)
    !! @param[in] water_flux_data%wetsep
    !!     seepage from wetland bottom for day (units: m^3 H2O)
    !! @par Local definitions
    !! - ano3_ppm: nitrate concentration in pond (units: mg N/L)
    !! - ano3_ppw: nitrate concentration in wetland (units: mg N/L)
    !! - chla_ppm: chlorophyll-a concentration in pond (units: mg chla/L)
    !! - chla_ppw: chlorophyll-a concentration in wetland (units: mg chla/L)
    !! - cnv: convert mm H2O to m^3 H2O
    !! - iflag: flag to denote presence of impoundment in HRU
    !! - ii: counter
    !! - j: HRU number
    !! - minp_ppm: mineral P concentration in pond (units: mg P/L)
    !! - minp_ppw: mineral P concentration in wetland (units: mg P/L)
    !! - orgn_ppm: organic N concentration in pond (units: mg N/L)
    !! - orgn_ppw: organic N concentration in wetland (units: mg N/L)
    !! - orgp_ppm: organic P concentration in pond (units: mg P/L)
    !! - orgp_ppw: organic P concentration in wetland (units: mg P/L)
    !! - pdvas(:): array to hold HRU output values (units: varies)
    !! - sb: subbasin number
    !!


    ! Local variables
    integer(int64) :: j, sb, ii, iflag
    real(real64) :: orgn_ppm, orgp_ppm, ano3_ppm, minp_ppm, chla_ppm
    real(real64) :: orgn_ppw, orgp_ppw, ano3_ppw, solp_ppw, chla_ppw, cnv
    real(real64), dimension (40) :: pdvas
    character*4 cropname

    j = 0
    sb = 0
    j = indices_data%ihru
    sb = topology_data%inum1

    iflag = 0
    if (hydrology_data%pnd_fr(j) >= 0.01) iflag = 1
    if (hydrology_data%wet_fr(j) >= 0.01) iflag = 1
    if (hydrology_data%pot_fr(j) > 0.) iflag = 1

    if (iflag == 1) then
      cnv = 0.
      cnv = 10. * topology_data%hru_ha(j)

      ! Calculate nutrient concentrations
      orgn_ppm = 0.
      orgp_ppm = 0.
      ano3_ppm = 0.
      minp_ppm = 0.
      chla_ppm = 0.
      orgn_ppw = 0.
      orgp_ppw = 0.
      ano3_ppw = 0.
      solp_ppw = 0.
      chla_ppw = 0.
      if (water_state_data%pnd_vol(j) > 1.) then
        orgn_ppm = 1000. * nitrogen_data%pnd_orgn(j) / water_state_data%pnd_vol(j)
        orgp_ppm = 1000. * phosphorus_data%pnd_orgp(j) / water_state_data%pnd_vol(j)
        ano3_ppm = 1000. * (nitrogen_data%pnd_no3(j) + nitrogen_data%pnd_no3s(j) + nitrogen_data%pnd_no3g(j)) / &
          water_state_data%pnd_vol(j)
        minp_ppm = 1000. * (phosphorus_data%pnd_solp(j) + sediment_data%pnd_psed(j) + phosphorus_data%pnd_solpg(j)) / &
          water_state_data%pnd_vol(j)
        chla_ppm = 1000. * water_quality_data%pnd_chla(j) / water_state_data%pnd_vol(j)
      end if
      if (water_state_data%wet_vol(j) > 1.) then
        orgn_ppw = 1000. * nitrogen_data%wet_orgn(j) / water_state_data%wet_vol(j)
        orgp_ppw = 1000. * phosphorus_data%wet_orgp(j) / water_state_data%wet_vol(j)
        ano3_ppw = 1000. * (nitrogen_data%wet_no3(j) + nitrogen_data%wet_no3s(j) + nitrogen_data%wet_no3g(j)) / &
          water_state_data%wet_vol(j)
        solp_ppw = 1000. * (phosphorus_data%wet_solp(j) + phosphorus_data%wet_solpg(j) + sediment_data%wet_psed(j)) / &
          water_state_data%wet_vol(j)
        chla_ppw = 1000. * water_quality_data%wet_chla(j) / water_state_data%wet_vol(j)
      end if

      pdvas = 0.

      pdvas(1) = water_flux_data%pndpcp / cnv
      pdvas(2) = water_flux_data%pndflwi / cnv
      pdvas(3) = sediment_data%pndsedin / topology_data%hru_ha(j)
      pdvas(4) = water_flux_data%pndev / cnv
      pdvas(5) = water_flux_data%pndsep / cnv
      pdvas(6) = water_flux_data%pndflwo / cnv
      pdvas(7) = sediment_data%pndsedo / topology_data%hru_ha(j)
      pdvas(8) = water_state_data%pnd_vol(j)
      pdvas(9) = orgn_ppm
      pdvas(10) = ano3_ppm
      pdvas(11) = orgp_ppm
      pdvas(12) = minp_ppm
      pdvas(13) = chla_ppm
      pdvas(14) = water_quality_data%pnd_seci(j)
      pdvas(15) = water_flux_data%wetpcp / cnv
      pdvas(16) = water_flux_data%wetflwi / cnv
      pdvas(17) = sediment_data%wetsedi / topology_data%hru_ha(j)
      pdvas(18) = water_flux_data%wetev / cnv
      pdvas(19) = water_flux_data%wetsep / cnv
      pdvas(20) = water_flux_data%wetflwo / cnv
      pdvas(21) = sediment_data%wetsedo / topology_data%hru_ha(j)
      pdvas(22) = water_state_data%wet_vol(j)
      pdvas(23) = orgn_ppw
      pdvas(24) = ano3_ppw
      pdvas(25) = orgp_ppw
      pdvas(26) = solp_ppw
      pdvas(27) = chla_ppw
      pdvas(28) = water_quality_data%wet_seci(j)
      pdvas(29) = water_flux_data%potpcpmm
      pdvas(30) = water_flux_data%potflwi(j) / cnv
      pdvas(31) = sediment_data%potsedi(j) / topology_data%hru_ha(j)
      pdvas(32) = water_flux_data%potevmm
      pdvas(33) = water_flux_data%potsepmm
      pdvas(34) = water_flux_data%potflwo
      pdvas(35) = sediment_data%potsedo / topology_data%hru_ha(j)
      pdvas(36) = water_state_data%pot_vol(j)
      pdvas(37) = hydrology_data%potsa(j)
      pdvas(38) = water_flux_data%qday + water_flux_data%tloss
      pdvas(39) = water_flux_data%ep_day
      pdvas(40) = water_flux_data%es_day

      if (plant_data%idplt(j) > 0) then
        cropname = plant_data%cpnm(plant_data%idplt(j))
      else
        cropname = 'BARR'
      end if

      if (input_data%iwtr == 1) then
        write (29, 1000) cropname, j, topology_data%subnum(j), topology_data%hruno(j), sb, &
          management_data%nmgt(j), control_data%iida, topology_data%hru_km(j), (pdvas(ii), ii = 1, 40)
      end if
    end if

    return
    1000 format (a4, i5, 1x, a5, a4, 1x, i4, 1x, i4, 1x, i4, 8f10.3, 1e10.4, 13f10.3, &
      1e10.4, 13f10.3, 1e10.4, 5f10.3)
  end subroutine impndday
end module swat_impndday_kernel
