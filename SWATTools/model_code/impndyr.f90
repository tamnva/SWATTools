module swat_impndyr_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, hydrology_data, input_data, management_data, nitrogen_data, &
    & output_data, phosphorus_data, plant_data, sediment_data, topology_data, water_quality_data, &
    & water_state_data
  implicit none
  private
  public :: impndyr
contains

  subroutine impndyr

    !> @brief This subroutine writes annual HRU impondment output to the output.wtr
    !!
    !! @details
    !! File
    !! @param[in] plant_data%cpnm(:)
    !!     four character code to represent crop name (units: NA)
    !! @param[in] topology_data%hru_km(:)
    !!     area of HRU in square kilometers (units: km^2)
    !! @param[in] topology_data%hru_sub(:)
    !!     subbasin in which HRU is located
    !! @param[in] topology_data%hrugis(:)
    !!     GIS code printed to output files(output.hru,.rch)
    !! @param[in] output_data%hruyro(4,:)
    !!     amount of surface runoff to main channel from HRU during year (ignores impact of
    !!     transmission losses) (units: mm H2O)
    !! @param[in] output_data%hruyro(15,:)
    !!     actual amount of transpiration that occurs during year in HRU (units: mm H2O)
    !! @param[in] output_data%hruyro(16,:)
    !!     actual amount of evaporation (from soil) that occurs during year in HRU (units: mm H2O)
    !! @param[in] management_data%icr(:)
    !!     sequence number of crop grown within the current year
    !! @param[in] plant_data%idplt(:,:,:)
    !!     land cover code from crop.dat
    !! @param[in] ihru
    !!     HRU number
    !! @param[in] ipot(:)
    !!     number of HRU (in subbasin) that is ponding water--the HRU that the surface runoff from
    !!     current HRU drains into. This variable is used only for rice paddys or closed
    !!     depressional areas
    !! @param[in] control_data%iyr
    !!     current year of simulation
    !! @param[in] topology_data%nhru
    !!     number of HRUs in watershed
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
    !! @param[in] water_state_data%pot_vol(:)
    !!     current volume of water stored in the depression/impounded area (units: m**3 H2O)
    !! @param[in] hydrology_data%potsa(:)
    !!     surface area of impounded water body (units: ha)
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
    !! @param[in] output_data%wtryr(1,:)
    !!     evaporation from ponds in HRU for year (units: mm H2O)
    !! @param[in] output_data%wtryr(2,:)
    !!     seepage from ponds in HRU for year (units: mm H2O)
    !! @param[in] output_data%wtryr(3,:)
    !!     precipitation on ponds in HRU for year (units: mm H2O)
    !! @param[in] output_data%wtryr(4,:)
    !!     amount of water entering ponds in HRU for year (units: mm H2O)
    !! @param[in] output_data%wtryr(5,:)
    !!     sediment entering ponds in HRU for year (units: metric tons/ha)
    !! @param[in] output_data%wtryr(6,:)
    !!     amount of water leaving ponds in HRU for year (units: mm H2O)
    !! @param[in] output_data%wtryr(7,:)
    !!     sediment leaving ponds in HRU for year (units: metric tons/ha)
    !! @param[in] output_data%wtryr(8,:)
    !!     precipitation on wetlands in HRU for year (units: mm H2O)
    !! @param[in] output_data%wtryr(9,:)
    !!     volume of water entering wetlands from HRU for year (units: mm H2O)
    !! @param[in] output_data%wtryr(10,:)
    !!     sediment loading to wetlands for year from HRU (units: metric tons/ha)
    !! @param[in] output_data%wtryr(11,:)
    !!     evaporation from wetlands in HRU for year (units: mm H2O)
    !! @param[in] output_data%wtryr(12,:)
    !!     seeepage from wetlands in HRU for year (units: mm H2O)
    !! @param[in] output_data%wtryr(13,:)
    !!     volume of water leaving wetlands in HRU for year (units: mm H2O)
    !! @param[in] output_data%wtryr(14,:)
    !!     sediment loading from wetlands in HRU to main channel during year (units: metric tons/ha)
    !! @param[in] output_data%wtryr(15,:)
    !!     precipitation on potholes in HRU during year (units: mm H2O)
    !! @param[in] output_data%wtryr(16,:)
    !!     evaporation from potholes in HRU during year (units: mm H2O)
    !! @param[in] output_data%wtryr(17,:)
    !!     seepage from potholes in HRU during year (units: mm H2O)
    !! @param[in] output_data%wtryr(18,:)
    !!     water leaving potholes in HRU during year (units: mm H2O)
    !! @param[in] output_data%wtryr(19,:)
    !!     water entering potholes in HRU during year (units: mm H2O)
    !! @param[in] output_data%wtryr(20,:)
    !!     sediment entering potholes in HRU during year (units: metric tons/ha)
    !! @param[in] output_data%wtryr(21,:)
    !!     sediment leaving potholes in HRU during year (units: metric tons/ha)
    !! @par Local definitions
    !! - ano3_ppm: nitrate concentration in pond (units: mg N/L)
    !! - ano3_ppw: nitrate concentration in wetland (units: mg N/L)
    !! - chla_ppm: chlorophyll-a concentration in pond (units: mg chla/L)
    !! - chla_ppw: chlorophyll-a concentration in wetland (units: mg chla/L)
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
    real(real64) :: orgn_ppw, orgp_ppw, ano3_ppw, solp_ppw, chla_ppw
    real(real64), dimension (40) :: pdvas
    character*4 cropname

    do j = 1, topology_data%nhru
      sb = 0
      sb = topology_data%hru_sub(j)

      iflag = 0
      if (hydrology_data%pnd_fr(j) >= 0.01) iflag = 1
      if (hydrology_data%wet_fr(j) >= 0.01) iflag = 1
      if (hydrology_data%pot_fr(j) > 0.) iflag = 1

      if (iflag == 1) then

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

        pdvas(1) = output_data%wtryr(3, j)
        pdvas(2) = output_data%wtryr(4, j)
        pdvas(3) = output_data%wtryr(5, j)
        pdvas(4) = output_data%wtryr(1, j)
        pdvas(5) = output_data%wtryr(2, j)
        pdvas(6) = output_data%wtryr(6, j)
        pdvas(7) = output_data%wtryr(7, j)
        pdvas(8) = water_state_data%pnd_vol(j)
        pdvas(9) = orgn_ppm
        pdvas(10) = ano3_ppm
        pdvas(11) = orgp_ppm
        pdvas(12) = minp_ppm
        pdvas(13) = chla_ppm
        pdvas(14) = water_quality_data%pnd_seci(j)
        pdvas(15) = output_data%wtryr(8, j)
        pdvas(16) = output_data%wtryr(9, j)
        pdvas(17) = output_data%wtryr(10, j)
        pdvas(18) = output_data%wtryr(11, j)
        pdvas(19) = output_data%wtryr(12, j)
        pdvas(20) = output_data%wtryr(13, j)
        pdvas(21) = output_data%wtryr(14, j)
        pdvas(22) = water_state_data%wet_vol(j)
        pdvas(23) = orgn_ppw
        pdvas(24) = ano3_ppw
        pdvas(25) = orgp_ppw
        pdvas(26) = solp_ppw
        pdvas(27) = chla_ppw
        pdvas(28) = water_quality_data%wet_seci(j)
        pdvas(29) = output_data%wtryr(15, j)
        pdvas(30) = output_data%wtryr(19, j)
        pdvas(31) = output_data%wtryr(20, j)
        pdvas(32) = output_data%wtryr(16, j)
        pdvas(33) = output_data%wtryr(17, j)
        pdvas(34) = output_data%wtryr(18, j)
        pdvas(35) = output_data%wtryr(21, j)
        pdvas(36) = water_state_data%pot_vol(j)
        pdvas(37) = hydrology_data%potsa(j)
        pdvas(38) = output_data%hruyro(4, j)
        pdvas(39) = output_data%hruyro(15, j)
        pdvas(40) = output_data%hruyro(16, j)

        if (plant_data%idplt(j) > 0) then
          cropname = plant_data%cpnm(plant_data%idplt(j))
        else
          cropname = 'BARR'
        end if

        if (input_data%iwtr == 1) then
          write (29, 1000) cropname, j, topology_data%subnum(j), topology_data%hruno(j), sb, &
            management_data%nmgt(j), control_data%iyr, topology_data%hru_km(j), (pdvas(ii), ii = 1, 40)
        end if
      end if
    end do

    return
    1000 format (a4, i5, 1x, a5, a4, 1x, i4, 1x, i4, 1x, i4, 8f10.3, 1e10.4, 13f10.3, &
      1e10.4, 13f10.3, 1e10.4, 5f10.3)
  end subroutine impndyr
end module swat_impndyr_kernel
