module swat_hruaa_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: carbon_data, control_data, indices_data, management_data, output_data, plant_data, &
    & topology_data, water_state_data
  implicit none
  private
  public :: hruaa
contains

  subroutine hruaa(years)
    !> @brief This subroutine writes average annual HRU output to the output.hru file
    !!
    !! @param[in] plant_data%bio_aams(:)
    !!     average annual biomass (dry weight) in HRU (units: metric tons/ha)
    !! @param[in] plant_data%cpnm(:)
    !!     four character code to represent crop name (units: NA)
    !! @param[in] water_state_data%deepst(:)
    !!     depth of water in deep aquifer (units: mm H2O)
    !! @param[in] topology_data%hru_km(:)
    !!     area of HRU in square kilometers (units: km^2)
    !! @param[in] topology_data%hru_sub(:)
    !!     subbasin in which HRU is located
    !! @param[in] output_data%hruaao(1,:)
    !!     precipitation in HRU during simulation (units: mm H2O)
    !! @param[in] output_data%hruaao(2,:)
    !!     amount of precipitation falling as freezing rain/snow in HRU during simulation (units: mm
    !!     H2O)
    !! @param[in] output_data%hruaao(3,:)
    !!     amount of snow melt in HRU during simulation (units: mm H2O)
    !! @param[in] output_data%hruaao(4,:)
    !!     amount of surface runoff to main channel from HRU during simulation (ignores impact of
    !!     transmission losses) (units: mm H2O)
    !! @param[in] output_data%hruaao(5,:)
    !!     amount of lateral flow contribution to main channel from HRU during simulation (units: mm
    !!     H2O)
    !! @param[in] output_data%hruaao(6,:)
    !!     amount of groundwater flow contribution to main channel from HRU during simulation
    !!     (units: mm H2O)
    !! @param[in] output_data%hruaao(7,:)
    !!     amount of water moving from shallow aquifer to plants or soil profile in HRU during
    !!     simulation (units: mm H2O)
    !! @param[in] output_data%hruaao(8,:)
    !!     amount of water recharging deep aquifer in HRU during simulation (units: mm H2O)
    !! @param[in] output_data%hruaao(9,:)
    !!     total amount of water entering both aquifers from HRU during simulation (units: mm H2O)
    !! @param[in] output_data%hruaao(10,:)
    !!     water yield (total amount of water entering main channel) from HRU during simulation
    !!     (units: mm H2O)
    !! @param[in] output_data%hruaao(11,:)
    !!     amount of water percolating out of the soil profile and into the vadose zone in HRU
    !!     during simulation (units: mm H2O)
    !! @param[in] output_data%hruaao(12,:)
    !!     actual evapotranspiration in HRU during simulation (units: mm H2O)
    !! @param[in] output_data%hruaao(13,:)
    !!     amount of transmission losses from tributary channels in HRU for simulation (units: mm
    !!     H2O)
    !! @param[in] output_data%hruaao(14,:)
    !!     sediment yield from HRU for simulation (units: metric tons/ha)
    !! @param[in] output_data%hruaao(17,:)
    !!     amount of nitrogen applied in continuous fertilizer operation in HRU for simulation
    !!     (units: kg N/ha)
    !! @param[in] output_data%hruaao(18,:)
    !!     amount of phosphorus applied in continuous fertilizer operation in HRU for simulation
    !!     (units: kg P/ha)
    !! @param[in] output_data%hruaao(23,:)
    !!     amount of water removed from shallow aquifer in HRU for irrigation during simulation
    !!     (units: mm H2O)
    !! @param[in] output_data%hruaao(24,:)
    !!     amount of water removed from deep aquifer in HRU for irrigation during simulation (units:
    !!     mm H2O)
    !! @param[in] output_data%hruaao(25,:)
    !!     potential evapotranspiration in HRU during simulation (units: mm H2O)
    !! @param[in] output_data%hruaao(26,:)
    !!     annual amount of N (organic & mineral) applied in HRU during grazing (units: kg N/ha)
    !! @param[in] output_data%hruaao(27,:)
    !!     annual amount of P (organic & mineral) applied in HRU during grazing (units: kg P/ha)
    !! @param[in] output_data%hruaao(28,:)
    !!     average annual amount of N (organic & mineral) auto-applied in HRU (units: kg N/ha)
    !! @param[in] output_data%hruaao(29,:)
    !!     average annual amount of P (organic & mineral) auto-applied in HRU (units: kg P/ha)
    !! @param[in] output_data%hruaao(31,:)
    !!     water stress days in HRU during simulation (units: stress days)
    !! @param[in] output_data%hruaao(32,:)
    !!     temperature stress days in HRU during simulation (units: stress days)
    !! @param[in] output_data%hruaao(33,:)
    !!     nitrogen stress days in HRU during simulation (units: stress days)
    !! @param[in] output_data%hruaao(34,:)
    !!     phosphorus stress days in HRU during simulation (units: stress days)
    !! @param[in] output_data%hruaao(35,:)
    !!     organic nitrogen in surface runoff in HRU during simulation (units: kg N/ha)
    !! @param[in] output_data%hruaao(36,:)
    !!     organic phosphorus in surface runoff in HRU during simulation (units: kg P/ha)
    !! @param[in] output_data%hruaao(37,:)
    !!     nitrate in surface runoff in HRU during simulation (units: kg N/ha)
    !! @param[in] output_data%hruaao(38,:)
    !!     nitrate in lateral flow in HRU during simulation (units: kg N/ha)
    !! @param[in] output_data%hruaao(39,:)
    !!     soluble phosphorus in surface runoff in HRU during simulation (units: kg P/ha)
    !! @param[in] output_data%hruaao(40,:)
    !!     amount of nitrogen removed from soil by plant uptake in HRU during simulation (units: kg
    !!     N/ha)
    !! @param[in] output_data%hruaao(41,:)
    !!     nitrate percolating past bottom of soil profile in HRU during simulation (units: kg N/ha)
    !! @param[in] output_data%hruaao(42,:)
    !!     amount of phosphorus removed from soil by plant uptake in HRU during simulation (units:
    !!     kg P/ha)
    !! @param[in] output_data%hruaao(43,:)
    !!     amount of phosphorus moving from labile mineral to active mineral pool in HRU during
    !!     simulation (units: kg P/ha)
    !! @param[in] output_data%hruaao(44,:)
    !!     amount of phosphorus moving from active mineral to stable mineral pool in HRU during
    !!     simulation (units: kg P/ha)
    !! @param[in] output_data%hruaao(45,:)
    !!     amount of nitrogen applied to HRU in fertilizer and grazing operations during simulation
    !!     (units: kg N/ha)
    !! @param[in] output_data%hruaao(46,:)
    !!     amount of phosphorus applied to HRU in fertilizer and grazing operations during
    !!     simulation (units: kg P/ha)
    !! @param[in] output_data%hruaao(47,:)
    !!     amount of nitrogen added to soil by fixation in HRU during simulation (units: kg N/ha)
    !! @param[in] output_data%hruaao(48,:)
    !!     amount of nitrogen lost by denitrification in HRU during simulation (units: kg N/ha)
    !! @param[in] output_data%hruaao(49,:)
    !!     amount of nitrogen moving from active organic to nitrate pool in HRU during simulation
    !!     (units: kg N/ha)
    !! @param[in] output_data%hruaao(50,:)
    !!     amount of nitrogen moving from active organic to stable organic pool in HRU during
    !!     simulation (units: kg N/ha)
    !! @param[in] output_data%hruaao(51,:)
    !!     amount of phosphorus moving from organic to labile mineral pool in HRU during simulation
    !!     (units: kg P/ha)
    !! @param[in] output_data%hruaao(52,:)
    !!     amount of nitrogen moving from fresh organic to nitrate and active organic pools in HRU
    !!     during simulation (units: kg N/ha)
    !! @param[in] output_data%hruaao(53,:)
    !!     amount of phosphorus moving from fresh organic to the labile mineral and organic pools in
    !!     HRU during simulation (units: kg P/ha)
    !! @param[in] output_data%hruaao(54,:)
    !!     amount of nitrogen added to soil in rain during simulation (units: kg N/ha)
    !! @param[in] output_data%hruaao(61,:)
    !!     daily soil loss predicted with USLE equation (units: metric tons/ha)
    !! @param[in] output_data%hruaao(63,:)
    !!     less persistent bacteria transported to main channel from HRU during simulation (units: #
    !!     bacteria/ha)
    !! @param[in] output_data%hruaao(64,:)
    !!     persistent bacteria transported to main channel from HRU during simulation (units: #
    !!     bacteria/ha)
    !! @param[in] output_data%hruaao(65,:)
    !!     nitrate loading from groundwater in HRU to main channel during simulation (units: kg
    !!     N/ha)
    !! @param[in] output_data%hruaao(66,:)
    !!     soluble P loading from groundwater in HRU to main channel during simulation (units: kg
    !!     P/ha)
    !! @param[in] output_data%hruaao(67,:)
    !!     loading of mineral P attached to sediment in HRU to main channel during simulation
    !!     (units: kg P/ha)
    !! @param[in] topology_data%hrugis(:)
    !!     GIS code printed to output files(output.hru,.rch)
    !! @param[in] management_data%icr(:)
    !!     sequence number of crop grown within the current year
    !! @param[in] plant_data%idplt(:)
    !!     land cover code from crop.dat
    !! @param[in] output_data%ipdvas(:)
    !!     output variable codes for output.hru file
    !! @param[in] control_data%isproj
    !!     special project code: 1 test rewind (run simulation twice)
    !! @param[in] output_data%itots
    !!     number of output variables printed (output.hru)
    !! @param[in] plant_data%lai_aamx(:)
    !!     average annual maximum leaf area index in HRU
    !! @param[in] topology_data%mhruo
    !!     maximum number of variables written to HRU output file (output.hru)
    !! @param[in] topology_data%nhru
    !!     number of HRUs in watershed
    !! @param[in] management_data%nmgt(:)
    !!     management code (for GIS output only)
    !! @param[in] management_data%nro(:)
    !!     sequence number of year in rotation
    !! @param[in] water_state_data%shallst(:)
    !!     depth of water in shallow aquifer (units: mm H2O)
    !! @param[in] water_state_data%sol_sw(:)
    !!     amount of water stored in the soil profile on any given day (units: mm H2O)
    !! @param[in] plant_data%yldaa(:)
    !!     average annual yield (dry weight) in HRU (units: metric tons/ha)
    !! @par Local definitions
    !! - ii: counter
    !! - j: HRU number
    !! - pdvas(:): array to hold HRU output values (units: varies)
    !! - pdvs(:): array to hold selected HRU output values when user doesn't want to print all
    !! - pdvs(:): (units: varies)
    !! - sb: subbasin number
    !! - years: length of simulation (units: years)
    !!

    ! Input variables
    real(real64), intent (in) :: years

    ! Local variables
    integer(int64) :: idplant

    integer(int64) :: j, sb, ii, iflag
    real(real64), dimension (topology_data%mhruo) :: pdvas, pdvs
    character (len=4) :: cropname

    do j = 1, topology_data%nhru
      sb = topology_data%hru_sub(j)

      iflag = 0
      do ii = 1, output_data%itoth
        if (output_data%ipdhru(ii) == j) iflag = 1
      end do

      if (iflag == 1) then
        pdvas = 0.
        pdvs = 0.

        pdvas(1) = output_data%hruaao(1, j)
        pdvas(2) = output_data%hruaao(2, j)
        pdvas(3) = output_data%hruaao(3, j)
        pdvas(4) = output_data%hruaao(22, j)
        pdvas(5) = output_data%hruaao(25, j)
        pdvas(6) = output_data%hruaao(12, j)
        pdvas(7) = output_data%hruaao(21, j) / 365.4
        pdvas(8) = water_state_data%sol_sw(j)
        pdvas(9) = output_data%hruaao(11, j)
        pdvas(10) = output_data%hruaao(9, j)
        pdvas(11) = output_data%hruaao(8, j)
        pdvas(12) = output_data%hruaao(7, j)
        pdvas(13) = output_data%hruaao(23, j)
        pdvas(14) = output_data%hruaao(24, j)
        pdvas(15) = water_state_data%shallst(j)
        pdvas(16) = water_state_data%deepst(j)
        pdvas(17) = output_data%hruaao(19, j)
        pdvas(18) = output_data%hruaao(4, j)
        pdvas(19) = output_data%hruaao(13, j)
        pdvas(20) = output_data%hruaao(5, j)
        pdvas(21) = output_data%hruaao(6, j)
        pdvas(22) = output_data%hruaao(10, j)
        pdvas(23) = output_data%hruaao(20, j) / 365.4
        pdvas(24) = output_data%hruaao(57, j) / 365.4
        pdvas(25) = output_data%hruaao(55, j) / 365.4
        pdvas(26) = output_data%hruaao(56, j) / 365.4
        pdvas(27) = output_data%hruaao(30, j) / 365.4
        pdvas(28) = output_data%hruaao(58, j) / 365.4
        pdvas(29) = output_data%hruaao(14, j)
        pdvas(30) = output_data%hruaao(61, j)
        pdvas(31) = output_data%hruaao(45, j)
        pdvas(32) = output_data%hruaao(46, j)
        pdvas(33) = output_data%hruaao(28, j)
        pdvas(34) = output_data%hruaao(29, j)
        pdvas(35) = output_data%hruaao(26, j)
        pdvas(36) = output_data%hruaao(27, j)
        pdvas(37) = output_data%hruaao(17, j)
        pdvas(38) = output_data%hruaao(18, j)
        pdvas(39) = output_data%hruaao(54, j)
        pdvas(40) = output_data%hruaao(47, j)
        pdvas(41) = output_data%hruaao(52, j)
        pdvas(42) = output_data%hruaao(49, j)
        pdvas(43) = output_data%hruaao(50, j)
        pdvas(44) = output_data%hruaao(53, j)
        pdvas(45) = output_data%hruaao(51, j)
        pdvas(46) = output_data%hruaao(43, j)
        pdvas(47) = output_data%hruaao(44, j)
        pdvas(48) = output_data%hruaao(48, j)
        pdvas(49) = output_data%hruaao(40, j)
        pdvas(50) = output_data%hruaao(42, j)
        pdvas(51) = output_data%hruaao(35, j)
        pdvas(52) = output_data%hruaao(36, j)
        pdvas(53) = output_data%hruaao(67, j)
        pdvas(54) = output_data%hruaao(37, j)
        pdvas(55) = output_data%hruaao(38, j)
        pdvas(56) = output_data%hruaao(41, j)
        pdvas(57) = output_data%hruaao(65, j)
        pdvas(58) = output_data%hruaao(39, j)
        pdvas(59) = output_data%hruaao(66, j)
        pdvas(60) = output_data%hruaao(31, j)
        pdvas(61) = output_data%hruaao(32, j)
        pdvas(62) = output_data%hruaao(33, j)
        pdvas(63) = output_data%hruaao(34, j)
        pdvas(64) = plant_data%bio_aams(j)
        pdvas(65) = plant_data%lai_aamx(j)
        pdvas(66) = plant_data%yldaa(j)
        pdvas(67) = output_data%hruaao(63, j)
        pdvas(68) = output_data%hruaao(64, j)
        ! The following two variables are values at the of the year
        ! They are not summed each day
        pdvas(69) = water_state_data%wtab(j)  ! Based on 30 day antecedent climate(mm) (prec,et)
        pdvas(70) = water_state_data%wtabelo  ! Based on depth from soil surface(mm)
        ! Added current snow content in the hru (not summed)
        pdvas(71) = water_state_data%sno_hru(j)

        ! Added current soil carbon for first layer
        pdvas(72) = carbon_data%cmup_kgh(j)  ! First soil layer only
        ! Added current soil carbon integrated - aggregating all soil layers
        pdvas(73) = carbon_data%cmtot_kgh(j)

        ! Adding qtile to output.hru write 3/2/2010 gsm
        pdvas(74) = output_data%hruaao(62, j)
        ! Tileno3 - output.hru
        pdvas(75) = output_data%hruaao(68, j)
        ! Latno3 - output.hru
        pdvas(76) = output_data%hruaao(69, j)
        ! Gw deep
        pdvas(77) = output_data%hruaao(70, j)
        ! Latq contribution
        pdvas(78) = output_data%hruaao(71, j)
        ! Phos due to crack flow (tvap)
        pdvas(79) = output_data%hruaao(72, j)

        if (output_data%ipdvas(1) > 0) then
          do ii = 1, output_data%itots
            pdvs(ii) = pdvas(output_data%ipdvas(ii))
          end do

          idplant = plant_data%idplt(j)
          if (idplant > 0) then
            cropname = plant_data%cpnm(idplant)
          else
            cropname = "NOCR"
          end if

          if (indices_data%iscen == 1 .and. control_data%isproj == 0) then
            write (28, 1000) cropname, j, topology_data%subnum(j), topology_data%hruno(j), sb, &
              management_data%nmgt(j), years, topology_data%hru_km(j), (pdvs(ii), ii = 1, output_data%itots)
          else if (control_data%isproj == 1) then
            write (21, 1000) cropname, j, topology_data%subnum(j), topology_data%hruno(j), &
              sb, management_data%nmgt(j), years, topology_data%hru_km(j), (pdvs(ii), ii = 1, output_data%itots)
          else if (indices_data%iscen == 1 .and. control_data%isproj == 2) then
            write (28, 2000) cropname, j, topology_data%subnum(j), topology_data%hruno(j), sb, &
              management_data%nmgt(j), years, topology_data%hru_km(j), (pdvs(ii), ii = 1, output_data%itots), control_data%iyr
          end if
        else
          if (indices_data%iscen == 1 .and. control_data%isproj == 0) then
            write (28, 1001) cropname, j, topology_data%subnum(j), topology_data%hruno(j), sb, &
              management_data%nmgt(j), years, topology_data%hru_km(j), (pdvas(ii), ii = 1, topology_data%mhruo)
          else if (control_data%isproj == 1) then
            write (21, 1001) cropname, j, topology_data%subnum(j), topology_data%hruno(j), &
              sb, management_data%nmgt(j), years, topology_data%hru_km(j), (pdvas(ii), ii = 1, topology_data%mhruo)
          else if (indices_data%iscen == 1 .and. control_data%isproj == 2) then
            write (28, 1001) cropname, j, topology_data%subnum(j), topology_data%hruno(j), sb, &
              management_data%nmgt(j), years, topology_data%hru_km(j), (pdvas(ii), ii = 1, topology_data%mhruo), control_data%iyr
          end if
        end if
      end if
    end do

    return

    1000 format (a4, i5, 1x, a5, a4, i5, 1x, i4, 1x, f4.1, e10.5, 66f10.3, 1x, &
      e10.5, 1x, e10.5, 8e10.3, 3f10.3)
    2000 format (a4, i5, 1x, a5, a4, i5, 1x, i4, 1x, f4.1, e10.5, 66f10.3, 1x, &
      e10.5, 1x, e10.5, 5e10.3, 6f10.3, 1x, i4)
    1001 format (a4, i7, 1x, a5, a4, i5, 1x, i4, 1x, f4.1, e10.5, 66f10.3, 1x &
      e10.5, 1x, e10.5, 8e10.3, 3f10.3, 1x, i4)

  end subroutine hruaa
end module swat_hruaa_kernel
