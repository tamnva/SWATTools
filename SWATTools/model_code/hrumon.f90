module swat_hrumon_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: carbon_data, control_data, indices_data, management_data, output_data, plant_data, &
    & topology_data, water_state_data
  implicit none
  private
  public :: hrumon
contains

  subroutine hrumon

    !> @brief This subroutine writes monthly HRU output to the output.hru file
    !!
    !! @param[in] plant_data%bio_ms(:)
    !!     land cover/crop biomass (dry weight) (units: kg/ha)
    !! @param[in] plant_data%cpnm(:)
    !!     four character code to represent crop name (units: NA)
    !! @param[in] water_state_data%deepst(:)
    !!     depth of water in deep aquifer (units: mm H2O)
    !! @param[in] topology_data%hru_km(:)
    !!     area of HRU in square kilometers (units: km^2)
    !! @param[in] topology_data%hru_sub(:)
    !!     subbasin in which HRU is located
    !! @param[in] topology_data%hrugis(:)
    !!     GIS code printed to output files(output.hru,.rch)
    !! @param[in] plant_data%hvstiadj(:)
    !!     optimal harvest index for current time during growing season (units: (kg/ha)/(kg/ha))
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
    !! @param[in] control_data%mo_chk
    !!     current month of simulation
    !! @param[in] topology_data%mhruo
    !!     maximum number of variables written to HRU output file (output.hru)
    !! @param[in] topology_data%nhru
    !!     number of HRUs in watershed
    !! @param[in] management_data%nmgt(:)
    !!     management code (for GIS output only)
    !! @param[in] management_data%nro(:)
    !!     sequence number of year in rotation
    !! @param[in] plant_data%rwt(:)
    !!     fraction of total plant biomass that is in roots
    !! @param[in] water_state_data%shallst(:)
    !!     depth of water in shallow aquifer (units: mm H2O)
    !! @param[in] water_state_data%sol_sw(:)
    !!     amount of water stored in the soil profile on any given day (units: mm H2O)
    !! @param[in] output_data%hrumono(1,:)
    !!     precipitation in HRU during month (units: mm H2O)
    !! @param[in] output_data%hrumono(2,:)
    !!     amount of precipitation falling as freezing rain/snow in HRU during month (units: mm H2O)
    !! @param[in] output_data%hrumono(3,:)
    !!     amount of snow melt in HRU during month (units: mm H2O)
    !! @param[in] output_data%hrumono(4,:)
    !!     amount of surface runoff to main channel from HRU during month (ignores impact of
    !!     transmission losses) (units: mm H2O)
    !! @param[in] output_data%hrumono(5,:)
    !!     amount of lateral flow contribution to main channel from HRU during month (units: mm H2O)
    !! @param[in] output_data%hrumono(6,:)
    !!     amount of groundwater flow contribution to main channel from HRU during month (units: mm
    !!     H2O)
    !! @param[in] output_data%hrumono(7,:)
    !!     amount of water moving from shallow aquifer to plants or soil profile in HRU during month
    !!     (units: mm H2O)
    !! @param[in] output_data%hrumono(8,:)
    !!     amount of water recharging deep aquifer in HRU during month (units: mm H2O)
    !! @param[in] output_data%hrumono(9,:)
    !!     total amount of water entering both aquifers from HRU during month (units: mm H2O)
    !! @param[in] output_data%hrumono(10,:)
    !!     water yield (total amount of water entering main channel) from HRU during month (units:
    !!     mm H2O)
    !! @param[in] output_data%hrumono(11,:)
    !!     amount of water percolating out of the soil profile and into the vadose zone in HRU
    !!     during month (units: mm H2O)
    !! @param[in] output_data%hrumono(12,:)
    !!     actual evapotranspiration in HRU during month (units: mm H2O)
    !! @param[in] output_data%hrumono(13,:)
    !!     amount of transmission losses from tributary channels in HRU for month (units: mm H2O)
    !! @param[in] output_data%hrumono(14,:)
    !!     sediment yield from HRU for month (units: metric tons/ha)
    !! @param[in] output_data%hrumono(17,:)
    !!     amount of nitrogen applied in continuous fertilizer operation during month in HRU (units:
    !!     kg N/ha)
    !! @param[in] output_data%hrumono(18,:)
    !!     amount of phosphorus applied in continuous fertilizer operation during month in HRU
    !!     (units: kg P/ha)
    !! @param[in] output_data%hrumono(23,:)
    !!     amount of water removed from shallow aquifer in HRU for irrigation during month (units:
    !!     mm H2O)
    !! @param[in] output_data%hrumono(24,:)
    !!     amount of water removed from deep aquifer in HRU for irrigation during month (units: mm
    !!     H2O)
    !! @param[in] output_data%hrumono(25,:)
    !!     potential evapotranspiration in HRU during month (units: mm H2O)
    !! @param[in] output_data%hrumono(26,:)
    !!     monthly amount of N (organic & mineral) applied in HRU during grazing (units: kg N/ha)
    !! @param[in] output_data%hrumono(27,:)
    !!     monthly amount of P (organic & mineral) applied in HRU during grazing (units: kg P/ha)
    !! @param[in] output_data%hrumono(28,:)
    !!     monthly amount of N (organic & mineral) auto-applied in HRU (units: kg N/ha)
    !! @param[in] output_data%hrumono(29,:)
    !!     monthly amount of P (organic & mineral) auto-applied in HRU (units: kg P/ha)
    !! @param[in] output_data%hrumono(31,:)
    !!     water stress days in HRU during month (units: stress days)
    !! @param[in] output_data%hrumono(32,:)
    !!     temperature stress days in HRU during month (units: stress days)
    !! @param[in] output_data%hrumono(33,:)
    !!     nitrogen stress days in HRU during month (units: stress days)
    !! @param[in] output_data%hrumono(34,:)
    !!     phosphorus stress days in HRU during month (units: stress days)
    !! @param[in] output_data%hrumono(35,:)
    !!     organic nitrogen in surface runoff in HRU during month (units: kg N/ha)
    !! @param[in] output_data%hrumono(36,:)
    !!     organic phosphorus in surface runoff in HRU during month (units: kg P/ha)
    !! @param[in] output_data%hrumono(37,:)
    !!     nitrate in surface runoff in HRU during month (units: kg N/ha)
    !! @param[in] output_data%hrumono(38,:)
    !!     nitrate in lateral flow in HRU during month (units: kg N/ha)
    !! @param[in] output_data%hrumono(39,:)
    !!     soluble phosphorus in surface runoff in HRU during month (units: kg P/ha)
    !! @param[in] output_data%hrumono(40,:)
    !!     amount of nitrogen removed from soil by plant uptake in HRU during month (units: kg N/ha)
    !! @param[in] output_data%hrumono(41,:)
    !!     nitrate percolating past bottom of soil profile in HRU during month (units: kg N/ha)
    !! @param[in] output_data%hrumono(42,:)
    !!     amount of phosphorus removed from soil by plant uptake in HRU during month (units: kg
    !!     P/ha)
    !! @param[in] output_data%hrumono(43,:)
    !!     amount of phosphorus moving from labile mineral to active mineral pool in HRU during
    !!     month (units: kg P/ha)
    !! @param[in] output_data%hrumono(44,:)
    !!     amount of phosphorus moving from active mineral to stable mineral pool in HRU during
    !!     month (units: kg P/ha)
    !! @param[in] output_data%hrumono(45,:)
    !!     amount of nitrogen applied to HRU in fertilizer and grazing operations during month
    !!     (units: kg N/ha)
    !! @param[in] output_data%hrumono(46,:)
    !!     amount of phosphorus applied to HRU in fertilizer and grazing operations during month
    !!     (units: kg P/ha)
    !! @param[in] output_data%hrumono(47,:)
    !!     amount of nitrogen added to soil by fixation in HRU during month (units: kg N/ha)
    !! @param[in] output_data%hrumono(48,:)
    !!     amount of nitrogen lost by denitrification in HRU during month (units: kg N/ha)
    !! @param[in] output_data%hrumono(49,:)
    !!     amount of nitrogen moving from active organic to nitrate pool in HRU during month (units:
    !!     kg N/ha)
    !! @param[in] output_data%hrumono(50,:)
    !!     amount of nitrogen moving from active organic to stable organic pool in HRU during month
    !!     (units: kg N/ha)
    !! @param[in] output_data%hrumono(51,:)
    !!     amount of phosphorus moving from organic to labile mineral pool in HRU during month
    !!     (units: kg P/ha)
    !! @param[in] output_data%hrumono(52,:)
    !!     amount of nitrogen moving from fresh organic to nitrate and active organic pools in HRU
    !!     during month (units: kg N/ha)
    !! @param[in] output_data%hrumono(53,:)
    !!     amount of phosphorus moving from fresh organic to the labile mineral and organic pools in
    !!     HRU during month (units: kg P/ha)
    !! @param[in] output_data%hrumono(54,:)
    !!     amount of nitrogen added to soil in rain (units: kg N/ha)
    !! @param[in] output_data%hrumono(61,:)
    !!     daily soil loss predicted with USLE equation (units: metric tons/ha)
    !! @param[in] output_data%hrumono(63,:)
    !!     less persistent bacteria transported to main channel from HRU during month (units: #
    !!     bacteria/ha)
    !! @param[in] output_data%hrumono(64,:)
    !!     persistent bacteria transported to main channel from HRU during month (units: #
    !!     bacteria/ha)
    !! @param[in] output_data%hrumono(65,:)
    !!     nitrate loading from groundwater in HRU to main channel during month (units: kg N/ha)
    !! @param[in] output_data%hrumono(66,:)
    !!     soluble P loading from groundwater in HRU to main channel during month (units: kg P/ha)
    !! @param[in] output_data%hrumono(67,:)
    !!     loading of mineral P attached to sediment in HRU to main channel during month (units: kg
    !!     P/ha)
    !! @param[in] plant_data%laiday(:)
    !!     leaf area index for HRU
    !! @par Local definitions
    !! - days: number of days in month
    !! - dmt: land cover/crop biomass (dry weight) (units: metric tons/ha)
    !! - ii: counter
    !! - j: HRU number
    !! - pdvas(:): array to hold HRU output values (units: varies)
    !! - pdvs(:): array to hold selected HRU output values when user doesn't want to print all
    !! - pdvs(:): (units: varies)
    !! - sb: subbasin number
    !! - yldt: land cover/crop yield (dry weight) (units: metric tons/ha)
    !!

    ! Local variables
    integer(int64) :: idplant, ix

    integer(int64) :: j, sb, ii, days, iflag
    real(real64) :: dmt, yldt
    real(real64), dimension (topology_data%mhruo) :: pdvas, pdvs
    character (len=4) :: cropname

    days = 0

    select case (control_data%mo_chk)
    case (9, 4, 6, 11)
      days = 30
    case (2)
      days = 29 - control_data%leapyr
    case default
      days = 31
    end select

    do j = 1, topology_data%nhru
      sb = 0
      sb = topology_data%hru_sub(j)

      iflag = 0
      do ii = 1, output_data%itoth
        if (output_data%ipdhru(ii) == j) iflag = 1
      end do

      if (iflag == 1) then

        pdvas = 0.
        pdvs = 0.

        dmt = 0.
        yldt = 0.
        dmt = plant_data%bio_ms(j) / 1000.
        yldt = (1. - plant_data%rwt(j)) * dmt * plant_data%hvstiadj(j)

        pdvas(1) = output_data%hrumono(1, j)
        pdvas(2) = output_data%hrumono(2, j)
        pdvas(3) = output_data%hrumono(3, j)
        pdvas(4) = output_data%hrumono(22, j)
        pdvas(5) = output_data%hrumono(25, j)
        pdvas(6) = output_data%hrumono(12, j)
        pdvas(7) = output_data%hrumono(21, j) / dfloat(days)
        pdvas(8) = water_state_data%sol_sw(j)
        pdvas(9) = output_data%hrumono(11, j)
        pdvas(10) = output_data%hrumono(9, j)
        pdvas(11) = output_data%hrumono(8, j)
        pdvas(12) = output_data%hrumono(7, j)
        pdvas(13) = output_data%hrumono(23, j)
        pdvas(14) = output_data%hrumono(24, j)
        pdvas(15) = water_state_data%shallst(j)
        pdvas(16) = water_state_data%deepst(j)
        pdvas(17) = output_data%hrumono(19, j)
        pdvas(18) = output_data%hrumono(4, j)
        pdvas(19) = output_data%hrumono(13, j)
        pdvas(20) = output_data%hrumono(5, j)
        pdvas(21) = output_data%hrumono(6, j)
        pdvas(22) = output_data%hrumono(10, j)
        pdvas(23) = output_data%hrumono(20, j) / dfloat(days)
        pdvas(24) = output_data%hrumono(57, j) / dfloat(days)
        pdvas(25) = output_data%hrumono(55, j) / dfloat(days)
        pdvas(26) = output_data%hrumono(56, j) / dfloat(days)
        pdvas(27) = output_data%hrumono(30, j) / dfloat(days)
        pdvas(28) = output_data%hrumono(58, j) / dfloat(days)
        pdvas(29) = output_data%hrumono(14, j)
        pdvas(30) = output_data%hrumono(61, j)
        pdvas(31) = output_data%hrumono(45, j)
        pdvas(32) = output_data%hrumono(46, j)
        pdvas(33) = output_data%hrumono(28, j)
        pdvas(34) = output_data%hrumono(29, j)
        pdvas(35) = output_data%hrumono(26, j)
        pdvas(36) = output_data%hrumono(27, j)
        pdvas(37) = output_data%hrumono(17, j)
        pdvas(38) = output_data%hrumono(18, j)
        pdvas(39) = output_data%hrumono(54, j)
        pdvas(40) = output_data%hrumono(47, j)
        pdvas(41) = output_data%hrumono(52, j)
        pdvas(42) = output_data%hrumono(49, j)
        pdvas(43) = output_data%hrumono(50, j)
        pdvas(44) = output_data%hrumono(53, j)
        pdvas(45) = output_data%hrumono(51, j)
        pdvas(46) = output_data%hrumono(43, j)
        pdvas(47) = output_data%hrumono(44, j)
        pdvas(48) = output_data%hrumono(48, j)
        pdvas(49) = output_data%hrumono(40, j)
        pdvas(50) = output_data%hrumono(42, j)
        pdvas(51) = output_data%hrumono(35, j)
        pdvas(52) = output_data%hrumono(36, j)
        pdvas(53) = output_data%hrumono(67, j)
        pdvas(54) = output_data%hrumono(37, j)
        pdvas(55) = output_data%hrumono(38, j)
        pdvas(56) = output_data%hrumono(41, j)
        pdvas(57) = output_data%hrumono(65, j)
        pdvas(58) = output_data%hrumono(39, j)
        pdvas(59) = output_data%hrumono(66, j)
        pdvas(60) = output_data%hrumono(31, j)
        pdvas(61) = output_data%hrumono(32, j)
        pdvas(62) = output_data%hrumono(33, j)
        pdvas(63) = output_data%hrumono(34, j)
        pdvas(64) = dmt
        pdvas(65) = plant_data%laiday(j)
        pdvas(66) = yldt
        pdvas(67) = output_data%hrumono(63, j)
        pdvas(68) = output_data%hrumono(64, j)
        pdvas(69) = water_state_data%wtab(j)  ! Based on 30 day antecedent climate(mm) (prec,et)
        ! Pdvas(70) = wtabelo   !! based on depth from soil surface (mm)
        pdvas(70) = water_state_data%wat_tbl(j)  ! Based on depth from soil surface (mm): Dmoriasi 4/08/2014
        ! Added current snow content in the hru (not summed)
        pdvas(71) = water_state_data%sno_hru(j)

        ! Added current soil carbon for first layer
        pdvas(72) = carbon_data%cmup_kgh(j)  ! First soil layer only
        ! Added current soil carbon integrated - aggregating all soil layers
        pdvas(73) = carbon_data%cmtot_kgh(j)

        ! Adding qtile to output.hru write 3/2/2010 gsm
        pdvas(74) = output_data%hrumono(62, j)
        ! Tileno3 - output.hru
        pdvas(75) = output_data%hrumono(68, j)
        ! Latno3 - output.hru
        pdvas(76) = output_data%hrumono(69, j)
        ! Gw_qdeep
        pdvas(77) = output_data%hrumono(70, j)
        ! Latq continuous
        pdvas(78) = output_data%hrumono(71, j)
        ! Phos due to crack flow (tvap)
        pdvas(79) = output_data%hrumono(72, j)

        if (output_data%itots > 0) then
          ix = output_data%itots
        else
          ix = topology_data%mhruo
        end if

        if (output_data%ipdvas(1) > 0) then
          do ii = 1, ix
            pdvs(ii) = pdvas(output_data%ipdvas(ii))
          end do

          idplant = plant_data%idplt(j)
          if (idplant > 0) then
            cropname = plant_data%cpnm(idplant)
          else
            cropname = "NOCR"
          end if

          if (indices_data%iscen == 1) then
            select case (control_data%isproj)
            case (0)
              write (28, 1000) cropname, j, topology_data%subnum(j), topology_data%hruno(j), sb, &
                management_data%nmgt(j), control_data%mo_chk, topology_data%hru_km(j), (pdvs(ii), ii = 1, ix)
            case (1)
              write (21, 1000) cropname, j, topology_data%subnum(j), topology_data%hruno(j), &
                sb, management_data%nmgt(j), control_data%mo_chk, topology_data%hru_km(j), (pdvs(ii), ii = 1, ix)
            case (2)
              write (28, 2000) cropname, j, topology_data%subnum(j), topology_data%hruno(j), sb, &
                management_data%nmgt(j), control_data%mo_chk, topology_data%hru_km(j), (pdvs(ii), ii = 1, ix), control_data%iyr
            end select
          end if
          ! Write with different format for hrus greater than 9999
        end if

      end if
    end do

    return
    1000 format (a4, i5, 1x, a5, a4, i5, 1x, i4, 1x, i4, e10.5, 66f10.3, 1x, &
      e10.5, 1x, e10.5, 8e10.3, 3f10.3)
    2000 format (a4, i5, 1x, a5, a4, i5, 1x, i4, 1x, i4, e10.5, 66f10.3, 1x, &
      e10.5, 1x, e10.5, 5e10.3, 6f10.3, 1x, i4)
    1001 format (a4, i7, 1x, a5, a4, i5, 1x, i4, 1x, i4, e10.5, 66f10.3, 1x, &
      e10.5, 1x, e10.5, 3e10.3, 3f10.3, 1x, i4)
  end subroutine hrumon
end module swat_hrumon_kernel
