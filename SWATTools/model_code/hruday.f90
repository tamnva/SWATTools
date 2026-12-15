module swat_hruday_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_icl_kernel, only: icl
  use swat_xmon_kernel, only: xmon
  use parm, only: bacteria_data, carbon_data, control_data, hydrology_data, indices_data, &
    & management_data, nitrogen_data, output_data, phosphorus_data, plant_data, sediment_data, &
    & septic_data, soil_data, topology_data, water_flux_data, water_state_data, weather_data
  implicit none
  private
  public :: hruday
contains

  subroutine hruday

    !> @brief This subroutine writes daily HRU output to the output.hru file
    !!
    !! @param[in] weather_data%aird(:)
    !!     amount of water applied to HRU on current day (units: mm H2O)
    !! @param[in] nitrogen_data%auton
    !!     amount of nitrogen applied in auto-fert application (units: kg N/ha)
    !! @param[in] phosphorus_data%autop
    !!     amount of phosphorus applied in auto-fert application (units: kg P/ha)
    !! @param[in] bacteria_data%bactrolp
    !!     less persistent bacteria transported to main channel with surface runoff (units: #
    !!     colonies/ha)
    !! @param[in] bacteria_data%bactrop
    !!     persistent bacteria transported to main channel with surface runoff (units: #
    !!     colonies/ha)
    !! @param[in] bacteria_data%bactsedlp
    !!     less persistent bacteria transported with sediment in surface runoff (units: #
    !!     colonies/ha)
    !! @param[in] bacteria_data%bactsedp
    !!     persistent bacteria transported with sediment in surface runoff (units: # colonies/ha)
    !! @param[in] plant_data%bio_ms(:)
    !!     land cover/crop biomass (dry weight) (units: kg/ha)
    !! @param[in] nitrogen_data%cfertn
    !!     amount of nitrogen added to soil in continuous fertilizer operation on day (units: kg
    !!     N/ha)
    !! @param[in] phosphorus_data%cfertp
    !!     amount of phosphorus added to soil in continuous fertilizer operation on day (units: kg
    !!     P/ha)
    !! @param[in] hydrology_data%cnday(:)
    !!     curve number for current day, HRU and at current soil moisture
    !! @param[in] plant_data%cpnm(:)
    !!     four character code to represent crop name (units: NA)
    !! @param[in] management_data%deepirr(:)
    !!     amount of water removed from deep aquifer for irrigation (units: mm H2O)
    !! @param[in] water_state_data%deepst(:)
    !!     depth of water in deep aquifer (units: mm H2O)
    !! @param[in] water_flux_data%etday
    !!     actual amount of evapotranspiration that occurs on day in HRU (units: mm H2O)
    !! @param[in] nitrogen_data%fertn
    !!     total amount of nitrogen added to soil in HRU on day in fertilizer application (units: kg
    !!     N/ha)
    !! @param[in] phosphorus_data%fertp
    !!     total amount of phosphorus added to soil in HRU on day in fertilizer application (units:
    !!     kg P/ha)
    !! @param[in] nitrogen_data%fixn
    !!     amount of nitrogen added to plant biomass via fixation on the day in HRU (units: kg N/ha)
    !! @param[in] nitrogen_data%grazn
    !!     amount of nitrogen added to soil in grazing on the day in HRU (units: kg N/ha)
    !! @param[in] phosphorus_data%grazp
    !!     amount of phosphorus added to soil in grazing on the day in HRU (units: kg P/ha)
    !! @param[in] water_flux_data%gw_q(:)
    !!     groundwater contribution to streamflow from HRU on current day (units: mm H2O)
    !! @param[in] water_flux_data%gwseep
    !!     amount of water recharging deep aquifer on current day (units: mm H2O)
    !! @param[in] nitrogen_data%hmntl
    !!     amount of nitrogen moving from active organic to nitrate pool in soil profile on current
    !!     day in HRU (units: kg N/ha)
    !! @param[in] phosphorus_data%hmptl
    !!     amount of phosphorus moving from the organic to labile pool in soil profile on current
    !!     day in HRU (units: kg P/ha)
    !! @param[in] topology_data%hru_ha(:)
    !!     area of HRU in hectares (units: ha)
    !! @param[in] topology_data%hru_km(:)
    !!     area of HRU in square kilometers (units: km^2)
    !! @param[in] weather_data%hru_ra(:)
    !!     solar radiation for the day in HRU (units: MJ/m^2)
    !! @param[in] topology_data%hrugis(:)
    !!     GIS code printed to output files (output.hru, output.rch)
    !! @param[in] management_data%icr(:)
    !!     sequence number of crop grown within the current year
    !! @param[in] control_data%iida
    !!     current day of simulation (units: julian date)
    !! @param[in] plant_data%idplt(:)
    !!     land cover code from crop.dat
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] output_data%ipdvas(:)
    !!     output variable codes for output.hru file
    !! @param[in] control_data%isproj
    !!     special project code: 1 test rewind (run simulation twice)
    !! @param[in] output_data%itots
    !!     number of output variables printed (output.hru)
    !! @param[in] plant_data%laiday(:)
    !!     leaf area index for HRU
    !! @param[in] nitrogen_data%latno3(:)
    !!     amount of NO3-N in lateral flow in HRU for the day (units: kg N/ha)
    !! @param[in] water_flux_data%latq(:)
    !!     amount of water in lateral flow in HRU for the day (units: mm H2O)
    !! @param[in] topology_data%mhruo
    !!     maximum number of variables written to HRU output file (output.hru)
    !! @param[in] phosphorus_data%minpgw(:)
    !!     soluble P loading to reach in groundwater (units: kg P/ha)
    !! @param[in] management_data%nmgt(:)
    !!     management code (for GIS output only)
    !! @param[in] nitrogen_data%no3gw(:)
    !!     nitrate loading to reach in groundwater (units: kg N/ha)
    !! @param[in] nitrogen_data%no3pcp
    !!     nitrate added to the soil in rainfall (units: kg N/ha)
    !! @param[in] management_data%nro(:)
    !!     sequence number of year in rotation
    !! @param[in] nitrogen_data%nplnt(:)
    !!     plant uptake of nitrogen in HRU for the day (units: kg N/ha)
    !! @param[in] nitrogen_data%percn(:)
    !!     NO3-N leached from soil profile during the day (units: kg N/ha)
    !! @param[in] water_flux_data%pet_day
    !!     potential evapotranspiration for day in HRU (units: mm H2O)
    !! @param[in] plant_data%pplnt(:)
    !!     plant uptake of phosphorus in HRU for the day (units: kg P/ha)
    !! @param[in] water_flux_data%qday
    !!     surface runoff loading to main channel for day in HRU (units: mm H2O)
    !! @param[in] water_flux_data%qdr(:)
    !!     total amount of water entering main channel for day from HRU (units: mm H2O)
    !! @param[in] water_flux_data%rchrg(:)
    !!     amount of water recharging both aquifers on current day in HRU (units: mm H2O)
    !! @param[in] water_flux_data%revapday
    !!     amount of water moving from the shallow aquifer into the soil profile or being taken up
    !!     by plant roots in the shallow aquifer (units: mm H2O)
    !! @param[in] nitrogen_data%rmn2tl
    !!     amount of nitrogen moving from the fresh organic (residue) to the nitrate(80%) and active
    !!     organic(20%) pools in soil profile on current day in HRU (units: kg N/ha)
    !! @param[in] phosphorus_data%rmp1tl
    !!     amount of phosphorus moving from the labile mineral pool to the active mineral pool in
    !!     the soil profile on the current day in the HRU (units: kg P/ha)
    !! @param[in] phosphorus_data%rmptl
    !!     amount of phosphorus moving from the fresh organic (residue) to the labile(80%) and
    !!     organic(20%) pools in soil profile on current day in HRU (units: kg P/ha)
    !! @param[in] phosphorus_data%roctl
    !!     amount of phosphorus moving from the active mineral pool to the stable mineral pool in
    !!     the soil profile on the current day in the HRU (units: kg P/ha)
    !! @param[in] nitrogen_data%rwntl
    !!     amount of nitrogen moving from active organic to stable organic pool in soil profile on
    !!     current day in HRU (units: kg N/ha)
    !! @param[in] phosphorus_data%sedminpa(:)
    !!     amount of active mineral phosphorus sorbed to sediment in surface runoff in HRU for day
    !!     (units: kg P/ha)
    !! @param[in] phosphorus_data%sedminps(:)
    !!     amount of stable mineral phosphorus sorbed to sediment in surface runoff in HRU for day
    !!     (units: kg P/ha)
    !! @param[in] nitrogen_data%sedorgn(:)
    !!     amount of organic nitrogen in surface runoff in HRU for the day (units: kg N/ha)
    !! @param[in] phosphorus_data%sedorgp(:)
    !!     amount of organic phosphorus in surface runoff in HRU for the day (units: kg P/ha)
    !! @param[in] sediment_data%sedyld(:)
    !!     daily soil loss caused by water erosion (units: metric tons)
    !! @param[in] septic_data%sepbtm(:)
    !!     seepage leaving the bottom of the soil profile on day in HRU (units: mm H2O)
    !! @param[in] management_data%shallirr(:)
    !!     amount of water removed from shallow aquifer for irrigation (units: mm H2O)
    !! @param[in] water_state_data%shallst(:)
    !!     depth of water in shallow aquifer (units: mm H2O)
    !! @param[in] water_flux_data%snofall
    !!     amount of precipitation falling as freezing rain/snow on day in HRU (units: mm H2O)
    !! @param[in] water_flux_data%snomlt
    !!     amount of water in snow melt for the day in HRU (units: mm H2O)
    !! @param[in] soil_data%sol_cnsw(:)
    !!     soil water content used to calculate daily CN value (initial soil wter content for day)
    !!     (units: mm H2O)
    !! @param[in] water_state_data%sol_sw(:)
    !!     amount of water stored in the soil profile at end of any given day (units: mm H2O)
    !! @param[in] soil_data%sol_tmp(2,:)
    !!     daily average temperature of second soil layer (units: deg C)
    !! @param[in] plant_data%strsn(:)
    !!     fraction of potential plant growth achieved on the day where the reduction is caused by
    !!     nitrogen stress
    !! @param[in] plant_data%strsp(:)
    !!     fraction of potential plant growth achieved on the day where the reduction is caused by
    !!     phosphorus stress
    !! @param[in] plant_data%strstmp(:)
    !!     fraction of potential plant growth achieved on the day in HRU where the reduction is
    !!     caused by temperature stress
    !! @param[in] plant_data%strsw(:)
    !!     fraction of potential plant growth achieved on the day where the reduction is caused by
    !!     water stress
    !! @param[in] water_flux_data%subp(:)
    !!     precipitation for the day in HRU (units: mm H2O)
    !! @param[in] water_flux_data%surfq(:)
    !!     surface runoff generated on day in HRU (units: mm H2O)
    !! @param[in] nitrogen_data%surqno3(:)
    !!     amount of NO3-N in surface runoff in HRU for the day (units: kg N/ha)
    !! @param[in] phosphorus_data%surqsolp(:)
    !!     amount of soluble phosphorus in surface runoff in HRU for the day (units: kg P/ha)
    !! @param[in] water_flux_data%tloss
    !!     amount of water removed from surface runoff via transmission losses on day in HRU (units:
    !!     mm H2O)
    !! @param[in] weather_data%tmn(:)
    !!     minimum temperature for the day in HRU (units: deg C)
    !! @param[in] weather_data%tmpav(:)
    !!     average temperature for the day in HRU (units: deg C)
    !! @param[in] weather_data%tmx(:)
    !!     maximum temperature for the day in HRU (units: deg C)
    !! @param[in] sediment_data%usle
    !!     daily soil loss predicted with USLE equation (units: metric tons)
    !! @param[in] nitrogen_data%wdntl
    !!     amount of nitrogen lost from nitrate pool by denitrification in soil profile on current
    !!     day in HRU (units: kg N/ha)
    !! @par Local definitions
    !! - ii: counter
    !! - j: HRU number
    !! - pdvas(:): array to hold HRU output values (units: varies)
    !! - pdvs(:): array to hold selected HRU output values when user doesn't want to print all
    !! - pdvs(:): (units: varies)
    !! - sb: subbasin number
    !!

    ! Local variables
    integer(int64) :: idplant, k
    real(real64) :: sol_cmass, sol_mass, sol_nmass, tot_bmc, tot_cmass, tot_hpc, tot_hsc, tot_lmc
    real(real64) :: tot_lsc, tot_mass, tot_nmass, tot_no3_nh3, tot_pmass, tot_solp

    integer(int64) :: j, sb, ii, iflag
    real(real64), dimension (topology_data%mhruo) :: pdvas, pdvs
    character (len=4) :: cropname

    ! By zhang print out soil water
    ! ===============================
    integer(int64) :: ly
    real(real64) :: sumwater, sumwfsc, sumdepth, sat, wc, dp
    real(real64) :: soilwater(11), wfsc(11), sum_depth(11)  ! 10, 100, 200, 300, 400, ..., 1000 mm
    ! By zhang print out soil water
    ! ===============================

    ! By zhang print out soil water
    ! ===============================
    if (carbon_data%cswat == 2) then

      soilwater(1) = 0.
      wfsc(1) = 0.
      sum_depth(1) = 10.
      do k = 2, 11
        soilwater(k) = 0.
        wfsc(k) = 0.
        sum_depth(k) = 100. * (k -1)
      end do

      wc = water_state_data%sol_st(1, indices_data%ihru) + soil_data%sol_wpmm(1, indices_data%ihru)
      sat = soil_data%sol_ul(1, indices_data%ihru) + soil_data%sol_wpmm(1, indices_data%ihru)
      soilwater(1) = wc
      wfsc(1) = soil_data%sol_por(1, indices_data%ihru) * (wc / sat)  ! Fraction

      if (soil_data%sol_nly(indices_data%ihru) .ge. 2) then
        do k = 2, 11
          sumwater = 0.
          sumwfsc = 0.
          sumdepth = 0.
          do ly = 2, soil_data%sol_nly(indices_data%ihru)
            if (soil_data%sol_z(ly-1, indices_data%ihru) .ge. sum_depth(k-1) .and. soil_data%sol_z(ly, indices_data%ihru) .le. sum_depth(k)) then

              dp = soil_data%sol_z(ly, indices_data%ihru) - soil_data%sol_z(ly-1, indices_data%ihru)
              if (dp .gt. 0.) then
                wc = water_state_data%sol_st(ly, indices_data%ihru) + soil_data%sol_wpmm(ly, indices_data%ihru)*(dp/(soil_data%sol_z(ly, indices_data%ihru)-soil_data%sol_z(ly-1, indices_data%ihru)))
                sat = soil_data%sol_ul(ly, indices_data%ihru) + soil_data%sol_wpmm(ly, indices_data%ihru)*(dp/(soil_data%sol_z(ly, indices_data%ihru)-soil_data%sol_z(ly-1, indices_data%ihru)))

                sumwater = sumwater + wc * dp
                sumwfsc = sumwfsc + soil_data%sol_por(ly, indices_data%ihru) * (wc / sat) * dp
                sumdepth = sumdepth + dp
              end if

            else if ((soil_data%sol_z(ly-1, indices_data%ihru) .gt. sum_depth(k-1) .and. soil_data%sol_z(ly, indices_data%ihru) .gt. sum_depth(k)) &
              .or. (soil_data%sol_z(ly-1, indices_data%ihru) .ge. sum_depth(k-1) .and. soil_data%sol_z(ly, indices_data%ihru) .gt. sum_depth(k)) &
              .or. (soil_data%sol_z(ly-1, indices_data%ihru) .gt. sum_depth(k-1) .and. soil_data%sol_z(ly, indices_data%ihru) .ge. sum_depth(k))) &
              then
              if (soil_data%sol_z(ly-1, indices_data%ihru) .le. sum_depth(k)) then
                dp = sum_depth(k) - soil_data%sol_z(ly-1, indices_data%ihru)
                if (dp .gt. 0.) then
                  wc = (water_state_data%sol_st(ly, indices_data%ihru) + soil_data%sol_wpmm(ly, indices_data%ihru)) *(dp/(soil_data%sol_z(ly, indices_data%ihru)-soil_data%sol_z(ly-1, indices_data%ihru)))
                  sat = (soil_data%sol_ul(ly, indices_data%ihru) + soil_data%sol_wpmm(ly, indices_data%ihru)) *(dp/(soil_data%sol_z(ly, indices_data%ihru)-soil_data%sol_z(ly-1, indices_data%ihru)))

                  sumwater = sumwater + wc * dp
                  sumwfsc = sumwfsc + soil_data%sol_por(ly, indices_data%ihru) * (wc / sat) * dp
                  sumdepth = sumdepth + dp
                end if
              end if
            else if ((soil_data%sol_z(ly-1, indices_data%ihru) .lt. sum_depth(k-1) .and. soil_data%sol_z(ly, indices_data%ihru) .lt. sum_depth(k)) &
              .or. (soil_data%sol_z(ly-1, indices_data%ihru) .le. sum_depth(k-1) .and. soil_data%sol_z(ly, indices_data%ihru) .lt. sum_depth(k)) &
              .or. (soil_data%sol_z(ly-1, indices_data%ihru) .lt. sum_depth(k-1) .and. soil_data%sol_z(ly, indices_data%ihru) .le. sum_depth(k))) &
              then
              if (soil_data%sol_z(ly, indices_data%ihru) .ge. sum_depth(k-1)) then
                dp = soil_data%sol_z(ly, indices_data%ihru) - sum_depth(k-1)
                if (dp .gt. 0.) then
                  wc = (water_state_data%sol_st(ly, indices_data%ihru) + soil_data%sol_wpmm(ly, indices_data%ihru))*(dp/(soil_data%sol_z(ly, indices_data%ihru)-soil_data%sol_z(ly-1, indices_data%ihru)))
                  sat = (soil_data%sol_ul(ly, indices_data%ihru) + soil_data%sol_wpmm(ly, indices_data%ihru)) *(dp/(soil_data%sol_z(ly, indices_data%ihru)-soil_data%sol_z(ly-1, indices_data%ihru)))

                  sumwater = sumwater + wc * dp
                  sumwfsc = sumwfsc + soil_data%sol_por(ly, indices_data%ihru) * (wc / sat) * dp
                  sumdepth = sumdepth + dp
                end if
              end if

            else if ((soil_data%sol_z(ly-1, indices_data%ihru) .lt. sum_depth(k-1) .and. soil_data%sol_z(ly, indices_data%ihru) .gt. sum_depth(k)) &
              .or. (soil_data%sol_z(ly-1, indices_data%ihru) .le. sum_depth(k-1) .and. soil_data%sol_z(ly, indices_data%ihru) .gt. sum_depth(k)) &
              .or. (soil_data%sol_z(ly-1, indices_data%ihru) .lt. sum_depth(k-1) .and. soil_data%sol_z(ly, indices_data%ihru) .ge. sum_depth(k))) &
              then
              dp = sum_depth(k) - sum_depth(k-1)
              if (dp .gt. 0.) then
                wc = (water_state_data%sol_st(ly, indices_data%ihru) + soil_data%sol_wpmm(ly, indices_data%ihru))*(dp/(soil_data%sol_z(ly, indices_data%ihru)-soil_data%sol_z(ly-1, indices_data%ihru)))
                sat = (soil_data%sol_ul(ly, indices_data%ihru) + soil_data%sol_wpmm(ly, indices_data%ihru))*(dp/(soil_data%sol_z(ly, indices_data%ihru)-soil_data%sol_z(ly-1, indices_data%ihru)))

                sumwater = sumwater + wc * dp
                sumwfsc = sumwfsc + soil_data%sol_por(ly, indices_data%ihru) * (wc / sat) * dp
                sumdepth = sumdepth + dp
              end if
            end if
          end do  ! End lyr

          if (sumdepth .gt. 0.) then
            soilwater(k) = sumwater / sumdepth
            wfsc(k) = sumwfsc / sumdepth  ! Fraction
          end if

        end do  ! End k

      end if
    end if
    ! By zhang print out soil water
    ! ===============================

    j = indices_data%ihru
    sb = topology_data%hru_sub(j)
    iflag = 0
    do ii = 1, output_data%itoth
      if (output_data%ipdhru(ii) == j) iflag = 1
    end do
    if (iflag == 0) return

    pdvas = 0.
    pdvs = 0.

    pdvas(1) = water_flux_data%subp(j)
    pdvas(2) = water_flux_data%snofall
    pdvas(3) = water_flux_data%snomlt
    pdvas(4) = weather_data%aird(j)
    pdvas(5) = water_flux_data%pet_day
    pdvas(6) = water_flux_data%etday
    pdvas(7) = soil_data%sol_cnsw(j)
    pdvas(8) = water_state_data%sol_sw(j)
    pdvas(9) = septic_data%sepbtm(j)
    pdvas(10) = water_flux_data%rchrg(j)
    pdvas(11) = water_flux_data%gwseep
    pdvas(12) = water_flux_data%revapday
    pdvas(13) = management_data%shallirr(j)
    pdvas(14) = management_data%deepirr(j)
    pdvas(15) = water_state_data%shallst(j)
    pdvas(16) = water_state_data%deepst(j)
    pdvas(17) = water_flux_data%surfq(j)
    pdvas(18) = water_flux_data%qday
    pdvas(19) = water_flux_data%tloss
    pdvas(20) = water_flux_data%latq(j)
    pdvas(21) = water_flux_data%gw_q(j)
    pdvas(22) = water_flux_data%qdr(j)
    pdvas(23) = hydrology_data%cnday(j)
    pdvas(24) = weather_data%tmpav(j)
    pdvas(25) = weather_data%tmx(j)
    pdvas(26) = weather_data%tmn(j)
    pdvas(27) = soil_data%sol_tmp(2, j)
    pdvas(28) = weather_data%hru_ra(j)
    pdvas(29) = sediment_data%sedyld(j) / topology_data%hru_ha(j)
    pdvas(30) = sediment_data%usle
    pdvas(31) = nitrogen_data%fertn
    pdvas(32) = phosphorus_data%fertp
    pdvas(33) = nitrogen_data%auton
    pdvas(34) = phosphorus_data%autop
    pdvas(35) = nitrogen_data%grazn
    pdvas(36) = phosphorus_data%grazp
    pdvas(37) = nitrogen_data%cfertn
    pdvas(38) = phosphorus_data%cfertp
    pdvas(39) = nitrogen_data%no3pcp
    pdvas(40) = nitrogen_data%fixn
    pdvas(41) = nitrogen_data%rmn2tl
    pdvas(42) = nitrogen_data%hmntl
    pdvas(43) = nitrogen_data%rwntl
    pdvas(44) = phosphorus_data%rmptl
    pdvas(45) = phosphorus_data%hmptl
    pdvas(46) = phosphorus_data%rmp1tl
    pdvas(47) = phosphorus_data%roctl
    pdvas(48) = nitrogen_data%wdntl
    pdvas(49) = nitrogen_data%nplnt(j)
    pdvas(50) = plant_data%pplnt(j)
    pdvas(51) = nitrogen_data%sedorgn(j)
    pdvas(52) = phosphorus_data%sedorgp(j)
    pdvas(53) = phosphorus_data%sedminpa(j) + phosphorus_data%sedminps(j)
    pdvas(54) = nitrogen_data%surqno3(j)
    pdvas(55) = nitrogen_data%latno3(j)
    pdvas(56) = nitrogen_data%percn(j)
    pdvas(57) = nitrogen_data%no3gw(j)
    pdvas(58) = phosphorus_data%surqsolp(j)
    pdvas(59) = phosphorus_data%minpgw(j)
    pdvas(60) = (1.-plant_data%strsw(j))
    pdvas(61) = (1.-plant_data%strstmp(j))
    pdvas(62) = (1.-plant_data%strsn(j))
    pdvas(63) = (1.-plant_data%strsp(j))
    pdvas(64) = plant_data%bio_ms(j) / 1000.
    pdvas(65) = plant_data%laiday(j)
    pdvas(66) = plant_data%yield
    plant_data%yield = 0.
    pdvas(67) = bacteria_data%bactrop + bacteria_data%bactsedp
    pdvas(68) = bacteria_data%bactrolp + bacteria_data%bactsedlp
    pdvas(69) = water_state_data%wtab(j)  ! Based on 30 day antecedent climate (mm) (prec,et)
    ! Pdvas(70) = wtabelo   !! based on depth from soil surface (mm)
    pdvas(70) = water_state_data%wat_tbl(j)  ! Based on depth from soil surface (mm): Dmoriasi 4/08/2014
    ! Added current snow content in the hru (not summed)
    pdvas(71) = water_state_data%sno_hru(j)

    ! Added current soil carbon for first layer
    pdvas(72) = carbon_data%cmup_kgh(j)  ! First soil layer only
    ! Added current soil carbon integrated - aggregating all soil layers
    pdvas(73) = carbon_data%cmtot_kgh(j)

    ! Adding qtile to output.hru write 3/2/2010 gsm
    pdvas(74) = water_flux_data%qtile
    ! Tileno3 - output.hru
    pdvas(75) = nitrogen_data%tileno3(j)
    ! Latno3 - output.hru
    pdvas(76) = nitrogen_data%latno3(j)
    ! Groundwater deep
    pdvas(77) = water_flux_data%gw_qdeep(j)
    pdvas(78) = water_flux_data%latq(j) - water_flux_data%lpndloss - water_flux_data%lwetloss
    ! Phos due to crack flow (tvap)
    pdvas(79) = water_flux_data%vap_tile

    call xmon()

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
        if (control_data%icalen == 0) write (28, 1001) cropname, j, topology_data%subnum(j), &
          topology_data%hruno(j), sb, management_data%nmgt(j), control_data%iida, topology_data%hru_km(j), &
          (pdvs(ii), ii = 1, output_data%itots)
        if (control_data%icalen == 1) write (28, 1002) cropname, j, topology_data%subnum(j), &
          topology_data%hruno(j), sb, management_data%nmgt(j), indices_data%i_mo, icl(control_data%iida), control_data%iyr, topology_data%hru_km(j), &
          (pdvs(ii), ii = 1, output_data%itots)
        1002 format (a4, i5, 1x, a5, a4, i5, 1x, i4, 1x, i2, 1x, i2, 1x, i4, 1x, e10.5, &
          66f10.3, 1x, e10.5, 1x, e10.5, 8e10.3, 3f10.3)

        ! Added for binary files 3/25/09 gsm line below and write (33333
        if (output_data%ia_b == 1) then
          write (33333) j, topology_data%hrugis(j), sb, &
            management_data%nmgt(j), control_data%iida, topology_data%hru_km(j), (pdvs(ii), ii = 1, output_data%itots)
        end if
      else if (control_data%isproj == 1) then
        write (21, 1000) cropname, j, topology_data%subnum(j), topology_data%hruno(j), sb, &
          management_data%nmgt(j), control_data%iida, topology_data%hru_km(j), (pdvs(ii), ii = 1, output_data%itots)
      else if (indices_data%iscen == 1 .and. control_data%isproj == 2) then
        if (control_data%icalen == 0)write (28, 1000) cropname, j, topology_data%subnum(j), topology_data%hruno(j), &
          sb, management_data%nmgt(j), control_data%iida, topology_data%hru_km(j), (pdvs(ii), ii = 1, output_data%itots), control_data%iyr
        if (control_data%icalen == 1)write (28, 1003) cropname, j, topology_data%subnum(j), topology_data%hruno(j), &
          sb, management_data%nmgt(j), indices_data%i_mo, icl(control_data%iida), control_data%iyr, topology_data%hru_km(j), &
          (pdvs(ii), ii = 1, output_data%itots), control_data%iyr
        1003 format(a4, i5, 1x, a5, a4, i5, 1x, i4, 1x, i2, 1x, i2, 1x, i4, 1x, e10.5, 66f10.3, &
          1x, e10.5, 1x, e10.5, 8e10.3, f10.3, 1x, i4)
      end if
    else
      if (indices_data%iscen == 1 .and. control_data%isproj == 0) then
        if (control_data%icalen == 0)write (28, 1000) cropname, j, topology_data%subnum(j), topology_data%hruno(j), &
          sb, management_data%nmgt(j), control_data%iida, topology_data%hru_km(j), (pdvas(ii), ii = 1, topology_data%mhruo)
        if (control_data%icalen == 1)write (28, 1003) cropname, j, topology_data%subnum(j), topology_data%hruno(j), &
          sb, management_data%nmgt(j), indices_data%i_mo, icl(control_data%iida), control_data%iyr, topology_data%hru_km(j), &
          (pdvas(ii), ii = 1, topology_data%mhruo)
        ! Added for binary files 3/25/09 gsm line below and write (33333
        if (output_data%ia_b == 1) then
          write (33333)  j, topology_data%hrugis(j), sb, &
            management_data%nmgt(j), control_data%iida, topology_data%hru_km(j), (pdvas(ii), ii = 1, topology_data%mhruo)
        end if

      else if (control_data%isproj == 1) then
        write (21, 1000) cropname, j, topology_data%subnum(j), topology_data%hruno(j), sb, &
          management_data%nmgt(j), control_data%iida, topology_data%hru_km(j), (pdvas(ii), ii = 1, topology_data%mhruo)
      else if (indices_data%iscen == 1 .and. control_data%isproj == 2) then
        if (control_data%icalen == 0)write (28, 1000) cropname, j, topology_data%subnum(j), topology_data%hruno(j), &
          sb, management_data%nmgt(j), control_data%iida, topology_data%hru_km(j), (pdvas(ii), ii = 1, topology_data%mhruo), control_data%iyr
        if (control_data%icalen == 1)write(28, 1000) cropname, j, topology_data%subnum(j), topology_data%hruno(j), &
          sb, management_data%nmgt(j), indices_data%i_mo, icl(control_data%iida), control_data%iyr, topology_data%hru_km(j), &
          (pdvas(ii), ii = 1, topology_data%mhruo), control_data%iyr
      end if
    end if

    ! Add by zhang
    ! Output carbon related variables
    ! =================================
    if (carbon_data%cswat == 2) then
      if (j == 1) then
        tot_mass = 0.
        tot_cmass = 0.
        tot_nmass = 0.
        tot_lsc = 0.
        tot_lmc = 0.
        tot_hsc = 0.
        tot_hpc = 0.
        tot_bmc = 0.
        tot_pmass = 0.
        tot_solp = 0.
        tot_no3_nh3 =0.
        do k=1, soil_data%sol_nly(j)
          sol_mass = 0.
          if (k == 1) then
            sol_mass = (10) / 1000.* 10000. * soil_data%sol_bd(k, j)* 1000. * &
              (1- soil_data%sol_rock(k, j) / 100.)
          else
            sol_mass = (soil_data%sol_z(k, j) - soil_data%sol_z(k-1, j)) / 1000.* 10000. &
              * soil_data%sol_bd(k, j)* 1000. *	(1- soil_data%sol_rock(k, j) / 100.)
          end if
          sol_cmass = 0.
          sol_cmass = carbon_data%sol_lsc(k, j)+carbon_data%sol_lmc(k, j)+carbon_data%sol_hpc(k, j)+carbon_data%sol_hsc(k, j) &
            +carbon_data%sol_bmc(k, j)
          sol_nmass = 0.
          sol_nmass = carbon_data%sol_lsn(k, j)+carbon_data%sol_lmn(k, j)+carbon_data%sol_hpn(k, j)+carbon_data%sol_hsn(k, j) &
            +carbon_data%sol_bmn(k, j)
          write (98, 9000) control_data%iyr, indices_data%i, k, j, sol_mass, sol_cmass, &
            sol_nmass, carbon_data%sol_ls(k, j), carbon_data%sol_lm(k, j), &
            carbon_data%sol_lsc(k, j), carbon_data%sol_lmc(k, j), carbon_data%sol_hsc(k, j), carbon_data%sol_hpc(k, j), &
            carbon_data%sol_bmc(k, j), carbon_data%sol_lsn(k, j), carbon_data%sol_lmn(k, j), carbon_data%sol_hpn(k, j), &
            carbon_data%sol_hsn(k, j), carbon_data%sol_bmn(k, j), nitrogen_data%sol_no3(k, j), phosphorus_data%sol_fop(k, j), &
            phosphorus_data%sol_orgp(k, j), phosphorus_data%sol_solp(k, j)

          tot_mass = tot_mass + sol_mass
          tot_cmass = tot_cmass + sol_cmass
          tot_nmass = tot_nmass + sol_nmass
          tot_lsc = tot_lsc + carbon_data%sol_lsc(k, j)
          tot_lmc = tot_lmc + carbon_data%sol_lmc(k, j)
          tot_hsc = tot_hsc + carbon_data%sol_hsc(k, j)
          tot_hpc = tot_hpc + carbon_data%sol_hpc(k, j)
          tot_bmc = tot_bmc + carbon_data%sol_bmc(k, j)
          tot_pmass =tot_pmass+ phosphorus_data%sol_orgp(k, j) + phosphorus_data%sol_fop(k, j) &
            +  phosphorus_data%sol_solp(k, j)
          tot_solp = tot_solp + phosphorus_data%sol_solp(k, j)

          tot_no3_nh3 = tot_no3_nh3  + nitrogen_data%sol_no3(k, j) + nitrogen_data%sol_nh3(k, j)
        end do

        write (1001, 9001) control_data%iyr, indices_data%i, j, carbon_data%rsdc_d(j), carbon_data%sedc_d(j), carbon_data%percc_d(j), &
          carbon_data%latc_d(j), carbon_data%emitc_d(j), carbon_data%grainc_d(j), carbon_data%surfqc_d(j), carbon_data%stoverc_d(j), &
          carbon_data%nppc_d(j), carbon_data%foc_d(j), carbon_data%rspc_d(j), tot_mass, tot_cmass, tot_nmass, &
          tot_lsc, tot_lmc, tot_hsc, tot_hpc, tot_bmc, &
          plant_data%bio_ms(j)*0.42, plant_data%rwt(j), tot_no3_nh3, nitrogen_data%wdntl, water_flux_data%etday, carbon_data%tillage_factor(j), &
          (soilwater(ii), ii = 1, 11), (wfsc(ii), ii = 1, 11)
      end if
    end if
    ! Add by zhang
    ! Output carbon related variables
    ! =================================

    return

    1000 format (a4, i5, 1x, a5, a4, i5, 1x, i4, 1x, i4, e10.5, 66f10.3, 1x, e10.5, 1x, e10.5, 8e10.3, 3f10.3, 1x, i4)
    1001 format (a4, i5, 1x, a5, a4, i5, 1x, i4, 1x, i4, e10.5, 66f10.3, 1x, e10.5, 1x, e10.5, 8e10.3, 3f10.3)
    9000 format(i4, i4, i2, i8, 21(f16.3))
    9001 format(i4, i4, i8, 48(f16.3))
  end subroutine hruday
end module swat_hruday_kernel
