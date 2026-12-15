module swat_rchyr_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, hydrology_data, indices_data, output_data, salinity_data, &
    & topology_data
  implicit none
  private
  public :: rchyr
contains

  subroutine rchyr

    !> @brief This subroutine writes the annual reach output to the .rch file
    !!
    !! @param[in] indices_data%i
    !!     current day of simulation (units: julian date)
    !! @param[in] control_data%id1
    !!     first day of simulation in current year (units: julian date)
    !! @param[in] control_data%ilog
    !!     streamflow print code 0 print streamflow in reach 1 print Log10 streamflow in reach
    !! @param[in] output_data%ipdvar(:)
    !!     output variable codes for .rch file
    !! @param[in] control_data%isproj
    !!     special project code: 1 test rewind (run simulation twice)
    !! @param[in] control_data%itotr
    !!     number of output variables printed (.rch)
    !! @param[in] control_data%iyr
    !!     current year of simulation (eg 1980) (units: year)
    !! @param[in] topology_data%mrcho
    !!     maximum number of variables written to reach output file (.rch)
    !! @param[in] hydrology_data%rch_dakm(:)
    !!     total drainage area contributing to flow at the outlet (pour point) of the reach in
    !!     square kilometers (units: km**2)
    !! @param[in] output_data%rchdy(37,:)
    !!     amount of pesticide stored in river bed sediments (units: mg pst)
    !! @param[in] output_data%rchyro(1,:)
    !!     flow into reach during year (units: m^3/s)
    !! @param[in] output_data%rchyro(2,:)
    !!     flow out of reach during year (units: m^3/s)
    !! @param[in] output_data%rchyro(3,:)
    !!     sediment transported into reach during year (units: metric tons)
    !! @param[in] output_data%rchyro(4,:)
    !!     sediment transported out of reach during year (units: metric tons)
    !! @param[in] output_data%rchyro(5,:)
    !!     sediment concentration in outflow during year (units: mg/L)
    !! @param[in] output_data%rchyro(6,:)
    !!     organic N transported into reach during year (units: kg N)
    !! @param[in] output_data%rchyro(7,:)
    !!     organic N transported out of reach during year (units: kg N)
    !! @param[in] output_data%rchyro(8,:)
    !!     organic P transported into reach during year (units: kg P)
    !! @param[in] output_data%rchyro(9,:)
    !!     organic P transported out of reach during year (units: kg P)
    !! @param[in] output_data%rchyro(10,:)
    !!     evaporation from reach during year (units: m^3/s)
    !! @param[in] output_data%rchyro(11,:)
    !!     transmission losses from reach during year (units: m^3/s)
    !! @param[in] output_data%rchyro(12,:)
    !!     conservative metal #1 transported out of reach during year (units: kg)
    !! @param[in] output_data%rchyro(13,:)
    !!     conservative metal #2 transported out of reach during year (units: kg)
    !! @param[in] output_data%rchyro(14,:)
    !!     conservative metal #3 transported out of reach during year (units: kg)
    !! @param[in] output_data%rchyro(15,:)
    !!     nitrate transported into reach during year (units: kg N)
    !! @param[in] output_data%rchyro(16,:)
    !!     nitrate transported out of reach during year (units: kg N)
    !! @param[in] output_data%rchyro(17,:)
    !!     soluble P transported into reach during year (units: kg P)
    !! @param[in] output_data%rchyro(18,:)
    !!     soluble P transported out of reach during year (units: kg P)
    !! @param[in] output_data%rchyro(19,:)
    !!     soluble pesticide transported into reach during year (units: mg pst)
    !! @param[in] output_data%rchyro(20,:)
    !!     soluble pesticide transported out of reach during year (units: mg pst)
    !! @param[in] output_data%rchyro(21,:)
    !!     sorbed pesticide transported into reach during year (units: mg pst)
    !! @param[in] output_data%rchyro(22,:)
    !!     sorbed pesticide transported out of reach during year (units: mg pst)
    !! @param[in] output_data%rchyro(23,:)
    !!     amount of pesticide lost through reactions in reach during year (units: mg pst)
    !! @param[in] output_data%rchyro(24,:)
    !!     amount of pesticide lost through volatilization from reach during year (units: mg pst)
    !! @param[in] output_data%rchyro(25,:)
    !!     amount of pesticide settling out of reach to bed sediment during year (units: mg pst)
    !! @param[in] output_data%rchyro(26,:)
    !!     amount of pesticide resuspended from bed sediment to reach during year (units: mg pst)
    !! @param[in] output_data%rchyro(27,:)
    !!     amount of pesticide diffusing from reach to bed sediment during year (units: mg pst)
    !! @param[in] output_data%rchyro(28,:)
    !!     amount of pesticide in sediment layer lost through reactions during year (units: mg pst)
    !! @param[in] output_data%rchyro(29,:)
    !!     amount of pesticide in sediment layer lost through burial during year (units: mg pst)
    !! @param[in] output_data%rchyro(30,:)
    !!     chlorophyll-a transported into reach during year (units: kg chla)
    !! @param[in] output_data%rchyro(31,:)
    !!     chlorophyll-a transported out of reach during year (units: kg chla)
    !! @param[in] output_data%rchyro(32,:)
    !!     ammonia transported into reach during year (units: kg N)
    !! @param[in] output_data%rchyro(33,:)
    !!     ammonia transported out of reach during year (units: kg N)
    !! @param[in] output_data%rchyro(34,:)
    !!     nitrite transported into reach during year (units: kg N)
    !! @param[in] output_data%rchyro(35,:)
    !!     nitrite transported out of reach during year (units: kg N)
    !! @param[in] output_data%rchyro(36,:)
    !!     CBOD transported into reach during year (units: kg O2)
    !! @param[in] output_data%rchyro(37,:)
    !!     CBOD transported out of reach during year (units: kg O2)
    !! @param[in] output_data%rchyro(38,:)
    !!     dissolved oxygen transported into reach during year (units: kg O2)
    !! @param[in] output_data%rchyro(39,:)
    !!     dissolved oxygen transported out of reach during year (units: kg O2)
    !! @param[in] output_data%rchyro(40,:)
    !!     persistent bacteria transported out of reach during year (units: kg bact)
    !! @param[in] output_data%rchyro(41,:)
    !!     less persistent bacteria transported out of reach during year (units: kg bact)
    !! @param[in] topology_data%subgis(:)
    !!     GIS code printed to output files(output.sub,.rch)
    !! @param[in] topology_data%subtot
    !!     number of subbasins in watershed
    !! @par Local definitions
    !! - control_data%idlast: number of days simulated in year
    !! - ii: counter
    !! - j: (counter) reach number
    !! - pdvar(:): array of default reach output values (units: varies)
    !! - pdvr(:): array of custom reach output values (units: varies)
    !! - srch_av(:): annual reach inflow/outflow (units: varies)
    !! @par Called routines
    !! - Intrinsic: real*8, Log10
    !!

    ! Local variables
    integer(int64) :: ii

    integer(int64) :: j
    real(real64), dimension (topology_data%mrcho) :: pdvar, pdvr
    real(real64), dimension (5) :: srch_av

    control_data%idlast = 0
    control_data%idlast = indices_data%i - (control_data%id1 - 1)

    do j = 1, topology_data%subtot

      ! Calculate annual averages where applicable
      output_data%rchyro(1, j) = output_data%rchyro(1, j) / dfloat(control_data%idlast)
      output_data%rchyro(2, j) = output_data%rchyro(2, j) / dfloat(control_data%idlast)
      output_data%rchyro(5, j) = output_data%rchyro(5, j) / dfloat(control_data%idlast)
      output_data%rchyro(10, j) = output_data%rchyro(10, j) / dfloat(control_data%idlast)
      output_data%rchyro(11, j) = output_data%rchyro(11, j) / dfloat(control_data%idlast)

      ! Take log10 of annual inflow/outflow for graphing
      srch_av = 0.
      srch_av(1) = output_data%rchyro(1, j)
      srch_av(2) = output_data%rchyro(2, j)
      if (control_data%ilog > 0) then
        if (srch_av(1) > 1.) then
          srch_av(1) = log10(srch_av(1))
        else
          srch_av(1) = 0.
        end if
        if (srch_av(2) > 1.) then
          srch_av(2) = log10(srch_av(2))
        else
          srch_av(2) = 0.
        end if
      end if

      ! Yearly averages for salt1, salt2, and salt3 - katrin 3/14/2017
      srch_av(3) = output_data%rchyro(59, j) / real(control_data%idlast)
      srch_av(4) = output_data%rchyro(60, j) / real(control_data%idlast)
      srch_av(5) = output_data%rchyro(61, j) / real(control_data%idlast)

      pdvar = 0.
      pdvr = 0.

      ! Assign yearly values
      pdvar(1) = srch_av(1)  ! Flow in (m^3/s)
      pdvar(2) = srch_av(2)  ! Flow out (m^3/s)
      pdvar(3) = output_data%rchyro(10, j)  ! Evaporation (m^3/s)
      pdvar(4) = output_data%rchyro(11, j)  ! Tloss (m^3/s)
      pdvar(5) = output_data%rchyro(3, j)  ! Sed in (metric tons)
      pdvar(6) = output_data%rchyro(4, j)  ! Sed out (met tons)
      pdvar(7) = output_data%rchyro(5, j)  ! Sed conc (mg/L)
      pdvar(8) = output_data%rchyro(6, j)  ! OrgN in (kg N)
      pdvar(9) = output_data%rchyro(7, j)  ! OrgN out (kg N)
      pdvar(10) = output_data%rchyro(8, j)  ! OrgP in (kg P)
      pdvar(11) = output_data%rchyro(9, j)  ! OrgP out (kg P)
      pdvar(12) = output_data%rchyro(15, j)  ! NO3 in (kg N)
      pdvar(13) = output_data%rchyro(16, j)  ! NO3 out (kg N)
      pdvar(14) = output_data%rchyro(32, j)  ! NH4 in (kg)
      pdvar(15) = output_data%rchyro(33, j)  ! NH4 out (kg)
      pdvar(16) = output_data%rchyro(34, j)  ! NO2 in (kg)
      pdvar(17) = output_data%rchyro(35, j)  ! NO2 out (kg)
      pdvar(18) = output_data%rchyro(17, j)  ! SolP in (kg P)
      pdvar(19) = output_data%rchyro(18, j)  ! SolP out (kg P)
      pdvar(20) = output_data%rchyro(30, j)  ! Algae in (kg)
      pdvar(21) = output_data%rchyro(31, j)  ! Algae out (kg)
      pdvar(22) = output_data%rchyro(36, j)  ! CBOD in (kg)
      pdvar(23) = output_data%rchyro(37, j)  ! CBOD out (kg)
      pdvar(24) = output_data%rchyro(38, j)  ! Dis O2 in (kg)
      pdvar(25) = output_data%rchyro(39, j)  ! Dis O2 out (kg)
      pdvar(26) = output_data%rchyro(19, j)  ! Solpst in (mg pst)
      pdvar(27) = output_data%rchyro(20, j)  ! Solpst out (mg pst)
      pdvar(28) = output_data%rchyro(21, j)  ! Srbpst in (mg pst)
      pdvar(29) = output_data%rchyro(22, j)  ! Srbpst out (mg pst)
      pdvar(30) = output_data%rchyro(23, j)  ! Reacted pst (mg pst)
      pdvar(31) = output_data%rchyro(24, j)  ! Volatilized pst (mg)
      pdvar(32) = output_data%rchyro(25, j)  ! Pst settling (mg pst)
      pdvar(33) = output_data%rchyro(26, j)  ! Pst resuspension (mg)
      pdvar(34) = output_data%rchyro(27, j)  ! Pst diffuse to sed mg
      pdvar(35) = output_data%rchyro(28, j)  ! React pst/sed (mg)
      pdvar(36) = output_data%rchyro(29, j)  ! Pst bury (mg)
      pdvar(37) = output_data%rchdy(37, j)  ! Pst in rivbed sed mg
      pdvar(38) = output_data%rchyro(40, j)  ! P bact out
      pdvar(39) = output_data%rchyro(41, j)  ! Lessp bact out
      pdvar(40) = output_data%rchyro(12, j)  ! Metal #1
      pdvar(41) = output_data%rchyro(13, j)  ! Metal #2
      pdvar(42) = output_data%rchyro(14, j)  ! Metal #3
      ! Added for Total N (org N + no3 + no2 + nh4 outs) to output.rch gsm 10/17/2011
      pdvar(43) = output_data%rchyro(7, j)+ output_data%rchyro(16, j) + output_data%rchyro(35, j) + &
        output_data%rchyro(33, j)  ! Total N
      ! Added for Total P (org P + sol p outs)to output.rch gsm 10/17/2011
      pdvar(44) = output_data%rchyro(9, j) + output_data%rchyro(18, j)  ! Total P
      ! Added NO3 Concentration to output.rch (for daily only) gsm 10/26/2011
      pdvar(45) = 0.
      pdvar(46) = 0.

      ! Salt - srini
      do ii=1, 10
        pdvar(46+ii) = output_data%rchyro(58+ii, j)
      end do

      ! Salt sar and ec - katrin

      if (srch_av(2) > .00001 .and. srch_av(3) > 0 .and. &
        srch_av(4) > 0 .and. srch_av(5) > 0) then
        pdvar(57) = (srch_av(5) / (srch_av(2) * 86.4) / 23) / &
          sqrt(.5 * ((srch_av(3) / (srch_av(2) * 86.4) / 20.039) &
          + (srch_av(4) / (srch_av(2) * 86.4) / 12.1525)))
      else
        pdvar(57) = 0.
      end if

      if (srch_av(2) > .00001 .and. output_data%rchyro(58 + salinity_data%salt_num, j) > 0) then
        pdvar(58) = salinity_data%ec_slp * ((output_data%rchyro(58 + salinity_data%salt_num, j) / &
          real(control_data%idlast)) / (srch_av(2) * 86.4)) + salinity_data%ec_int
      else
        pdvar(58) = 0.
      end if

      if (output_data%ipdvar(1) > 0) then
        do ii = 1, control_data%itotr
          pdvr(ii) = pdvar(output_data%ipdvar(ii))
        end do
        if (indices_data%iscen == 1 .and. control_data%isproj == 0 .or. control_data%isproj == 3) then
          write (7, 5000) j, topology_data%subgis(j), control_data%iyr, hydrology_data%rch_dakm(j), &
            (pdvr(ii), ii = 1, control_data%itotr)
        else if (control_data%isproj == 1) then
          write (20, 5000) j, topology_data%subgis(j), control_data%iyr, hydrology_data%rch_dakm(j), &
            (pdvr(ii), ii = 1, control_data%itotr)
        else if (indices_data%iscen == 1 .and. control_data%isproj == 2) then
          write (7, 6000) j, topology_data%subgis(j), control_data%iyr, hydrology_data%rch_dakm(j), &
            (pdvr(ii), ii = 1, control_data%itotr), control_data%iyr
        end if
      else
        ! Increase to 44 in loops below from 42 gsm 10/17/2011
        ! Increase to 54 in loops below from 44 srini - salt 2/4/2017
        if (indices_data%iscen == 1 .and. control_data%isproj == 0) then
          write (7, 5000) j, topology_data%subgis(j), control_data%iyr, hydrology_data%rch_dakm(j), &
            (pdvar(ii), ii = 1, 55)
        else if (control_data%isproj == 1) then
          write (20, 5000) j, topology_data%subgis(j), control_data%iyr, hydrology_data%rch_dakm(j), &
            (pdvar(ii), ii = 1, 55)
        else if (indices_data%iscen == 1 .and. control_data%isproj == 2) then
          write (7, 6000) j, topology_data%subgis(j), control_data%iyr, hydrology_data%rch_dakm(j), &
            (pdvar(ii), ii = 1, 55), control_data%iyr

        end if
      end if
    end do

    return
    5000 format ('REACH ', i4, 1x, i8, 1x, i5, 59e12.4)
    6000 format ('REACH ', i4, 1x, i8, 1x, i5, 59e12.4, 1x, i4)
  end subroutine rchyr
end module swat_rchyr_kernel
