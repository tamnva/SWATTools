module swat_rchday_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_icl_kernel, only: icl
  use swat_xmon_kernel, only: xmon
  use parm, only: control_data, hydrology_data, indices_data, output_data, salinity_data, &
    & topology_data
  implicit none
  private
  public :: rchday
contains

  subroutine rchday

    !> @brief This subroutine writes the daily reach output to the .rch file
    !!
    !! @param[in] control_data%iida
    !!     current day of simulation (units: julian date)
    !! @param[in] control_data%ilog
    !!     streamflow print code 0 print streamflow in reach 1 print Log10 streamflow in reach
    !! @param[in] output_data%ipdvar(:)
    !!     output variable codes for .rch file
    !! @param[in] control_data%isproj
    !!     special project code: 1 test rewind (run simulation twice)
    !! @param[in] control_data%itotr
    !!     number of output variables printed (.rch)
    !! @param[in] topology_data%mrcho
    !!     maximum number of variables written to reach output file (.rch)
    !! @param[in] hydrology_data%rch_dakm(:)
    !!     total drainage area contributing to flow at the outlet (pour point) of the reach in
    !!     square kilometers (units: km**2)
    !! @param[in] output_data%rchdy(1,:)
    !!     flow into reach on day (units: m^3/s)
    !! @param[in] output_data%rchdy(2,:)
    !!     flow out of reach on day (units: m^3/s)
    !! @param[in] output_data%rchdy(3,:)
    !!     evaporation from reach on day (units: m^3/s)
    !! @param[in] output_data%rchdy(4,:)
    !!     transmission losses from reach on day (units: m^3/s)
    !! @param[in] output_data%rchdy(5,:)
    !!     sediment transported into reach on day (units: metric tons)
    !! @param[in] output_data%rchdy(6,:)
    !!     sediment transported out of reach on day (units: metric tons)
    !! @param[in] output_data%rchdy(7,:)
    !!     sediment concentration in outflow (units: mg/L)
    !! @param[in] output_data%rchdy(8,:)
    !!     organic N transported into reach on day (units: kg N)
    !! @param[in] output_data%rchdy(9,:)
    !!     organic N transported out of reach on day (units: kg N)
    !! @param[in] output_data%rchdy(10,:)
    !!     organic P transported into reach on day (units: kg P)
    !! @param[in] output_data%rchdy(11,:)
    !!     organic P transported out of reach on day (units: kg P)
    !! @param[in] output_data%rchdy(12,:)
    !!     nitrate transported into reach on day (units: kg N)
    !! @param[in] output_data%rchdy(13,:)
    !!     nitrate transported out of reach on day (units: kg N)
    !! @param[in] output_data%rchdy(14,:)
    !!     ammonia transported into reach on day (units: kg N)
    !! @param[in] output_data%rchdy(15,:)
    !!     ammonia transported out of reach on day (units: kg N)
    !! @param[in] output_data%rchdy(16,:)
    !!     nitrite transported into reach on day (units: kg N)
    !! @param[in] output_data%rchdy(17,:)
    !!     nitrite transported out of reach on day (units: kg N)
    !! @param[in] output_data%rchdy(18,:)
    !!     soluble P transported into reach on day (units: kg P)
    !! @param[in] output_data%rchdy(19,:)
    !!     soluble P transported out of reach on day (units: kg P)
    !! @param[in] output_data%rchdy(20,:)
    !!     chlorophyll-a transported into reach on day (units: kg chla)
    !! @param[in] output_data%rchdy(21,:)
    !!     chlorophyll-a transported out of reach on day (units: kg chla)
    !! @param[in] output_data%rchdy(22,:)
    !!     CBOD transported into reach on day (units: kg O2)
    !! @param[in] output_data%rchdy(23,:)
    !!     CBOD transported out of reach on day (units: kg O2)
    !! @param[in] output_data%rchdy(24,:)
    !!     dissolved oxygen transported into reach on day (units: kg O2)
    !! @param[in] output_data%rchdy(25,:)
    !!     dissolved oxygen transported out of reach on day (units: kg O2)
    !! @param[in] output_data%rchdy(26,:)
    !!     soluble pesticide transported into reach on day (units: mg pst)
    !! @param[in] output_data%rchdy(27,:)
    !!     soluble pesticide transported out of reach on day (units: mg pst)
    !! @param[in] output_data%rchdy(28,:)
    !!     sorbed pesticide transported into reach on day (units: mg pst)
    !! @param[in] output_data%rchdy(29,:)
    !!     sorbed pesticide transported out of reach on day (units: mg pst)
    !! @param[in] output_data%rchdy(30,:)
    !!     amount of pesticide lost through reactions in reach on day (units: mg pst)
    !! @param[in] output_data%rchdy(31,:)
    !!     amount of pesticide lost through volatilization from reach on day (units: mg pst)
    !! @param[in] output_data%rchdy(32,:)
    !!     amount of pesticide settling out of reach to bed sediment on day (units: mg pst)
    !! @param[in] output_data%rchdy(33,:)
    !!     amount of pesticide resuspended from bed sediment to reach on day (units: mg pst)
    !! @param[in] output_data%rchdy(34,:)
    !!     amount of pesticide diffusing from reach to bed sediment on day (units: mg pst)
    !! @param[in] output_data%rchdy(35,:)
    !!     amount of pesticide in sediment layer lost through reactions on day (units: mg pst)
    !! @param[in] output_data%rchdy(36,:)
    !!     amount of pesticide in sediment layer lost through burial on day (units: mg pst)
    !! @param[in] output_data%rchdy(37,:)
    !!     amount of pesticide stored in river bed sediments (units: mg pst)
    !! @param[in] output_data%rchdy(38,:)
    !!     persistent bacteria transported out of reach on day (units: kg bact)
    !! @param[in] output_data%rchdy(39,:)
    !!     less persistent bacteria transported out of reach on day (units: kg bact)
    !! @param[in] output_data%rchdy(40,:)
    !!     amount of conservative metal #1 transported out of reach on day (units: kg)
    !! @param[in] output_data%rchdy(41,:)
    !!     amount of conservative metal #2 transported out of reach on day (units: kg)
    !! @param[in] output_data%rchdy(42,:)
    !!     amount of conservative metal #3 transported out of reach on day (units: kg)
    !! @param[in] rchday(43,:)
    !!     Total N (org N + no3 + no2 + nh4 outs) (units: kg)
    !! @param[in] rchday(44,:)
    !!     Total P (org P + sol p outs) (units: kg)
    !! @param[in] rchday(45-54,:)
    !!     Salt 1-10 Srini (units: kg)
    !! @param[in] topology_data%subgis(:)
    !!     GIS code printed to output files(output.sub,.rch)
    !! @param[in] topology_data%subtot
    !!     number of subbasins in watershed
    !! @par Local definitions
    !! - ii: counter
    !! - j: counter (reach number)
    !! - pdvar(:): array of default reach output values (units: varies)
    !! - pdvr(:): array of custom reach output values (units: varies)
    !! - srch_av(:): daily flow values for reach (units: varies)
    !! @par Called routines
    !! - Intrinsic: Log10
    !!

    ! Local variables
    integer(int64) :: ii, kk

    integer(int64) :: j
    real(real64), dimension (topology_data%mrcho) :: pdvar, pdvr
    real(real64), dimension (2) :: srch_av

    do j = 1, topology_data%subtot

      ! Take log10 of daily flow for graphing
      srch_av = 0.
      srch_av(1) = output_data%rchdy(1, j)
      srch_av(2) = output_data%rchdy(2, j)

      ! Take log10 of daily flow for graphing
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
      pdvar = 0.
      pdvr = 0.

      ! Assign daily values
      pdvar(1) = srch_av(1)  ! Flow in (m^3/s)
      pdvar(2) = srch_av(2)  ! Flow out (m^3/s)
      pdvar(3) = output_data%rchdy(3, j)  ! Evaporation (m^3/s)
      pdvar(4) = output_data%rchdy(4, j)  ! Tloss (m^3/s)
      pdvar(5) = output_data%rchdy(5, j)  ! Sed in (metric tons)
      pdvar(6) = output_data%rchdy(6, j)  ! Sed out (met tons)
      pdvar(7) = output_data%rchdy(7, j)  ! Sed conc (mg/L)
      pdvar(8) = output_data%rchdy(8, j)  ! OrgN in (kg N)
      pdvar(9) = output_data%rchdy(9, j)  ! OrgN out (kg N)
      pdvar(10) = output_data%rchdy(10, j)  ! OrgP in (kg P)
      pdvar(11) = output_data%rchdy(11, j)  ! OrgP out (kg P)
      pdvar(12) = output_data%rchdy(12, j)  ! NO3 in (kg N)
      pdvar(13) = output_data%rchdy(13, j)  ! NO3 out (kg N)
      pdvar(14) = output_data%rchdy(14, j)  ! NH4 in (kg)
      pdvar(15) = output_data%rchdy(15, j)  ! NH4 out (kg)
      pdvar(16) = output_data%rchdy(16, j)  ! NO2 in (kg)
      pdvar(17) = output_data%rchdy(17, j)  ! NO2 out (kg)
      pdvar(18) = output_data%rchdy(18, j)  ! SolP in (kg P)
      pdvar(19) = output_data%rchdy(19, j)  ! SolP out (kg P)
      pdvar(20) = output_data%rchdy(20, j)  ! Algae in (kg)
      pdvar(21) = output_data%rchdy(21, j)  ! Algae out (kg)
      pdvar(22) = output_data%rchdy(22, j)  ! CBOD in (kg)
      pdvar(23) = output_data%rchdy(23, j)  ! CBOD out (kg)
      pdvar(24) = output_data%rchdy(24, j)  ! Dis O2 in (kg)
      pdvar(25) = output_data%rchdy(25, j)  ! Dis O2 out (kg)
      pdvar(26) = output_data%rchdy(26, j)  ! Solpst in (mg pst)
      pdvar(27) = output_data%rchdy(27, j)  ! Solpst out (mg pst)
      pdvar(28) = output_data%rchdy(28, j)  ! Srbpst in (mg pst)
      pdvar(29) = output_data%rchdy(29, j)  ! Srbpst out (mg pst)
      pdvar(30) = output_data%rchdy(30, j)  ! Reacted pst (mg pst)
      pdvar(31) = output_data%rchdy(31, j)  ! Volatilized pst (mg)
      pdvar(32) = output_data%rchdy(32, j)  ! Pst settling (mg pst)
      pdvar(33) = output_data%rchdy(33, j)  ! Pst resuspension (mg)
      pdvar(34) = output_data%rchdy(34, j)  ! Pst diffuse to sed mg
      pdvar(35) = output_data%rchdy(35, j)  ! React pst/sed (mg)
      pdvar(36) = output_data%rchdy(36, j)  ! Pst bury (mg)
      pdvar(37) = output_data%rchdy(37, j)  ! Pst in rivbed sed mg
      pdvar(38) = output_data%rchdy(38, j)  ! P bact out
      pdvar(39) = output_data%rchdy(39, j)  ! Lessp bact out
      pdvar(40) = output_data%rchdy(40, j)  ! Metal #1
      pdvar(41) = output_data%rchdy(41, j)  ! Metal #2
      pdvar(42) = output_data%rchdy(42, j)  ! Metal #3
      ! Added for Total N (org N + no3 + no2 + nh4 outs) to output.rch gsm 10/17/2011
      pdvar(43) = output_data%rchdy(9, j)+ output_data%rchdy(13, j) + output_data%rchdy(17, j) + output_data%rchdy(15, j)  ! Total N
      ! Added for Total P (org P + sol p outs)to output.rch gsm 10/17/2011
      pdvar(44) = output_data%rchdy(11, j) + output_data%rchdy(19, j)  ! Total P
      ! Added for NO3 Concentration to output.rch (daily only) gsm 10/26/2011
      if (srch_av(2) > .001) then
        pdvar(45) = output_data%rchdy(13, j) / (srch_av(2)* 86.4)  ! NO3 Concentration
      else
        pdvar(45) = 0.
      end if
      pdvar(46) = output_data%rchdy(60, j)  ! Water temperature deg c

      ! Salt - srini
      do kk=1, 10
        pdvar(46+kk) = output_data%rchdy(60+kk, j)  ! Salt1
      end do

      ! Salt sar and ec - katrin

      if (srch_av(2) > .00001 .and. output_data%rchdy(61, j) > 0 .and. &
        output_data%rchdy(62, j) > 0 .and. output_data%rchdy(63, j) > 0) then
        pdvar(57) = (output_data%rchdy(63, j) / (srch_av(2) * 86.4) / 23) / sqrt(.5 &
          * ((output_data%rchdy(61, j) / (srch_av(2) * 86.4) / 20.039) &
          + (output_data%rchdy(62, j) / (srch_av(2) * 86.4) / 12.1525)))
      else
        pdvar(57) = 0.
      end if

      if (srch_av(2) > .00001 .and. output_data%rchdy(60 + salinity_data%salt_num, j) > 0) then
        pdvar(58) = salinity_data%ec_slp * (output_data%rchdy(60 + salinity_data%salt_num, j) / &
          (srch_av(2) * 86.4)) + salinity_data%ec_int
      else
        pdvar(58) = 0.
      end if

      ! Compute month and day given julian day
      call xmon()

      if (control_data%ievent==1.and.output_data%iprint==3) then
        ! Print out subdaily reach output in output.rch
        if (output_data%ipdvar(1) > 0) then
          do kk=1, control_data%nstep
            do ii = 1, control_data%itotr
              pdvr(ii) = hydrology_data%rchhr(output_data%ipdvar(ii), j, kk)
            end do
            if (indices_data%iscen == 1 .and. control_data%isproj == 0) then
              write (7, 5001) j, topology_data%subgis(j), control_data%iida, kk, hydrology_data%rch_dakm(j), &
                (pdvr(ii), ii = 1, control_data%itotr)
            end if
          end do
        else
          if (indices_data%iscen == 1 .and. control_data%isproj == 0) then
            do kk=1, control_data%nstep
              write (7, 5001) j, topology_data%subgis(j), control_data%iida, kk, hydrology_data%rch_dakm(j), &
                (hydrology_data%rchhr(ii, j, kk), ii = 1, 7)
            end do
          end if
        end if
      else
        if (output_data%ipdvar(1) > 0) then
          do ii = 1, control_data%itotr
            pdvr(ii) = pdvar(output_data%ipdvar(ii))
          end do
          if (indices_data%iscen == 1 .and. control_data%isproj == 0 .or. control_data%isproj == 3) then
            if (control_data%icalen == 0) write (7, 5000) j, topology_data%subgis(j), control_data%iida, &
              hydrology_data%rch_dakm(j), (pdvr(ii), ii = 1, control_data%itotr)
            if (control_data%icalen == 1)write (7, 5002) j, topology_data%subgis(j), indices_data%i_mo, icl(control_data%iida), &
              control_data%iyr, hydrology_data%rch_dakm(j), (pdvr(ii), ii = 1, control_data%itotr)
            ! Added for binary files 3/25/09 gsm line below and write (77777
            if (output_data%ia_b == 1) then
              write (77777) j, topology_data%subgis(j), control_data%iida, hydrology_data%rch_dakm(j), &
                (pdvr(ii), ii = 1, control_data%itotr)
            end if
          else if (control_data%isproj == 1) then
            write (20, 5000) j, topology_data%subgis(j), control_data%iida, hydrology_data%rch_dakm(j), &
              (pdvr(ii), ii = 1, control_data%itotr)
          else if (indices_data%iscen == 1 .and. control_data%isproj == 2) then
            if (control_data%icalen == 0)write (7, 6000) j, topology_data%subgis(j), control_data%iida, hydrology_data%rch_dakm(j), &
              (pdvr(ii), ii = 1, control_data%itotr), control_data%iyr
            if (control_data%icalen == 1) write (7, 6002) j, topology_data%subgis(j), indices_data%i_mo, icl(control_data%iida), &
              control_data%iyr, hydrology_data%rch_dakm(j), (pdvr(ii), ii = 1, control_data%itotr), control_data%iyr
          end if
        else

          ! Increase to 45 in loops below from 42 gsm 10/26/2011
          ! Increase to 55 in loops below from 45 srini 2/4/2017 for salt printing
          if (indices_data%iscen == 1 .and. control_data%isproj == 0) then
            if (control_data%icalen == 0)write(7, 5000) j, topology_data%subgis(j), control_data%iida, hydrology_data%rch_dakm(j), &
              (pdvar(ii), ii = 1, 57)
            if (control_data%icalen == 1) write (7, 5002) j, topology_data%subgis(j), indices_data%i_mo, icl(control_data%iida), &
              control_data%iyr, hydrology_data%rch_dakm(j), (pdvar(ii), ii = 1, 57)

            ! Added for binary files 3/25/09 gsm line below and write (77777
            if (output_data%ia_b == 1) then
              write (77777) j, topology_data%subgis(j), control_data%iida, hydrology_data%rch_dakm(j), &
                (pdvr(ii), ii = 1, control_data%itotr)
            end if

          else if (control_data%isproj == 1) then
            write (20, 5000) j, topology_data%subgis(j), control_data%iida, hydrology_data%rch_dakm(j), &
              (pdvar(ii), ii = 1, 57)
          else if (indices_data%iscen == 1 .and. control_data%isproj == 2) then
            if (control_data%icalen == 0)write(7, 6000) j, topology_data%subgis(j), control_data%iida, hydrology_data%rch_dakm(j), &
              (pdvar(ii), ii = 1, 57), control_data%iyr
            if (control_data%icalen == 1) write (7, 6002) j, topology_data%subgis(j), indices_data%i_mo, icl(control_data%iida), &
              control_data%iyr, hydrology_data%rch_dakm(j), (pdvar(ii), ii = 1, 57)
          end if
        end if
      end if
    end do
    return

    5000 format ('REACH ', i4, 1x, i8, 1x, i5, 59e12.4)
    5001 format ('REACH ', i4, 1x, i8, 1x, i5, 1x, i5, 59e12.4)
    5002 format ('REACH ', i4, 1x, i8, 2x, i2, 1x, i2, 1x, i4, 1x, 59e12.4)
    6000 format ('REACH ', i4, 1x, i8, 1x, i5, 59e12.4, 1x, i4)
    6002 format ('REACH ', i4, 1x, i8, 1x, i2, 1x, i2, 1x, i4, 1x, 59e12.4, 1x, i4)
  end subroutine rchday
end module swat_rchday_kernel
