module swat_rchmon_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, hydrology_data, indices_data, output_data, salinity_data, &
    & topology_data
  implicit none
  private
  public :: rchmon
contains

  subroutine rchmon(mdays)

    !> @brief This subroutine writes the monthly reach output to the .rch file
    !!
    !! @param[in] control_data%ilog
    !!     streamflow print code 0 print streamflow in reach 1 print Log10 streamflow in reach
    !! @param[in] output_data%ipdvar(:)
    !!     output variable codes for .rch file
    !! @param[in] control_data%isproj
    !!     special project code: 1 test rewind (run simulation twice)
    !! @param[in] control_data%itotr
    !!     number of output variables printed (.rch)
    !! @param[in] control_data%mo_chk
    !!     month for current day of simulation
    !! @param[in] topology_data%mrcho
    !!     maximum number of variables written to reach output file (.rch)
    !! @param[in] hydrology_data%rch_dakm(:)
    !!     total drainage area contributing to flow at the outlet (pour point) of the reach in
    !!     square kilometers (units: km**2)
    !! @param[in] output_data%rchdy(37,:)
    !!     amount of pesticide stored in river bed sediments (units: mg pst)
    !! @param[in] output_data%rchmono(1,:)
    !!     flow into reach during month (units: m^3/s)
    !! @param[in] output_data%rchmono(2,:)
    !!     flow out of reach during month (units: m^3/s)
    !! @param[in] output_data%rchmono(3,:)
    !!     sediment transported into reach during month (units: metric tons)
    !! @param[in] output_data%rchmono(4,:)
    !!     sediment transported out of reach during month (units: metric tons)
    !! @param[in] output_data%rchmono(5,:)
    !!     sediment concentration in outflow during month (units: mg/L)
    !! @param[in] output_data%rchmono(6,:)
    !!     organic N transported into reach during month (units: kg N)
    !! @param[in] output_data%rchmono(7,:)
    !!     organic N transported out of reach during month (units: kg N)
    !! @param[in] output_data%rchmono(8,:)
    !!     organic P transported into reach during month (units: kg P)
    !! @param[in] output_data%rchmono(9,:)
    !!     organic P transported out of reach during month (units: kg P)
    !! @param[in] output_data%rchmono(10,:)
    !!     evaporation from reach during month (units: m^3/s)
    !! @param[in] output_data%rchmono(11,:)
    !!     transmission losses from reach during month (units: m^3/s)
    !! @param[in] output_data%rchmono(12,:)
    !!     conservative metal #1 transported out of reach during month (units: kg)
    !! @param[in] output_data%rchmono(13,:)
    !!     conservative metal #2 transported out of reach during month (units: kg)
    !! @param[in] output_data%rchmono(14,:)
    !!     conservative metal #3 transported out of reach during month (units: kg)
    !! @param[in] output_data%rchmono(15,:)
    !!     nitrate transported into reach during month (units: kg N)
    !! @param[in] output_data%rchmono(16,:)
    !!     nitrate transported out of reach during month (units: kg N)
    !! @param[in] output_data%rchmono(17,:)
    !!     soluble P transported into reach during month (units: kg P)
    !! @param[in] output_data%rchmono(18,:)
    !!     soluble P transported out of reach during month (units: kg P)
    !! @param[in] output_data%rchmono(19,:)
    !!     soluble pesticide transported into reach during month (units: mg pst)
    !! @param[in] output_data%rchmono(20,:)
    !!     soluble pesticide transported out of reach during month (units: mg pst)
    !! @param[in] output_data%rchmono(21,:)
    !!     sorbed pesticide transported into reach during month (units: mg pst)
    !! @param[in] output_data%rchmono(22,:)
    !!     sorbed pesticide transported out of reach during month (units: mg pst)
    !! @param[in] output_data%rchmono(23,:)
    !!     amount of pesticide lost through reactions in reach during month (units: mg pst)
    !! @param[in] output_data%rchmono(24,:)
    !!     amount of pesticide lost through volatilization from reach during month (units: mg pst)
    !! @param[in] output_data%rchmono(25,:)
    !!     amount of pesticide settling out of reach to bed sediment during month (units: mg pst)
    !! @param[in] output_data%rchmono(26,:)
    !!     amount of pesticide resuspended from bed sediment to reach during month (units: mg pst)
    !! @param[in] output_data%rchmono(27,:)
    !!     amount of pesticide diffusing from reach to bed sediment during month (units: mg pst)
    !! @param[in] output_data%rchmono(28,:)
    !!     amount of pesticide in sediment layer lost through reactions during month (units: mg pst)
    !! @param[in] output_data%rchmono(29,:)
    !!     amount of pesticide in sediment layer lost through burial during month (units: mg pst)
    !! @param[in] output_data%rchmono(30,:)
    !!     chlorophyll-a transported into reach during month (units: kg chla)
    !! @param[in] output_data%rchmono(31,:)
    !!     chlorophyll-a transported out of reach during month (units: kg chla)
    !! @param[in] output_data%rchmono(32,:)
    !!     ammonia transported into reach during month (units: kg N)
    !! @param[in] output_data%rchmono(33,:)
    !!     ammonia transported out of reach during month (units: kg N)
    !! @param[in] output_data%rchmono(34,:)
    !!     nitrite transported into reach during month (units: kg N)
    !! @param[in] output_data%rchmono(35,:)
    !!     nitrite transported out of reach during month (units: kg N)
    !! @param[in] output_data%rchmono(36,:)
    !!     CBOD transported into reach during month (units: kg O2)
    !! @param[in] output_data%rchmono(37,:)
    !!     CBOD transported out of reach during month (units: kg O2)
    !! @param[in] output_data%rchmono(38,:)
    !!     dissolved oxygen transported into reach during month (units: kg O2)
    !! @param[in] output_data%rchmono(39,:)
    !!     dissolved oxygen transported out of reach during month (units: kg O2)
    !! @param[in] output_data%rchmono(40,:)
    !!     persistent bacteria transported out of reach during month (units: kg bact)
    !! @param[in] output_data%rchmono(41,:)
    !!     less persistent bacteria transported out of reach during month (units: kg bact)
    !! @param[in] output_data%rchmono(43,:)
    !!     Total N (org N + no3 + no2 + nh4 outs) (units: kg)
    !! @param[in] output_data%rchmono(44,:)
    !!     Total P (org P + sol p outs) (units: kg)
    !! @param[in] topology_data%subgis(:)
    !!     GIS code printed to output files(output.sub,.rch)
    !! @param[in] topology_data%subtot
    !!     number of subbasins in watershed
    !! @par Local definitions
    !! - ii: counter
    !! - j: counter (reach number)
    !! - mdays: number of days simulated in month
    !! - pdvar(:): array of default reach output values (units: varies)
    !! - pdvr(:): array of custom reach output values (units: varies)
    !! - srch_av(:): array storing average monthly values for reach output data (units: varies)
    !! @par Called routines
    !! - Intrinsic: real*8, Log10
    !!

    ! Input variables
    integer(int64), intent (in) :: mdays

    ! Local variables
    integer(int64) :: ii

    integer(int64) :: j
    real(real64), dimension (topology_data%mrcho) :: pdvar, pdvr
    real(real64), dimension (14) :: srch_av

    do j = 1, topology_data%subtot

      ! Calculate monthly averages where applicable
      srch_av = 0.
      srch_av(1) = output_data%rchmono(1, j) / dfloat(mdays)
      srch_av(2) = output_data%rchmono(2, j) / dfloat(mdays)
      ! Take log10 of monthly flow for graphing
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
      srch_av(5) = output_data%rchmono(5, j) / dfloat(mdays)
      srch_av(10) = output_data%rchmono(10, j) / dfloat(mdays)
      srch_av(11) = output_data%rchmono(11, j) / dfloat(mdays)
      ! Monthly averages for salt1, salt2, and salt3 - katrin 3/14/2017
      srch_av(12) = output_data%rchmono(59, j) / real(mdays)
      srch_av(13) = output_data%rchmono(60, j) / real(mdays)
      srch_av(14) = output_data%rchmono(61, j) / real(mdays)

      pdvar = 0.
      pdvr = 0.

      ! Assign monthly values
      pdvar(1) = srch_av(1)  ! Flow in (m^3/s)
      pdvar(2) = srch_av(2)  ! Flow out (m^3/s)
      pdvar(3) = srch_av(10)  ! Evaporation (m^3/s)
      pdvar(4) = srch_av(11)  ! Tloss (m^3/s)
      pdvar(5) = output_data%rchmono(3, j)  ! Sed in (metric tons)
      pdvar(6) = output_data%rchmono(4, j)  ! Sed out (met tons)
      pdvar(7) = srch_av(5)  ! Sed conc (mg/L)
      pdvar(8) = output_data%rchmono(6, j)  ! OrgN in (kg N)
      pdvar(9) = output_data%rchmono(7, j)  ! OrgN out (kg N)
      pdvar(10) = output_data%rchmono(8, j)  ! OrgP in (kg P)
      pdvar(11) = output_data%rchmono(9, j)  ! OrgP out (kg P)
      pdvar(12) = output_data%rchmono(15, j)  ! NO3 in (kg N)
      pdvar(13) = output_data%rchmono(16, j)  ! NO3 out (kg N)
      pdvar(14) = output_data%rchmono(32, j)  ! NH4 in (kg)
      pdvar(15) = output_data%rchmono(33, j)  ! NH4 out (kg)
      pdvar(16) = output_data%rchmono(34, j)  ! NO2 in (kg)
      pdvar(17) = output_data%rchmono(35, j)  ! NO2 out (kg)
      pdvar(18) = output_data%rchmono(17, j)  ! SolP in (kg P)
      pdvar(19) = output_data%rchmono(18, j)  ! SolP out (kg P)
      pdvar(20) = output_data%rchmono(30, j)  ! Algae in (kg)
      pdvar(21) = output_data%rchmono(31, j)  ! Algae out (kg)
      pdvar(22) = output_data%rchmono(36, j)  ! CBOD in (kg)
      pdvar(23) = output_data%rchmono(37, j)  ! CBOD out (kg)
      pdvar(24) = output_data%rchmono(38, j)  ! Dis O2 in (kg)
      pdvar(25) = output_data%rchmono(39, j)  ! Dis O2 out (kg)
      pdvar(26) = output_data%rchmono(19, j)  ! Solpst in (mg pst)
      pdvar(27) = output_data%rchmono(20, j)  ! Solpst out (mg pst)
      pdvar(28) = output_data%rchmono(21, j)  ! Srbpst in (mg pst)
      pdvar(29) = output_data%rchmono(22, j)  ! Srbpst out (mg pst)
      pdvar(30) = output_data%rchmono(23, j)  ! Reacted pst (mg pst)
      pdvar(31) = output_data%rchmono(24, j)  ! Volatilized pst (mg)
      pdvar(32) = output_data%rchmono(25, j)  ! Pst settling (mg pst)
      pdvar(33) = output_data%rchmono(26, j)  ! Pst resuspension (mg)
      pdvar(34) = output_data%rchmono(27, j)  ! Pst diffuse to sed mg
      pdvar(35) = output_data%rchmono(28, j)  ! React pst/sed (mg)
      pdvar(36) = output_data%rchmono(29, j)  ! Pst bury (mg)
      pdvar(37) = output_data%rchdy(37, j)  ! Pst in rivbed sed mg
      pdvar(38) = output_data%rchmono(40, j)  ! P bact out
      pdvar(39) = output_data%rchmono(41, j)  ! Lessp bact out
      pdvar(40) = output_data%rchmono(12, j)  ! Metal #1
      pdvar(41) = output_data%rchmono(13, j)  ! Metal #2
      pdvar(42) = output_data%rchmono(14, j)  ! Metal #3
      ! Added for Total N (org N + no3 + no2 + nh4 outs) to output.rch gsm 10/17/2011
      pdvar(43) = output_data%rchmono(7, j)+ output_data%rchmono(16, j) + output_data%rchmono(35, j) + &
        output_data%rchmono(33, j)  ! Total N
      ! Added for Total P (org P + sol p outs)to output.rch gsm 10/17/2011
      pdvar(44) = output_data%rchmono(9, j) + output_data%rchmono(18, j)  ! Total P
      ! Added NO3 Concentration to output.rch (for daily only) gsm 10/26/2011
      pdvar(45) = 0.
      pdvar(46) = 0.

      ! Salt - srini
      do ii=1, 10
        pdvar(46+ii) = output_data%rchmono(58+ii, j)
      end do

      ! Salt sar and ec - katrin

      if (srch_av(2) > .00001 .and. srch_av(12) > 0 .and. &
        srch_av(13) > 0 .and. srch_av(14) > 0) then
        pdvar(57) = (srch_av(14) / (srch_av(2) * 86.4) / 23) / &
          sqrt(.5 * ((srch_av(12) / (srch_av(2) * 86.4) / 20.039) &
          + (srch_av(13) / (srch_av(2) * 86.4) / 12.1525)))
      else
        pdvar(57) = 0.
      end if

      if (srch_av(2) > .00001 .and. output_data%rchmono(58 + salinity_data%salt_num, j) > 0) then
        pdvar(58) = salinity_data%ec_slp * ((output_data%rchmono(58 + salinity_data%salt_num, j) / &
          real(mdays)) / (srch_av(2) * 86.4)) + salinity_data%ec_int
      else
        pdvar(58) = 0.
      end if

      if (output_data%ipdvar(1) > 0) then
        do ii = 1, control_data%itotr
          pdvr(ii) = pdvar(output_data%ipdvar(ii))
        end do

        if (indices_data%iscen == 1 .and. control_data%isproj == 0 .or. control_data%isproj == 3) then  ! Nbs added Srini 9-2-22
          write (7, 5000) j, topology_data%subgis(j), control_data%mo_chk, hydrology_data%rch_dakm(j), &
            (pdvr(ii), ii = 1, control_data%itotr)
        else if (control_data%isproj == 1) then
          write (20, 5000) j, topology_data%subgis(j), control_data%mo_chk, hydrology_data%rch_dakm(j), &
            (pdvr(ii), ii = 1, control_data%itotr)
        else if (indices_data%iscen == 1 .and. control_data%isproj == 2) then
          write (7, 6000) j, topology_data%subgis(j), control_data%mo_chk, hydrology_data%rch_dakm(j), &
            (pdvr(ii), ii = 1, control_data%itotr), control_data%iyr
        end if
      else
        ! Increase to 44 in loops below from 42 gsm 10/17/2011
        ! Increase to 54 in loops below from 44 for salt srini 2/4/2017

        if (indices_data%iscen == 1 .and. control_data%isproj == 0) then
          write (7, 5000) j, topology_data%subgis(j), control_data%mo_chk, hydrology_data%rch_dakm(j), &
            (pdvar(ii), ii = 1, 56)
        else if (control_data%isproj == 1) then
          write (20, 5000) j, topology_data%subgis(j), control_data%mo_chk, hydrology_data%rch_dakm(j), &
            (pdvar(ii), ii = 1, 56)
        else if (indices_data%iscen == 1 .and. control_data%isproj == 2) then
          write (7, 6000) j, topology_data%subgis(j), control_data%mo_chk, hydrology_data%rch_dakm(j), &
            (pdvar(ii), ii = 1, 56), control_data%iyr

        end if
      end if
    end do

    return
    5000 format ('REACH ', i4, 1x, i8, 1x, i5, 59e12.4)
    6000 format ('REACH ', i4, 1x, i8, 1x, i5, 59e12.4, 1x, i4)
  end subroutine rchmon
end module swat_rchmon_kernel
