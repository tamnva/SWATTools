module swat_writem_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_hrumon_kernel, only: hrumon
  use swat_impndmon_kernel, only: impndmon
  use swat_rchmon_kernel, only: rchmon
  use swat_rsedmon_kernel, only: rsedmon
  use swat_submon_kernel, only: submon
  use swat_writea_kernel, only: writea
  use parm, only: control_data, indices_data, management_data, output_data, pesticide_data, &
    & topology_data, water_quality_data, water_state_data
  implicit none
  private
  public :: writem
contains

  subroutine writem

    !> @brief This subroutine writes monthly output
    !!
    !! @param[in] indices_data%curyr
    !!     current year of simulation
    !! @param[in,out] output_data%hrumono(:,:)
    !!     HRU monthly output array (units: varies)
    !! @param[in] pesticide_data%hrupest(:)
    !!     pesticide use flag: 0: no pesticides used in HRU 1: pesticides used in HRU
    !! @param[in] pesticide_data%hrupstm(:,1,:)
    !!     amount of pesticide type in surface runoff contribution to stream from HRU during month
    !!     (in solution) (units: mg pst)
    !! @param[in] pesticide_data%hrupstm(:,2,:)
    !!     amount of pesticide type in surface runoff contribution to stream from HRU during month
    !!     (sorbed to sediment) (units: mg pst)
    !! @param[in] indices_data%i
    !!     current day of simulation (units: julian date)
    !! @param[in] control_data%idaf
    !!     beginning day of simulation (units: julian date)
    !! @param[in] control_data%idal
    !!     ending day of simulation (units: julian date)
    !! @param[in] output_data%iprint
    !!     print code: 0 monthly 1 daily 2 annually
    !! @param[in] control_data%iprp
    !!     print code for output.pes file 0 do not print pesticide output 1 print pesticide output
    !! @param[in] control_data%isproj
    !!     special project code: 1 test rewind (run simulation twice)
    !! @param[in] control_data%leapyr
    !!     leap year flag 0 leap year 1 regular year
    !! @param[in] indices_data%i_mo
    !!     month for next day of simulation
    !! @param[in] control_data%mo_chk
    !!     month for current day of simulation
    !! @param[in] control_data%nbyr
    !!     number of years in simulation
    !! @param[in] control_data%ndays(:)
    !!     julian date for last day of preceding month (where the array location is the number of
    !!     the month). The dates are for leap years (units: julian date)
    !! @param[in] topology_data%nhru
    !!     number of HRUs in watershed
    !! @param[in] topology_data%npmx
    !!     number of different pesticides used in the simulation
    !! @param[in] topology_data%nres
    !!     total number of reservoirs in the watershed
    !! @param[in] control_data%nyskip
    !!     number of years to skip output summarization and printing
    !! @param[in] water_quality_data%res_seci(:)
    !!     secchi-disk depth (units: m)
    !! @param[in] water_state_data%res_vol(:)
    !!     reservoir volume (units: m^3 H2O)
    !! @param[in] output_data%resoutm(1,:)
    !!     flow into reservoir during month (units: m^3/s)
    !! @param[in] output_data%resoutm(2,:)
    !!     flow out of reservoir during month (units: m^3/s)
    !! @param[in] output_data%resoutm(3,:)
    !!     sediment entering reservoir during month (units: metric tons)
    !! @param[in] output_data%resoutm(4,:)
    !!     sediment leaving reservoir during month (units: metric tons)
    !! @param[in] output_data%resoutm(5,:)
    !!     sediment concentration in reservoir during month (units: mg/L)
    !! @param[in] output_data%resoutm(6,:)
    !!     pesticide entering reservoir during month (units: mg pst)
    !! @param[in] output_data%resoutm(7,:)
    !!     pesticide lost from reservoir through reactions during month (units: mg pst)
    !! @param[in] output_data%resoutm(8,:)
    !!     pesticide lost from reservoir through volatilization during month (units: mg pst)
    !! @param[in] output_data%resoutm(9,:)
    !!     pesticide moving from water to sediment through settling during month (units: mg pst)
    !! @param[in] output_data%resoutm(10,:)
    !!     pesticide moving from sediment to water through resuspension during month (units: mg pst)
    !! @param[in] output_data%resoutm(11,:)
    !!     pesticide moving from water to sediment through diffusion during month (units: mg pst)
    !! @param[in] output_data%resoutm(12,:)
    !!     pesticide lost from reservoir sediment layer through reactions during month (units: mg
    !!     pst)
    !! @param[in] output_data%resoutm(13,:)
    !!     pesticide lost from reservoir sediment layer through burial during month (units: mg pst)
    !! @param[in] output_data%resoutm(14,:)
    !!     pesticide transported out of reservoir during month (units: mg pst)
    !! @param[in] output_data%resoutm(15,:)
    !!     pesticide concentration in reservoir water during month (units: mg pst/m^3)
    !! @param[in] output_data%resoutm(16,:)
    !!     pesticide concentration in reservoir sediment layer during month (units: mg pst/m^3)
    !! @param[in] output_data%resoutm(17,:)
    !!     evaporation from reservoir during month (units: m^3 H2O)
    !! @param[in] output_data%resoutm(18,:)
    !!     seepage from reservoir during month (units: m^3 H2O)
    !! @param[in] output_data%resoutm(19,:)
    !!     precipitation on reservoir during month (units: m^3 H2O)
    !! @param[in] output_data%resoutm(22,:)
    !!     organic N entering reservoir during month (units: kg N)
    !! @param[in] output_data%resoutm(23,:)
    !!     organic N leaving reservoir during month (units: kg N)
    !! @param[in] output_data%resoutm(24,:)
    !!     organic P entering reservoir during month (units: kg P)
    !! @param[in] output_data%resoutm(25,:)
    !!     organic P leaving reservoir during month (units: kg P)
    !! @param[in] output_data%resoutm(26,:)
    !!     nitrate entering reservoir during month (units: kg N)
    !! @param[in] output_data%resoutm(27,:)
    !!     nitrate leaving reservoir during month (units: kg N)
    !! @param[in] output_data%resoutm(28,:)
    !!     nitrite entering reservoir during month (units: kg N)
    !! @param[in] output_data%resoutm(29,:)
    !!     nitrite leaving reservoir during month (units: kg N)
    !! @param[in] output_data%resoutm(30,:)
    !!     ammonia entering reservoir during month (units: kg N)
    !! @param[in] output_data%resoutm(31,:)
    !!     ammonia leaving reservoir during month (units: kg N)
    !! @param[in] output_data%resoutm(32,:)
    !!     mineral P entering reservoir during month (units: kg P)
    !! @param[in] output_data%resoutm(33,:)
    !!     mineral P leaving reservoir during month (units: kg P)
    !! @param[in] output_data%resoutm(34,:)
    !!     chlorophyll-a entering reservoir during month (units: kg chla)
    !! @param[in] output_data%resoutm(35,:)
    !!     chlorophyll-a leaving reservoir during month (units: kg chla)
    !! @param[in] output_data%resoutm(36,:)
    !!     organic P concentration in reservoir water during month (units: mg P/L)
    !! @param[in] output_data%resoutm(37,:)
    !!     mineral P concentration in reservoir water during month (units: mg P/L)
    !! @param[in] output_data%resoutm(38,:)
    !!     organic N concentration in reservoir water during month (units: mg N/L)
    !! @param[in] output_data%resoutm(39,:)
    !!     nitrate concentration in reservoir water during month (units: mg N/L)
    !! @param[in] output_data%resoutm(40,:)
    !!     nitrite concentration in reservoir water during month (units: mg N/L)
    !! @param[in] output_data%resoutm(41,:)
    !!     ammonia concentration in reservoir water during month (units: mg N/L)
    !! @param[in] output_data%wshddayo(35)
    !!     amount of water stored in soil profile in watershed at end of day (units: mm H2O)
    !! @param[in] output_data%wshdmono(1)
    !!     average amount of precipitation in watershed for the month (units: mm H2O)
    !! @param[in] output_data%wshdmono(3)
    !!     surface runoff in watershed for month (units: mm H2O)
    !! @param[in] output_data%wshdmono(4)
    !!     lateral flow contribution to streamflow in watershed for month (units: mm H2O)
    !! @param[in] output_data%wshdmono(5)
    !!     water percolation past bottom of soil profile in watershed for month (units: mm H2O)
    !! @param[in] output_data%wshdmono(6)
    !!     water yield to streamflow from HRUs in watershed for month (units: mm H2O)
    !! @param[in] output_data%wshdmono(7)
    !!     actual evapotranspiration in watershed for month (units: mm H2O)
    !! @param[in] output_data%wshdmono(8)
    !!     average maximum temperature in watershed for the month (units: deg C)
    !! @param[in] output_data%wshdmono(9)
    !!     average minimum temperature in watershed for the month (units: deg C)
    !! @param[in] output_data%wshdmono(12)
    !!     sediment yield from HRUs in watershed for the month (units: metric tons)
    !! @param[in] output_data%wshdmono(39)
    !!     freezing rain/snow fall in watershed for the month (units: mm H2O)
    !! @param[in] output_data%wshdmono(40)
    !!     organic N loading to stream in watershed for the month (units: kg N/ha)
    !! @param[in] output_data%wshdmono(41)
    !!     organic P loading to stream in watershed for the month (units: kg P/ha)
    !! @param[in] output_data%wshdmono(42)
    !!     nitrate loading to stream in surface runoff in watershed for the month (units: kg N/ha)
    !! @param[in] output_data%wshdmono(43)
    !!     soluble P loading to stream in watershed for the month (units: kg P/ha)
    !! @param[in] output_data%wshdmono(44)
    !!     plant uptake of N in watershed for the month (units: kg N/ha)
    !! @param[in] output_data%wshdmono(45)
    !!     nitrate loading to stream in lateral flow in watershed for the month (units: kg N/ha)
    !! @param[in] output_data%wshdmono(46)
    !!     nitrate percolation past bottom of soil profile in watershed for the month (units: kg
    !!     N/ha)
    !! @param[in] output_data%wshdmono(104)
    !!     groundwater contribution to stream in watershed for the month (units: mm H2O)
    !! @param[in] output_data%wshdmono(108)
    !!     potential evapotranspiration in watershed for the month (units: mm H2O)
    !! @param[in] output_data%wshdmono(109)
    !!     drainage tile flow contribution to stream in watershed for the month (units: mm H2O)
    !! @param[in,out] output_data%wtrmon(:,:)
    !!     HRU impoundment monthly output array (units: varies)
    !! @param[out] pesticide_data%hrupstm(:,:,:)
    !!     HRU monthly pesticide output array (units: varies)
    !! @param[out] pesticide_data%hrupsty(:,:,:)
    !!     HRU annual pesticide output array (units: varies)
    !! @param[out] output_data%hruyro(:,:)
    !!     HRU annual output array (units: varies)
    !! @param[out] control_data%immo
    !!     current cumulative month of simulation
    !! @param[out] output_data%rchmono(:,:)
    !!     reach monthly output array (units: varies)
    !! @param[out] output_data%rchyro(:,:)
    !!     reach annual output array (units: varies)
    !! @param[out] output_data%resoutm(:,:)
    !!     reservoir monthly output array (units: varies)
    !! @param[out] output_data%resouty(:,:)
    !!     reservoir annual output array (units: varies)
    !! @param[out] output_data%submono(:,:)
    !!     subbasin monthly output array (units: varies)
    !! @param[out] output_data%subyro(:,:)
    !!     subbasin annual output array (units: varies)
    !! @param[out] output_data%wshd_aamon(:,1)
    !!     average annual precipitation in watershed falling during month (units: mm H2O)
    !! @param[out] output_data%wshd_aamon(:,2)
    !!     average annual freezing rain in watershed falling during month (units: mm H2O)
    !! @param[out] output_data%wshd_aamon(:,3)
    !!     average annual surface runoff in watershed during month (units: mm H2O)
    !! @param[out] output_data%wshd_aamon(:,4)
    !!     average annual lateral flow in watershed during month (units: mm H2O)
    !! @param[out] output_data%wshd_aamon(:,5)
    !!     average annual water yield in watershed during month (units: mm H2O)
    !! @param[out] output_data%wshd_aamon(:,6)
    !!     average annual actual evapotranspiration in watershed during month (units: mm H2O)
    !! @param[out] output_data%wshd_aamon(:,7)
    !!     average annual sediment yield in watershed during month (units: metric tons)
    !! @param[out] output_data%wshd_aamon(:,8)
    !!     average annual potential evapotranspiration in watershed during month (units: mm H2O)
    !! @param[out] output_data%wshdmono(:)
    !!     watershed monthly output array (units: varies)
    !! @param[out] output_data%wshdyro(:)
    !!     watershed annual output array (units: varies)
    !! @param[out] output_data%wtryr(:,:)
    !!     HRU impoundment annual output array (units: varies)
    !! @par Local definitions
    !! - control_data%idlast: number of days simulated in month
    !! - j: counter
    !! - k: counter
    !! - sum: total pesticide loading (units: mg)
    !! @par Called routines
    !! - Intrinsic: Real
    !! - SWAT: hrumon, impndmon, submon, rchmon, writea
    !!


    ! Local variables
    integer(int64) :: j, k
    real(real64) :: sum

    ! If last day of month or last day in last year

    if (indices_data%i_mo /= control_data%mo_chk .or. (indices_data%curyr == control_data%nbyr .and. indices_data%i == control_data%idal)) then
      indices_data%mo_atmo = indices_data%mo_atmo + 1

      ! Calculate current month (cumulative) of simulation

      ! Calculate number of days in month
      control_data%idlast = 0
      if (control_data%immo == 1 .and. control_data%idaf > 0) then
        control_data%idlast = control_data%ndays(control_data%mo_chk+1) - (control_data%idaf - 1)
        if (control_data%leapyr == 1 .and. control_data%mo_chk == 2) control_data%idlast = control_data%idlast - 1
      else if (indices_data%curyr == control_data%nbyr .and. indices_data%i == control_data%idal) then
        control_data%idlast = indices_data%i - control_data%ndays(control_data%mo_chk)
      else
        control_data%idlast = control_data%ndays(control_data%mo_chk+1) - control_data%ndays(control_data%mo_chk)
        if (control_data%leapyr == 1 .and. control_data%mo_chk == 2) control_data%idlast = control_data%idlast - 1
      end if

      ! Calculate average temperature for month in watershed
      if (control_data%idlast > 0.) then
        output_data%wshdmono(8) = output_data%wshdmono(8) / dfloat(control_data%idlast)
        output_data%wshdmono(9) = output_data%wshdmono(9) / dfloat(control_data%idlast)
      else
        output_data%wshdmono(8) = 0.
        output_data%wshdmono(9) = 0.
      end if

      if (output_data%iprint /= 2 .and. indices_data%curyr > control_data%nyskip) then

        ! Monthly write--output.std
        if (indices_data%iscen == 1) then
          write (26, 6200) control_data%mo_chk, output_data%wshdmono(1), output_data%wshdmono(3), output_data%wshdmono(4), &
            output_data%wshdmono(104), output_data%wshdmono(5), output_data%wshdmono(109), &
            output_data%wshddayo(35), output_data%wshdmono(7), output_data%wshdmono(108), output_data%wshdmono(6), &
            output_data%wshdmono(12), output_data%wshdmono(42), output_data%wshdmono(45), &
            output_data%wshdmono(46), output_data%wshdmono(44), output_data%wshdmono(40), &
            output_data%wshdmono(43), output_data%wshdmono(41), output_data%wshdmono(111)
        else if (control_data%isproj == 1) then
          write (19, 6200) control_data%mo_chk, output_data%wshdmono(1), output_data%wshdmono(3), output_data%wshdmono(4), &
            output_data%wshdmono(104), output_data%wshdmono(5), output_data%wshdmono(109), &
            output_data%wshddayo(35), output_data%wshdmono(7), output_data%wshdmono(108), output_data%wshdmono(6), &
            output_data%wshdmono(12), output_data%wshdmono(42), output_data%wshdmono(45), &
            output_data%wshdmono(46), output_data%wshdmono(44), output_data%wshdmono(40), &
            output_data%wshdmono(43), output_data%wshdmono(41), output_data%wshdmono(111)
        end if

        if (output_data%iprint == 0) then
          ! Monthly write--pesticide output (output.pes) for HRUs
          do j = 1, topology_data%nhru
            if (pesticide_data%hrupest(j) == 1) then
              sum = 0.
              do k = 1, topology_data%npmx
                sum = sum + pesticide_data%hrupstm(k, 1, j) + pesticide_data%hrupstm(k, 2, j)
              end do
              if (sum > 0. .and. control_data%iprp == 1) then
                write (30, 5100) topology_data%subnum(j), topology_data%hruno(j), control_data%iyr, control_data%mo_chk, &
                  (pesticide_data%hrupstm(k, 1, j), pesticide_data%hrupstm(k, 2, j), k = 1, topology_data%npmx)
              end if
            end if
          end do

          ! Monthly write--reservoir output (.rsv)
          do j = 1, topology_data%nres
            ! Monthly write-reservoir file
            if (control_data%iyr > control_data%iyres(j) .or. &
              (control_data%mo_chk >= management_data%mores(j) .and. control_data%iyr == control_data%iyres(j))) then
              if (indices_data%iscen == 1 .and. control_data%isproj == 0) then
                write (8, 5800) j, control_data%mo_chk, water_state_data%res_vol(j), &
                  output_data%resoutm(1, j) / dfloat(control_data%idlast), &
                  output_data%resoutm(2, j) / dfloat(control_data%idlast), &
                  output_data%resoutm(19, j), output_data%resoutm(17, j), output_data%resoutm(18, j), &
                  output_data%resoutm(3, j), output_data%resoutm(4, j), &
                  output_data%resoutm(5, j) / dfloat(control_data%idlast), &
                  (output_data%resoutm(k, j), k = 22, 23), &
                  output_data%resoutm(38, j) / dfloat(control_data%idlast), &
                  (output_data%resoutm(k, j), k = 24, 25), &
                  output_data%resoutm(36, j) / dfloat(control_data%idlast), &
                  (output_data%resoutm(k, j), k = 26, 27), &
                  output_data%resoutm(39, j) / dfloat(control_data%idlast), &
                  (output_data%resoutm(k, j), k = 28, 29), &
                  output_data%resoutm(40, j) / dfloat(control_data%idlast), &
                  (output_data%resoutm(k, j), k = 30, 31), &
                  output_data%resoutm(41, j) / dfloat(control_data%idlast), &
                  (output_data%resoutm(k, j), k = 32, 33), &
                  output_data%resoutm(37, j) / dfloat(control_data%idlast), &
                  (output_data%resoutm(k, j), k = 34, 35), water_quality_data%res_seci(j), &
                  (output_data%resoutm(k, j), k = 6, 14), &
                  output_data%resoutm(15, j) / dfloat(control_data%idlast), &
                  output_data%resoutm(16, j) / dfloat(control_data%idlast)
              else if (control_data%isproj == 1) then
                write (22, 5800) j, control_data%mo_chk, water_state_data%res_vol(j), &
                  output_data%resoutm(1, j) / dfloat(control_data%idlast), &
                  output_data%resoutm(2, j) / dfloat(control_data%idlast), &
                  output_data%resoutm(19, j), output_data%resoutm(17, j), output_data%resoutm(18, j), &
                  output_data%resoutm(3, j), output_data%resoutm(4, j), &
                  output_data%resoutm(5, j) / dfloat(control_data%idlast), &
                  (output_data%resoutm(k, j), k = 22, 23), &
                  output_data%resoutm(38, j) / dfloat(control_data%idlast), &
                  (output_data%resoutm(k, j), k = 24, 25), &
                  output_data%resoutm(36, j) / dfloat(control_data%idlast), &
                  (output_data%resoutm(k, j), k = 26, 27), &
                  output_data%resoutm(39, j) / dfloat(control_data%idlast), &
                  (output_data%resoutm(k, j), k = 28, 29), &
                  output_data%resoutm(40, j) / dfloat(control_data%idlast), &
                  (output_data%resoutm(k, j), k = 30, 31), &
                  output_data%resoutm(41, j) / dfloat(control_data%idlast), &
                  (output_data%resoutm(k, j), k = 32, 33), &
                  output_data%resoutm(37, j) / dfloat(control_data%idlast), &
                  (output_data%resoutm(k, j), k = 34, 35), water_quality_data%res_seci(j), &
                  (output_data%resoutm(k, j), k = 6, 14), &
                  output_data%resoutm(15, j) / dfloat(control_data%idlast), &
                  output_data%resoutm(16, j) / dfloat(control_data%idlast)
              else if (indices_data%iscen == 1 .and. control_data%isproj == 2) then
                write (8, 6800) j, control_data%mo_chk, water_state_data%res_vol(j), &
                  output_data%resoutm(1, j) / dfloat(control_data%idlast), &
                  output_data%resoutm(2, j) / dfloat(control_data%idlast), &
                  output_data%resoutm(19, j), output_data%resoutm(17, j), output_data%resoutm(18, j), &
                  output_data%resoutm(3, j), output_data%resoutm(4, j), &
                  output_data%resoutm(5, j) / dfloat(control_data%idlast), &
                  (output_data%resoutm(k, j), k = 22, 23), &
                  output_data%resoutm(38, j) / dfloat(control_data%idlast), &
                  (output_data%resoutm(k, j), k = 24, 25), &
                  output_data%resoutm(36, j) / dfloat(control_data%idlast), &
                  (output_data%resoutm(k, j), k = 26, 27), &
                  output_data%resoutm(39, j) / dfloat(control_data%idlast), &
                  (output_data%resoutm(k, j), k = 28, 29), &
                  output_data%resoutm(40, j) / dfloat(control_data%idlast), &
                  (output_data%resoutm(k, j), k = 30, 31), &
                  output_data%resoutm(41, j) / dfloat(control_data%idlast), &
                  (output_data%resoutm(k, j), k = 32, 33), &
                  output_data%resoutm(37, j) / dfloat(control_data%idlast), &
                  (output_data%resoutm(k, j), k = 34, 35), water_quality_data%res_seci(j), &
                  (output_data%resoutm(k, j), k = 6, 14), &
                  output_data%resoutm(15, j) / dfloat(control_data%idlast), &
                  output_data%resoutm(16, j) / dfloat(control_data%idlast), control_data%iyr
              end if
            end if

          end do

          ! Monthly write--HRU output (output.hru)
          call hrumon()

          call impndmon()

          ! Monthly write--subbasin output (output.sub)
          call submon()

          ! Monthly write--reach output (.rch)
          if (control_data%idlast > 0) call rchmon(control_data%idlast)

          ! Monthly write--sediment routing output (.sed)
          if (control_data%idlast > 0) call rsedmon(control_data%idlast)

        end if

      end if

      if (indices_data%curyr > control_data%nyskip) then
        ! Calculating monthly averages
        output_data%wshd_aamon(control_data%mo_chk, 1) = output_data%wshd_aamon(control_data%mo_chk, 1) + output_data%wshdmono(1)
        output_data%wshd_aamon(control_data%mo_chk, 2) = output_data%wshd_aamon(control_data%mo_chk, 2) + output_data%wshdmono(39)
        output_data%wshd_aamon(control_data%mo_chk, 3) = output_data%wshd_aamon(control_data%mo_chk, 3) + output_data%wshdmono(3)
        output_data%wshd_aamon(control_data%mo_chk, 4) = output_data%wshd_aamon(control_data%mo_chk, 4) + output_data%wshdmono(4)
        output_data%wshd_aamon(control_data%mo_chk, 5) = output_data%wshd_aamon(control_data%mo_chk, 5) + output_data%wshdmono(6)
        output_data%wshd_aamon(control_data%mo_chk, 6) = output_data%wshd_aamon(control_data%mo_chk, 6) + output_data%wshdmono(7)
        output_data%wshd_aamon(control_data%mo_chk, 7) = output_data%wshd_aamon(control_data%mo_chk, 7) + output_data%wshdmono(12)
        output_data%wshd_aamon(control_data%mo_chk, 8) = output_data%wshd_aamon(control_data%mo_chk, 8) + output_data%wshdmono(108)

        ! Sum annual values
        output_data%wshdyro = output_data%wshdyro + output_data%wshdmono
        pesticide_data%wpstyro = pesticide_data%wpstyro + pesticide_data%wpstmono
        output_data%hruyro = output_data%hruyro + output_data%hrumono
        output_data%wtryr = output_data%wtryr + output_data%wtrmon
        output_data%subyro = output_data%subyro + output_data%submono
        output_data%rchyro = output_data%rchyro + output_data%rchmono
        output_data%resouty = output_data%resouty + output_data%resoutm
        pesticide_data%hrupsty = pesticide_data%hrupsty + pesticide_data%hrupstm
      end if

      output_data%wshdmono = 0.
      pesticide_data%wpstmono = 0.
      output_data%hrumono = 0.
      output_data%wtrmon = 0.
      output_data%submono = 0.
      output_data%rchmono = 0.
      output_data%resoutm = 0.
      pesticide_data%hrupstm = 0.

      call writea()
    end if

    return
    5100 format (1x, a5, a4, 1x, i4, 1x, i3, 1x, 250(e16.4, 1x))
    5200 format (/, 1x, i4, a4, 1x, 10f12.2)
    5300 format (1x, i4, a4, 1x, 10f12.2, /)
    5800 format ('RES   ', i8, 1x, i4, 41e12.4)
    6800 format ('RES   ', i8, 1x, i4, 41e12.4, 1x, i4)
    6200 format (i5, 15f8.2, 1x, 4f8.2)
  end subroutine writem
end module swat_writem_kernel
