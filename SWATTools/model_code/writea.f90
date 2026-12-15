module swat_writea_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_hruyr_kernel, only: hruyr
  use swat_impndyr_kernel, only: impndyr
  use swat_rchyr_kernel, only: rchyr
  use swat_rsedyr_kernel, only: rsedyr
  use swat_subyr_kernel, only: subyr
  use parm, only: control_data, hydrology_data, indices_data, output_data, pesticide_data, &
    & plant_data, topology_data, water_quality_data, water_state_data
  implicit none
  private
  public :: writea
contains

  subroutine writea

    !> @brief This subroutine writes annual output
    !!
    !! @param[in] plant_data%bio_yrms(:)
    !!     annual biomass (dry weight) in the HRU (units: metric tons/ha)
    !! @param[in] hydrology_data%ch_d(:)
    !!     average depth of main channel (units: m)
    !! @param[in] hydrology_data%ch_s(2,:)
    !!     average slope of main channel (units: m/m)
    !! @param[in] hydrology_data%ch_w(2,:)
    !!     average width of main channel (units: m)
    !! @param[in] indices_data%curyr
    !!     current year of simulation (consecutive)
    !! @param[in] pesticide_data%hrupest(:)
    !!     pesticide use flag: 0: no pesticides used in HRU 1: pesticides used in HRU
    !! @param[in] pesticide_data%hrupsty(:,1,:)
    !!     amount of pesticide type in surface runoff contribution to stream from HRU during year
    !!     (in solution) (units: mg pst)
    !! @param[in] pesticide_data%hrupsty(:,2,:)
    !!     amount of pesticide type in surface runoff contribution to stream from HRU during year
    !!     (sorbed to sediment) (units: mg pst)
    !! @param[in,out] output_data%hruyro(:,:)
    !!     HRU annual output array (units: varies)
    !! @param[in] indices_data%i
    !!     current day of simulation (units: julian date)
    !! @param[in] control_data%id1
    !!     first day of simulation in current year (units: julian date)
    !! @param[in] control_data%ideg
    !!     channel degredation code 0: do not compute channel degradation 1: compute channel
    !!     degredation (downcutting and widening)
    !! @param[in] output_data%iprint
    !!     print code: 0 monthly 1 daily 2 annually
    !! @param[in] control_data%isproj
    !!     special project code: 1 test rewind (run simulation twice)
    !! @param[in] control_data%iyr
    !!     current year of simulation (eg 1980) (units: year)
    !! @param[in] plant_data%lai_yrmx(:)
    !!     maximum leaf area index for the year in the HRU
    !! @param[in] indices_data%i_mo
    !!     month of next day of simulation
    !! @param[in] control_data%mo_chk
    !!     month of current day of simulation
    !! @param[in] topology_data%nhru
    !!     number of HRUs in watershed
    !! @param[in] topology_data%npmx
    !!     number of different pesticides used in the simulation
    !! @param[in] topology_data%nres
    !!     total number of reservoirs in the watershed
    !! @param[in] control_data%nyskip
    !!     number of years to skip output summarization and printing
    !! @param[in,out] output_data%rchyro(:,:)
    !!     reach annual output array (units: varies)
    !! @param[in] water_quality_data%res_seci(:)
    !!     secchi-disk depth (units: m)
    !! @param[in] water_state_data%res_vol(:)
    !!     reservoir volume (units: m^3 H2O)
    !! @param[in] output_data%resouty(1,:)
    !!     flow into reservoir during year (units: m^3/s)
    !! @param[in] output_data%resouty(2,:)
    !!     flow out of reservoir during year (units: m^3/s)
    !! @param[in] output_data%resouty(3,:)
    !!     sediment entering reservoir during year (units: metric tons)
    !! @param[in] output_data%resouty(4,:)
    !!     sediment leaving reservoir during year (units: metric tons)
    !! @param[in] output_data%resouty(5,:)
    !!     sediment concentration in reservoir during year (units: mg/L)
    !! @param[in] output_data%resouty(6,:)
    !!     pesticide entering reservoir during year (units: mg pst)
    !! @param[in] output_data%resouty(7,:)
    !!     pesticide lost from reservoir through reactions during year (units: mg pst)
    !! @param[in] output_data%resouty(8,:)
    !!     pesticide lost from reservoir through volatilization during year (units: mg pst)
    !! @param[in] output_data%resouty(9,:)
    !!     pesticide moving from water to sediment through settling during year (units: mg pst)
    !! @param[in] output_data%resouty(10,:)
    !!     pesticide moving from sediment to water through resuspension during year (units: mg pst)
    !! @param[in] output_data%resouty(11,:)
    !!     pesticide moving from water to sediment through diffusion during year (units: mg pst)
    !! @param[in] output_data%resouty(12,:)
    !!     pesticide lost from reservoir sediment layer through reactions during year (units: mg
    !!     pst)
    !! @param[in] output_data%resouty(13,:)
    !!     pesticide lost from reservoir sediment layer through burial during year (units: mg pst)
    !! @param[in] output_data%resouty(14,:)
    !!     pesticide transported out of reservoir during year (units: mg pst)
    !! @param[in] output_data%resouty(15,:)
    !!     pesticide concentration in reservoir water during year (units: mg pst/m^3)
    !! @param[in] output_data%resouty(16,:)
    !!     pesticide concentration in reservoir sediment layer during year (units: mg pst/m^3)
    !! @param[in] output_data%resouty(17,:)
    !!     evaporation from reservoir during year (units: m^3 H2O)
    !! @param[in] output_data%resouty(18,:)
    !!     seepage from reservoir during year (units: m^3 H2O)
    !! @param[in] output_data%resouty(19,:)
    !!     precipitation on reservoir during year (units: m^3 H2O)
    !! @param[in] output_data%resouty(22,:)
    !!     organic N entering reservoir during year (units: kg N)
    !! @param[in] output_data%resouty(23,:)
    !!     organic N leaving reservoir during year (units: kg N)
    !! @param[in] output_data%resouty(24,:)
    !!     organic P entering reservoir during year (units: kg P)
    !! @param[in] output_data%resouty(25,:)
    !!     organic P leaving reservoir during year (units: kg P)
    !! @param[in] output_data%resouty(26,:)
    !!     nitrate entering reservoir during year (units: kg N)
    !! @param[in] output_data%resouty(27,:)
    !!     nitrate leaving reservoir during year (units: kg N)
    !! @param[in] output_data%resouty(28,:)
    !!     nitrite entering reservoir during year (units: kg N)
    !! @param[in] output_data%resouty(29,:)
    !!     nitrite leaving reservoir during year (units: kg N)
    !! @param[in] output_data%resouty(30,:)
    !!     ammonia entering reservoir during year (units: kg N)
    !! @param[in] output_data%resouty(31,:)
    !!     ammonia leaving reservoir during year (units: kg N)
    !! @param[in] output_data%resouty(32,:)
    !!     mineral P entering reservoir during year (units: kg P)
    !! @param[in] output_data%resouty(33,:)
    !!     mineral P leaving reservoir during year (units: kg P)
    !! @param[in] output_data%resouty(34,:)
    !!     chlorophyll-a entering reservoir during year (units: kg chla)
    !! @param[in] output_data%resouty(35,:)
    !!     chlorophyll-a leaving reservoir during year (units: kg chla)
    !! @param[in] output_data%resouty(36,:)
    !!     organic P concentration in reservoir water during year (units: mg P/L)
    !! @param[in] output_data%resouty(37,:)
    !!     mineral P concentration in reservoir water during year (units: mg P/L)
    !! @param[in] output_data%resouty(38,:)
    !!     organic N concentration in reservoir water during year (units: mg N/L)
    !! @param[in] output_data%resouty(39,:)
    !!     nitrate concentration in reservoir water during year (units: mg N/L)
    !! @param[in] output_data%resouty(40,:)
    !!     nitrite concentration in reservoir water during year (units: mg N/L)
    !! @param[in] output_data%resouty(41,:)
    !!     ammonia concentration in reservoir water during year (units: mg N/L)
    !! @param[in] topology_data%subtot
    !!     number of subbasins in watershed
    !! @param[in,out] output_data%subyro(:,:)
    !!     subbasin annual output array (units: varies)
    !! @param[in] output_data%wshddayo(35)
    !!     amount of water stored in soil profile in watershed at end of day (units: mm H2O)
    !! @param[in] output_data%wshdyro(1)
    !!     average amount of precipitation in watershed for the year (units: mm H2O)
    !! @param[in] output_data%wshdyro(3)
    !!     surface runoff in watershed for year (units: mm H2O)
    !! @param[in] output_data%wshdyro(4)
    !!     lateral flow contribution to streamflow in watershed for year (units: mm H2O)
    !! @param[in] output_data%wshdyro(5)
    !!     water percolation past bottom of soil profile in watershed for year (units: mm H2O)
    !! @param[in] output_data%wshdyro(6)
    !!     water yield to streamflow from HRUs in watershed for year (units: mm H2O)
    !! @param[in] output_data%wshdyro(7)
    !!     actual evapotranspiration in watershed for year (units: mm H2O)
    !! @param[in] output_data%wshdyro(8)
    !!     average maximum temperature in watershed for the year (units: deg C)
    !! @param[in] output_data%wshdyro(9)
    !!     average minimum temperature in watershed for the year (units: deg C)
    !! @param[in] output_data%wshdyro(12)
    !!     sediment yield from HRUs in watershed for the year (units: metric tons)
    !! @param[in] output_data%wshdyro(40)
    !!     organic N loading to stream in watershed for the year (units: kg N/ha)
    !! @param[in] output_data%wshdyro(41)
    !!     organic P loading to stream in watershed for the year (units: kg P/ha)
    !! @param[in] output_data%wshdyro(42)
    !!     nitrate loading to stream in surface runoff in watershed for the year (units: kg N/ha)
    !! @param[in] output_data%wshdyro(43)
    !!     soluble P loading to stream in watershed for the year (units: kg P/ha)
    !! @param[in] output_data%wshdyro(44)
    !!     plant uptake of N in watershed for the year (units: kg N/ha)
    !! @param[in] output_data%wshdyro(45)
    !!     nitrate loading to stream in lateral flow in watershed for the year (units: kg N/ha)
    !! @param[in] output_data%wshdyro(46)
    !!     nitrate percolation past bottom of soil profile in watershed for the year (units: kg
    !!     N/ha)
    !! @param[in] output_data%wshdyro(104)
    !!     groundwater contribution to stream in watershed for the year (units: mm H2O)
    !! @param[in] output_data%wshdyro(108)
    !!     potential evapotranspiration in watershed for the year (units: mm H2O)
    !! @param[in] output_data%wshdyro(109)
    !!     drainage tile flow contribution to stream in watershed for the year (units: mm H2O)
    !! @param[in,out] output_data%wtryr(:,:)
    !!     HRU impoundment annual output array (units: varies)
    !! @param[in] plant_data%yldanu(:)
    !!     annual yield (dry weight) in the HRU (units: metric tons/ha)
    !! @param[out] plant_data%bio_aams(:)
    !!     average annual biomass (dry weight) in HRU (units: metric tons/ha)
    !! @param[out] output_data%hruaao(:,:)
    !!     HRU average annual output array (units: varies)
    !! @param[out] pesticide_data%hrupsta(:,:,:)
    !!     HRU average annual pesticide output array (units: varies)
    !! @param[out] pesticide_data%hrupsty(:,:,:)
    !!     HRU annual pesticide output array (units: varies)
    !! @param[out] plant_data%lai_aamx(:)
    !!     average annual maximum leaf area index in HRU
    !! @param[out] output_data%rchaao(:,:)
    !!     reach average annual output array (units: varies)
    !! @param[out] output_data%resouta(:,:)
    !!     reservoir average annual output array (units: varies)
    !! @param[out] output_data%resouty(:,:)
    !!     reservoir annual output array (units: varies)
    !! @param[out] output_data%subaao(:,:)
    !!     subbasin average annual output array (units: varies)
    !! @param[out] output_data%wshdaao(:)
    !!     watershed average annual output array (units: varies)
    !! @param[out] output_data%wshdyro(:)
    !!     watershed annual output array (units: varies)
    !! @param[out] output_data%wtraa(:,:)
    !!     HRU impoundment average annual output array (units: varies)
    !! @param[out] plant_data%yldaa(:)
    !!     average annual yield (dry weight) in HRU (units: metric tons/ha)
    !! @par Local definitions
    !! - control_data%idlast: number of days simulated in year
    !! - j: counter
    !! - k: counter
    !! - sum: total pesticide loading for year (units: mg pst)
    !! @par Called routines
    !! - Intrinsic: Real
    !! - SWAT: hruyr, impndyr, subyr, rchyr
    !!


    ! Local variables
    integer(int64) :: j, k
    real(real64) :: sum

    if (indices_data%i_mo <= control_data%mo_chk .or. (indices_data%curyr == control_data%nbyr .and. indices_data%i == control_data%idal)) then
      ! Calculate average annual max and min temperature
      output_data%wshdyro(8) = output_data%wshdyro(8) / 12.
      output_data%wshdyro(9) = output_data%wshdyro(9) / 12.

      ! Annual write-output.std
      if (indices_data%iscen == 1) then
        write (26, 6300) control_data%iyr, output_data%wshdyro(1), output_data%wshdyro(3), output_data%wshdyro(4), &
          output_data%wshdyro(104), output_data%wshdyro(5), output_data%wshdyro(109), output_data%wshddayo(35), &
          output_data%wshdyro(7), output_data%wshdyro(108), output_data%wshdyro(6), output_data%wshdyro(12), &
          output_data%wshdyro(42), output_data%wshdyro(45), output_data%wshdyro(46), output_data%wshdyro(44), &
          output_data%wshdyro(40), output_data%wshdyro(43), output_data%wshdyro(41), output_data%wshdyro(111)
      else if (control_data%isproj == 1) then
        write (19, 6300) control_data%iyr, output_data%wshdyro(1), output_data%wshdyro(3), output_data%wshdyro(4), &
          output_data%wshdyro(104), output_data%wshdyro(5), output_data%wshdyro(109), output_data%wshddayo(35), &
          output_data%wshdyro(7), output_data%wshdyro(108), output_data%wshdyro(6), output_data%wshdyro(12), &
          output_data%wshdyro(42), output_data%wshdyro(45), output_data%wshdyro(46), output_data%wshdyro(44), &
          output_data%wshdyro(40), output_data%wshdyro(43), output_data%wshdyro(41), output_data%wshdyro(111)
      end if

      ! Write channel degradation data (chan.deg)
      if (control_data%ideg == 1) then
        write (16, 780) control_data%iyr
        do j = 1, topology_data%nrch
          write (16, 779) j, hydrology_data%ch_d(j), hydrology_data%ch_w(2, j), hydrology_data%ch_s(2, j)
        end do
      end if

      if (output_data%iprint /= 1) then
        ! Annual write--pesticide output (output.pes) for HRUs
        do j = 1, topology_data%nhru
          if (pesticide_data%hrupest(j) == 1) then
            sum = 0.
            do k = 1, topology_data%npmx
              sum = sum + pesticide_data%hrupsty(k, 1, j) + pesticide_data%hrupsty(k, 2, j)
            end do
            if (sum > 0. .and. control_data%iprp == 1) then
              write (30, 5100) topology_data%subnum(j), topology_data%hruno(j), control_data%iyr, &
                (pesticide_data%hrupsty(k, 1, j), pesticide_data%hrupsty(k, 2, j), k = 1, topology_data%npmx)
            end if
          end if
        end do

        ! Annual write--HRU output (output.hru)
        call hruyr()
        call impndyr()

        ! Annual write--subbasin output (output.sub)
        call subyr()

        ! Annual write--reach output (.rch)
        call rchyr()

        ! !! annual write--sediment routing (.sed)
        call rsedyr()

        control_data%idlast = 0
        control_data%idlast = indices_data%i - (control_data%id1 - 1)
        do j = 1, topology_data%nres
          output_data%resouty(1, j) = output_data%resouty(1, j) / dfloat(control_data%idlast)
          output_data%resouty(2, j) = output_data%resouty(2, j) / dfloat(control_data%idlast)
          output_data%resouty(5, j) = output_data%resouty(5, j) / dfloat(control_data%idlast)
          output_data%resouty(15, j) = output_data%resouty(15, j) / dfloat(control_data%idlast)
          output_data%resouty(16, j) = output_data%resouty(16, j) / dfloat(control_data%idlast)
          output_data%resouty(36, j) = output_data%resouty(36, j) / dfloat(control_data%idlast)
          output_data%resouty(37, j) = output_data%resouty(37, j) / dfloat(control_data%idlast)
          output_data%resouty(38, j) = output_data%resouty(38, j) / dfloat(control_data%idlast)
          output_data%resouty(39, j) = output_data%resouty(39, j) / dfloat(control_data%idlast)
          output_data%resouty(40, j) = output_data%resouty(40, j) / dfloat(control_data%idlast)
          output_data%resouty(41, j) = output_data%resouty(41, j) / dfloat(control_data%idlast)
          if (control_data%iyr >= control_data%iyres(j)) then
            if (indices_data%iscen == 1 .and. control_data%isproj == 0) then
              write (8, 5800) j, control_data%iyr, water_state_data%res_vol(j), output_data%resouty(1, j), &
                output_data%resouty(2, j), output_data%resouty(19, j), output_data%resouty(17, j), &
                output_data%resouty(18, j), output_data%resouty(3, j), output_data%resouty(4, j), &
                output_data%resouty(5, j), &
                (output_data%resouty(k, j), k = 22, 23), output_data%resouty(38, j), &
                (output_data%resouty(k, j), k = 24, 25), output_data%resouty(36, j), &
                (output_data%resouty(k, j), k = 26, 27), output_data%resouty(39, j), &
                (output_data%resouty(k, j), k = 28, 29), output_data%resouty(40, j), &
                (output_data%resouty(k, j), k = 30, 31), output_data%resouty(41, j), &
                (output_data%resouty(k, j), k = 32, 33), output_data%resouty(37, j), &
                (output_data%resouty(k, j), k = 34, 35), water_quality_data%res_seci(j), &
                (output_data%resouty(k, j), k = 6, 16)
            else if (control_data%isproj == 1) then
              write (22, 5800) j, control_data%iyr, water_state_data%res_vol(j), output_data%resouty(1, j), &
                output_data%resouty(2, j), output_data%resouty(19, j), output_data%resouty(17, j), &
                output_data%resouty(18, j), output_data%resouty(3, j), output_data%resouty(4, j), &
                output_data%resouty(5, j), &
                (output_data%resouty(k, j), k = 22, 23), output_data%resouty(38, j), &
                (output_data%resouty(k, j), k = 24, 25), output_data%resouty(36, j), &
                (output_data%resouty(k, j), k = 26, 27), output_data%resouty(39, j), &
                (output_data%resouty(k, j), k = 28, 29), output_data%resouty(40, j), &
                (output_data%resouty(k, j), k = 30, 31), output_data%resouty(41, j), &
                (output_data%resouty(k, j), k = 32, 33), output_data%resouty(37, j), &
                (output_data%resouty(k, j), k = 34, 35), water_quality_data%res_seci(j), &
                (output_data%resouty(k, j), k = 6, 16)
            else if (indices_data%iscen == 1 .and. control_data%isproj == 2) then
              write (8, 6800) j, control_data%iyr, water_state_data%res_vol(j), output_data%resouty(1, j), &
                output_data%resouty(2, j), output_data%resouty(19, j), output_data%resouty(17, j), &
                output_data%resouty(18, j), output_data%resouty(3, j), output_data%resouty(4, j), &
                output_data%resouty(5, j), &
                (output_data%resouty(k, j), k = 22, 23), output_data%resouty(38, j), &
                (output_data%resouty(k, j), k = 24, 25), output_data%resouty(36, j), &
                (output_data%resouty(k, j), k = 26, 27), output_data%resouty(39, j), &
                (output_data%resouty(k, j), k = 28, 29), output_data%resouty(40, j), &
                (output_data%resouty(k, j), k = 30, 31), output_data%resouty(41, j), &
                (output_data%resouty(k, j), k = 32, 33), output_data%resouty(37, j), &
                (output_data%resouty(k, j), k = 34, 35), water_quality_data%res_seci(j), &
                (output_data%resouty(k, j), k = 6, 16), control_data%iyr

            end if
          end if
        end do
      end if

      if (indices_data%curyr > control_data%nyskip) then
        do j = 1, topology_data%nhru
          plant_data%bio_aams(j) = plant_data%bio_aams(j) + plant_data%bio_yrms(j)
          plant_data%lai_aamx(j) = plant_data%lai_aamx(j) + plant_data%lai_yrmx(j)
          plant_data%yldaa(j) = plant_data%yldaa(j) + plant_data%yldanu(j)
        end do

        output_data%wshdaao = output_data%wshdaao + output_data%wshdyro
        pesticide_data%wpstaao = pesticide_data%wpstaao + pesticide_data%wpstyro
        output_data%hruaao = output_data%hruaao + output_data%hruyro
        output_data%wtraa = output_data%wtraa + output_data%wtryr
        output_data%subaao = output_data%subaao + output_data%subyro
        output_data%rchaao = output_data%rchaao + output_data%rchyro
        output_data%resouta = output_data%resouta + output_data%resouty
        pesticide_data%hrupsta = pesticide_data%hrupsta + pesticide_data%hrupsty
      end if

      output_data%wshdyro = 0.
      pesticide_data%wpstyro = 0.
      output_data%hruyro = 0.
      output_data%wtryr = 0.
      output_data%subyro = 0.
      output_data%rchyro = 0.
      output_data%resouty = 0.
      pesticide_data%hrupsty = 0.

    end if

    return
    777 format (i4, 500e12.4)
    779 format (i4, 3f12.4)
    780 format (/,' Year End', i5,' Channel Dimensions ', /,' Reach', &
      '    Depth (m)','  Width (m)','  Slope (m/m)')
    5100 format (1x, a5, a4, 1x, i4, 4x, 1x, 250(e16.4, 1x))
    5200 format (/, 1x, i4, a4, 1x, 10f12.2)
    5300 format (1x, i4, a4, 1x, 10f12.2, /)
    5800 format ('RES   ', i8, 1x, i4, 41e12.4)
    6800 format ('RES   ', i8, 1x, i4, 41e12.4, 1x, i4)
    6300 format (/i5, 15f8.2, 1x, 5f8.2//)
  end subroutine writea
end module swat_writea_kernel
