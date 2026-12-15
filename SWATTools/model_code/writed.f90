module swat_writed_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_rchday_kernel, only: rchday
  use swat_rseday_kernel, only: rseday
  use parm, only: control_data, hydrology_data, indices_data, output_data, pesticide_data, soil_data, &
    & topology_data, water_state_data
  implicit none
  private
  public :: writed
contains

  subroutine writed

    !> @brief This subroutine contains the daily output writes
    !!
    !! @param[in] topology_data%da_ha
    !!     area of watershed in hectares (units: ha)
    !! @param[in] pesticide_data%hrupest(:)
    !!     pesticide use flag: 0: no pesticides used in HRU 1: pesticides used in HRU
    !! @param[in] pesticide_data%hrupstd(:,1,:)
    !!     amount of pesticide type in surface runoff contribution to stream from HRU on day (in
    !!     solution) (units: mg pst)
    !! @param[in] pesticide_data%hrupstd(:,2,:)
    !!     amount of pesticide type in surface runoff contribution to stream from HRU on day (sorbed
    !!     to sediment) (units: mg pst)
    !! @param[in] control_data%iida
    !!     current day of simulation (units: julian date)
    !! @param[in] output_data%iprint
    !!     print code: 0 monthly 1 daily 2 annually
    !! @param[in] control_data%iprp
    !!     print code for output.pes file 0 do not print pesticide output 1 print pesticide output
    !! @param[in] control_data%isproj
    !!     special project code: 1 test rewind (run simulation twice)
    !! @param[in] control_data%iyr
    !!     year being simulated (eg 1980) (units: year)
    !! @param[in] output_data%mstdo
    !!     watershed output array size
    !! @param[in] topology_data%nhru
    !!     number of HRUs in watershed
    !! @param[in] topology_data%npmx
    !!     number of different pesticides used in the simulation
    !! @param[in] topology_data%subtot
    !!     number of subbasins in watershed
    !! @param[in] output_data%wshddayo(1)
    !!     average amountof precipitation in watershed for the day (units: mm H2O)
    !! @param[in] output_data%wshddayo(3)
    !!     surface runoff in watershed for day (units: mm H2O)
    !! @param[in] output_data%wshddayo(4)
    !!     lateral flow contribution to streamflow in watershed for day (units: mm H2O)
    !! @param[in] output_data%wshddayo(5)
    !!     water percolation past bottom of soil profile in watershed for day (units: mm H2O)
    !! @param[in] output_data%wshddayo(6)
    !!     water yield to streamflow from HRUs in watershed for day (units: mm H2O)
    !! @param[in] output_data%wshddayo(7)
    !!     actual evapotranspiration in watershed for day (units: mm H2O)
    !! @param[in,out] output_data%wshddayo(12)
    !!     sediment yield from HRUs in watershed for day (units: metric tons)
    !! @param[in] output_data%wshddayo(35)
    !!     amount of water stored in soil profile in watershed for day (units: mm H2O)
    !! @param[in] output_data%wshddayo(40)
    !!     organic N loading to stream in watershed for day (units: kg N/ha)
    !! @param[in] output_data%wshddayo(41)
    !!     organic P loading to stream in watershed for day (units: kg P/ha)
    !! @param[in] output_data%wshddayo(42)
    !!     nitrate loading to stream in surface runoff in watershed for day (units: kg N/ha)
    !! @param[in] output_data%wshddayo(43)
    !!     soluble P loading to stream in watershed for day (units: kg P/ha)
    !! @param[in] output_data%wshddayo(44)
    !!     plant uptake of N in watershed for day (units: kg N/ha)
    !! @param[in] output_data%wshddayo(45)
    !!     nitrate loading to stream in lateral flow in watershed for day (units: kg N/ha)
    !! @param[in] output_data%wshddayo(46)
    !!     nitrate percolation past bottom of soil profile in watershed for day (units: kg N/ha)
    !! @param[in] output_data%wshddayo(104)
    !!     groundwater contribution to stream in watershed on day (units: mm H2O)
    !! @param[in] output_data%wshddayo(108)
    !!     potential evapotranspiration in watershed on day (units: mm H2O)
    !! @param[in] output_data%wshddayo(109)
    !!     drainage tile flow contribution to stream in watershed on day (units: mm H2O)
    !! @param[out] pesticide_data%hrupstm(:,1,:)
    !!     amount of pesticide type in surface runoff contribution to stream from HRU during month
    !!     (in solution) (units: mg pst)
    !! @param[out] pesticide_data%hrupstm(:,2,:)
    !!     amount of pesticide type in surface runoff contribution to stream from HRU during month
    !!     (sorbed to sediment) (units: mg pst)
    !! @param[out] pesticide_data%hrupstm(:,3,:)
    !!     total pesticide loading to stream in surface runoff from HRU during month (units: mg
    !!     pst/ha)
    !! @param[out] output_data%wshdmono(:)
    !!     watershed monthly output array (see definitions for wshddayo array elements) (units:
    !!     varies)
    !! @par Local definitions
    !! - j: counter
    !! - k: counter
    !! - pstsum: pesticide loading in watershed (units: mg pst)
    !! @par Called routines
    !! - SWAT: rchday
    !!
    ! Local variables
    integer(int64) :: j1

    integer(int64) :: j, k
    real(real64) :: pstsum

    ! Write statement to new output file (output.swr)
    ! Writes out the amount of water stored in the soil layer
    if (output_data%isto > 0) then
      do j = 1, topology_data%nhru
        write (129, 5000) control_data%iida, j, topology_data%subnum(j), topology_data%hruno(j), (water_state_data%sol_st(j1, j), &
          j1 = 1, soil_data%sol_nly(j))
      end do
    end if

    if (output_data%iprint == 1.or.output_data%iprint==3) then
      if (topology_data%da_ha < 1.e-9) then
        call rchday()
        call rseday()
        return
      end if

      ! Daily write to output.std
      if (indices_data%iscen == 1) then
        write (26, 6200) control_data%iida, output_data%wshddayo(1), output_data%wshddayo(3), output_data%wshddayo(4), &
          output_data%wshddayo(104), output_data%wshddayo(5), output_data%wshddayo(109), &
          output_data%wshddayo(35), output_data%wshddayo(7), output_data%wshddayo(108), &
          output_data%wshddayo(6), output_data%wshddayo(12) / topology_data%da_ha, output_data%wshddayo(42), &
          output_data%wshddayo(45), output_data%wshddayo(46), output_data%wshddayo(44), &
          output_data%wshddayo(40), output_data%wshddayo(43), output_data%wshddayo(41), &
          output_data%wshddayo(111)
      else if (control_data%isproj == 1) then
        write (19, 6200) control_data%iida, output_data%wshddayo(1), output_data%wshddayo(3), output_data%wshddayo(4), &
          output_data%wshddayo(104), output_data%wshddayo(5), output_data%wshddayo(109), &
          output_data%wshddayo(35), output_data%wshddayo(7), output_data%wshddayo(108), &
          output_data%wshddayo(6), output_data%wshddayo(12) / topology_data%da_ha, output_data%wshddayo(42), &
          output_data%wshddayo(45), output_data%wshddayo(46), output_data%wshddayo(44), &
          output_data%wshddayo(40), output_data%wshddayo(43), output_data%wshddayo(41)
      end if

      ! Daily write to pesticide output file (output.pes) for HRUs
      do j = 1, topology_data%nhru
        if (pesticide_data%hrupest(j) == 1) then
          pstsum = 0.
          do k = 1, topology_data%npmx
            pstsum = pstsum + pesticide_data%hrupstd(k, 1, j) + pesticide_data%hrupstd(k, 2, j)
          end do
          if (pstsum > 0. .and. control_data%iprp == 1) then
            write (30, 5100) topology_data%subnum(j), topology_data%hruno(j), control_data%iyr, control_data%iida, &
              (pesticide_data%hrupstd(k, 1, j), pesticide_data%hrupstd(k, 2, j), k = 1, topology_data%npmx)
          end if
        end if
      end do

      ! Write daily reach output
      call rchday()

      ! Write daily sediment routing output (.sed)
      call rseday()

    end if

    ! Write velocities for steve/woody in temp file (Balaji)
    if (output_data%itemp == 1 .and. topology_data%nrch > 0) then
      write (141, 5001) control_data%iida, control_data%iyr, (hydrology_data%vel_chan(k), k= 1, topology_data%nrch)
      write (142, 5001) control_data%iida, control_data%iyr, (hydrology_data%dep_chan(k), k= 1, topology_data%nrch)
    end if

    ! Monthly watershed output
    output_data%wshddayo(12) = output_data%wshddayo(12) / (topology_data%da_ha + 1.e-6)

    output_data%wshdmono = output_data%wshdmono + output_data%wshddayo
    pesticide_data%wpstmono = pesticide_data%wpstmono + pesticide_data%wpstdayo
    pesticide_data%hrupstm = pesticide_data%hrupstm + pesticide_data%hrupstd

    return

    5000 format (i5, 1x, i5, 1x, a5, a4, 1x, 500e12.4)
    5001 format(2i5, 500f12.4)
    5100 format(1x, a5, a4, 1x, i4, 1x, i3, 1x, 250(e16.4, 1x))
    5200 format(i7, i9, i6, i5, 1x, e9.4, f12.3, f7.1, f14.3)
    6200 format(i5, 15f8.2, 1x, 4f8.2)
  end subroutine writed
end module swat_writed_kernel
