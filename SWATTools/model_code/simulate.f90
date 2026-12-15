module swat_time_loop
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_gcycl_kernel, only: gcycl
  use swat_newtillmix_kernel, only: newtillmix
  use swat_operatn_kernel, only: operatn
  use swat_resetlu_kernel, only: resetlu
  use swat_sim_initday_kernel, only: sim_initday
  use swat_sim_inityr_kernel, only: sim_inityr
  use swat_soil_write_kernel, only: soil_write
  use swat_std3_kernel, only: std3
  use swat_writed_kernel, only: writed
  use swat_writem_kernel, only: writem
  use swat_xmon_kernel, only: xmon
  use swat_network, only: watershed_network
  use swat_weather, only: clicon
  use parm, only: carbon_data, control_data, hydrology_data, indices_data, input_data, &
    & management_data, nitrogen_data, output_data, phosphorus_data, plant_data, soil_data, &
    & topology_data, water_flux_data, watershed_data, weather_data
  implicit none
  private
  public :: simulate
contains

  subroutine simulate(network)

    !> @brief This subroutine contains the loops governing the modeling of processes
    !!
    !! @details
    !! In the watershed
    !! @param[in] soil_data%biomix(:)
    !!     biological mixing efficiency. Mixing of soil due to activity of earthworms and other soil
    !!     biota. Mixing is performed at the end of every calendar year.
    !! @param[in,out] plant_data%hi_targ(:,:,:)
    !!     harvest index target of cover defined at planting (units: (kg/ha)/(kg/ha))
    !! @param[in,out] management_data%icr(:)
    !!     sequence number of crop grown within the current year
    !! @param[in] control_data%idaf
    !!     beginning day of simulation (units: julian date)
    !! @param[in] control_data%idal
    !!     ending day of simulation (units: julian date)
    !! @param[in,out] plant_data%idplt(:)
    !!     land cover code from crop.dat
    !! @param[in] plant_data%igro(:)
    !!     land cover status code: 0 no land cover currently growing 1 land cover growing
    !! @param[in,out] control_data%iyr
    !!     beginning year of simulation
    !! @param[in] topology_data%mcr
    !!     max number of crops grown per year
    !! @param[in] control_data%nbyr
    !!     number of years in simulation management_data%ncrops(:,:,:)|
    !! @param[in] topology_data%nhru
    !!     number of HRUs in watershed
    !! @param[in,out] management_data%nro(:)
    !!     sequence number of year in rotation
    !! @param[in] management_data%nrot(:)
    !!     number of years of rotation
    !! @param[in] control_data%nyskip
    !!     number of years to not print output
    !! @param[in,out] plant_data%phu_plt(:)
    !!     total number of heat units to bring plant to maturity (units: heat units)
    !! @param[in] water_flux_data%sub_lat(:)
    !!     latitude of HRU/subbasin (units: degrees)
    !! @param[in] plant_data%tnyld(:)
    !!     modifier for autofertilization target nitrogen content for plant (units: kg N/kg yield)
    !! @param[in,out] plant_data%tnylda(:)
    !!     estimated/target nitrogen content of yield used in autofertilization (units: kg N/kg
    !!     yield)
    !! @param[out] indices_data%curyr
    !!     current year in simulation (sequence)
    !! @param[out] plant_data%hvstiadj(:)
    !!     optimal harvest index for current time during growing season (units: (kg/ha)/(kg/ha))
    !! @param[out] indices_data%i
    !!     current day in simulation--loop counter (units: julian date)
    !! @param[out] control_data%id1
    !!     first day of simulation in current year (units: julian date)
    !! @param[out] control_data%iida
    !!     day being simulated (current julian day) (units: julian date)
    !! @param[out] control_data%leapyr
    !!     leap year flag: 0 leap year 1 regular year management_data%ncrops(:,:,:)|
    !! @param[out] management_data%ncut(:)
    !!     sequence number of harvest operation within a year
    !! @param[out] control_data%ndmo(:)
    !!     cumulative number of days accrued in the month since the simulation began where the array
    !!     location number is the number of the month (units: days)
    !! @param[out] management_data%ntil(:)
    !!     sequence number of tillage operation within current year
    !! @param[out] plant_data%phuacc(:)
    !!     fraction of plant heat units accumulated
    !! @par Local definitions
    !! - ic: counter
    !! - idlst: last day of simulation in current year (units: julian date)
    !! - iix: sequence number of current year in rotation
    !! - iiz: sequence number of current crop grown within the current year
    !! - j: counter
    !! - xx: current year in simulation sequence
    !! @par Called routines
    !! - Intrinsic: Mod, real*8
    !! - SWAT: sim_inityr, std3, xmon, sim_initday, clicon, command
    !! - SWAT: writed, writem, tillmix
    !!


    ! Input variables
    type(watershed_network), intent(in) :: network

    ! Local variables
    integer(int64) :: loop_index_curyr, loop_index_i, loop_index_ihru
    integer(int64) :: idlst, j, ic, mon, ii, k, l, ly, isb
    integer(int64) :: iyp, idap, iyr_at, mo_at
    real(real64) :: xx
    integer(int64) :: eof

    eof = 0

    do loop_index_curyr = 1, control_data%nbyr
      indices_data%curyr = loop_index_curyr
      write (*, 1234) loop_index_curyr

      ! Initialize annual variables
      call sim_inityr()

      ! Write header for watershed annual table in .std file
      call std3()

      ! Determine beginning and ending dates of simulation in current year
      if (mod(control_data%iyr, 4) == 0) then
        control_data%leapyr = 0  ! Leap year
        control_data%ndays = control_data%ndays_leap
      else
        control_data%leapyr = 1  ! Regular year
        control_data%ndays = control_data%ndays_noleap
      end if

      ! Set beginning day of simulation for year
      control_data%id1 = 0
      if (loop_index_curyr == 1 .and. control_data%idaf > 0) then
        control_data%id1 = control_data%idaf
      else
        control_data%id1 = 1
      end if

      ! Set ending day of simulation for year
      idlst = 0
      if (loop_index_curyr == control_data%nbyr .and. control_data%idal > 0) then
        idlst = control_data%idal
      else
        idlst = 366 - control_data%leapyr
      end if

      ! Set current julian date to begin annual simulation
      control_data%iida = 0
      control_data%iida = control_data%id1

      call xmon()
      if (control_data%ifirstatmo == 1) then
        control_data%ifirstatmo = 0
        if (control_data%iatmodep == 1) then
          iyr_at = control_data%iyr_atmo1
          mo_at = control_data%mo_atmo1
          do
            indices_data%mo_atmo = indices_data%mo_atmo + 1
            if (iyr_at == control_data%iyr .and. mo_at == indices_data%i_mo) exit
            mo_at = mo_at + 1
            if (mo_at > 12) then
              mo_at = 1
              iyr_at = iyr_at + 1
            end if
            if (indices_data%mo_atmo > 1000) exit
          end do
        end if
      end if

      do loop_index_i = control_data%id1, idlst  ! Begin daily loop
        indices_data%i = loop_index_i

        ! Screen print days of the year for subdaily runs
        if (control_data%ievent > 0) then
          write(*,'(3x,I5,a6,i4)') control_data%iyr,'  day:', control_data%iida
        end if

        ! If last day of month
        if (indices_data%i_mo /= control_data%mo_chk) then
          control_data%immo = control_data%immo + 1
        end if

        ! Initialize variables at beginning of day
        call sim_initday()
        ! Added for Srini in output.mgt nitrogen and phosphorus nutrients per JGA by gsm 9/8/2011

        nitrogen_data%sol_sumno3 = 0.
        phosphorus_data%sol_sumsolp = 0.
        do j = 1, topology_data%mhru
          do ly = 1, soil_data%sol_nly(j)
            nitrogen_data%sol_sumno3(j) = nitrogen_data%sol_sumno3(j) + nitrogen_data%sol_no3(ly, j) + &
              nitrogen_data%sol_nh3(ly, j)
            phosphorus_data%sol_sumsolp(j) = phosphorus_data%sol_sumsolp(j) + phosphorus_data%sol_solp(ly, j)
          end do
        end do

        if ( control_data%fcstyr == control_data%iyr .and. control_data%fcstday == loop_index_i) then
          weather_data%ffcst = 1
          weather_data%pcpsim = 2
          weather_data%tmpsim = 2
          weather_data%rhsim = 2
          weather_data%slrsim = 2
          weather_data%wndsim = 2
          control_data%igen = control_data%igen + indices_data%iscen
          call gcycl()
          do j = 1, topology_data%subtot
            ii = 0
            ii = weather_data%fcst_reg(j)
            if (ii <= 0) ii = 1
            do mon = 1, 12
              weather_data%tmpmx(mon, j) = 0.
              weather_data%tmpmn(mon, j) = 0.
              weather_data%tmpstdmx(mon, j) = 0.
              weather_data%tmpstdmn(mon, j) = 0.
              weather_data%pcp_stat(mon, 1, j) = 0.
              weather_data%pcp_stat(mon, 2, j) = 0.
              weather_data%pcp_stat(mon, 3, j) = 0.
              weather_data%pr_w(1, mon, j) = 0.
              weather_data%pr_w(2, mon, j) = 0.
              weather_data%tmpmx(mon, j) = weather_data%ftmpmx(mon, ii)
              weather_data%tmpmn(mon, j) = weather_data%ftmpmn(mon, ii)
              weather_data%tmpstdmx(mon, j) = weather_data%ftmpstdmx(mon, ii)
              weather_data%tmpstdmn(mon, j) = weather_data%ftmpstdmn(mon, ii)
              weather_data%pcp_stat(mon, 1, j) = weather_data%fpcp_stat(mon, 1, ii)
              weather_data%pcp_stat(mon, 2, j) = weather_data%fpcp_stat(mon, 2, ii)
              weather_data%pcp_stat(mon, 3, j) = weather_data%fpcp_stat(mon, 3, ii)
              weather_data%pr_w(1, mon, j) = weather_data%fpr_w(1, mon, ii)
              weather_data%pr_w(2, mon, j) = weather_data%fpr_w(2, mon, ii)
            end do
          end do
        end if

        watershed_data%dtot = watershed_data%dtot + 1.
        control_data%nd_30 = control_data%nd_30 + 1
        if (control_data%nd_30 > 30) control_data%nd_30 = 1

        if (loop_index_curyr > control_data%nyskip) control_data%ndmo(indices_data%i_mo) = control_data%ndmo(indices_data%i_mo) + 1

        if (weather_data%pcpsim < 3) call clicon()  ! Read in/generate weather
        if (control_data%iatmodep == 2) then
          read (127, *, iostat=eof) iyp, idap, (nitrogen_data%rammo_d(l), nitrogen_data%rcn_d(l), &
            nitrogen_data%drydep_nh4_d(l), nitrogen_data%drydep_no3_d(l), l=1, input_data%matmo)
          if (eof < 0) exit
        end if

        if (management_data%ida_lup(management_data%no_lup) == loop_index_i .and. control_data%iyr_lup(management_data%no_lup) == control_data%iyr) then
          call resetlu()
          management_data%no_lup = management_data%no_lup + 1
        end if

        call network%advance()

        if (control_data%idaf > 180 .and. loop_index_i == 180) then
          do loop_index_ihru = 1, topology_data%nhru
            indices_data%ihru = loop_index_ihru
            if (water_flux_data%sub_lat(topology_data%hru_sub(loop_index_ihru)) < 0) then
              if (management_data%mgtop(management_data%nop(loop_index_ihru), loop_index_ihru) /=17) then
                plant_data%dorm_flag = 1
                call operatn()
                plant_data%dorm_flag = 0
              end if
              management_data%nop(loop_index_ihru) = management_data%nop(loop_index_ihru) + 1

              if (management_data%nop(loop_index_ihru) > management_data%nopmx(loop_index_ihru)) then
                management_data%nop(loop_index_ihru) = 1
              end if

              plant_data%phubase(loop_index_ihru) = 0.
              management_data%yr_skip(loop_index_ihru) = 0
            end if
          end do
        end if
        indices_data%ihru = topology_data%nhru + 1

        ! Write daily and/or monthly output
        if (loop_index_curyr > control_data%nyskip) then
          call writed()

          ! Output.sol file
          if (output_data%isol == 1) call soil_write()

          control_data%iida = loop_index_i + 1
          call xmon()
          call writem()
        else
          control_data%iida = loop_index_i + 1
          call xmon()
        end if

        if (control_data%ievent>0) then
          hydrology_data%qhy(:, :, hydrology_data%ihx(1))=0.
          ii=hydrology_data%ihx(1)
          do k=2, 4
            hydrology_data%ihx(k-1)=hydrology_data%ihx(k)
          end do
          hydrology_data%ihx(4)=ii
        end if

      end do  ! End daily loop
      indices_data%i = loop_index_i

      ! Perform end-of-year processes
      do isb = 1, topology_data%msub
        ! Srin co2 (EPA)
        ! Increment co2 concentrations
        carbon_data%co2(isb) = carbon_data%co2_x2 * loop_index_curyr **2 + carbon_data%co2_x * loop_index_curyr + carbon_data%co2(isb)
      end do

      do j = 1, topology_data%nhru
        ! Compute biological mixing at the end of every year

        if (soil_data%biomix(j) > .001) call newtillmix (j, soil_data%biomix(j))

        ! Update sequence number for year in rotation to that of
        ! The next year and reset sequence numbers for operations
        if (plant_data%idplt(j) > 0) then
          if (plant_data%idc(plant_data%idplt(j)) == 7) then
            management_data%curyr_mat(j) = management_data%curyr_mat(j) + 1
            management_data%curyr_mat(j) = min(management_data%curyr_mat(j), &
              plant_data%mat_yrs(plant_data%idplt(j)))
          end if
        end if

        ! Update target nitrogen content of yield with data from
        ! Year just simulated
        do ic = 1, topology_data%mcr
          xx = 0.
          xx = dfloat(loop_index_curyr)
          plant_data%tnylda(j) = (plant_data%tnylda(j) * xx + plant_data%tnyld(j)) / (xx + 1.)
        end do

        if (control_data%idaf < 181) then
          if (management_data%mgtop(management_data%nop(j), j) /= 17) then
            plant_data%dorm_flag = 1
            indices_data%ihru = j
            call operatn()
            plant_data%dorm_flag = 0
          end if
          management_data%nop(j) = management_data%nop(j) + 1

          if (management_data%nop(j) > management_data%nopmx(j)) then
            management_data%nop(j) = 1
          end if

          plant_data%phubase(j) = 0.
          management_data%yr_skip(j) = 0
        end if
        if (management_data%mgtop(management_data%nop(j), j) == 17) then
          management_data%nop(j) = management_data%nop(j) + 1
          if (management_data%mgtop(management_data%nop(j), j) == 17) then
            management_data%yr_skip(j) = 1
          end if
        end if

      end do

      ! Update simulation year
      control_data%iyr = control_data%iyr + 1
    end do  ! End annual loop
    indices_data%curyr = loop_index_curyr

    return
    1234 format (1x,' Executing year ', i4)
  end subroutine simulate
end module swat_time_loop
