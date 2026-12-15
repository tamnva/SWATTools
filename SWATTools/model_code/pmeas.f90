module swat_pmeas_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_pgen_kernel, only: pgen
  use swat_pgenhr_kernel, only: pgenhr
  use parm, only: control_data, indices_data, pesticide_data, topology_data, water_flux_data, &
    & weather_data
  implicit none
  private
  public :: pmeas
contains

  subroutine pmeas

    !> @brief This subroutine reads in precipitation data and assigns it to the Proper subbasins
    !!
    !! @param[in] topology_data%hru_sub(:)
    !!     number of subbasin in which HRU is located
    !! @param[in] indices_data%i
    !!     current day of simulation (units: julian date)
    !! @param[in] control_data%id1
    !!     first day of simulation in current year (units: julian date)
    !! @param[in] control_data%ievent
    !!     rainfall/runoff code 0 daily rainfall/curve number technique 1 sub-daily
    !!     rainfall/Green&Ampt/hourly routing 3 sub-daily rainfall/Green&Ampt/hourly routing
    !! @param[in,out] weather_data%ifirstpcp(:)
    !!     precipitation data search code 0 first day of precipitation data located in file 1 first
    !!     day of precipitation data not located in file
    !! @param[in] weather_data%irgage(:)
    !!     HRU rain gage data code (gage # for rainfall data used in HRU)
    !! @param[in] control_data%iyr
    !!     beginning year of simulation
    !! @param[in] topology_data%mrg
    !!     maximum number of rainfall/temp gages
    !! @param[in] topology_data%nhru
    !!     number of HRUs in watershed
    !! @param[in] weather_data%nrgage
    !!     number of raingage files
    !! @param[in] weather_data%nrgfil
    !!     number of rain gage per file
    !! @param[in] weather_data%nrtot
    !!     total number of rain gages
    !! @param[in] control_data%nstep
    !!     number of lines of rainfall data for each day
    !! @param[out] weather_data%rainsub(:,:)
    !!     precipitation for the time step during the day in HRU (units: mm H2O)
    !! @param[out] water_flux_data%subp(:)
    !!     precipitation for the day in HRU (units: mm H2O)
    !! @par Local definitions
    !! - a: check for hour/min ":" on first time step of day (units: NA)
    !! - flag: flag to locate first day of simulation in precipitation file
    !! - hrmeas(:,:): precipitation falling in hour on day of simulation (units: mm H2O)
    !! - idap: julian date of measured weather data (units: julian date)
    !! - ihour: hour of measured weather data (0 - 23)
    !! - ii: counter
    !! - imin: minute of measured weather data within hour
    !! - inum3sprev: subbasin number of previous HRU
    !! - iyp: last 2 digits of year measured weather data
    !! - k: counter
    !! - kk1: gage code for first dataset in weather file
    !! - kk2: gage code for last dataset in weather file
    !! - l: counter
    !! - rainsb(:,:): precipitation falling in time increment defined by IDT (units: mm H2O)
    !! - rbsb: generated precipitation for subbasin (units: mm H2O)
    !! - rmeas(:): precipitation read in from file (units: mm H2O)
    !! @par Called routines
    !! - SWAT subroutines: pgen
    !!


    ! Local variables
    character (len=1) :: a
    integer(int64) :: k, kk1, kk2, iyp, idap, l, inum3sprev, ii
    integer(int64) :: ihour, imin, flag
    real(real64) :: rbsb
    real(real64), dimension (topology_data%mrg) :: rmeas
    real(real64), dimension (:, :), allocatable :: rainsb
    if (control_data%nstep > 0) then
      allocate (rainsb(topology_data%mrg, control_data%nstep))
    end if

    inum3sprev = 0

    ! Initialize variables for the day
    rmeas = 0.
    if (control_data%nstep > 0) then
      rainsb = 0.
    end if

    select case (control_data%ievent)
    case (0)  ! Daily rainfall

      ! Read precipitation data from files
      do k = 1, weather_data%nrgage
        ! Calculate gage id codes for first and last dataset in file
        kk1 = 0
        kk2 = 0
        kk1 = weather_data%nrgfil * (k - 1) + 1
        if (k == weather_data%nrgage) then
          kk2 = weather_data%nrtot
        else
          kk2 = kk1 + (weather_data%nrgfil - 1)
        end if

        ! Read data from file
        if (weather_data%ifirstpcp(k) == 0) then
          read (100+k, 5000) (rmeas(l), l = kk1, kk2)
        else
          weather_data%ifirstpcp(k) = 0
          do
            iyp = 0
            idap = 0
            read (100+k, 5100) iyp, idap, (rmeas(l), l = kk1, kk2)
            if (iyp + idap <= 0) exit
            if (iyp == control_data%iyr .and. idap == control_data%id1) exit
          end do
        end if
      end do

      ! Assign precipitation data to HRUsoutput.std

      inum3sprev = 0
      do k = 1, topology_data%nhru
        water_flux_data%subp(k) = rmeas(weather_data%irgage(topology_data%hru_sub(k)))
        ! Generate data to replace missing values
        if (water_flux_data%subp(k) < -97.) then
          ! Use same generated data for all HRUs in a subbasin
          if (topology_data%hru_sub(k) == inum3sprev .and. topology_data%hru_sub(k) /= 0) then
            water_flux_data%subp(k) = rbsb
            if (control_data%ievent == 1) then
              do l = 1, control_data%nstep
                weather_data%rainsub(k, l) = pesticide_data%rstpbsb(l)
              end do
            end if
          else
            call pgen(k)
            ! Set subbasin generated values
            inum3sprev = 0
            rbsb = 0.
            inum3sprev = topology_data%hru_sub(k)
            rbsb = water_flux_data%subp(k)
            if (control_data%ievent == 1) then
              pesticide_data%rstpbsb(:) = 0.
              do l = 1, control_data%nstep
                pesticide_data%rstpbsb(l) = weather_data%rainsub(k, l)
              end do
            end if
          end if
        else
          if (control_data%ievent == 1 .and. water_flux_data%subp(k) >= 0.01) call pgenhr(k)
        end if
      end do

    case (1)  ! Subdaily precipitation

      ! Read precipitation data from files
      do k = 1, weather_data%nrgage
        ! Calculate gage id codes for first and last dataset in file
        kk1 = 0
        kk2 = 0
        kk1 = weather_data%nrgfil * (k - 1) + 1
        if (k == weather_data%nrgage) then
          kk2 = weather_data%nrtot
        else
          kk2 = kk1 + (weather_data%nrgfil - 1)
        end if

        ! Read data from file
        if (weather_data%ifirstpcp(k) == 0) then
          read (100+k, 5300) a
          backspace (100+k)
          if (a /= " ") then  ! Subdaily precip on day
            do ii = 1, control_data%nstep
              flag = 0
              ihour = 0
              imin = 0
              a = ""
              read (100+k, 5200) iyp, idap, ihour, imin, &
                (rainsb(l, ii), l = kk1, kk2)
              if (iyp /= control_data%iyr .or. idap /= indices_data%i) flag = 1
              if (flag == 1) then
                write (24, 5400) control_data%iyr, indices_data%i
              end if
              do l = kk1, kk2
                if (rainsb(l, ii)<-97) then
                  call pgen(k)
                  rainsb(l, ii) = water_flux_data%subp(k) / control_data%nstep
                end if
                rmeas(l) = rmeas(l) + rainsb(l, ii)
              end do
            end do
          else  ! No precip on day
            read (100+k, 5201) iyp, idap, (rmeas(l), l = kk1, kk2)
            flag = 0
            if (iyp /= control_data%iyr .or. idap /= indices_data%i) flag = 1
            if (flag == 1) then
              write (24, 5400) control_data%iyr, indices_data%i
            end if
            do l = kk1, kk2
              do ii = 1, control_data%nstep
                rainsb(l, ii) = 0.
              end do
              rmeas(l) = 0.
            end do
          end if
        else
          weather_data%ifirstpcp(k) = 0
          flag = 0
          do
            iyp = 0
            idap = 0
            read (100+k, 5202) iyp, idap, ihour, a, imin, &
              (rainsb(l, 1), l = kk1, kk2)
            if (iyp == control_data%iyr .and. idap == indices_data%i) flag = 1
            if (flag == 1) then
              if (a /= " ") then
                do l = kk1, kk2
                  if (rainsb(l, 1)<-97) then
                    call pgen(k)
                    rainsb(l, 1) = water_flux_data%subp(k) / control_data%nstep
                  end if
                  rmeas(l) = rmeas(l) + rainsb(l, 1)
                end do
                do ii = 2, control_data%nstep
                  ihour = 0
                  imin = 0
                  read (100+k, 5200) iyp, idap, ihour, imin, &
                    (rainsb(l, ii), l = kk1, kk2)
                  do l = kk1, kk2
                    if (rainsb(l, 1)<-97) then
                      call pgen(k)
                      rainsb(l, 1) = water_flux_data%subp(k) / control_data%nstep
                    end if
                    rmeas(l) = rmeas(l) + rainsb(l, ii)
                  end do
                end do
              else
                do l = kk1, kk2
                  rmeas(l) = rainsb(l, 1)
                  do ii = 1, control_data%nstep
                    rainsb(l, ii) = 0.
                  end do
                end do
              end if
            end if
            if (flag == 1) exit
          end do
        end if
      end do

      ! Assign precipitation data to HRUs
      ! Missing precipitation data cannot be generated for
      ! Sub-daily simulation
      do k = 1, topology_data%nhru
        water_flux_data%subp(k) = rmeas(weather_data%irgage(topology_data%hru_sub(k)))
        do ii = 1, control_data%nstep
          weather_data%rainsub(k, ii) = rainsb(weather_data%irgage(topology_data%hru_sub(k)), ii)
        end do
        ! Generate data to replace missing values
        if (water_flux_data%subp(k) < -97.) then
          ! Use same generated data for all HRUs in a subbasin
          if (topology_data%hru_sub(k) == inum3sprev .and. topology_data%hru_sub(k) /= 0) then
            water_flux_data%subp(k) = rbsb
            if (control_data%ievent == 1) then
              do l = 1, control_data%nstep
                weather_data%rainsub(k, l) = pesticide_data%rstpbsb(l)
              end do
            end if
          else
            call pgen(k)
            ! Set subbasin generated values
            inum3sprev = 0
            rbsb = 0.
            inum3sprev = topology_data%hru_sub(k)
            rbsb = water_flux_data%subp(k)
            pesticide_data%rstpbsb(:) = 0.
            do l = 1, control_data%nstep
              pesticide_data%rstpbsb(l) = weather_data%rainsub(k, l)
            end do
          end if
        end if
      end do

    end select

    if (control_data%nstep > 0) then
      deallocate (rainsb)
    end if

    return
    5000 format (7x, 1800f5.1)  ! SWAT2012 Code
    5100 format (i4, i3, 1800f5.1)  ! SWAT2012 Code
    5200 format (i4, i3, i2, 1x, i2, 300f6.2)
    5201 format (i4, i3, 5x, 300f5.1)
    5202 format (i4, i3, i2, a1, i2, 300f6.2)
    5300 format (9x, a1)
    5400 format (10x,"ERROR: Precipitation data dates do not match for", &
      " simulation year: ", i4," and julian date: ", i3)
  end subroutine pmeas
end module swat_pmeas_kernel
