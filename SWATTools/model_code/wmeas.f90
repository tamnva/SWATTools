module swat_wmeas_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_wndgen_kernel, only: wndgen
  use parm, only: control_data, topology_data, weather_data
  implicit none
  private
  public :: wmeas
contains

  subroutine wmeas

    !> @brief This subroutine reads in wind speed data from file and assigns the Data to HRUs
    !!
    !! @param[in] topology_data%hru_sub(:)
    !!     subbasin in which HRU is located
    !! @param[in] control_data%id1
    !!     first day of simulation in current year (units: julian date)
    !! @param[in,out] control_data%ifirstw
    !!     wind speed data search code 0 first day of wind speed data located in file 1 first day of
    !!     wind speed data not located in file
    !! @param[in] weather_data%iwgage(:)
    !!     HRU wind speed gage data code (gage # for wind speed data used in HRU)
    !! @param[in] control_data%iyr
    !!     beginning year of simulation
    !! @param[in] topology_data%mrg
    !!     maximum number of rainfall/temp gages
    !! @param[in] topology_data%nhru
    !!     number of HRUs in watershed
    !! @param[in] weather_data%nwtot
    !!     total number of wind speed records
    !! @param[out] weather_data%u10(:)
    !!     wind speed for the day in HRU (units: m/s)
    !! @par Local definitions
    !! - idap: julian date of measured weather data (units: julian date)
    !! - inum3sprev: subbasin number of previous HRU
    !! - iyp: last 2 digits of year measured weather data
    !! - k: counter
    !! - l: counter
    !! - u10bsb: generated wind speed for subbasin (units: m/s)
    !! - wndmeas(:): wind speed read from file (units: m/s)
    !! @par Called routines
    !! - SWAT: wndgen
    !!


    ! Local variables
    integer(int64) :: k, iyp, idap, l, inum3sprev
    real(real64) :: u10bsb
    real(real64), dimension (topology_data%mrg) :: wndmeas

    ! Initialize variables for the day
    wndmeas = 0.

    ! Read wind speed data from file
    if (control_data%ifirstw == 0) then
      read (139, 5200) (wndmeas(l), l = 1, weather_data%nwtot)
    else
      control_data%ifirstw = 0
      do
        iyp = 0
        idap = 0
        read (139, 5300) iyp, idap, (wndmeas(l), l = 1, weather_data%nwtot)
        if (iyp + idap <= 0) exit
        if (iyp == control_data%iyr .and. idap == control_data%id1) exit
      end do
    end if

    ! Assign wind speed data to HRUs
    inum3sprev = 0
    do k = 1, topology_data%nhru
      weather_data%u10(k) = wndmeas(weather_data%iwgage(topology_data%hru_sub(k)))
      ! Generate values to replace missing data
      if (weather_data%u10(k) <  -97.) then
        ! Use same generated data for all HRUs in a subbasin
        if (topology_data%hru_sub(k) == inum3sprev .and. topology_data%hru_sub(k) /= 0) then
          weather_data%u10(k) = u10bsb
        else
          call wndgen(k)
          ! Set subbasin generated values
          inum3sprev = 0
          u10bsb = 0.
          inum3sprev = topology_data%hru_sub(k)
          u10bsb = weather_data%u10(k)
        end if
      end if
    end do

    return

    5200 format (7x, 1900f8.3)  ! Pouya
    5300 format (i4, i3, 1900f8.3)  ! Pouya
  end subroutine wmeas
end module swat_wmeas_kernel
