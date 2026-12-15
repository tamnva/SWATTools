module swat_tmeas_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_tgen_kernel, only: tgen
  use swat_weatgn_kernel, only: weatgn
  use parm, only: control_data, topology_data, weather_data
  implicit none
  private
  public :: tmeas
contains

  subroutine tmeas

    !> @brief This subroutine reads in temperature data and assigns it to the HRUs
    !!
    !! @param[in] topology_data%hru_sub(:)
    !!     subbasin in which HRU is located
    !! @param[in] control_data%id1
    !!     first day of simulation in current year (units: julian date)
    !! @param[in,out] weather_data%ifirstt(:)
    !!     temperature data search code 0 first day of temperature data located in file 1 first day
    !!     of temperature data not located in file
    !! @param[in] weather_data%itgage(:)
    !!     HRU temperature gage data code (gage # for temperature data used in HRU)
    !! @param[in] control_data%iyr
    !!     beginning year of simulation
    !! @param[in] topology_data%mrg
    !!     maximum number of rainfall/temp gages
    !! @param[in] topology_data%nhru
    !!     number of HRUs in watershed
    !! @param[in] weather_data%ntgage
    !!     number of temperature gage files
    !! @param[in] weather_data%ntgfil
    !!     number of temperature gages per file
    !! @param[in] weather_data%nttot
    !!     total number of temperature gages
    !! @param[out] weather_data%tmn(:)
    !!     minimum temperature for the day in HRU (units: deg C)
    !! @param[out] weather_data%tmx(:)
    !!     maximum temperature for the day in HRU (units: deg C)
    !! @par Local definitions
    !! - idap: julian date of measured weather data (units: julian date)
    !! - inum3sprev: subbasin number of previous HRU
    !! - iyp: last 2 digits of year measured weather data
    !! - k: counter
    !! - kk1: gage code for first dataset in weather file
    !! - kk2: gage code for last dataset in weather file
    !! - l: counter
    !! - tmnbsb: generated minimum temperature for subbasin (units: deg C)
    !! - tmxbsb: generated maximum temperature for subbasin (units: deg C)
    !! - tnmeas(:): minimum temperature read in from file (units: deg C)
    !! - txmeas(:): maximum temperature read in from file (units: deg C)
    !! @par Called routines
    !! - SWAT subroutines: tgen, weatgn
    !!


    ! Local variables
    integer(int64) :: k, kk1, kk2, iyp, idap, l, inum3sprev
    real(real64) :: tmxbsb, tmnbsb
    real(real64), dimension (topology_data%mrg) :: txmeas, tnmeas

    ! Initialize variables for the day
    txmeas = 0.
    tnmeas = 0.

    ! Read temperature data from files
    do k = 1, weather_data%ntgage
      ! Calculate gage id codes for first and last dataset in file
      kk1 = 0
      kk2 = 0
      kk1 = weather_data%ntgfil * (k - 1) + 1
      if (k == weather_data%ntgage) then
        kk2 = weather_data%nttot
      else
        kk2 = kk1 + (weather_data%ntgfil - 1)
      end if

      ! Read in date from files
      if (weather_data%ifirstt(k) == 0) then
        read (118+k, 5000) (txmeas(l), tnmeas(l), l = kk1, kk2)
      else
        weather_data%ifirstt(k) = 0
        do
          iyp = 0
          idap = 0
          read (118+k, 5100) iyp, idap, (txmeas(l), tnmeas(l), &
            l = kk1, kk2)
          if (iyp + idap <= 0) exit
          if (iyp == control_data%iyr .and. idap == control_data%id1) exit
        end do
      end if
    end do

    ! Assign temperature data to HRUs
    inum3sprev = 0
    do k = 1, topology_data%nhru
      call weatgn(k)
      weather_data%tmx(k) = txmeas(weather_data%itgage(topology_data%hru_sub(k)))
      weather_data%tmn(k) = tnmeas(weather_data%itgage(topology_data%hru_sub(k)))
      ! Generate values to replace missing data
      if (weather_data%tmx(k) <  -97. .or. weather_data%tmn(k) < -97. .or. &
        weather_data%tmx(k) + weather_data%tmn(k) == 0.) then
        ! Use same generated data for all HRUs in a subbasin
        if (topology_data%hru_sub(k) == inum3sprev .and. topology_data%hru_sub(k) /= 0) then
          weather_data%tmx(k) = tmxbsb
          weather_data%tmn(k) = tmnbsb
        else
          call tgen(k)
          ! Set subbasin generated values
          inum3sprev = 0
          tmxbsb = 0.
          tmnbsb = 0.
          inum3sprev = topology_data%hru_sub(k)
          tmxbsb = weather_data%tmx(k)
          tmnbsb = weather_data%tmn(k)
        end if
      end if
    end do

    return

    5000 format (7x, 3600f5.1)
    5100 format (i4, i3, 3600f5.1)
  end subroutine tmeas
end module swat_tmeas_kernel
