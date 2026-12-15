module swat_smeas_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_clgen_kernel, only: clgen
  use swat_slrgen_kernel, only: slrgen
  use parm, only: control_data, topology_data, weather_data
  implicit none
  private
  public :: smeas
contains

  subroutine smeas

    !> @brief This subroutine reads in daily solar radiation data and assigns the Values to the proper HRUs
    !!
    !! @param[in] topology_data%hru_sub(:)
    !!     subbasin in which HRU is located
    !! @param[in] control_data%id1
    !!     first day of simulation in current year (units: julian date)
    !! @param[in,out] control_data%ifirsts
    !!     solar radiation data search code 0 first day of solar radiation data located in file 1
    !!     first day of solar radiation data not located in file
    !! @param[in] weather_data%isgage(:)
    !!     HRU solar radiation data code (record # for solar radiation used in HRU)
    !! @param[in] control_data%iyr
    !!     beginning year of simulation
    !! @param[in] topology_data%mrg
    !!     maximum number of rainfall/temp gages
    !! @param[in] topology_data%nhru
    !!     number of HRUs in watershed
    !! @param[in] weather_data%nstot
    !!     total number of solar radiation records
    !! @param[out] weather_data%hru_ra(:)
    !!     solar radiation for the day in HRU (units: MJ/m^2)
    !! @par Local definitions
    !! - idap: julian date of measured weather data (units: julian date)
    !! - inum3sprev: subbasin number of previous HRU
    !! - iyp: last 2 digits of year measured weather data
    !! - k: counter
    !! - l: counter
    !! - rabsb: generated solar radiation for subbasin (units: MJ/m^2)
    !! - slrmeas(:): solar radiation read in from file (units: MJ/m^2)
    !! @par Called routines
    !! - SWAT subroutines: clgen, slrgen
    !!


    ! Local variables
    integer(int64) :: k, iyp, idap, l, inum3sprev
    real(real64) :: rabsb
    real(real64), dimension (topology_data%mrg) :: slrmeas

    ! Initialize variables for the day
    slrmeas = 0.

    ! Read solar radiation data from file
    if (control_data%ifirsts == 0) then
      read (137, 5200) (slrmeas(l), l = 1, weather_data%nstot)
    else
      control_data%ifirsts = 0
      do
        iyp = 0
        idap = 0
        read (137, 5300) iyp, idap, (slrmeas(l), l = 1, weather_data%nstot)
        if (iyp + idap <= 0) exit
        if (iyp == control_data%iyr .and. idap == control_data%id1) exit
      end do
    end if

    ! Assign solar radiation data to HRUs
    inum3sprev = 0
    do k = 1, topology_data%nhru
      call clgen(k)
      weather_data%hru_ra(k) = slrmeas(weather_data%isgage(topology_data%hru_sub(k)))
      ! Generate values to replace missing data
      if (weather_data%hru_ra(k) <  -97.) then
        ! Use same generated data for all HRUs in a subbasin
        if (topology_data%hru_sub(k) == inum3sprev .and. topology_data%hru_sub(k) /= 0) then
          weather_data%hru_ra(k) = rabsb
        else
          call slrgen(k)
          ! Set subbasin generated values
          inum3sprev = 0
          rabsb = 0.
          inum3sprev = topology_data%hru_sub(k)
          rabsb = weather_data%hru_ra(k)
        end if
      end if
    end do

    return

    5200 format (7x, 1900f8.3)  ! For pouya
    5300 format (i4, i3, 1900f8.3)  ! For pouya

  end subroutine smeas
end module swat_smeas_kernel
