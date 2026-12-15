module swat_hmeas_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_ee_kernel, only: ee
  use swat_rhgen_kernel, only: rhgen
  use parm, only: control_data, indices_data, topology_data, weather_data
  implicit none
  private
  public :: hmeas
contains

  subroutine hmeas

    !> @brief This subroutine reads in relative humidity data from file and Assigns the data to the HRUs
    !!
    !! @param[in] topology_data%hru_sub(:)
    !!     subbasin in which HRU is located
    !! @param[in] control_data%id1
    !!     first day of simulation in current year (units: julian date)
    !! @param[in,out] control_data%ifirsth
    !!     relative humidity data search code 0 first day of relative humidity data located in file
    !!     1 first day of relative humidity data not located in file
    !! @param[in] weather_data%ihgage(:)
    !!     HRU relative humidity data code (gage # for relative humidity data used in HRU)
    !! @param[in] control_data%iyr
    !!     beginning year of simulation
    !! @param[in] topology_data%mrg
    !!     maximum number of rainfall/temp gages
    !! @param[in] topology_data%nhru
    !!     number of HRUs in watershed
    !! @param[in] weather_data%nhtot
    !!     total number of relative humidity records
    !! @param[out] weather_data%rhd(:)
    !!     relative humidity for the day in HRU
    !! @par Local definitions
    !! - idap: julian date of measured weather data (units: julian date)
    !! - inum3sprev: subbasin number of previous HRU
    !! - iyp: last 2 digits of year measured weather data
    !! - k: counter
    !! - l: counter
    !! - rhdbsb: generated relative humidity for subbasin
    !! - rhmeas(:): relative humidity read in from file (fraction)
    !! @par Called routines
    !! - SWAT: rhgen
    !!


    ! Local variables
    integer(int64) :: k, iyp, idap, l, inum3sprev
    real(real64) :: rhdbsb, tmpmean
    real(real64), dimension (topology_data%mrg) :: rhmeas

    ! Initialize variables for the day
    rhmeas = 0.

    ! Read relative humidity data from file
    if (control_data%ifirsth == 0) then
      read (138, 5200) (rhmeas(l), l = 1, weather_data%nhtot)
    else
      control_data%ifirsth = 0
      do
        iyp = 0
        idap = 0
        read (138, 5300) iyp, idap, (rhmeas(l), l = 1, weather_data%nhtot)
        if (iyp + idap <= 0) exit
        if (iyp == control_data%iyr .and. idap == control_data%id1) exit
      end do
    end if

    ! Assign relative humidity data to HRUs
    inum3sprev = 0
    do k = 1, topology_data%nhru
      ! Generate values to replace missing data
      if (rhmeas(weather_data%ihgage(topology_data%hru_sub(k))) <  -97.) then
        ! Use same generated data for all HRUs in a subbasin
        if (topology_data%hru_sub(k) == inum3sprev .and. topology_data%hru_sub(k) /= 0) then
          weather_data%rhd(k) = rhdbsb
        else
          call rhgen(k)
          ! Set subbasin generated values
          inum3sprev = 0
          rhdbsb = 0.
          inum3sprev = topology_data%hru_sub(k)
          rhdbsb = weather_data%rhd(k)
        end if
      else

        if (rhmeas(weather_data%ihgage(topology_data%hru_sub(k))) > 1. .or. &
          rhmeas(weather_data%ihgage(topology_data%hru_sub(k))) < 0.) then
          ! Convert dew point to humidity
          tmpmean=(weather_data%tmpmx(indices_data%i_mo, topology_data%hru_sub(k))+weather_data%tmpmn(indices_data%i_mo, topology_data%hru_sub(k)))/2.
          weather_data%rhd(k) = ee(rhmeas(weather_data%ihgage(topology_data%hru_sub(k)))) / ee(tmpmean)
        else
          weather_data%rhd(k) = rhmeas(weather_data%ihgage(topology_data%hru_sub(k)))
        end if
      end if
    end do

    return

    5200 format (7x, 1900f8.3)
    5300 format (i4, i3, 1900f8.3)
  end subroutine hmeas
end module swat_hmeas_kernel
