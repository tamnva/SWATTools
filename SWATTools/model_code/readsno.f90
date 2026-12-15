module swat_readsno_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use parm, only: indices_data, weather_data
  implicit none
  private
  public :: readsno
contains

  subroutine readsno

    !> @brief This subroutine reads snow data from the HRU/subbasin soil chemical input
    !!
    !! @param[in] indices_data%ihru
    !!     HRU number watershed
    !! @param[out] weather_data%sub_sftmp
    !!     Snowfall temperature Mean air temperature at which precipitation is equally likely to be
    !!     rain as snow/freezing rain. (units: deg C)
    !! @param[out] weather_data%sub_smfmn
    !!     Minimum melt rate for snow during year (Dec. 21) where deg C refers to the air
    !!     temperature (units: mm/deg C/day)
    !! @param[out] weather_data%sub_smfmx
    !!     Maximum melt rate for snow during year (June 21) where deg C refers to the air
    !!     temperature SMFMX and SMFMN allow the rate of snow melt to vary through the year. These
    !!     parameters are accounting for the impact of soil temperature on snow melt. (units: mm/deg
    !!     C/day)
    !! @param[out] weather_data%sub_smtmp
    !!     Snow melt base temperature Mean air temperature at which snow melt will occur. (units:
    !!     deg C)
    !! @param[out] weather_data%sub_timp
    !!     snow pack temperature lag factor (0-1)
    !! @param[out] pesticide_data%hrupest(:)
    !!     pesticide use flag:
    !! @par Local definitions
    !! - eof: end of file flag
    !!

    ! Local variables
    integer(int64) :: ib

    character (len=80) :: titldum
    integer(int64) :: eof
    eof = 0

    do
      read (113, 1001) titldum
      if (eof < 0) exit
      read (113, 1000, iostat=eof) (weather_data%sub_sftmp(ib, indices_data%i), ib = 1, 10)
      if (eof < 0) exit
      read (113, 1000, iostat=eof) (weather_data%sub_smtmp(ib, indices_data%i), ib = 1, 10)
      if (eof < 0) exit
      read (113, 1000, iostat=eof) (weather_data%sub_smfmx(ib, indices_data%i), ib = 1, 10)
      if (eof < 0) exit
      read (113, 1000, iostat=eof) (weather_data%sub_smfmn(ib, indices_data%i), ib = 1, 10)
      if (eof < 0) exit
      read (113, 1000, iostat=eof) (weather_data%sub_timp(ib, indices_data%i), ib = 1, 10)
      if (eof < 0) exit
      exit
    end do

    do ib = 1, 10
      if (weather_data%sub_sftmp(ib, indices_data%i) <= 0.) weather_data%sub_sftmp(ib, indices_data%i) = weather_data%sftmp
      if (weather_data%sub_smtmp(ib, indices_data%i) <= 0.) weather_data%sub_smtmp(ib, indices_data%i) = weather_data%smtmp
      if (weather_data%sub_smfmx(ib, indices_data%i) <= 0.) weather_data%sub_smfmx(ib, indices_data%i) = weather_data%smfmx
      if (weather_data%sub_smfmn(ib, indices_data%i) <= 0.) weather_data%sub_smfmn(ib, indices_data%i) = weather_data%smfmn
      if (weather_data%sub_timp(ib, indices_data%i) <= 0.) weather_data%sub_timp(ib, indices_data%i) = weather_data%timp
    end do

    close (113)

    return
    1000 format (10f8.3)
    1001 format (a)
  end subroutine readsno
end module swat_readsno_kernel
