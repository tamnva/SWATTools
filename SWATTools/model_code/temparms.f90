module swat_temparms_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use parm, only: indices_data, topology_data, weather_data
  implicit none
  private
  public :: temparms
contains

  subroutine temparms

    !> @brief This subroutine summarizes data for subbasins with multiple HRUs and Prints the daily output.hru file
    !!
    !!

    ! Local variables
    integer(int64) :: jrch

    jrch = topology_data%inum1

    ! Check for month to input water temperature parms
    if (indices_data%i_mo == 12 .or. indices_data%i_mo == 1 .or. indices_data%i_mo == 2) then
      weather_data%wtmp = weather_data%tmp_win1(jrch) + weather_data%tmp_win2(jrch) * weather_data%tmpav(jrch)
    end if

    if (indices_data%i_mo == 3 .or. indices_data%i_mo == 4 .or. indices_data%i_mo == 5) then
      weather_data%wtmp = weather_data%tmp_spr1(jrch) + weather_data%tmp_spr2(jrch) * weather_data%tmpav(jrch)
    end if

    if (indices_data%i_mo == 6 .or. indices_data%i_mo == 7 .or. indices_data%i_mo == 8) then
      weather_data%wtmp = weather_data%tmp_sum1(jrch) + weather_data%tmp_sum2(jrch) * weather_data%tmpav(jrch)
    end if

    if (indices_data%i_mo == 9 .or. indices_data%i_mo == 10 .or. indices_data%i_mo == 11) then
      weather_data%wtmp = weather_data%tmp_fal1(jrch) + weather_data%tmp_fal2(jrch) * weather_data%tmpav(jrch)
    end if


    return
  end subroutine temparms
end module swat_temparms_kernel
