module swat_xmon_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use parm, only: control_data, indices_data
  implicit none
  private
  public :: xmon
contains

  subroutine xmon

    !> @brief This subroutine determines the month, given the julian date and leap
    !!
    !! @details
    !! Year flag
    !! @param[in] control_data%iida
    !!     day being simulated (current julian day) (units: julian date)
    !! @param[in] control_data%leapyr
    !!     leap year flag 0 leap year 1 regular year
    !! @param[in] control_data%ndays(:)
    !!     julian date for last day of preceding month (where the array location is the number of
    !!     the month). The dates are for leap years (units: julian date)
    !! @param[out] indices_data%i_mo
    !!     current month being simulated
    !! @par Local definitions
    !! - m1: array location (see definition of ndays)
    !! - nda: julian date of last day in the month (units: julian date)
    !!


    ! Local variables
    integer(int64) :: loop_index_i_mo
    integer(int64) :: m1, nda

    if (control_data%iida > control_data%ndays(2)) then
      do loop_index_i_mo = 2, 12
        indices_data%i_mo = loop_index_i_mo
        m1 = 0
        nda = 0
        m1 = loop_index_i_mo + 1
        nda = control_data%ndays(m1)
        if (control_data%iida <= nda) return
      end do
      indices_data%i_mo = loop_index_i_mo
    end if

    ! Set month to January when iida <= 31 or when iida > 365/366
    indices_data%i_mo = 1

    return
  end subroutine xmon
end module swat_xmon_kernel
