module swat_icl_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use parm, only: control_data, indices_data
  implicit none
  private
  public :: icl
contains

  function icl(id)
    !> @brief This subroutine determines the month and day, given the julian date
    !!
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
    ! Input variables
    integer(int64), intent(in) :: id

    ! Local variables
    integer(int64) :: icl
    if (indices_data%i_mo.le.2) then
      icl = id - control_data%ndays(indices_data%i_mo)
    else
      icl = id - control_data%ndays(indices_data%i_mo)
    end if
    if (icl > 31) icl = 31
    return
  end function icl
end module swat_icl_kernel
