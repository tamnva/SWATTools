module swat_jdt_kernel
use, intrinsic :: iso_fortran_env, only: int64
  implicit none
  private
  public :: jdt
contains

  function jdt(numdays, i, m)

    !> @brief This subroutine computes the julian date given the month and The day of the month
    !!
    !! @param[in] numdays(:)
    !!     julian date for last day of preceding month (where the array location is the number of
    !!     the month). The dates are for leap years (numdays=ndays) (units: julian date)
    !! @param[in] m
    !!     month
    !! @param[in] i
    !!     day
    !! @param[out] jdt
    !!     julian date (units: julian date)
    !!

    ! Input variables
    integer(int64), intent (in), dimension (13) :: numdays
    integer(int64), intent (in) :: m, i

    ! Local variables
    integer(int64) :: jdt

    jdt = 0

    if (m /= 0) then
      if (m <= 2) then
        jdt = numdays(m) + i
      else
        jdt = numdays(m) - 1 + i
      end if
    end if

    return
  end function jdt
end module swat_jdt_kernel
