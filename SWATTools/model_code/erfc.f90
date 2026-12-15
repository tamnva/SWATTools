module swat_erfc_kernel
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
  private
  public :: erfc
contains

  function erfc(xx)

    !> @brief Erfc is the complementary error function;
    !!
    !! @details
    !! Erf(B) is the error function for B
    !! erfc |
    !! @param[in] xx
    !! @par Local definitions
    !! - x: variable to hold intermediate calculation result
    !! @par Called routines
    !! - Intrinsic: abs
    !!

    ! Input variables
    real(real64), intent (in) :: xx

    ! Local variables
    real(real64), parameter :: c1 = .19684, c2 = .115194
    real(real64), parameter :: c3 = .00034, c4 = .019527
    real(real64) :: x, erf, erfc

    x = 0.
    erf = 0.
    erfc = 0.

    x = abs(1.4142 * xx)
    erf = 1. - (1. + c1 * x + c2 * x * x + c3 * x**3 + c4 * x**4) ** &
      (-4)
    if (xx < 0.) erf = -erf

    erfc = 1. - erf

    return
  end function erfc
end module swat_erfc_kernel
