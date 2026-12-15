module swat_ascrv_kernel
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
  private
  public :: ascrv
contains

  subroutine ascrv(x1, x2, x3, x4, x5, x6)

    !> @brief This subroutine computes shape parameters x5 and x6 for the S curve
    !!
    !! @details
    !! Equation x = y/(y + exp(x5 + x6*y)) given 2 (x,y) points along the curve.
    !! X5 is determined by solving the equation with x and y values measured
    !! Around the midpoint of the curve (approx. 50% of the maximum value for x)
    !! And x6 is determined by solving the equation with x and y values measured
    !! Close to one of the endpoints of the curve (100% of the maximum value for
    !! X) This subroutine is called from readbsn.f and readcrop.f
    !! @param[in] x1
    !!     value for x in the above equation for first datapoint, x1 should be close to 0.5 (the
    !!     midpoint of the curve)
    !! @param[in] x2
    !!     value for x in the above equation for second datapoint, x2 should be close to 0.0 or 1.0
    !! @param[in] x3
    !!     value for y in the above equation corresponding to x1
    !! @param[in] x4
    !!     value for y in the above equation corresponding to x2
    !! @param[out] x5
    !!     1st shape parameter for S curve equation characterizing the midpoint of the curve
    !! @param[out] x6
    !!     2nd shape parameter for S curve equation characterizing the regions close to the
    !!     endpoints of the curve
    !! @par Local definitions
    !! - xx: temp variable, used to hold calculated value needed in later equations
    !! @par Called routines
    !! - Intrinsic: Log
    !!
    ! Input variables
    real(real64), intent (in) :: x1, x2, x3, x4

    ! Output variables
    real(real64), intent (out) :: x5, x6

    ! Local variables
    real(real64) :: xx


    xx = 0.0
    x5 = 0.0
    x6 = 0.0

    xx = log(x3/x1 - x3)
    x6 = (xx - log(x4/x2 - x4)) / (x4 - x3)
    x5 = xx + (x3 * x6)

    return
  end subroutine ascrv
end module swat_ascrv_kernel
