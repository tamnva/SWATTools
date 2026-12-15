module swat_qman_kernel
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
  private
  public :: qman
contains

  real(real64) function qman(x1, x2, x3, x4) result (r_qman)

    !> @brief This subroutine calculates flow rate or flow velocity using Manning's
    !!
    !! @details
    !! Equation. If x1 is set to 1, the velocity is calculated. If x1 is set to
    !! Cross-sectional area of flow, the flow rate is calculated.
    !! @param[in] x1
    !!     cross-sectional flow area or 1. (units: m^2 or none)
    !! @param[in] x2
    !!     hydraulic radius (units: m)
    !! @param[in] x3
    !!     Manning's "n" value for channel
    !! @param[in] x4
    !!     average slope of channel (units: m/m)
    !! @param[out] qman
    !!     flow rate or flow velocity (units: m^3/s or m/s)
    !! @par Called routines
    !! - Intrinsic: Sqrt
    !!

    ! Input variables
    real(real64), intent (in) :: x1, x2, x3, x4

    r_qman = 0.
    r_qman = x1 * x2 ** .6666 * sqrt(x4) / x3

    return
  end function qman
end module swat_qman_kernel
