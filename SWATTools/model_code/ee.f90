module swat_ee_kernel
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
  private
  public :: ee
contains

  real(real64) function ee(tk) result (r_ee)

    !> @brief This function calculates saturation vapor pressure at a given
    !!
    !! @details
    !! Air temperature.
    !! @param[in] tk
    !!     mean air temperature (units: deg C)
    !! @param[out] ee
    !!     saturation vapor pressure (units: kPa)
    !! @par Called routines
    !! - Intrinsic: Exp
    !!

    ! Input variables
    real(real64), intent (in) :: tk

    r_ee = 0.
    if (tk + 237.3 /= 0.) then
      r_ee = (16.78 * tk - 116.9) / (tk + 237.3)
      r_ee = exp(r_ee)
    end if

    return
  end function ee
end module swat_ee_kernel
