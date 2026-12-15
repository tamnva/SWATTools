module swat_theta_kernel
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
  private
  public :: theta
contains

  real(real64) function theta(r20, thk, tmp) result (r_theta)

    !> @brief This function corrects rate constants for temperature
    !!
    !! @details
    !! Equation is III-52 from QUAL2E
    !! @param[in] r20
    !!     value of the reaction rate coefficient at the standard temperature (20 degrees C) (units:
    !!     1/day)
    !! @param[in] thk
    !!     temperature adjustment factor (empirical constant for each reaction coefficient)
    !! @param[in] tmp
    !!     temperature on current day (units: deg C)
    !! @param[out] theta
    !!     value of the reaction rate coefficient at the local temperature (units: 1/day)
    !!

    ! Input variables
    real(real64), intent (in) :: r20, thk, tmp

    r_theta = 0.
    r_theta = r20 * thk ** (tmp - 20.)

    return
  end function theta
end module swat_theta_kernel
