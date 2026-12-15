module swat_dstn1_kernel
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
  private
  public :: dstn1
contains

  real(real64) function dstn1(rn1, rn2) result (r_dstn1)

    !> @brief This function computes the distance from the mean of a normal
    !!
    !! @details
    !! Distribution with mean = 0 and standard deviation = 1, given two
    !! Random numbers
    !! @param[in] rn1
    !!     first random number
    !! @param[in] rn2
    !!     second random number
    !! @param[out] dstn1
    !! @par Called routines
    !! - Intrinsic: Sqrt, Log, Cos
    !!

    ! Input variables
    real(real64), intent (in) :: rn1, rn2

    r_dstn1 = 0.
    r_dstn1 = sqrt(-2. * log(rn1)) * cos(6.283185 * rn2)

    return
  end function dstn1
end module swat_dstn1_kernel
