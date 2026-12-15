module swat_log_normal_kernel
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
  private
  public :: log_normal
contains

  subroutine log_normal(mu, sig, c)

    !> @brief This function generates a random number from a lognormal distribution curve
    !!
    !! @details
    !! For estimating constituent concentration in the effluent of urban bmps
    !! Given mean and standard deviation values.
    !! Jaehak Jeong, 2017
    !! @param[in] mu
    !!     mean value (units: mg/l)
    !! @param[in] sig
    !!     standard deviation (units: mg/l)
    !! @param[out] c
    !!     value generated for distribution (units: mg/l)
    !!

    ! Input variables
    real(real64), intent(in) :: mu, sig

    ! Output variables
    real(real64), intent(out) :: c

    ! Local variables
    real(real64) :: temp(2), r, theta
    real(real64), parameter :: pi=3.141592653589793238462
    call random_number(temp)
    r = (-2.0d0*log(temp(1)))**0.5
    theta = 2.0d0*pi*temp(2)
    c = mu+sig*r*sin(theta)
    c = exp(c)
  end subroutine log_normal
end module swat_log_normal_kernel
