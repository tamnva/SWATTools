module swat_ndenit_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: carbon_data, nitrogen_data
  implicit none
  private
  public :: ndenit
contains

  subroutine ndenit(k, j, cdg, wdn, void)
    ! This subroutine computes denitrification

    ! Input variables
    integer(int64), intent(in) :: k, j
    real(real64), intent(in) :: cdg, void

    ! Output variables
    real(real64), intent(out) :: wdn

    ! Local variables
    real(real64) :: vof

    wdn = 0.
    vof = 1. / (1. + (void/0.04)**5)
    wdn = nitrogen_data%sol_no3(k, j) * (1. - exp(-nitrogen_data%cdn(j) * cdg * vof * carbon_data%sol_cbn(k, j)))
    nitrogen_data%sol_no3(k, j) = nitrogen_data%sol_no3(k, j) - wdn

    return
  end subroutine ndenit
end module swat_ndenit_kernel
