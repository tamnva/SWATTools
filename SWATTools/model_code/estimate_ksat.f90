module swat_estimate_ksat_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  implicit none
  private
  public :: estimate_ksat
contains

  subroutine estimate_ksat(perc_clay, esti_ksat)

    ! This subroutine calculates ksat value for a soil layer
    ! Given the % of clay in the soil layer

    ! Background: Published work of Walter Rawls- calculated
    ! Ksat values  based on soil texture (sand,silt and clay)
    ! Idea: there exists a relationship between % clay and Ksat
    ! Equations used in this subroutine are based on the above
    ! Idea (Jimmy willimas).

    ! NK June 28,2006

    implicit none

    ! Input variables
    real(real64), intent(in) :: perc_clay

    ! Output variables
    real(real64), intent(out) :: esti_ksat

    ! Local variables
    integer(int64) :: i, eof
    real(real64) :: xc, exksat
    exksat = 5.0

    ! Read *,perc_clay

    xc=100.0-perc_clay
    esti_ksat=12.7*xc/(xc+exp(11.45-0.097*xc))+1.0


    return

  end subroutine estimate_ksat
end module swat_estimate_ksat_kernel
