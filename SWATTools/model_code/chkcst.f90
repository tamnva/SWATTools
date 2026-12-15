module swat_chkcst_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  implicit none
  private
  public :: chkcst
contains

  subroutine chkcst(nopt, xi, bl, bu, ibound)
    !
    ! This subroutine check if the trial point satisfies all
    ! Constraints.
    !
    ! Ibound - violation indicator
    ! = -1 initial value
    ! = 0  no violation
    ! = 1  violation
    ! Nopt = number of optimizing variables
    ! Ii = the ii'th variable of the arrays x, bl, and bu
    !
    ! Input variables
    integer(int64), intent(in) :: nopt
    real(real64), intent(in) :: xi(nopt), bl(nopt), bu(nopt)

    ! Output variables
    integer(int64), intent(out) :: ibound

    ! Local variables
    integer(int64) :: ii
    !
    ibound = -1
    !
    ! Check if explicit constraints are violated
    !
    do ii=1, nopt
      if (xi(ii) .lt. bl(ii) .or. xi(ii) .gt. bu(ii)) go to 10
    end do
    if (nopt .eq. 1) go to 9
    !
    ! Check if implicit constraints are violated
    ! (no implicit constraints for this function)
    !
    ! No constraints are violated
    !
    9 ibound = 0
    return
    !
    ! At least one of the constraints are violated
    !
    10 ibound = 1
    return
  end subroutine chkcst
end module swat_chkcst_kernel
