module swat_aveval_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  implicit none
  private
  public :: aveval
contains

  subroutine aveval(itel, ave)
    implicit real(real64) (a-h, o-z)
    ! Input variables
    integer(int64), intent(in) :: itel

    ! Output variables
    real(real64), intent(out) :: ave

    ! Local variables
    integer(int64) :: ii

    real(real64) :: sumdat, sumout, cal1, cal2
    sumdat=0.
    sumout=0.
    rewind(7778)
    do ii=1, itel
      read(7778, 78) cal1, cal2
      78 format(2e12.5)
      sumdat=sumdat+cal1
      sumout=sumout+cal2
    end do
    ave=(sumout-sumdat)*100./sumdat
    return
  end subroutine aveval
end module swat_aveval_kernel
