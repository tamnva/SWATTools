module swat_atri_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_aunif_kernel, only: aunif
  implicit none
  private
  public :: atri
contains

  function atri(at1, at2, at3, at4i) result (r_atri)

    !> @brief This function generates a random number from a triangular distribution
    !!
    !! @details
    !! Given X axis points at start, end, and peak Y value
    !! @param[in] at1
    !!     lower limit for distribution
    !! @param[in] at2
    !!     monthly mean for distribution
    !! @param[in] at3
    !!     upper limit for distribution
    !! @param[in] at4i
    !!     random number seed
    !! @param[out] atri
    !!     daily value generated for distribution
    !! @par Local definitions
    !! - rn: random number between 0.0 and 1.0
    !! @par Called routines
    !! - Intrinsic: Sqrt
    !! - SWAT: Aunif
    !!


    ! Input variables
    real(real64), intent (in) :: at1, at2, at3

    ! In out variables
    integer(int64), intent (in out) :: at4i

    ! Local variables
    real(real64) :: u3, rn, y, b1, b2, x1, xx, yy, amn
    real(real64) :: r_atri

    u3 = 0.
    rn = 0.
    y = 0.
    b1 = 0.
    b2 = 0.
    x1 = 0.
    xx = 0.
    yy = 0.
    amn = 0.

    u3 = at2 - at1
    rn = aunif(at4i)
    y = 2.0 / (at3 - at1)
    b2 = at3 - at2
    b1 = rn / y
    x1 = y * u3 / 2.0

    if (rn <= x1) then
      xx = 2.0 * b1 * u3
      if (xx <= 0.) then
        yy = 0.
      else
        yy = sqrt(xx)
      end if
      r_atri = yy + at1
    else
      xx = b2 * b2 - 2.0 * b2 * (b1 - 0.5 * u3)
      if (xx <= 0.) then
        yy = 0.
      else
        yy = sqrt(xx)
      end if
      r_atri = at3 - yy
    end if

    amn = (at3 + at2 + at1) / 3.0
    r_atri = r_atri * at2 / amn

    if (r_atri >= 1.0) r_atri = 0.99
    if (r_atri <= 0.0) r_atri = 0.001

    return
  end function atri
end module swat_atri_kernel
