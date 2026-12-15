module swat_nuts_kernel
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
  private
  public :: nuts
contains

  subroutine nuts(u1, u2, uu)

    !> @brief This function calculates the plant stress factor caused by limited
    !!
    !! @details
    !! Supply of nitrogen or phosphorus
    !! @param[in] u1
    !!     actual amount of element in plant (units: kg/ha)
    !! @param[in] u2
    !!     optimal amount of element in plant (units: kg/ha)
    !! @param[out] uu
    !!     fraction of optimal plant growth achieved where reduction is caused by plant element
    !!     deficiency
    !! @par Called routines
    !! - Intrinsic: Exp
    !!

    ! Input variables
    real(real64), intent (in) :: u1, u2

    ! Output variables
    real(real64), intent (out) :: uu

    uu = 0.

    uu = 200. * (u1 / (u2 + .0001) - .5)

    if (uu <= 0.) then
      uu = 0.
    else
      if (uu < 99.) then
        uu = uu / (uu + exp(3.535 - .02597 * uu))
      else
        uu = 1.
      end if
    end if

    if (u2 <= 1.e-6) uu = 1.

    return
  end subroutine nuts
end module swat_nuts_kernel
