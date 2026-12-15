module swat_aunif_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  implicit none
  private
  public :: aunif
contains

  real(real64) function aunif (x1) result (unif)

    !> @brief This function generates random numbers ranging from 0.0 to 1.0.
    !!
    !! @details
    !! In the process of calculating the random number, the seed (x1) is
    !! Set to a new value.
    !! This function implements the prime-modulus generator
    !! xi = 16807 xi Mod(2**(31) - 1)
    !! Using code which ensures that no intermediate result uses more than
    !! 31 bits
    !! The theory behind the code is summarized in
    !! Bratley, P., B.L. Fox and L.E. Schrage. 1983. A Guide to Simulation.
    !! Springer-Verlag, New York. (pages 199-202)
    !! @param[in,out] x1
    !!     random number generator seed (integer) where 0 < x1 < 2147483647
    !! @param[out] unif
    !!     random number between 0.0 and 1.0
    !! @par Local definitions
    !! - x2: variable to hold calculation results
    !!

    ! In out variables
    integer(int64), intent (in out) :: x1

    ! Local variables
    integer(int64) :: x2

    x2 = 0
    unif = 0.

    x2 = x1 / 127773
    x1 = 16807 * (x1-x2*127773) - x2 * 2836
    if (x1 < 0) x1 = x1 + 2147483647
    unif = x1 * 4.656612875d-10

    return
  end function aunif
end module swat_aunif_kernel
