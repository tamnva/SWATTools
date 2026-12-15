module swat_gcycl_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_aunif_kernel, only: aunif
  use parm, only: control_data, topology_data
  implicit none
  private
  public :: gcycl
contains

  subroutine gcycl

    !> @brief This subroutine initializes the random number seeds. If the user
    !!
    !! @details
    !! Desires a different set of random numbers for each simulation run,
    !! The random number generator is used to reset the values of the
    !! Seeds.
    !! @param[in] control_data%igen
    !!     random number generator code: 0: use default numbers 1: generate new numbers in every
    !!     simulation
    !! @param[out] topology_data%idg(:)
    !!     array location of random number seed used for a given process
    !! @param[out] control_data%rndseed(:,:)
    !!     random number seeds. The seeds in the array are used to generate random numbers for the
    !!     following purposes (1) wet/dry day probability (2) solar radiation (3) precipitation (4)
    !!     USLE rainfall erosion index (5) wind speed (6) 0.5 hr rainfall fraction (7) relative
    !!     humidity (8) maximum temperature (9) minimum temperature (10) generate new random numbers
    !! @par Local definitions
    !! - ii: variable to hold calculated value
    !! - j: counter
    !! - k: counter, and variable
    !! - rn: random number between 0.0 and 1.0
    !! - rndseed10: seed for random number generator that is used to reset other random number seeds
    !! - xx: dummy variable to accept function value which is then discarded
    !! @par Called routines
    !! - SWAT: Aunif
    !!


    ! Local variables
    real(real64) :: xx, rn
    integer(int64) :: ii, j, k, rndseed10

    ! Initialize random number array locator
    topology_data%idg = (/1, 2, 3, 4, 5, 6, 7, 8, 9/)

    ! Initialize random number seeds

    do j = 1, topology_data%mhru
      control_data%rndseed(1, j) = 748932582
      control_data%rndseed(2, j) = 1985072130
      control_data%rndseed(3, j) = 1631331038
      control_data%rndseed(4, j) = 67377721
      control_data%rndseed(5, j) = 366304404
      control_data%rndseed(6, j) = 1094585182
      control_data%rndseed(7, j) = 1767585417
      control_data%rndseed(8, j) = 1980520317
      control_data%rndseed(9, j) = 392682216
    end do
    rndseed10 = 64298628

    if (control_data%igen /= 0) then
      ! Assign new random number seeds
      do j = 1, 9
        rn = 0.
        ii = 0
        rn = aunif(rndseed10)
        ii = 100 * control_data%igen * rn
        do k = 1, ii
          xx = aunif(rndseed10)
        end do
        control_data%rndseed(j, 1) = rndseed10
      end do

      ! Shuffle seeds randomly (Bratley, Fox, Schrage, p34)
      do j = 9, 1, -1
        ii = 0
        rn = 0.
        ii = topology_data%idg(j)
        rn = aunif(rndseed10)
        k = j * rn + 1
        topology_data%idg(j) = topology_data%idg(k)
        topology_data%idg(k) = ii
      end do
    end if

    ! Assign half-hour maximum rainfall seed to second array location for use
    ! In sub-daily pcp generator
    do j = 1, topology_data%mhru
      control_data%rndseed(10, j) = control_data%rndseed(topology_data%idg(6), j)
    end do

    do j = 1, topology_data%mhru
      control_data%rnd2(j) = aunif(control_data%rndseed(topology_data%idg(2), j))
      control_data%rnd3(j) = aunif(control_data%rndseed(topology_data%idg(3), j))
      control_data%rnd8(j) = aunif(control_data%rndseed(topology_data%idg(8), j))
      control_data%rnd9(j) = aunif(control_data%rndseed(topology_data%idg(9), j))
    end do

    return
  end subroutine gcycl
end module swat_gcycl_kernel
