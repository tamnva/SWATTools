module swat_weatgn_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_aunif_kernel, only: aunif
  use swat_dstn1_kernel, only: dstn1
  use parm, only: control_data, topology_data, weather_data
  implicit none
  private
  public :: weatgn
contains

  subroutine weatgn(j)

    !> @brief This subroutine generates weather parameters used to simulate the impact
    !!
    !! @details
    !! Of precipitation on the other climatic processes
    !! @param[in,out] control_data%rnd2(:)
    !!     random number between 0.0 and 1.0
    !! @param[in,out] control_data%rnd8(:)
    !!     random number between 0.0 and 1.0
    !! @param[in,out] control_data%rnd9(:)
    !!     random number between 0.0 and 1.0
    !! @param[in] control_data%rndseed(:,:)
    !!     random number generator seeds
    !! @param[in,out] weather_data%wgnold(:,:)
    !!     previous value of wgncur(:)
    !! @param[out] weather_data%wgncur(:,:)
    !!     parameter to predict the impact of precip on other weather attributes
    !! @par Local definitions
    !! - a(:,:): 3 x 3 matrix whose elements are defined such that the new sequences of max temp,
    !! - a(:,:): min temp, and radiation have the desired serialcorrelation and cross-correlation
    !! - a(:,:): coefficients
    !! - b(:,:): 3 x 3 matrix whose elements are defined such that the new sequences of max temp,
    !! - b(:,:): min temp, and radiation have the desired serialcorrelation and cross-correlation
    !! - b(:,:): coefficients
    !! - e(:): 3 x 1 matrix of independent random components
    !! - j: HRU number
    !! - l: counter
    !! - n: counter
    !! - v2: random number between 0.0 and 1.0
    !! - xx(:): variable to hold calculation value
    !! - zshape(:): array shape parameters
    !! @par Called routines
    !! - SWAT: Aunif, Dstn1
    !!


    ! Input variables
    integer(int64), intent (in) :: j

    ! Local variables
    integer(int64), dimension (2) :: zshape
    integer(int64) :: n, l
    real(real64), dimension (3, 3) :: a, b
    real(real64), dimension (3) :: xx, e
    real(real64) :: v2

    zshape = (/3, 3/)
    a = reshape((/.567, .253, -.006, .086, .504, -.039, -.002, -.050, &
      .244/), zshape)
    b = reshape((/.781, .328, .238, 0., .637, -.341, 0., 0., .873/), &
      zshape)
    xx = 0.
    e = 0.

    ! Set random number array values
    v2 = 0.
    v2 = aunif(control_data%rndseed(topology_data%idg(8), j))
    e(1) = dstn1(control_data%rnd8(j), v2)  ! For max temp
    control_data%rnd8(j) = v2
    v2 = 0.
    v2 = aunif(control_data%rndseed(topology_data%idg(9), j))
    e(2) = dstn1(control_data%rnd9(j), v2)  ! For min temp
    control_data%rnd9(j) = v2
    v2 = 0.
    v2 = aunif(control_data%rndseed(topology_data%idg(2), j))
    e(3) = dstn1(control_data%rnd2(j), v2)  ! For radiation
    control_data%rnd2(j) = v2

    do n = 1, 3
      weather_data%wgncur(n, j) = 0.
      do l = 1, 3
        weather_data%wgncur(n, j) = weather_data%wgncur(n, j) + b(n, l) * e(l)
        xx(n) = xx(n) + a(n, l) * weather_data%wgnold(l, j)
      end do
    end do

    do n = 1, 3
      weather_data%wgncur(n, j) = weather_data%wgncur(n, j) + xx(n)
      weather_data%wgnold(n, j) = weather_data%wgncur(n, j)
    end do

    return
  end subroutine weatgn
end module swat_weatgn_kernel
