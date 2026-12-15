module swat_wndgen_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_aunif_kernel, only: aunif
  use parm, only: control_data, indices_data, topology_data, weather_data
  implicit none
  private
  public :: wndgen
contains

  subroutine wndgen(j)

    !> @brief This subroutine generates wind speed
    !!
    !! @param[in] topology_data%idg(:)
    !!     array location of random number seed used for a given process
    !! @param[in] j
    !!     HRU number
    !! @param[in] indices_data%i_mo
    !!     month being simulated
    !! @param[in] control_data%rndseed(:,:)
    !!     random number seeds
    !! @param[in] weather_data%wndav(:,:)
    !!     average wind speed for the month in HRU (units: m/s)
    !! @param[out] weather_data%u10(:)
    !!     wind speed for the day in HRU (units: m/s)
    !! @par Local definitions
    !! - v6: random number between 0.0 and 1.0
    !! @par Called routines
    !! - Intrinsic: Log
    !! - SWAT: Aunif
    !!


    ! Input variables
    integer(int64), intent (in) :: j

    ! Local variables
    real(real64) :: v6

    ! Generate wind speed !!
    v6 = 0.
    v6 = aunif(control_data%rndseed(topology_data%idg(5), j))
    weather_data%u10(j) = weather_data%wndav(indices_data%i_mo, topology_data%hru_sub(j)) * (-log(v6)) ** 0.3

    return
  end subroutine wndgen
end module swat_wndgen_kernel
