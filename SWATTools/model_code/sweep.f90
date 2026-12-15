module swat_sweep_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: conservation_data, indices_data, management_data
  implicit none
  private
  public :: sweep
contains

  subroutine sweep

    !> @brief The subroutine performs the street sweeping operation
    !!
    !! @param[in] fr_curb
    !!     availability factor, the fraction of the curb length that is sweepable
    !! @param[in] conservation_data%dirtmx(:)
    !!     maximum amount of solids allowed to build up on impervious surfaces (units: kg/curb km)
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] management_data%nro(:)
    !!     sequence number of year in rotation
    !! @param[in,out] management_data%nsweep(:)
    !!     sequence number of street sweeping operation within the year
    !! @param[in] management_data%sweepeff
    !!     removal efficiency of sweeping operation
    !! @param[in] conservation_data%thalf(:)
    !!     time for the amount of solids on impervious areas to build up to 1/2 the maximum level
    !!     (units: days)
    !! @param[out] conservation_data%twash(:)
    !!     time that solids have built-up on streets (units: days)
    !! @par Local definitions
    !! - dirt: amount of solids built up on impervious surfaces (units: kg/curb km)
    !! - j: HRU number
    !!

    ! Local variables
    real(real64) :: fr_curb

    integer(int64) :: j
    real(real64) :: dirt

    j = indices_data%ihru

    ! Calculate amount of dirt on streets prior to sweeping
    dirt = 0.
    dirt = conservation_data%dirtmx(conservation_data%urblu(j)) * conservation_data%twash(j) / (conservation_data%thalf(conservation_data%urblu(j)) + conservation_data%twash(j))

    ! Calculate reduced amount of solid built up on impervious areas
    dirt = dirt * &
      (1. - fr_curb * management_data%sweepeff)
    if (dirt < 1.e-6) dirt = 0.

    ! Set time to correspond to lower amount of dirt
    conservation_data%twash(j) = 0.
    conservation_data%twash(j) = conservation_data%thalf(conservation_data%urblu(j)) * dirt / (conservation_data%dirtmx(conservation_data%urblu(j)) - dirt)

    management_data%nsweep(j) = management_data%nsweep(j) + 1

    return
  end subroutine sweep
end module swat_sweep_kernel
