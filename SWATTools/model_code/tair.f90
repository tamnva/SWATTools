module swat_tair_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: weather_data
  implicit none
  private
  public :: tair
contains

  function tair(hr, jj) result (r_tair)

    !> @brief This function approximates hourly air temperature from daily max and Min temperatures as documented by Campbell (1985)
    !!
    !! @param[in] weather_data%tmn(:)
    !!     minimum temperature for the day in HRU (units: deg C)
    !! @param[in,out] weather_data%tmp_hi(:)
    !!     last maximum temperature in HRU (units: deg C)
    !! @param[in,out] weather_data%tmp_lo(:)
    !!     last minimum temperature in HRU (units: deg C)
    !! @param[in] weather_data%tmx(:)
    !!     maximum temperature for the day in HRU (units: deg C)
    !! @param[out] tair
    !!     air temperature for hour in HRU (units: deg C)
    !! @par Local definitions
    !! - hr: hour if the day
    !! - jj: HRU number
    !! @par Called routines
    !! - Intrinsic: real*8, Cos
    !!

    ! Subroutine developed by A. Van Griensven
    ! Hydrology-Vrije Universiteit Brussel, Belgium
    ! Subroutine modified by SLN


    ! Input variables
    integer(int64), intent (in) :: jj
    real(real64), intent(in) :: hr

    ! Local variables
    real(real64) :: r_tair

    ! Update hi or lo temperature depending on hour of day
    if (hr == 3) weather_data%tmp_lo(jj) = weather_data%tmn(jj)
    if (hr == 15) weather_data%tmp_hi(jj) = weather_data%tmx(jj)

    ! SWAT manual equation 2.3.1
    r_tair = 0.
    r_tair = 0.5 * (weather_data%tmp_hi(jj) + weather_data%tmp_lo(jj) + (weather_data%tmp_hi(jj) - weather_data%tmp_lo(jj) &
      * cos(0.2618 * (hr - 15))))

    return
  end function tair
end module swat_tair_kernel
