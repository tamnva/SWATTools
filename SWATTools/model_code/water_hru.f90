module swat_water_hru_kernel
use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: indices_data, water_flux_data, weather_data
  implicit none
  private
  public :: water_hru
contains

  subroutine water_hru

    !> @brief Routine purpose.
    !!
    !!

    ! Local variables
    integer(int64) :: j
    real(real64) :: d, gma, ho, pet_alpha, tmpk
    j = indices_data%ihru
    ! If the HRU is water compute only pet and et
    ! Using Priestly-Taylor and a coefficient
    tmpk = 0.
    d = 0.
    gma = 0.
    ho = 0.
    weather_data%albday = .08
    pet_alpha = 1.28
    tmpk = weather_data%tmpav(j) + 273.15
    d = exp(21.255 - 5304. / tmpk) * 5304. / tmpk ** 2
    gma = d / (d + .68)
    ho = weather_data%hru_ra(j) * (1. - weather_data%albday) / 2.44
    water_flux_data%pet_day = pet_alpha * ho * gma
    water_flux_data%etday = .7 * water_flux_data%pet_day

    return
  end subroutine water_hru
end module swat_water_hru_kernel
