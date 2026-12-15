module swat_tstr_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: indices_data, plant_data, topology_data, weather_data
  implicit none
  private
  public :: tstr
contains

  subroutine tstr

    !> @brief computes temperature stress for crop growth - strstmp
    !!
    !! @param[in] management_data%icr(:)
    !!     sequence number of crop grown within the current year
    !! @param[in] plant_data%idplt(:)
    !!     land cover code from crop.dat
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] management_data%nro(:)
    !!     sequence number of year in rotation
    !! @param[in] plant_data%t_base(:)
    !!     minimum temperature for plant growth (units: deg C)
    !! @param[in] plant_data%t_opt(:)
    !!     optimal temperature for plant growth (units: deg C)
    !! @param[in] weather_data%tmn(:)
    !!     minimum temperature for the day in HRU (units: deg C)
    !! @param[in] weather_data%tmp_an(:)
    !!     average annual air temperature (units: deg C)
    !! @param[in] weather_data%tmpav(:)
    !!     average air temperature on current day in HRU (units: deg C)
    !! @param[out] plant_data%strstmp(:)
    !!     fraction of potential plant growth achieved on the day in HRU where the reduction is
    !!     caused by temperature stress
    !! @par Local definitions
    !! - j: HRU number rto | tgx |
    !! @par Called routines
    !! - Intrinsic: Exp
    !!


    ! Local variables
    integer(int64) :: j
    real(real64) :: tgx, rto

    j = indices_data%ihru

    tgx = 0.
    tgx = weather_data%tmpav(j) - plant_data%t_base(plant_data%idplt(j))

    if (tgx <= 0.) then
      plant_data%strstmp(j) = 0.
    else
      if (weather_data%tmpav(j) > plant_data%t_opt(plant_data%idplt(j))) then
        tgx = 2. * plant_data%t_opt(plant_data%idplt(j)) - &
          plant_data%t_base(plant_data%idplt(j)) - weather_data%tmpav(j)
      end if

      rto = 0.
      rto = ((plant_data%t_opt(plant_data%idplt(j)) - weather_data%tmpav(j)) / &
        (tgx + 1.e-6)) ** 2

      if (rto <= 200. .and. tgx > 0.) then
        plant_data%strstmp(j) = exp(-0.1054 * rto)
      else
        plant_data%strstmp(j) = 0.
      end if

      if (weather_data%tmn(j) <= weather_data%tmp_an(topology_data%hru_sub(j)) - 15.) plant_data%strstmp(j) = 0.

    end if

    return
  end subroutine tstr
end module swat_tstr_kernel
