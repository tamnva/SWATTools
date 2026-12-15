module swat_clgen_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, hydrology_data, input_data, topology_data, water_flux_data, &
    & weather_data
  implicit none
  private
  public :: clgen
contains

  subroutine clgen(j)

    !> @brief This subroutine calculates the daylength, distribution of Radiation throughout the day and maximum radiation for day
    !!
    !! @param[in] control_data%iida
    !!     day being simulated (current julian date) (units: julian date)
    !! @param[in] control_data%ipet
    !!     code for potential ET method 0 Priestley-Taylor method 1 Penman/Monteith method 2
    !!     Hargreaves method
    !! @param[in] j
    !!     HRU number
    !! @param[in] weather_data%latcos(:)
    !!     Cos(Latitude) for HRU
    !! @param[in] weather_data%latsin(:)
    !!     Sin(Latitude) for HRU
    !! @param[in,out] input_data%npcp(:)
    !!     prior day category 1 dry day 2 wet day
    !! @param[in] water_flux_data%subp(:)
    !!     precipitation for the day in HRU (units: mm H2O)
    !! @param[out] weather_data%dayl(:)
    !!     day length (units: hours)
    !! @param[out] weather_data%frad(:,:)
    !!     fraction of solar radiation occuring during hour in day in HRU
    !! @param[out] hydrology_data%hru_rmx(:)
    !!     maximum possible radiation for the day in HRU (units: MJ/m^2)
    !! @par Local definitions
    !! - ch: (-Tan(sd)*Tan(lat))
    !! - cosrho(:): Cos(zenith angle for hour)
    !! - dd: relative distance of the earth from the sun
    !! - h: Acos(-Tan(sd)*Tan(lat))
    !! - ii: counter
    !! - sd: solar declination: latitude at which the sun is directly overhead at noon (units:
    !! - sd: radians)
    !! - totrho: sum of cosrho values for all hours of day
    !! - yc: Cos(sd)*Cos(lat)
    !! - ys: Sin(sd)*Sin(lat)
    !! - w: hour angle
    !! @par Called routines
    !! - Intrinsic: Sin, Tan, Acos, Cos, Real
    !!


    ! Input variables
    integer(int64), intent (in) :: j

    ! Local variables
    integer(int64) :: ii
    real(real64) :: sd, ch, h, ys, yc, dd, w, cosrho(control_data%nstep), totrho

    ! Reset prior day category for precipitation
    if (water_flux_data%subp(j) >= 0.1) then
      input_data%npcp(j) = 2
    else
      input_data%npcp(j) = 1
    end if

    ! Calculate Daylength !!
    ! Calculate solar declination: equation 2.1.2 in SWAT manual
    sd = 0.
    sd = asin(.4 * sin((dfloat(control_data%iida) - 82.) / 58.09))  ! 365/2pi = 58.09

    ! Calculate the relative distance of the earth from the sun
    ! The eccentricity of the orbit
    ! Equation 2.1.1 in SWAT manual
    dd = 0.
    dd = 1.0 + 0.033 * cos(dfloat(control_data%iida) / 58.09)

    ! Daylength = 2 * Acos(-Tan(sd) * Tan(lat)) / omega
    ! Where the angular velocity of the earth's rotation, omega, is equal
    ! To 15 deg/hr or 0.2618 rad/hr and 2/0.2618 = 7.6374
    ! Equation 2.1.6 in SWAT manual

    ch = 0.
    h = 0.
    ch = -weather_data%latsin(topology_data%hru_sub(j)) * tan(sd) / weather_data%latcos(topology_data%hru_sub(j))
    if (ch > 1.) then  ! Ch will be >= 1. if latitude exceeds +/- 66.5 deg in winter
      h = 0.
    else if (ch >= -1.) then
      h = acos(ch)
    else
      h = 3.1416  ! Latitude exceeds +/- 66.5 deg in summer
    end if
    weather_data%dayl(j) = 7.6394 * h

    ! Calculate Potential (maximum) Radiation !!
    ! Equation 2.2.7 in SWAT manual
    ys = 0.
    yc = 0.
    ys = weather_data%latsin(topology_data%hru_sub(j)) * sin(sd)
    yc = weather_data%latcos(topology_data%hru_sub(j)) * cos(sd)
    hydrology_data%hru_rmx(j) = 30. * dd * (h * ys + yc * sin(h))

    ! Calculate fraction of radiation recieved during each hour in day
    ! This calculation assumes solar noon (when the angle between the
    ! Observer on the earth to the sun and a line normal to the earth's
    ! At that position is at a minimum) falls at 12 noon in day.
    ! Equation 2.2.10 in SWAT manual

    cosrho = 0.
    totrho = 0.
    do ii = 1, control_data%nstep
      ! Angular velocity times hour away from solar noon. To calculate
      ! Radiation for an hour, the hour angle for the midpoint of the
      ! Time period is used. time = 0. at solar noon with positive values
      ! In the morning and negative in the evening
      w = 0.
      w = (12.5 - dfloat(ii)) * 0.2618 * control_data%idt / 60.  ! 0.2618 rad/hr
      cosrho(ii) = ys + yc * cos(w)
      if (cosrho(ii) <= 0.) cosrho(ii) = 0.
      totrho = totrho + cosrho(ii)
    end do
    if (totrho > 0.001) then
      do ii = 1, control_data%nstep
        weather_data%frad(j, ii) = cosrho(ii) / totrho
      end do
    end if

    return
  end subroutine clgen
end module swat_clgen_kernel
