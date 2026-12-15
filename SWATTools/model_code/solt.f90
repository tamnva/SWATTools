module swat_solt_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, indices_data, septic_data, soil_data, topology_data, &
    & water_state_data, weather_data
  implicit none
  private
  public :: solt
contains

  subroutine solt

    !> @brief This subroutine estimates daily average temperature at the bottom
    !!
    !! @details
    !! Of each soil layer
    !! @param[in] weather_data%albday
    !!     albedo of ground for day
    !! @param[in] weather_data%hru_ra(:)
    !!     solar radiation for the day in HRU (units: MJ/m^2)
    !! @param[in] topology_data%hru_sub(:)
    !!     subbasin in which HRU is located
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] water_state_data%sno_hru(:)
    !!     amount of water in snow in HRU on current day (units: mm H2O)
    !! @param[in] soil_data%sol_avbd(:)
    !!     average bulk density of soil profile (units: Mg/m^3)
    !! @param[in] soil_data%sol_cov(:)
    !!     amount of residue on soil surface (units: kg/ha)
    !! @param[in] soil_data%sol_nly(:)
    !!     number of soil layers in profile
    !! @param[in] water_state_data%sol_sw(:)
    !!     amount of water stored in soil profile on any given day (units: mm H2O)
    !! @param[in,out] soil_data%sol_tmp(:,:)
    !!     average temperature of soil layer on previous day (units: deg C)
    !! @param[in] soil_data%sol_z(:,:)
    !!     depth to bottom of soil layer (units: mm)
    !! @param[in] weather_data%tmn(:)
    !!     minimum temperature for the day in HRU (units: deg C)
    !! @param[in] weather_data%tmp_an(:)
    !!     average annual air temperature (units: deg C)
    !! @param[in] weather_data%tmpav(:)
    !!     average temperature for the day in HRU (units: deg C)
    !! @param[in] weather_data%tmx(:)
    !!     maximum temperature for the day in HRU (units: deg C)
    !! @par Local definitions
    !! - b: variable to hold intermediate calculation
    !! - bcv: lagging factor for cover
    !! - dd: damping depth for day (units: mm)
    !! - df: depth factor
    !! - dp: maximum damping depth (units: mm)
    !! - f: variable to hold intermediate calculation result
    !! - j: HRU number
    !! - k: counter
    !! - st0: radiation hitting soil surface on day (units: MJ/m^2)
    !! - tbare: temperature of bare soil surface (units: deg C)
    !! - tcov: temperature of soil surface corrected for cover (units: deg C)
    !! - tlag: lag coefficient for soil temperature
    !! - tmp_srf: temperature of soil surface (units: deg C)
    !! - wc: scaling factor for soil water impact on daily damping depth
    !! - ww: variable to hold intermediate calculation
    !! - xx: variable to hold intermediate calculation
    !! - zd: ratio of depth at center of layer to damping depth
    !! @par Called routines
    !! - Intrinsic: Exp, Log, Max, Min
    !!


    ! Local variables
    integer(int64) :: j, k
    real(real64) :: f, dp, ww, b, wc, dd, xx, st0
    real(real64) :: tlag, df, zd, bcv, tbare, tcov, tmp_srf

    j = indices_data%ihru

    tlag = 0.8

    ! Calculate damping depth

    ! Calculate maximum damping depth
    ! SWAT manual equation 2.3.6
    f = 0.
    dp = 0.
    f = soil_data%sol_avbd(j) / (soil_data%sol_avbd(j) + 686. * exp(-5.63 * soil_data%sol_avbd(j)))
    dp = 1000. + 2500. * f

    ! Calculate scaling factor for soil water
    ! SWAT manual equation 2.3.7
    ww = 0.
    wc = 0.
    ww = .356 - .144 * soil_data%sol_avbd(j)
    wc = water_state_data%sol_sw(j) / (ww * soil_data%sol_z(soil_data%sol_nly(j), j))

    ! Calculate daily value for damping depth
    ! SWAT manual equation 2.3.8
    b = 0.
    f = 0.
    dd = 0.
    b = log(500. / dp)
    f = exp(b * ((1. - wc) / (1. + wc))**2)
    dd = f * dp

    ! Calculate lagging factor for soil cover impact on soil surface temp
    ! SWAT manual equation 2.3.11
    bcv = 0.
    bcv = soil_data%sol_cov(j) / &
      (soil_data%sol_cov(j) + exp(7.563 - 1.297e-4 * soil_data%sol_cov(j)))
    if (water_state_data%sno_hru(j) /= 0.) then
      if (water_state_data%sno_hru(j) <= 120.) then
        xx = 0.
        xx = water_state_data%sno_hru(j) / &
          (water_state_data%sno_hru(j) + exp(6.055 - .3002 * water_state_data%sno_hru(j)))
      else
        xx = 1.
      end if
      bcv = max(xx, bcv)
    end if

    ! Calculate temperature at soil surface
    st0 = 0.
    tbare = 0.
    tcov = 0.
    tmp_srf = 0.
    ! SWAT manual equation 2.3.10
    st0 = (weather_data%hru_ra(j) * (1. - weather_data%albday) - 14.) / 20.
    ! SWAT manual equation 2.3.9
    tbare = weather_data%tmpav(j) + 0.5 * (weather_data%tmx(j) - weather_data%tmn(j)) * st0
    ! SWAT manual equation 2.3.12
    tcov = bcv * soil_data%sol_tmp(2, j) + (1. - bcv) * tbare

    ! Taking average of bare soil and covered soil as in APEX
    ! Previously using minumum causing soil temp to decrease
    ! In summer due to high biomass

    tmp_srf = 0.5 * (tbare + tcov)  ! Following Jimmy's code

    ! Calculate temperature for each layer on current day
    xx = 0.
    do k = 1, soil_data%sol_nly(j)
      zd = 0.
      df = 0.
      zd = (xx + soil_data%sol_z(k, j)) / 2.  ! Calculate depth at center of layer
      zd = zd / dd  ! SWAT manual equation 2.3.5
      ! SWAT manual equation 2.3.4
      df = zd / (zd + exp(-.8669 - 2.0775 * zd))
      ! SWAT manual equation 2.3.3
      soil_data%sol_tmp(k, j) = tlag * soil_data%sol_tmp(k, j) + (1. - tlag) * &
        (df * (weather_data%tmp_an(topology_data%hru_sub(j)) - tmp_srf) + tmp_srf)
      xx = soil_data%sol_z(k, j)

      ! Temperature correction for Onsite Septic systems
      if (septic_data%isep_opt(j)/=0.and.control_data%iyr>=septic_data%isep_iyr(j).and.k>=septic_data%i_sep(j)) then
        if (soil_data%sol_tmp(k, j) < 10.) then
          soil_data%sol_tmp(k, j) = 10. - (10. - soil_data%sol_tmp(k, j)) * 0.1
        end if
      end if

    end do

    return
  end subroutine solt
end module swat_solt_kernel
