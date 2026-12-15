module swat_rhgen_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_atri_kernel, only: atri
  use swat_ee_kernel, only: ee
  use parm, only: control_data, indices_data, topology_data, water_flux_data, weather_data
  implicit none
  private
  public :: rhgen
contains

  subroutine rhgen(j)

    !> @brief This subroutine generates weather relative humidity, solar
    !!
    !! @details
    !! Radiation, and wind speed.
    !! @param[in] weather_data%dewpt(:,:)
    !!     average dew point temperature for the month (units: deg C)
    !! @param[in] topology_data%idg(:)
    !!     array location of random number seed used for a given process
    !! @param[in] j
    !!     HRU number
    !! @param[in] weather_data%irelh
    !!     irelh = 0 (dewpoint) = 1 (relative humidity) note: inputs > 1.0 (dewpoint) inputs < 1.0
    !!     (relative humidity)
    !! @param[in] indices_data%i_mo
    !!     month being simulated
    !! @param[in] weather_data%pr_w(3,:,:)
    !!     proportion of wet days in a month
    !! @param[in] control_data%rndseed(:,:)
    !!     random number seeds
    !! @param[in] water_flux_data%subp(:)
    !!     precipitation for the day in HRU (units: mm H2O)
    !! @param[in] weather_data%tmpmn(:,:)
    !!     avg monthly minimum air temperature (units: deg C)
    !! @param[in] weather_data%tmpmx(:,:)
    !!     avg monthly maximum air temperature (units: deg C)
    !! @param[out] weather_data%rhd(:)
    !!     relative humidity for the day in HRU
    !! @par Local definitions
    !! - blm: lowest relative humidity value allowed for any day in month
    !! - rhm: mean monthly relative humidity adjusted for wet or dry condiditions
    !! - rhmo: mean monthly relative humidity
    !! - tmpmean: average temperature for the month in HRU (units: deg C)
    !! - uplm: highest relative humidity value allowed for any day in month
    !! - vv: variable to hold intermediate calculation
    !! - yy: variable to hold intermediate calculation
    !! @par Called routines
    !! - Intrinsic: Exp
    !! - SWAT: Atri, Ee
    !!


    ! Input variables
    integer(int64), intent (in) :: j

    ! Local variables
    real(real64) :: vv, rhm, yy, uplm, blm
    real(real64) :: rhmo, tmpmean

    ! Climate Paramenters required for Penman-Monteith !!

    ! Generate relative humidity !!
    rhmo = 0.
    yy = 0.
    rhm = 0.
    vv = 0.
    uplm = 0.
    blm = 0.
    tmpmean = 0.
    tmpmean = (weather_data%tmpmx(indices_data%i_mo, topology_data%hru_sub(j)) + weather_data%tmpmn(indices_data%i_mo, topology_data%hru_sub(j))) / 2.

    ! Dewpoint or relative humidity --
    if (weather_data%irelh(topology_data%hru_sub(j)) == 1) then
      rhmo = weather_data%dewpt(indices_data%i_mo, topology_data%hru_sub(j))
    else
      rhmo = ee(weather_data%dewpt(indices_data%i_mo, topology_data%hru_sub(j))) / ee(tmpmean)
    end if

    yy = 0.9 * weather_data%pr_w(3, indices_data%i_mo, topology_data%hru_sub(j))
    rhm = (rhmo - yy) / (1.0 - yy)
    if (rhm < 0.05) rhm = 0.5 * rhmo
    if (water_flux_data%subp(j) > 0.0) rhm = rhm * 0.1 + 0.9
    vv = rhm - 1.
    uplm = rhm - vv * exp(vv)
    blm = rhm * (1.0 - exp(-rhm))
    weather_data%rhd(j) = atri(blm, rhm, uplm, control_data%rndseed(topology_data%idg(7), j))

    return
  end subroutine rhgen
end module swat_rhgen_kernel
