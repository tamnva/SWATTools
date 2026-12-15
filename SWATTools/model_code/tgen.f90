module swat_tgen_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: indices_data, topology_data, water_flux_data, weather_data
  implicit none
  private
  public :: tgen
contains

  subroutine tgen(j)

    !> @brief This subroutine generates temperature data when the user chooses to Simulate or when data is missing for particular days in the Weather file
    !!
    !! @param[in] j
    !!     HRU number
    !! @param[in] indices_data%i_mo
    !!     month being simulated
    !! @param[in] weather_data%pr_w(3,:,:)
    !!     proportion of wet days in month
    !! @param[in] water_flux_data%subp(:)
    !!     precipitation for the day in HRU (units: mm H2O)
    !! @param[in] weather_data%tmpmn(:,:)
    !!     avg monthly minimum air temperature (units: deg C)
    !! @param[in] weather_data%tmpmx(:,:)
    !!     avg monthly maximum air temperature (units: deg C)
    !! @param[in] weather_data%tmpstdmn(:,:)
    !!     standard deviation for avg monthly minimum air temperature (units: deg C)
    !! @param[in] weather_data%tmpstdmx(:,:)
    !!     standard deviation for avg monthly maximum air temperature (units: deg C)
    !! @param[in] weather_data%wgncur(1,:)
    !!     parameter which predicts impact of precip on daily maximum air temperature
    !! @param[in] weather_data%wgncur(2,:)
    !!     parameter which predicts impact of precip on daily minimum air temperature
    !! @param[out] weather_data%tmn(:)
    !!     minimum temperature for the day in HRU (units: deg C)
    !! @param[out] weather_data%tmx(:)
    !!     maximum temperature for the day in HRU (units: deg C)
    !! @par Local definitions
    !! - tamp: difference between mean monthly air temperature and monthly max or min temperature
    !! - tamp: (units: deg C)
    !! - tmng: generated minimum temperature for the day (units: deg C)
    !! - tmxg: generated maximum temperature for the day (units: deg C)
    !! - txxm: modified monthly maximum temperature (units: deg C)
    !! @par Called routines
    !! - Intrinsic: abs
    !!


    ! Input variables
    integer(int64), intent (in) :: j

    ! Local variables
    real(real64) :: tmxg, tmng, tamp, txxm

    tamp = 0.
    txxm = 0.
    tmng = 0.
    tmxg = 0.
    tamp = (weather_data%tmpmx(indices_data%i_mo, topology_data%hru_sub(j)) - weather_data%tmpmn(indices_data%i_mo, topology_data%hru_sub(j))) / 2
    txxm = weather_data%tmpmx(indices_data%i_mo, topology_data%hru_sub(j)) + tamp * weather_data%pr_w(3, indices_data%i_mo, topology_data%hru_sub(j))

    if (water_flux_data%subp(j) > 0.0) txxm = txxm - tamp

    tmxg = txxm + weather_data%tmpstdmx(indices_data%i_mo, topology_data%hru_sub(j)) * weather_data%wgncur(1, j)
    tmng = weather_data%tmpmn(indices_data%i_mo, topology_data%hru_sub(j)) + weather_data%tmpstdmn(indices_data%i_mo, topology_data%hru_sub(j)) * &
      weather_data%wgncur(2, j)
    if (tmng > tmxg) tmng = tmxg - .2 * abs(tmxg)

    weather_data%tmx(j) = tmxg
    weather_data%tmn(j) = tmng

    return
  end subroutine tgen
end module swat_tgen_kernel
