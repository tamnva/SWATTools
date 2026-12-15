module swat_slrgen_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: hydrology_data, indices_data, topology_data, water_flux_data, weather_data
  implicit none
  private
  public :: slrgen
contains

  subroutine slrgen(j)

    !> @brief This subroutine generates solar radiation
    !!
    !! @param[in] hydrology_data%hru_rmx(:)
    !!     maximum possible radiation for the day in HRU (units: MJ/m^2)
    !! @param[in] j
    !!     HRU number
    !! @param[in] indices_data%i_mo
    !!     month being simulated
    !! @param[in] weather_data%pr_w(3,:,:)
    !!     proportion of wet days in a month
    !! @param[in] weather_data%solarav(:,:)
    !!     average daily solar radiation for the month (units: MJ/m^2/day)
    !! @param[in] water_flux_data%subp(:)
    !!     precipitation for the day in HRU (units: mm H2O)
    !! @param[in] weather_data%wgncur(3,:)
    !!     parameter which predicts impact of precip on daily solar radiation
    !! @param[out] weather_data%hru_ra(:)
    !!     solar radiation for the day in HRU (units: MJ/m^2)
    !! @par Local definitions
    !! - rav: modified monthly average solar radiation (units: MJ/m^2)
    !! - rx: variable to hold intermediate calculation
    !!


    ! Input variables
    integer(int64), intent (in) :: j

    ! Local variables
    real(real64) :: rx, rav

    rav = 0.
    rav = weather_data%solarav(indices_data%i_mo, topology_data%hru_sub(j)) / &
      (1. - 0.5 * weather_data%pr_w(3, indices_data%i_mo, topology_data%hru_sub(j)))
    if (water_flux_data%subp(j) > 0.0) rav = 0.5 * rav
    rx = 0.
    rx = hydrology_data%hru_rmx(j) - rav
    weather_data%hru_ra(j) = rav + weather_data%wgncur(3, j) * rx / 4.
    if (weather_data%hru_ra(j) <= 0.) weather_data%hru_ra(j) = .05 * hydrology_data%hru_rmx(j)

    return
  end subroutine slrgen
end module swat_slrgen_kernel
