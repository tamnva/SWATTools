module swat_pkq_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: hydrology_data, indices_data, topology_data, water_flux_data, weather_data
  implicit none
  private
  public :: pkq
contains

  subroutine pkq(iwave)

    !> @brief This subroutine computes the peak runoff rate for each HRU
    !!
    !! @details
    !! And the entire subbasin using a modification of the rational formula
    !! altc |
    !! @param[in] weather_data%al5
    !!     fraction of daily rainfall that occurs during 0.5h highest intensity
    !! @param[in] topology_data%hru_km(:)
    !!     area of HRU in square kilometers (units: km^2)
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] iwave
    !!     flag to differentiate calculation of HRU and subbasin sediment calculation iwave = 0 for
    !!     HRU iwave = subbasin # for subbasin
    !! @param[in] water_flux_data%qday
    !!     surface runoff that reaches main channel during day in HRU (units: mm H2O)
    !! @param[in] topology_data%sub_km(:)
    !!     area of subbasin in square kilometers (units: km^2)
    !! @param[in] hydrology_data%sub_tc(:)
    !!     time of concentration for subbasin (units: hr)
    !! @param[in] hydrology_data%tconc(:)
    !!     time of concentration for HRU (units: hr)
    !! @param[in] water_flux_data%sub_qd(:)
    !!     surface runoff that reaches main channel during day in subbasin (units: mm H2O)
    !! @param[in] water_flux_data%sub_tran(:)
    !!     transmission losses on day in subbasin (units: mm H2O)
    !! @param[out] hydrology_data%peakr
    !!     peak runoff rate (units: m^3/s)
    !! @par Local definitions
    !! - j: HRU number
    !! @par Called routines
    !! - Intrinsic: Log, Exp
    !!

    ! Input variables
    integer(int64), intent (in) :: iwave

    ! Local variables
    real(real64) :: xx

    integer(int64) :: j
    real(real64) :: altc

    j = indices_data%ihru

    altc = 0.

    if (iwave > 0) then
      ! Subbasin sediment calculations
      xx = (2. * hydrology_data%sub_tc(iwave) * log(1. - weather_data%al5))
      altc = 1. - exp(xx)
      hydrology_data%peakr = altc * (water_flux_data%sub_qd(iwave) + water_flux_data%sub_tran(iwave)) / hydrology_data%sub_tc(iwave)  ! Mm/h
      hydrology_data%peakr = hydrology_data%peakr * topology_data%sub_km(iwave) / 3.6  ! M^3/s
    else
      ! HRU sediment calculations
      xx = (2. * hydrology_data%tconc(j) * log(1. - weather_data%al5))
      altc = 1. - exp(xx)
      hydrology_data%peakr = altc * water_flux_data%qday / hydrology_data%tconc(j)  ! Mm/h
      hydrology_data%peakr = hydrology_data%peakr * topology_data%hru_km(j) / 3.6  ! M^3/s
    end if

    return
  end subroutine pkq
end module swat_pkq_kernel
