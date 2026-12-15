module swat_surq_daycn_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: conservation_data, hydrology_data, indices_data, water_flux_data, weather_data
  implicit none
  private
  public :: surq_daycn
contains

  subroutine surq_daycn

    !> @brief Predicts daily runoff given daily precipitation and snow melt
    !!
    !! @details
    !! Using a modified SCS curve number approach
    !! @param[in] hydrology_data%cnday(:)
    !!     curve number for current day, HRU and at current soil moisture
    !! @param[in] conservation_data%fcimp(:)
    !!     fraction of HRU area that is classified as directly connected impervious (units:
    !!     fraction)
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] conservation_data%iurban(:)
    !!     urban simulation code: 0 no urban sections in HRU 1 urban sections in HRU, simulate using
    !!     USGS regression equations 2 urban sections in HRU, simulate using build up/wash off
    !!     algorithm
    !! @param[in] weather_data%precipday
    !!     precipitation for the day in HRU (units: mm H2O)
    !! @param[in] conservation_data%urblu(:)
    !!     urban land type identification number from urban.dat
    !! @param[out] water_flux_data%surfq(:)
    !!     surface runoff for the day in HRU (units: mm H2O)
    !! @par Local definitions
    !! - bb: variable used to store intermediate calculation result
    !! - cnimp: curve number for impervious areas
    !! - j: HRU number
    !! - pb: variable used to store intermediate calculation result
    !! - r2: retention parameter in CN equation
    !! - surfqimp: surface runoff from impervious area (units: mm H2O)
    !!


    ! Local variables
    integer(int64) :: j
    real(real64) :: r2, bb, pb, cnimp, surfqimp

    j = indices_data%ihru

    r2 = 0.
    bb = 0.
    pb = 0.
    r2 = 25400. / hydrology_data%cnday(j) - 254.
    bb = .2 * r2
    pb = weather_data%precipday - bb

    if (pb > 0.) then
      water_flux_data%surfq(j) = pb * pb / (weather_data%precipday + .8 * r2)
    end if

    if (conservation_data%iurban(j) > 0) then
      r2 = 0.
      bb = 0.
      pb = 0.
      surfqimp = 0.
      cnimp = 98.
      r2 = 25400. / cnimp - 254.
      bb = .2 * r2
      pb = weather_data%precipday - bb
      if (pb > 0.) then
        surfqimp = pb * pb / (weather_data%precipday + .8 * r2)
      end if
      water_flux_data%surfq(j) = water_flux_data%surfq(j) * (1. - conservation_data%fcimp(conservation_data%urblu(j))) + &
        surfqimp * conservation_data%fcimp(conservation_data%urblu(j))
    end if

    return
  end subroutine surq_daycn
end module swat_surq_daycn_kernel
