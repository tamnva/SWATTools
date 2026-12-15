module swat_regres_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: conservation_data, indices_data, topology_data, weather_data
  implicit none
  private
  public :: regres
contains

  real(real64) function regres(k) result (r_regres)

    !> @brief This function calculates constituent loadings to the main channel using
    !!
    !! @details
    !! USGS regression equations
    !! @param[in] conservation_data%fimp(:)
    !!     fraction of HRU area that is impervious (both directly and indirectly connected) (units:
    !!     fraction)
    !! @param[in] topology_data%hru_km(:)
    !!     area of HRU in square kilometers (units: km^2)
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] topology_data%ireg(:)
    !!     precipitation category: 1 precipitation <= 508 mm/yr 2 precipitation > 508 and <= 1016
    !!     mm/yr 3 precipitation > 1016 mm/yr
    !! @param[in] k
    !!     identification code for regression data 1 carbonaceous oxygen demand 2 suspended solid
    !!     load 3 total nitrogen 4 total phosphorus
    !! @param[in] weather_data%precipday
    !!     precipitation for the day in HRU (units: mm H2O)
    !! @param[in] conservation_data%urblu(:)
    !!     urban land type identification number from urban database
    !! @param[out] regres
    !!     amount of constituent removed in surface runoff (units: kg)
    !! @par Local definitions
    !! - bcod(:,:): regression coefficients for calculating carbonaceous oxygen demand of urban
    !! - bcod(:,:): runoff
    !! - bsus(:,:): regression coefficients for calculating suspended solid load of urban runoff
    !! - btn(:,:): regression coefficients for calculating total nitrogen in urban runoff
    !! - btp(:,:): regression coefficients for calculating total phosphorus in urban runoff
    !! - ii: precipitation category
    !! - j: HRU number
    !!


    ! Input variables
    integer(int64), intent (in) :: k

    ! Local variables
    real(real64), dimension (5, 3) :: beta
    integer(int64) :: j, ii
    real(real64), dimension(5, 3) :: bcod = &
      reshape ((/407.0, 0.626, 0.710, 0.379, 1.518, &
      151.0, 0.823, 0.726, 0.564, 1.451, &
      102.0, 0.851, 0.601, 0.528, 1.978/), (/5, 3/))
    real(real64), dimension(5, 3) :: bsus = &
      reshape ((/1778.0, 0.867, 0.728, 0.157, 2.367, &
      812.0, 1.236, 0.436, 0.202, 1.938, &
      97.7, 1.002, 1.009, 0.837, 2.818/), (/5, 3/))
    real(real64), dimension(5, 3) :: btn = &
      reshape ((/20.2, 0.825, 1.070, 0.479, 1.258, &
      4.04, 0.936, 0.937, 0.692, 1.373, &
      1.66, 0.703, 0.465, 0.521, 1.845/), (/5, 3/))
    real(real64), dimension(5, 3) :: btp = &
      reshape ((/1.725, 0.884, 0.826, 0.467, 2.130, &
      0.697, 1.008, 0.628, 0.469, 1.790, &
      1.618, 0.954, 0.789, 0.289, 2.247/), (/5, 3/))

    j = indices_data%ihru

    ii = 0
    ii = topology_data%ireg(topology_data%hru_sub(j))

    beta = 0.
    if (k==1) beta = bcod
    if (k==2) beta = bsus
    if (k==3) beta = btn
    if (k==4) beta = btp

    r_regres = 0.
    r_regres = beta(1, ii) * (weather_data%precipday / 25.4) ** beta(2, ii) * &
      (topology_data%hru_km(j) * conservation_data%fimp(conservation_data%urblu(j)) / 2.589) ** beta(3, ii) * &
      (conservation_data%fimp(conservation_data%urblu(j)) * 100. + 1.) ** beta(4, ii) * beta(5, ii)

    r_regres = r_regres / 2.205  ! Convert from lbs to kg

    return
  end function regres
end module swat_regres_kernel
