module swat_readwwq_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use parm, only: control_data, plant_data, water_quality_data
  implicit none
  private
  public :: readwwq
contains

  subroutine readwwq

    !> @brief This subroutine reads the watershed stream water quality input
    !!
    !! @details
    !! Data (.wwq file) and initializes the QUAL2E variables which apply to
    !! The entire watershed
    !! @param[out] water_quality_data%ai0
    !!     ratio of chlorophyll-a to algal biomass (units: ug chla/mg alg)
    !! @param[out] water_quality_data%ai1
    !!     fraction of algal biomass that is nitrogen (units: mg N/mg alg)
    !! @param[out] water_quality_data%ai2
    !!     fraction of algal biomass that is phosphorus (units: mg P/mg alg)
    !! @param[out] water_quality_data%ai3
    !!     the rate of oxygen production per unit of algal photosynthesis (units: mg O2/mg alg)
    !! @param[out] water_quality_data%ai4
    !!     the rate of oxygen uptake per unit of algae respiration (units: mg O2/mg alg)
    !! @param[out] water_quality_data%ai5
    !!     the rate of oxygen uptake per unit of NH3 nitrogen oxidation (units: mg O2/mg N)
    !! @param[out] water_quality_data%ai6
    !!     the rate of oxygen uptake per unit of NO2 nitrogen oxidation (units: mg O2/mg N)
    !! @param[out] water_quality_data%chla_subco
    !!     regional adjustment on sub chla_a loading (units: fraction)
    !! @param[out] control_data%ievent
    !!     rainfall/runoff code 0 daily rainfall/curve number technique 1 sub-daily
    !!     rainfall/Green&Ampt/hourly routing 3 sub-daily rainfall/Green&Ampt/hourly routing 3
    !!     sub-daily rainfall/Green&Ampt/hourly routing
    !! @param[out] plant_data%igropt
    !!     Qual2E option for calculating the local specific growth rate of algae 1: multiplicative:
    !!     u = mumax * fll * fnn * fpp 2: limiting nutrient u = mumax * fll * Min(fnn, fpp) 3:
    !!     harmonic mean u = mumax * fll * 2. / ((1/fnn)+(1/fpp))
    !! @param[out] water_quality_data%k_l
    !!     half-saturation coefficient for light (units: MJ/(m2*hr))
    !! @param[out] water_quality_data%k_n
    !!     michaelis-menton half-saturation constant for nitrogen (units: mg N/L)
    !! @param[out] water_quality_data%k_p
    !!     michaelis-menton half saturation constant for phosphorus (units: mg P/L)
    !! @param[out] water_quality_data%lambda0
    !!     non-algal portion of the light extinction coefficient (units: 1/m)
    !! @param[out] water_quality_data%lambda1
    !!     linear algal self-shading coefficient water_quality_data%lambda2 |(1/m)(ug
    !!     chla/L)**(-2/3) nonlinear algal self-shading coefficient (units: 1/(m*ug chla/L))
    !! @param[out] water_quality_data%lao
    !!     Qual2E light averaging option. Qual2E defines four light averaging options. The only
    !!     option currently available in SWAT is #2. (units: NA)
    !! @param[out] water_quality_data%mumax
    !!     maximum specific algal growth rate (units: 1/day or 1/hr)
    !! @param[out] water_quality_data%p_n
    !!     algal preference factor for ammonia
    !! @param[out] water_quality_data%rhoq
    !!     algal respiration rate (units: 1/day or 1/hr)
    !! @param[out] water_quality_data%tfact
    !!     fraction of solar radiation computed in the temperature heat balance that is
    !!     photosynthetically active
    !! @par Local definitions
    !! - titldum: title line for .wwq file, not used (units: NA)
    !! - eof: end of file flag
    !!


    ! Local variables
    character (len=80) :: titldum
    integer(int64) :: eof

    ! Initialize variables
    eof = 0

    do
      read (101, 5100, iostat=eof) titldum
      if (eof < 0) exit
      read (101, *, iostat=eof) water_quality_data%lao
      if (eof < 0) exit
      read (101, *, iostat=eof) plant_data%igropt
      if (eof < 0) exit
      read (101, *, iostat=eof) water_quality_data%ai0
      if (eof < 0) exit
      read (101, *, iostat=eof) water_quality_data%ai1
      if (eof < 0) exit
      read (101, *, iostat=eof) water_quality_data%ai2
      if (eof < 0) exit
      read (101, *, iostat=eof) water_quality_data%ai3
      if (eof < 0) exit
      read (101, *, iostat=eof) water_quality_data%ai4
      if (eof < 0) exit
      read (101, *, iostat=eof) water_quality_data%ai5
      if (eof < 0) exit
      read (101, *, iostat=eof) water_quality_data%ai6
      if (eof < 0) exit
      read (101, *, iostat=eof) water_quality_data%mumax
      if (eof < 0) exit
      read (101, *, iostat=eof) water_quality_data%rhoq
      if (eof < 0) exit
      read (101, *, iostat=eof) water_quality_data%tfact
      if (eof < 0) exit
      read (101, *, iostat=eof) water_quality_data%k_l
      if (eof < 0) exit
      read (101, *, iostat=eof) water_quality_data%k_n
      if (eof < 0) exit
      read (101, *, iostat=eof) water_quality_data%k_p
      if (eof < 0) exit
      read (101, *, iostat=eof) water_quality_data%lambda0
      if (eof < 0) exit
      read (101, *, iostat=eof) water_quality_data%lambda1
      if (eof < 0) exit
      read (101, *, iostat=eof) water_quality_data%lambda2
      if (eof < 0) exit
      read (101, *, iostat=eof) water_quality_data%p_n
      if (eof < 0) exit
      read (101, *, iostat=eof) water_quality_data%chla_subco
      if (eof < 0) exit
      exit
    end do

    ! Set default values for undefined parameters

    if (water_quality_data%lao <= 0) water_quality_data%lao = 2
    if (plant_data%igropt <= 0) plant_data%igropt = 2
    if (water_quality_data%ai0 <= 0.) water_quality_data%ai0 = 50.
    if (water_quality_data%ai1 <= 0.) water_quality_data%ai1 = 0.08
    if (water_quality_data%ai2 <= 0.) water_quality_data%ai2 = 0.015
    if (water_quality_data%ai3 <= 0.) water_quality_data%ai3 = 1.60
    if (water_quality_data%ai4 <= 0.) water_quality_data%ai4 = 2.0
    if (water_quality_data%ai5 <= 0.) water_quality_data%ai5 = 3.5
    if (water_quality_data%ai6 <= 0.) water_quality_data%ai6 = 1.07
    if (water_quality_data%mumax <= 0.) water_quality_data%mumax = 2.0
    if (water_quality_data%rhoq <= 0.) water_quality_data%rhoq = 2.5  ! Previous 0.3
    if (water_quality_data%tfact <= 0.) water_quality_data%tfact = 0.3
    if (water_quality_data%k_l <= 0.) water_quality_data%k_l = 0.75
    if (water_quality_data%k_n <= 0.) water_quality_data%k_n = 0.02
    if (water_quality_data%k_p <= 0.) water_quality_data%k_p = 0.025
    if (water_quality_data%lambda0 <= 0.) water_quality_data%lambda0 = 1.0
    if (water_quality_data%lambda1 <= 0.) water_quality_data%lambda1 = 0.03
    if (water_quality_data%lambda2 <= 0.) water_quality_data%lambda2 = 0.054
    if (water_quality_data%p_n <= 0.) water_quality_data%p_n = 0.5
    if (water_quality_data%chla_subco <= 0.) water_quality_data%chla_subco = 40.0

    ! Currently, only one of the four light averaging options is coded
    ! Lao must be set to this value
    water_quality_data%lao = 2

    ! Convert units on k_l:read in as kJ/(m2*min), use as MJ/(m2*hr)
    water_quality_data%k_l = water_quality_data%k_l * 1.e-3 * 60.

    ! Change units from day to hour if hourly (subdaily) routing is performed
    if (control_data%ievent > 0) then
      water_quality_data%mumax = water_quality_data%mumax / 24.
      water_quality_data%rhoq = water_quality_data%rhoq / 24.
    end if

    close (101)
    return
    5100 format (a)
  end subroutine readwwq
end module swat_readwwq_kernel
