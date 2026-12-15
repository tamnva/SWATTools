module swat_ovr_sed_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: conservation_data, control_data, hydrology_data, indices_data, plant_data, &
    & sediment_data, soil_data, topology_data, water_flux_data, weather_data
  implicit none
  private
  public :: ovr_sed
contains

  subroutine ovr_sed()

    !> @brief This subroutine computes splash erosion by raindrop impact and flow erosion by overland flow
    !!
    !! @param[in] plant_data%cht(:)
    !!     canopy height (units: m)
    !! @param[in] conservation_data%fimp(:)
    !!     fraction of HRU area that is impervious (both directly and indirectly connected) (units:
    !!     fraction)
    !! @param[in] water_flux_data%hhqday(:)
    !!     surface runoff generated each timestep of day in HRU (units: mm H2O)
    !! @param[in] topology_data%hru_km(:)
    !!     area of HRU in square kilometers (units: km2)
    !! @param[in] control_data%idt
    !!     length of time step used to report (units: minutes)
    !! @param[in] topology_data%inum1
    !!     subbasin number
    !! @param[in] plant_data%laiday(:)
    !!     leaf area index (units: m2/m2)
    !! @param[in] weather_data%rainsub(:,:)
    !!     precipitation for the time step during the day in HRU (units: mm H2O)
    !! @param[in] sediment_data%eros_spl
    !!     coefficient of splash erosion varing 0.9-3.1
    !! @param[in] conservation_data%urblu(:)
    !!     urban land type identification number from urban.dat
    !! @param[in] sediment_data%usle_k(:)
    !!     USLE equation soil erodibility (K) factor
    !! @param[out] sediment_data%hhsedy(:,:)
    !!     sediment yield from HRU drung a time step applied to HRU (units: tons)
    !! @par Local definitions
    !! - bed_shear: shear stress b/w stream bed and flow (units: N/m2)
    !! - erod_k: soil detachability value (units: g/J)
    !! - jj: HRU number
    !! - kk: time step of the day
    !! - ke_direct: rainfall kinetic energy of direct throughfall (units: J/m2/mm)
    !! - ke_leaf: rainfall kinetic energy of leaf drainage (units: J/m2/mm)
    !! - ke_total: total kinetic energy of rainfall (units: J/m2)
    !! - percent_clay: percent clay (units: percent)
    !! - percent_sand: percent sand (units: percent)
    !! - percent_silt: percent silt (units: percent)
    !! - pheff: effective plant height (units: m)
    !! - rdepth_direct: rainfall depth of direct throughfall (units: mm)
    !! - rdepth_leaf: rainfall depth of leaf drainage (units: mm)
    !! - rdepth_tot: total rainfall depth (units: mm)
    !! - rintnsty: rainfall intensity (units: mm/hr)
    !! - sedspl: sediment yield by rainfall impact during time step (units: tons)
    !! - sedov: sediment yield by overland flow during time step (units: tons)
    !! @par Called routines
    !! - Intrinsic: log10, Exp, Real
    !!

    ! Splash erosion model is adopted from EUROSEM model developed by Morgan (2001).
    ! Rill/interill erosion model is adoped from Modified ANSWERS model by Park et al.(1982)
    ! Code developed by J. Jeong and N. Kannan, BRC.


    ! Local variables
    integer(int64) :: k, j
    real(real64) :: percent_clay, percent_silt, percent_sand, erod_k
    real(real64) :: ke_direct, ke_leaf, ke_total, pheff, c
    real(real64) :: rdepth_direct, rdepth_leaf, rdepth_tot, canopy_cover
    real(real64) :: bed_shear, sedov, sedspl, rain_d50, rintnsty

    j = indices_data%ihru

    ! Fraction of sand
    percent_clay = soil_data%sol_clay(1, j)
    percent_silt = soil_data%sol_silt(1, j)
    percent_sand = 100. - percent_clay - percent_silt

    ! Soil detachability values adopted from EUROSEM User Guide (Table 1)
    if ((percent_clay>=40.) .and. (percent_sand>=20.) .and. &
      (percent_sand<=45.)) then
      erod_k = 2.0  ! Clay
    else if ((percent_clay>=27.) .and. (percent_sand>=20.) .and. &
      (percent_sand<=45.)) then
      erod_k = 1.7  ! Clay loam
    else if ((percent_silt<=40.).and.(percent_sand<=20.)) then
      erod_k = 2.0  ! Clay
    else if ((percent_silt>40.).and.(percent_clay>=40.)) then
      erod_k = 1.6  ! Silty clay
    else if ((percent_clay>=35.).and.(percent_sand>=45.)) then
      erod_k = 1.9  ! Sandy clay
    else if ((percent_clay>=27.).and.(percent_sand<20.)) then
      erod_k = 1.6  ! Silty clay loam
    else if ((percent_clay<=10.).and.(percent_silt>=80.)) then
      erod_k = 1.2  ! Silt
    else if (percent_silt>=50.) then
      erod_k = 1.5  ! Silt loam
    else if ((percent_clay>=7.) .and. (percent_sand<=52.) .and. &
      (percent_silt>=28.)) then
      erod_k = 2.0  ! Loam
    else if (percent_clay>=20.) then
      erod_k = 2.1  ! Sandy clay loam
    else if (percent_clay>=percent_sand-70.) then
      erod_k = 2.6  ! Sandy loam
    else if (percent_clay>=(2. * percent_sand) - 170.) then
      erod_k = 3.0  ! Loamy sand
    else
      erod_k = 1.9  ! Sand
    end if

    ! Canopy cover based on leaf area index
    ! Canopy cover is assumed to be 100% if LAI>=1
    if (plant_data%laiday(j)>=1.) then
      canopy_cover = 1.
    else
      canopy_cover = plant_data%laiday(j)
    end if

    do k=1, control_data%nstep
      rintnsty = 60. * weather_data%rainsub(j, k) / dfloat(control_data%idt)
      rain_d50 = 0.188 * rintnsty ** 0.182

      if (rintnsty>0) then

        ! Rainfall kinetic energy generated by direct throughfall (J/m^2/mm)
        ke_direct = 8.95 + 8.44 * log10(rintnsty)
        if (ke_direct<0.) ke_direct = 0.
        ! Rainfall kinetic energy generated by leaf drainage (J/m^2)
        pheff = 0.5 * plant_data%cht(j)
        ke_leaf = 15.8 * pheff ** 0.5 - 5.87
        if (ke_leaf<0) ke_leaf = 0.

        ! Depth of rainfall
        rdepth_tot = weather_data%rainsub(j, k) / (control_data%idt * 60.)
        rdepth_leaf = rdepth_tot * canopy_cover
        rdepth_direct = rdepth_tot - rdepth_leaf
      else
        ke_direct = 0.
        ke_leaf = 0.
        rdepth_tot = 0.
        rdepth_leaf = 0.
        rdepth_direct = 0.
      end if

      ! Total kinetic energy by rainfall (J/m^2)
      ke_total = 0.001 * (rdepth_direct * ke_direct + rdepth_leaf * &
        ke_leaf)

      ! Total soil detachment by raindrop impact
      sedspl = erod_k * ke_total * exp(-sediment_data%eros_spl * water_flux_data%hhqday(k) / 1000.) * &
        topology_data%hru_km(j)  ! Tons

      ! Impervious area of HRU
      if (conservation_data%urblu(j)>0) sedspl = sedspl * (1.- conservation_data%fimp(conservation_data%urblu(j)))

      ! Maximum water depth that allows splash erosion
      if (water_flux_data%hhqday(k)>=3.* rain_d50.or.water_flux_data%hhqday(k)<=1.e-3) sedspl = 0.

      ! Overland flow erosion
      ! Cover and management factor used in usle equation (ysed.f)
      if (plant_data%idplt(j) > 0) then
        c = exp((-.2231 - plant_data%cvm(plant_data%idplt(j))) * &
          exp(-.00115 * soil_data%sol_cov(j)) + plant_data%cvm(plant_data%idplt(j)))
      else
        if (soil_data%sol_cov(j) > 1.e-4) then
          c = exp(-.2231 * exp(-.00115 * soil_data%sol_cov(j)))
        else
          c = .8
        end if
      end if
      ! Specific weight of water at 5 centigrate =9807N/m3
      bed_shear = 9807 * (water_flux_data%hhqday(k) / 1000.) * hydrology_data%hru_slp(j)  ! N/m2
      sedov = 11.02 * sediment_data%rill_mult * sediment_data%usle_k(j) * sediment_data%c_factor * c * &
        bed_shear ** sediment_data%eros_expo  ! Kg/hour/m2
      if (control_data%ievent > 0) then
        sedov = 16.667 * sedov * topology_data%hru_km(j) * control_data%idt  ! Tons per time step
      else
        sedov = 24000. * sedov * topology_data%hru_km(j)  ! Tons per day
      end if

      ! Impervious area of HRU
      if (conservation_data%urblu(j)>0) sedov = sedov * (1.- conservation_data%fimp(conservation_data%urblu(j)))

      sediment_data%hhsedy(j, k) = hydrology_data%dratio(topology_data%inum1) * (sedspl + sedov)
      if (sediment_data%hhsedy(j, k) < 1.e-10) sediment_data%hhsedy(j, k) = 0.

    end do
    return
  end subroutine ovr_sed
end module swat_ovr_sed_kernel
