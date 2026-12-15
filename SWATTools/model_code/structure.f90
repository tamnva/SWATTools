module swat_structure_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, hydrology_data, topology_data, water_quality_data, weather_data
  implicit none
  private
  public :: structure
contains

  subroutine structure

    !> @brief This subroutine adjusts dissolved oxygen content for aeration at
    !!
    !! @details
    !! Structures.
    !! @param[in,out] hydrology_data%hhvaroute(:,:)
    !!     hourly routing storage array (units: varies)
    !! @param[in] control_data%ievent
    !!     rainfall/runoff code 0 daily rainfall/curve number technique 1 sub-daily
    !!     rainfall/Green&Ampt/hourly routing 3 sub-daily rainfall/Green&Ampt/hourly routing
    !! @param[in] topology_data%ihout
    !!     hydrograph storage location number for output
    !! @param[in] topology_data%mvaro
    !!     max number of variables routed through the reach
    !! @param[in] hydrology_data%rnum1
    !!     aeration coefficient
    !! @param[in,out] hydrology_data%varoute(:,:)
    !!     daily routing storage array (units: varies)
    !! @param[in] hydrology_data%varoute(1,:)
    !!     water temperature (units: deg C)
    !! @param[in] hydrology_data%varoute(2,:)
    !!     water (units: m^3 H2O)
    !! @param[in] hydrology_data%varoute(17,:)
    !!     dissolved oxygen (units: kg O2)
    !! @param[out] water_quality_data%soxy
    !!     saturation concetration of dissolved oxygen (units: mg O2/L)
    !! @par Local definitions
    !! - disoxin: dissolved oxygen concentration (units: mg O2/L)
    !! - ii: counter
    !! - reak: aeration coefficient
    !! - weather_data%wtmp: water temperature (units: deg C)
    !! - ww: variable to hold intermediate calculation result (units: varies)
    !! - xx: variable to hold intermediate calculation result (units: varies)
    !! - yy: variable to hold intermediate calculation result (units: varies)
    !! - zz: variable to hold intermediate calculation result (units: varies)
    !! @par Called routines
    !! - Intrinsic: Exp
    !!

    ! Subroutine developed by A. Van Griensven,
    ! Hydrology-Vrije Universiteit Brussel, Belgium


    ! Local variables
    real(real64) :: reak, ww, xx, yy, zz, disoxin
    integer(int64) :: ii

    ! Initialize variables
    reak = hydrology_data%rnum1
    if (reak <= 1.) reak = 1.
    water_quality_data%soxy = 0.

    ! Daily array
    do ii = 1, topology_data%mvaro
      hydrology_data%varoute(ii, topology_data%ihout) = 0.
      hydrology_data%varoute(ii, topology_data%ihout) = hydrology_data%varoute(ii, topology_data%inum1)
    end do
    if (hydrology_data%varoute(2, topology_data%inum1) > 0.001) then
      weather_data%wtmp = 0.
      weather_data%wtmp = hydrology_data%varoute(1, topology_data%inum1)
      ! Calculate saturation concentration for dissolved oxygen
      ! QUAL2E section 3.6.1 equation III-29
      disoxin = 0.
      ww = 0.
      xx = 0.
      yy = 0.
      zz = 0.
      ww = -139.34410 + (1.575701e05 / (weather_data%wtmp + 273.15))
      xx = 6.642308e07 / ((weather_data%wtmp + 273.15)**2)
      yy = 1.243800e10 / ((weather_data%wtmp + 273.15)**3)
      zz = 8.621949e11 / ((weather_data%wtmp + 273.15)**4)
      water_quality_data%soxy = exp(ww - xx + yy - zz)
      if (water_quality_data%soxy < 0.) water_quality_data%soxy = 0.
      disoxin = hydrology_data%varoute(17, topology_data%inum1) * 1000. / hydrology_data%varoute(2, topology_data%inum1)
      disoxin = water_quality_data%soxy - ((water_quality_data%soxy - disoxin) / reak)
      if (disoxin < 0.) disoxin = 0.
      hydrology_data%varoute(17, topology_data%ihout) = disoxin * hydrology_data%varoute(2, topology_data%inum1) / 1000.
    else
      hydrology_data%varoute(17, topology_data%ihout)=0.
    end if

    ! Subdaily array
    if (control_data%ievent > 0) then
      do ii = 1, control_data%nstep
        hydrology_data%hhvaroute(1:topology_data%mvaro, topology_data%ihout, ii) = &
          hydrology_data%hhvaroute(1:topology_data%mvaro, topology_data%inum1, ii)
        water_quality_data%soxy = 0.
        if (hydrology_data%hhvaroute(2, topology_data%inum1, ii) > 0.0001) then
          weather_data%wtmp = 0.
          weather_data%wtmp = hydrology_data%hhvaroute(1, topology_data%inum1, ii)
          ! Calculate saturation concentration for dissolved oxygen
          ! QUAL2E section 3.6.1 equation III-29
          disoxin = 0.
          ww = 0.
          xx = 0.
          yy = 0.
          zz = 0.
          ww = -139.34410 + (1.575701e05 / (weather_data%wtmp + 273.15))
          xx = 6.642308e07 / ((weather_data%wtmp + 273.15)**2)
          yy = 1.243800e10 / ((weather_data%wtmp + 273.15)**3)
          zz = 8.621949e11 / ((weather_data%wtmp + 273.15)**4)
          water_quality_data%soxy = exp(ww - xx + yy - zz)
          if (water_quality_data%soxy < 0.) water_quality_data%soxy = 0.
          disoxin = hydrology_data%hhvaroute(17, topology_data%inum1, ii) * 1000. / &
            hydrology_data%hhvaroute(2, topology_data%inum1, ii)
          disoxin = water_quality_data%soxy - ((water_quality_data%soxy - disoxin) / reak)
          if (disoxin < 0.) disoxin = 0.
          hydrology_data%hhvaroute(17, topology_data%ihout, ii) = disoxin * hydrology_data%hhvaroute(2, topology_data%inum1, ii) / &
            1000.
        end if
      end do
    end if

    return
  end subroutine structure
end module swat_structure_kernel
