module swat_urban_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_regres_kernel, only: regres
  use parm, only: conservation_data, hydrology_data, indices_data, nitrogen_data, phosphorus_data, &
    & sediment_data, topology_data, water_flux_data, weather_data
  implicit none
  private
  public :: urban
contains

  subroutine urban

    !> @brief This subroutine computes loadings from urban areas using the USGS regression equations or a build-up/wash-off algorithm
    !!
    !! @param[in] weather_data%al5
    !!     fraction of daily rainfall that occurs during 0.5h highest intensity
    !! @param[in] conservation_data%curbden(:)
    !!     curb length density in HRU (units: km/ha)
    !! @param[in] conservation_data%dirtmx(:)
    !!     maximum amount of solids allowed to build up on impervious surfaces (units: kg/curb km)
    !! @param[in] conservation_data%fimp(:)
    !!     fraction of HRU area that is impervious (both directly and indirectly connected) (units:
    !!     fraction)
    !! @param[in] topology_data%hru_km(:)
    !!     area of HRU in square kilometers (units: km^2)
    !! @param[in] control_data%iida
    !!     day being simulated (current julian date) (units: julian date)
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] conservation_data%iurban(:)
    !!     urban simulation code: 0 no urban sections in HRU 1 urban sections in HRU, simulate using
    !!     USGS regression equations 2 urban sections in HRU, simulate using build up/wash off
    !!     algorithm
    !! @param[in] management_data%nro(:)
    !!     sequence number of year in rotation
    !! @param[in] management_data%nsweep(:)
    !!     sequence number of street sweeping operation within the year
    !! @param[in] hydrology_data%peakr
    !!     peak runoff rate (units: m^3/s)
    !! @param[in] weather_data%precipday
    !!     precipitation for the day in HRU (units: mm H2O)
    !! @param[in,out] nitrogen_data%sedorgn(:)
    !!     amount of organic nitrogen in surface runoff in HRU for the day (units: kg N/ha)
    !! @param[in,out] phosphorus_data%sedorgp(:)
    !!     amount of organic phosphorus in surface runoff in HRU for the day (units: kg P/ha)
    !! @param[in,out] sediment_data%sedyld(:)
    !!     daily soil loss caused by water erosion (units: metric tons)
    !! @param[in] water_flux_data%surfq(:)
    !!     surface runoff for the day in HRU (units: mm H2O)
    !! @param[in,out] nitrogen_data%surqno3(:)
    !!     amount of NO3-N in surface runoff in HRU for the day (units: kg N/ha)
    !! @param[in,out] phosphorus_data%surqsolp(:)
    !!     amount of soluble phosphorus in surface runoff in HRU for the day (units: kg P/ha)
    !! @param[in] hydrology_data%tconc(:)
    !!     time of concentration (units: hr)
    !! @param[in] conservation_data%thalf(:)
    !!     time for the amount of solids on impervious areas to build up to 1/2 the maximum level
    !!     (units: days)
    !! @param[in] nitrogen_data%tnconc(:)
    !!     concentration of total nitrogen in suspended solid load from impervious areas (units: mg
    !!     N/kg sed)
    !! @param[in] nitrogen_data%tno3conc(:)
    !!     concentration of NO3-N in suspended solid load from impervious areas (units: mg NO3-N/kg
    !!     sed)
    !! @param[in] phosphorus_data%tpconc(:)
    !!     concentration of total phosphorus in suspended solid load from impervious areas (units:
    !!     mg P/kg sed)
    !! @param[in] conservation_data%twash(:)
    !!     time that solids have built-up on streets (units: days)
    !! @param[in] conservation_data%urbcoef(:)
    !!     wash-off coefficient for removal of constituents from an impervious surface (units: 1/mm)
    !! @param[in] conservation_data%urblu(:)
    !!     urban land type identification number from urban database
    !! @par Local definitions
    !! - cod: carbonaceous biological oxygen demand of surface runoff from urban area (units: kg)
    !! - dirt: amount of solids built up on impervious surfaces (units: kg/curb km)
    !! - dirto: amount of solids built up on impervious surfaces at beginning of day (units: kg/ha)
    !! - durf: duration of rainfall (units: hr)
    !! - j: HRU number
    !! - rp1: variable to hold intermediate calculation value
    !! - sus_sol: suspended solid loading in surface runoff from urban area (units: kg)
    !! - tn: total nitrogen in surface runoff from urban area (units: kg)
    !! - tp: total phosphorus in surface runoff from urban area turo | (units: kg)
    !! - urbk: (units: 1/hr)
    !! @par Called routines
    !! - Intrinsic: Exp, Max, Log
    !! - SWAT: Regres, sweep
    !!

    ! Local variables
    real(real64) :: tno3, xx

    real(real64) :: cod, sus_sol, tn, tp, urbk, turo, dirto, durf, rp1, dirt
    integer(int64) :: j

    j = indices_data%ihru

    select case (conservation_data%iurban(j))

    case (1)  ! USGS regression equations
      if (weather_data%precipday > .1 .and. water_flux_data%surfq(j) > .1) then
        cod = 0.
        sus_sol = 0.
        tn = 0.
        tp = 0.
        cod = regres(1_int64)
        sus_sol = regres(2_int64)
        tn = regres(3_int64)
        tp = regres(4_int64)

        sediment_data%sedyld(j) = (.001 * sus_sol) * conservation_data%fimp(conservation_data%urblu(j)) + sediment_data%sedyld(j) &
          * (1. - conservation_data%fimp(conservation_data%urblu(j)))

        ! The sediment loading from urban imprevious area is assumed
        ! To be all sitly particles
        sediment_data%silyld(j) = (.001 * sus_sol) * conservation_data%fimp(conservation_data%urblu(j)) &
          + sediment_data%silyld(j) * (1. - conservation_data%fimp(conservation_data%urblu(j)))
        sediment_data%sanyld(j) = sediment_data%sanyld(j) * (1. - conservation_data%fimp(conservation_data%urblu(j)))
        sediment_data%clayld(j) = sediment_data%clayld(j) * (1. - conservation_data%fimp(conservation_data%urblu(j)))
        sediment_data%sagyld(j) = sediment_data%sagyld(j) * (1. - conservation_data%fimp(conservation_data%urblu(j)))
        sediment_data%lagyld(j) = sediment_data%lagyld(j) * (1. - conservation_data%fimp(conservation_data%urblu(j)))

        nitrogen_data%sedorgn(j) = (.7 * tn / (topology_data%hru_km(j) * 100.)) * conservation_data%fimp(conservation_data%urblu(j)) + &
          nitrogen_data%sedorgn(j) * (1. - conservation_data%fimp(conservation_data%urblu(j)))
        nitrogen_data%surqno3(j) = (.3 * tn / (topology_data%hru_km(j) * 100.)) * conservation_data%fimp(conservation_data%urblu(j)) + &
          nitrogen_data%surqno3(j) * (1. - conservation_data%fimp(conservation_data%urblu(j)))
        phosphorus_data%sedorgp(j) = (.75 * tp / (topology_data%hru_km(j) * 100.)) * conservation_data%fimp(conservation_data%urblu(j)) &
          +  phosphorus_data%sedorgp(j) * (1. - conservation_data%fimp(conservation_data%urblu(j)))
        phosphorus_data%surqsolp(j) = .25 * tp / (topology_data%hru_km(j) * 100.) * conservation_data%fimp(conservation_data%urblu(j)) + &
          phosphorus_data%surqsolp(j) * (1. - conservation_data%fimp(conservation_data%urblu(j)))
      end if

    case (2)  ! Build-up/wash-off algorithm

      if (water_flux_data%surfq(j) > 0.1) then
        ! Rainy day: no build-up, street cleaning allowed

        ! Calculate amount of dirt on streets prior to wash-off
        dirt = 0.
        dirto = 0.
        dirt = conservation_data%dirtmx(conservation_data%urblu(j)) * conservation_data%twash(j) / &
          (conservation_data%thalf(conservation_data%urblu(j)) + conservation_data%twash(j))
        dirto = dirt

        ! Calculate wash-off of solids
        urbk = 0.
        urbk = conservation_data%urbcoef(conservation_data%urblu(j)) * (hydrology_data%peakr * 3.6 / topology_data%hru_km(j))
        ! Expression in () peakr in mm/hr
        rp1 = 0.
        durf = 0.
        turo = 0.
        if (weather_data%al5==0) weather_data%al5 = 1e-6  ! J.Jeong urban modeling
        rp1 = -2. * log(1.- weather_data%al5)
        durf = 4.605 / rp1
        turo = durf + hydrology_data%tconc(j)
        if (turo > 24.) turo = 24.
        xx = urbk * turo
        if (xx > 24.) xx = 24.
        dirt = dirt * exp (-xx)
        if (dirt < 1.e-6) dirt = 0.0

        ! Set time to correspond to lower amount of dirt
        conservation_data%twash(j) = 0.
        conservation_data%twash(j) = conservation_data%thalf(conservation_data%urblu(j)) * dirt / (conservation_data%dirtmx(conservation_data%urblu(j)) - dirt)

        sus_sol = 0.
        tn = 0.
        tp = 0.
        tno3 = 0.
        ! Amounts are kg/ha
        sus_sol = max(0., (dirto - dirt) * conservation_data%curbden(conservation_data%urblu(j)))
        tn = nitrogen_data%tnconc(conservation_data%urblu(j)) * sus_sol / 1.e6
        tp = phosphorus_data%tpconc(conservation_data%urblu(j)) * sus_sol / 1.e6
        tno3 = nitrogen_data%tno3conc(conservation_data%urblu(j)) * sus_sol / 1.e6

        sediment_data%sedyld(j) = (.001 * sus_sol * topology_data%hru_ha(j)) * &
          conservation_data%fimp(conservation_data%urblu(j)) + sediment_data%sedyld(j) * (1. - conservation_data%fimp(conservation_data%urblu(j)))

        ! The sediment loading from urban imprevious area is assumed
        ! To be all sitly particles
        sediment_data%silyld(j) = (.001 * sus_sol * topology_data%hru_ha(j)) * &
          conservation_data%fimp(conservation_data%urblu(j)) + sediment_data%silyld(j) * (1. - conservation_data%fimp(conservation_data%urblu(j)))
        sediment_data%sanyld(j) = sediment_data%sanyld(j) * (1. - conservation_data%fimp(conservation_data%urblu(j)))
        sediment_data%clayld(j) = sediment_data%clayld(j) * (1. - conservation_data%fimp(conservation_data%urblu(j)))
        sediment_data%sagyld(j) = sediment_data%sagyld(j) * (1. - conservation_data%fimp(conservation_data%urblu(j)))
        sediment_data%lagyld(j) = sediment_data%lagyld(j) * (1. - conservation_data%fimp(conservation_data%urblu(j)))

        nitrogen_data%surqno3(j) = tno3 * conservation_data%fimp(conservation_data%urblu(j)) + nitrogen_data%surqno3(j) * &
          (1. - conservation_data%fimp(conservation_data%urblu(j)))
        nitrogen_data%sedorgn(j) = (tn - tno3) * conservation_data%fimp(conservation_data%urblu(j)) + nitrogen_data%sedorgn(j) * &
          (1. - conservation_data%fimp(conservation_data%urblu(j)))
        phosphorus_data%sedorgp(j) = .75 * tp * conservation_data%fimp(conservation_data%urblu(j)) + phosphorus_data%sedorgp(j) * &
          (1. - conservation_data%fimp(conservation_data%urblu(j)))
        phosphorus_data%surqsolp(j) = .25 * tp * conservation_data%fimp(conservation_data%urblu(j)) + phosphorus_data%surqsolp(j) * &
          (1. - conservation_data%fimp(conservation_data%urblu(j)))
      else
        ! Dry day
        conservation_data%twash(j) = conservation_data%twash(j) + 1.

      end if

    end select

    return
  end subroutine urban
end module swat_urban_kernel
