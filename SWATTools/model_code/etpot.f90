module swat_etpot_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_ee_kernel, only: ee
  use parm, only: carbon_data, control_data, hydrology_data, indices_data, plant_data, topology_data, &
    & water_flux_data, water_state_data, weather_data
  implicit none
  private
  public :: etpot
contains

  subroutine etpot

    !> @brief This subroutine calculates potential evapotranspiration using one
    !!
    !! @details
    !! Of three methods. If Penman-Monteith is being used, potential plant
    !! Transpiration is also calculated.
    !! @param[in] plant_data%laiday(:)
    !!     leaf area index (units: m**2/m**2)
    !! @param[in] weather_data%albday
    !!     albedo for the day in HRU
    !! @param[in] plant_data%cht(:)
    !!     canopy height (units: m)
    !! @param[in] carbon_data%co2(:)
    !!     CO2 concentration (units: ppmv)
    !! @param[in] plant_data%gsi(:)
    !!     maximum stomatal conductance (units: m/s)
    !! @param[in] weather_data%hru_ra(:)
    !!     solar radiation for the day in HRU (units: MJ/m^2)
    !! @param[in] hydrology_data%hru_rmx(:)
    !!     maximum possible radiation for the day in HRU (units: MJ/m^2)
    !! @param[in] topology_data%hru_sub(:)
    !!     subbasin in which HRU is located
    !! @param[in] management_data%icr(:)
    !!     sequence number of crop grown within the current year
    !! @param[in] plant_data%idplt(:)
    !!     land cover code from crop.dat
    !! @param[in] plant_data%igro(:)
    !!     land cover status code 0 no land cover currently growing 1 land cover growing
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] control_data%ipet
    !!     code for potential ET method 0 Priestley-Taylor method 1 Penman/Monteith method 2
    !!     Hargreaves method 3 read in PET values
    !! @param[in] management_data%nro(:)
    !!     sequence number of year in rotation
    !! @param[in] weather_data%petmeas
    !!     potential ET value read in for day (units: mm H2O)
    !! @param[in] weather_data%rhd(:)
    !!     relative humidity for the day in HRU
    !! @param[in] water_state_data%sno_hru(:)
    !!     amount of water in snow in HRU on current day (units: mm H2O)
    !! @param[in] hydrology_data%sub_elev(:)
    !!     elevation of HRU (units: m)
    !! @param[in] weather_data%tmn(:)
    !!     minimum air temperature on current day in HRU (units: deg C)
    !! @param[in] weather_data%tmpav(:)
    !!     average air temperature on current day in HRU (units: deg C)
    !! @param[in] weather_data%tmx(:)
    !!     maximum air temperature on current day for HRU (units: deg C)
    !! @param[in] weather_data%u10(:)
    !!     wind speed (measured at 10 meters above surface) (units: m/s)
    !! @param[in] plant_data%vpd2(:)
    !!     rate of decline in stomatal conductance per |unit increase in vapor pressure deficit
    !!     (units: (m/s)*(1/kPa))
    !! @param[out] water_flux_data%ep_max
    !!     maximum amount of transpiration (plant et) that can occur on current day in HRU (units:
    !!     mm H2O)
    !! @param[out] water_flux_data%pet_day
    !!     potential evapotranspiration on current day in HRU (units: mm H2O)
    !! @param[out] weather_data%vpd
    !!     vapor pressure deficit (units: kPa)
    !! @par Local definitions
    !! - chz: vegetation height (units: cm)
    !! - d: displacement height for plant type (units: cm)
    !! - dlt: slope of the saturation vapor pressuretemperature curve (units: kPa/deg C)
    !! - ea: saturated vapor pressure (units: kPa)
    !! - ed: actual vapor pressure (units: kPa)
    !! - fvpd: amount of vapro pressure deficit over threshold value (units: kPa)
    !! - gma: psychrometric constant (units: kPa/deg C)
    !! - j: HRU number
    !! - pb: mean atmospheric pressure (units: kPa)
    !! - pet_alpha: alpha factor in Priestley-Taylor PET equation
    !! - ralb: net incoming radiation for PET (units: MJ/m2)
    !! - ralb1: net incoming radiation (units: MJ/m2)
    !! - ramm: extraterrestrial radiation (units: MJ/m2)
    !! - rbo: net emissivity
    !! - rc: canopy resistance (units: s/m)
    !! - rho: K1*0.622*xl*rho/pb (units: MJ/(m3*kPa))
    !! - rn: net radiation (units: MJ/m2)
    !! - rn_pet: net radiation for continuous crop cover (units: MJ/m2)
    !! - rout: outgoing radiation (units: MJ/m2)
    !! - rto: cloud cover factor
    !! - rv: aerodynamic resistance to sensible heat and vapor transfer (units: s/m)
    !! - tk: average air temperature on current day for HRU (units: deg K)
    !! - uzz: wind speed at height zz (units: m/s)
    !! - xl: latent heat of vaporization (units: MJ/kg)
    !! - xx: difference between vpd and vpthreshold (units: kPa)
    !! - zom: roughness length for momentum transfer (units: cm)
    !! - zov: roughness length for vapor transfer (units: cm)
    !! - zz: height at which wind speed is determined (units: cm)
    !! @par Called routines
    !! - Intrinsic: Log, Sqrt, Max, Min
    !! - SWAT: Ee
    !!


    ! Local variables
    integer(int64) :: j
    real(real64) :: tk, pb, gma, xl, ea, ed, dlt, ramm, ralb1, ralb, xx
    real(real64) :: rbo, rto, rn, uzz, zz, zom, zov, rv, rn_pet, fvpd
    real(real64) :: rc, rho, rout, d, chz, gsi_adj, pet_alpha

    ! Initialize local variables
    j = indices_data%ihru

    tk = 0.
    tk = weather_data%tmpav(j) + 273.15

    ! Calculate mean barometric pressure
    pb = 0.
    pb = 101.3 - hydrology_data%sub_elev(topology_data%hru_sub(j)) * &
      (0.01152 - 0.544e-6 * hydrology_data%sub_elev(topology_data%hru_sub(j)))

    ! Calculate latent heat of vaporization
    xl = 0.
    xl = 2.501 - 2.361e-3 * weather_data%tmpav(j)

    ! Calculate psychrometric constant
    gma = 1.013e-3 * pb / (0.622 * xl)

    ! Calculate saturation vapor pressure, actual vapor pressure and
    ! Vapor pressure deficit
    ea = 0.
    ed = 0.
    weather_data%vpd = 0.
    ea = ee(weather_data%tmpav(j))
    ed = ea * weather_data%rhd(j)
    weather_data%vpd = ea - ed

    ! Calculate the slope of the saturation vapor pressure curve
    dlt = 0.
    dlt = 4098. * ea / (weather_data%tmpav(j) + 237.3)**2

    ! DETERMINE POTENTIAL ET

    select case (control_data%ipet)

    case (0)  ! PRIESTLEY-TAYLOR POTENTIAL EVAPOTRANSPIRATION METHOD

      ! Net radiation
      ! Calculate net short-wave radiation for PET
      ralb = 0.
      if (water_state_data%sno_hru(j) <= .5) then
        ralb = weather_data%hru_ra(j) * (1.0 - 0.23)
      else
        ralb = weather_data%hru_ra(j) * (1.0 - 0.8)
      end if

      ! Calculate net long-wave radiation

      ! Net emissivity  equation 2.2.20 in SWAT manual
      rbo = 0.
      rbo = -(0.34 - 0.139 * sqrt(ed))

      ! Cloud cover factor equation 2.2.19
      rto = 0.
      if (hydrology_data%hru_rmx(j) < 1.e-4) then
        rto = 0.
      else
        rto = 0.9 * (weather_data%hru_ra(j) / hydrology_data%hru_rmx(j)) + 0.1
      end if

      ! Net long-wave radiation equation 2.2.21
      rout = rbo * rto * 4.9e-9 * (tk**4)

      ! Calculate net radiation
      rn_pet = ralb + rout
      ! Net radiation

      pet_alpha = 1.28
      water_flux_data%pet_day = pet_alpha * (dlt / (dlt + gma)) * rn_pet / xl
      water_flux_data%pet_day = max(0., water_flux_data%pet_day)

    case (1)  ! PENMAN-MONTEITH POTENTIAL EVAPOTRANSPIRATION METHOD

      ! Net radiation
      ! Calculate net short-wave radiation for PET
      ralb = 0.
      if (water_state_data%sno_hru(j) <= .5) then
        ralb = weather_data%hru_ra(j) * (1.0 - 0.23)
      else
        ralb = weather_data%hru_ra(j) * (1.0 - 0.8)
      end if
      ! Calculate net short-wave radiation for max plant ET
      ralb1 = 0.
      ralb1 = weather_data%hru_ra(j) * (1.0 - weather_data%albday)

      ! Calculate net long-wave radiation
      ! Net emissivity  equation 2.2.20 in SWAT manual
      rbo = 0.
      rbo = -(0.34 - 0.139 * sqrt(ed))

      ! Cloud cover factor equation 2.2.19
      rto = 0.
      if (hydrology_data%hru_rmx(j) < 1.e-4) then
        rto = 0.
      else
        rto = 0.9 * (weather_data%hru_ra(j) / hydrology_data%hru_rmx(j)) + 0.1
      end if

      ! Net long-wave radiation equation 2.2.21
      rout = rbo * rto * 4.9e-9 * (tk**4)

      ! Calculate net radiation
      rn = 0.
      rn_pet = 0.
      rn = ralb1 + rout
      rn_pet = ralb + rout
      ! Net radiation

      rho = 0.
      rho = 1710. - 6.85 * weather_data%tmpav(j)

      if (weather_data%u10(j) < 0.01) weather_data%u10(j) = 0.01

      ! Potential ET: reference crop alfalfa at 40 cm height
      rv = 0.
      rc = 0.
      rv = 114. / (weather_data%u10(j) * (170./1000.)**0.2)
      rc = 49. / (1.4 - 0.4 * carbon_data%co2(topology_data%hru_sub(j)) / 330.)
      water_flux_data%pet_day = (dlt * rn_pet + gma * rho * weather_data%vpd / rv) / &
        (xl * (dlt + gma * (1. + rc / rv)))

      water_flux_data%pet_day = max(0., water_flux_data%pet_day)

      ! Maximum plant ET
      if (plant_data%igro(j) <= 0) then
        water_flux_data%ep_max = 0.0
      else
        ! Determine wind speed and height of wind speed measurement
        ! Adjust to 100 cm (1 m) above canopy if necessary
        uzz = 0.
        zz = 0.
        if (plant_data%cht(j) <= 1.0) then
          zz = 170.0
        else
          zz = plant_data%cht(j) * 100. + 100.
        end if
        uzz = weather_data%u10(j) * (zz/1000.)**0.2

        ! Calculate canopy height in cm
        chz = 0.
        if (plant_data%cht(j) < 0.01) then
          chz = 1.
        else
          chz = plant_data%cht(j) * 100.
        end if

        ! Calculate roughness length for momentum transfer
        zom = 0.
        if (chz <= 200.) then
          zom = 0.123 * chz
        else
          zom = 0.058 * chz**1.19
        end if

        ! Calculate roughness length for vapor transfer
        zov = 0.1 * zom

        ! Calculate zero-plane displacement of wind profile
        d = 0.667 * chz

        ! Calculate aerodynamic resistance
        rv = log((zz - d) / zom) * log((zz - d) / zov)
        rv = rv / ((0.41)**2 * uzz)

        ! Adjust stomatal conductivity for low vapor pressure
        ! This adjustment will lower maximum plant ET for plants
        ! Sensitive to very low vapor pressure
        xx = 0.
        fvpd = 0.
        xx = weather_data%vpd - 1.
        if (xx > 0.0) then
          fvpd = max(0.1, 1.0 - plant_data%vpd2(plant_data%idplt(j)) * xx)
        else
          fvpd = 1.0
        end if
        gsi_adj = plant_data%gsi(plant_data%idplt(j)) * fvpd

        if (gsi_adj > 1.e-6) then
          ! Calculate canopy resistance
          rc = 1. / gsi_adj  ! Single leaf resistance
          rc = rc / (0.5 * (plant_data%laiday(j) + 0.01) &
            * (1.4 - 0.4 * carbon_data%co2(topology_data%hru_sub(j)) / 330.))

          ! Calculate maximum plant ET
          water_flux_data%ep_max = (dlt * rn + gma * rho * weather_data%vpd / rv) / &
            (xl * (dlt + gma * (1. + rc / rv)))
          if (water_flux_data%ep_max < 0.) water_flux_data%ep_max = 0.
          water_flux_data%ep_max = min(water_flux_data%ep_max, water_flux_data%pet_day)
        else
          water_flux_data%ep_max = 0.
        end if
      end if

    case (2)  ! HARGREAVES POTENTIAL EVAPOTRANSPIRATION METHOD

      ! Extraterrestrial radiation
      ! 37.59 is coefficient in equation 2.2.6 !!extraterrestrial
      ! 30.00 is coefficient in equation 2.2.7 !!max at surface
      ramm = 0.
      ramm = hydrology_data%hru_rmx(j) * 37.59 / 30.

      if (weather_data%tmx(j) > weather_data%tmn(j)) then
        water_flux_data%pet_day = weather_data%harg_petco(topology_data%hru_sub(j))*(ramm / xl)*(weather_data%tmpav(j) + 17.8)* &
          (weather_data%tmx(j) - weather_data%tmn(j))**0.5
        water_flux_data%pet_day = max(0., water_flux_data%pet_day)
      else
        water_flux_data%pet_day = 0.
      end if

    case (3)  ! READ IN PET VALUES
      water_flux_data%pet_day = weather_data%petmeas

    end select

    return
  end subroutine etpot
end module swat_etpot_kernel
