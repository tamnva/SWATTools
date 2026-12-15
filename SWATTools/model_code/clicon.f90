module swat_weather
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_clgen_kernel, only: clgen
  use swat_hmeas_kernel, only: hmeas
  use swat_pgen_kernel, only: pgen
  use swat_pmeas_kernel, only: pmeas
  use swat_rhgen_kernel, only: rhgen
  use swat_slrgen_kernel, only: slrgen
  use swat_smeas_kernel, only: smeas
  use swat_tgen_kernel, only: tgen
  use swat_tmeas_kernel, only: tmeas
  use swat_weatgn_kernel, only: weatgn
  use swat_wmeas_kernel, only: wmeas
  use swat_wndgen_kernel, only: wndgen
  use parm, only: control_data, hydrology_data, indices_data, input_data, pesticide_data, &
    & topology_data, water_flux_data, weather_data
  implicit none
  private
  public :: clicon
contains

  subroutine clicon

    !> @brief This subroutine controls weather inputs to SWAT. Precipitation and Temperature data is read in and the weather generator is called to Fill in radiation, wind speed and relative humidity as well as Missing precipitation and temperatures. Adjustments for climate Changes studies are also made in this subroutine.
    !!
    !! @param[in] weather_data%elevb(:,:)
    !!     elevation at center of band (units: m)
    !! @param[in] weather_data%elevb_fr(:,:)
    !!     fraction of subbasin area within elevation band
    !! @param[in] weather_data%elevp(:)
    !!     elevation of precipitation gage station (units: m)
    !! @param[in] weather_data%elevt(:)
    !!     elevation of temperature gage station (units: m)
    !! @param[in] topology_data%hru_sub(:)
    !!     subbasin in which HRU is located
    !! @param[in] weather_data%huminc(:,:)
    !!     monthly humidity adjustment. Daily values for relative humidity within the month are
    !!     raised or lowered by the specified amount. (used in climate change studies)
    !! @param[in] control_data%id1
    !!     first day of simulation in year (units: julian date)
    !! @param[in,out] control_data%ifirstpet
    !!     potential ET data search code 0 first day of potential ET data located in file 1 first
    !!     day of potential ET data not located in file
    !! @param[in] control_data%ipet
    !!     code for potential ET method 0 Priestley-Taylor method 1 Penman/Monteith method 2
    !!     Hargreaves method 3 read in daily potential ET values
    !! @param[in] weather_data%irgage(:)
    !!     HRU rain gage data code (gage # for rainfall data used in HRU)
    !! @param[in] weather_data%itgage(:)
    !!     HRU temperature gage data code (gage # for temperature data used in HRU)
    !! @param[in] control_data%iyr
    !!     year currently being simulated (eg 1980) (units: year)
    !! @param[in] indices_data%i_mo
    !!     current month of simulation
    !! @param[in] topology_data%nhru
    !!     number of HRUs in watershed
    !! @param[in] control_data%nstep
    !!     number of lines of rainfall data for each day
    !! @param[in] weather_data%pcpsim
    !!     rainfall input code 1 gage read for each subbasin 2 gage simulated for each subbasin
    !! @param[in] weather_data%plaps(:)
    !!     precipitation lapse rate: precipitation increase due to increase in elevation (units: mm
    !!     H2O/km)
    !! @param[in] weather_data%radinc(:,:)
    !!     monthly solar radiation adjustment. Daily radiation within the month is raised or lowered
    !!     by the specified amount. (used in climate change studies) (units: MJ/m^2)
    !! @param[in] weather_data%rfinc(:,:)
    !!     monthly rainfall adjustment. Daily rainfall within the month is adjusted to the specified
    !!     percentage of the original value (used in climate change studies) (units: %)
    !! @param[in] weather_data%rhsim
    !!     relative humidity input code 1 measured data read for each subbasin 2 data simulated for
    !!     each subbasin
    !! @param[in] weather_data%slrsim
    !!     solar radiation input code 1 measured data read for each subbasin 2 data simulated for
    !!     each subbasin
    !! @param[in] weather_data%tlaps(:)
    !!     temperature lapse rate: temperature increase due to increase in elevation (units: deg
    !!     C/km)
    !! @param[in] weather_data%tmpinc(:,:)
    !!     monthly temperature adjustment. Daily maximum and minimum temperatures within the month
    !!     are raised or lowered by the specified amount (used in climate change studies) (units:
    !!     deg C)
    !! @param[in] weather_data%tmpsim
    !!     temperature input code 1 daily max/min read for each subbasin 2 daily max/min simulated
    !!     for each subbasin
    !! @param[in] weather_data%welev(:)
    !!     elevation of weather station used to compile weather generator data (units: m)
    !! @param[in] weather_data%wndsim
    !!     wind speed input code 1 measured data read for each subbasin 2 data simulated for each
    !!     subbasin
    !! @param[out] weather_data%frad(:,:)
    !!     fraction of solar radiation occuring during hour in day in HRU
    !! @param[out] weather_data%hru_ra(:)
    !!     solar radiation for the day in HRU (units: MJ/m^2)
    !! @param[out] hydrology_data%hru_rmx(:)
    !!     maximum solar radiation for the day in HRU (units: MJ/m^2)
    !! @param[out] weather_data%pcpband(:,:)
    !!     precipitation for the day in band in HRU (units: mm H2O)
    !! @param[out] weather_data%petmeas
    !!     potential ET value read in for day (units: mm H2O)
    !! @param[out] weather_data%rainsub(:,:)
    !!     precipitation for the time step during the day in HRU (units: mm H2O)
    !! @param[out] weather_data%rhd(:)
    !!     relative humidity for the day in HRU
    !! @param[out] water_flux_data%subp(:)
    !!     precipitation for the day in HRU (units: mm H2O)
    !! @param[out] weather_data%tavband(:,:)
    !!     average temperature for the day in band in HRU (units: deg C)
    !! @param[out] weather_data%tmn(:)
    !!     minimum temperature for the day in HRU (units: deg C)
    !! @param[out] weather_data%tmnband(:,:)
    !!     minimum temperature for the day in band in HRU (units: deg C)
    !! @param[out] weather_data%tmpav(:)
    !!     average temperature for the day in HRU (units: deg C)
    !! @param[out] weather_data%tmx(:)
    !!     maximum temperature for the day in HRU (units: deg C)
    !! @param[out] weather_data%tmxband(:,:)
    !!     maximum temperature for the day in band in HRU (units: deg C)
    !! @param[out] weather_data%u10(:)
    !!     wind speed for the day in HRU (units: m/s)
    !! @par Local definitions
    !! - fradbsb(:): hourly solar radiation fractions for subbasin
    !! - ib: counter
    !! - idap: day currently being simulated (units: julain date)
    !! - ii: counter
    !! - inum3sprev: subbasin number of previous HRU
    !! - iyp: year currently being simulated
    !! - k: counter
    !! - pdif: difference in precipitation for station and precipitation for elevation band (units:
    !! - pdif: mm H2O)
    !! - rabsb: generated solar radiation for subbasin (units: MJ/m^2)
    !! - ratio: fraction change in precipitation due to elevation changes
    !! - rbsb: generated precipitation for subbasin (units: mm H2O)
    !! - rhdbsb: generated relative humidity for subbasin
    !! - rmxbsb: generated maximum solar radiation for subbasin (units: MJ/m^2)
    !! - tdif: difference in temperature for station and temperature for elevation band (units: deg
    !! - tdif: C)
    !! - tmnbsb: generated minimum temperature for subbasin (units: deg C)
    !! - tmxbsb: generated maximum temperature for subbasin (units: deg C)
    !! - u10bsb: generated wind speed for subbasin (units: m/s)
    !! @par Called routines
    !! - Intrinsic: Max, Min
    !! - SWAT: pmeas, tmeas, smeas, hmeas, wmeas
    !! - SWAT: pgen, tgen, weatgn, clgen, slrgen, rhgen, wndgen
    !!


    ! Local variables
    integer(int64) :: k, l, inum3sprev, npcpbsb, ii, iyp, idap, ib
    real(real64) :: tmxbsb, tmnbsb, rbsb, rhdbsb, rabsb, u10bsb, rmxbsb
    real(real64) :: daylbsb,  fradbsb(control_data%nstep), tdif, pdif, ratio
    real(real64) :: pcp_factor, temp_shift

    ! Precipitation: Measured !!
    if (weather_data%pcpsim == 1) call pmeas()

    ! Temperature: Measured !!
    if (weather_data%tmpsim == 1) call tmeas()

    ! Solar Radiation: Measured !!
    if (weather_data%slrsim == 1) call smeas()

    ! Relative Humidity: Measured !!
    if (weather_data%rhsim == 1) call hmeas()

    ! Wind Speed: Measured !!
    if (weather_data%wndsim == 1 .and. control_data%ipet == 1) call wmeas()

    ! Potential ET: Read in data !!
    if (control_data%ipet == 3) then
      if (control_data%ifirstpet == 0) then
        read (140, 5100) weather_data%petmeas
      else
        control_data%ifirstpet = 0
        do
          iyp = 0
          idap = 0
          read (140, 5000) iyp, idap, weather_data%petmeas
          if (iyp == control_data%iyr .and. idap == control_data%id1) exit
        end do
      end if
    end if

    ! Generate Relative Humidity, Wind Speed, Radiation
    ! Precipitation and Temperature if = 2
    inum3sprev = 0
    do k = 1, topology_data%nhru
      ! Use same generated data for all HRUs in a subbasin
      if (topology_data%hru_sub(k) == inum3sprev .and. topology_data%hru_sub(k) /= 0) then
        if (weather_data%tmpsim == 2) then
          weather_data%tmx(k) = tmxbsb
          weather_data%tmn(k) = tmnbsb
        end if
        if (weather_data%pcpsim == 2) then
          water_flux_data%subp(k) = rbsb
          if (control_data%ievent > 0) then
            do l = 1, control_data%nstep
              weather_data%rainsub(k, l) = pesticide_data%rstpbsb(l)
            end do
          end if
        end if
        if (weather_data%rhsim == 2) weather_data%rhd(k) = rhdbsb
        if (weather_data%slrsim == 2) then
          weather_data%hru_ra(k) = rabsb
          hydrology_data%hru_rmx(k) = rmxbsb
          weather_data%dayl(k) = daylbsb
          input_data%npcp(k) = npcpbsb
          do ii = 1, control_data%nstep
            weather_data%frad(k, ii) = fradbsb(ii)
          end do
        end if
        if (weather_data%wndsim == 2) weather_data%u10(k) = u10bsb
      else
        if (weather_data%pcpsim == 2) call pgen(k)
        if (weather_data%tmpsim == 2) then
          call weatgn(k)
          call tgen(k)
        end if
        if (weather_data%slrsim == 2) then
          call clgen(k)
          call slrgen(k)
        end if
        if (weather_data%rhsim == 2) call rhgen(k)
        if (control_data%ipet == 1) then
          if (weather_data%wndsim == 2) call wndgen(k)
        end if
        ! Set subbasin generated values
        inum3sprev = 0
        tmxbsb = 0.
        tmnbsb = 0.
        rbsb = 0.
        rhdbsb = 0.
        rabsb = 0.
        rmxbsb = 0.
        daylbsb = 0.
        npcpbsb = 0
        u10bsb = 0.
        fradbsb = 0.
        inum3sprev = topology_data%hru_sub(k)
        tmxbsb = weather_data%tmx(k)
        tmnbsb = weather_data%tmn(k)
        rbsb = water_flux_data%subp(k)
        if (control_data%ievent > 0) then
          pesticide_data%rstpbsb = 0.
          do l = 1, control_data%nstep
            pesticide_data%rstpbsb(l) = weather_data%rainsub(k, l)
          end do
        end if
        rhdbsb = weather_data%rhd(k)
        rabsb = weather_data%hru_ra(k)
        rmxbsb = hydrology_data%hru_rmx(k)
        daylbsb = weather_data%dayl(k)
        npcpbsb = input_data%npcp(k)
        u10bsb = weather_data%u10(k)
        do ii = 1, control_data%nstep
          fradbsb(ii) = weather_data%frad(k, ii)
        end do
      end if
      weather_data%tmpav(k) = (weather_data%tmx(k) + weather_data%tmn(k)) / 2.
    end do

    ! Climate Change Adjustments !!
    do k = 1, topology_data%nhru
      pcp_factor = 1. + weather_data%rfinc(topology_data%hru_sub(k), indices_data%i_mo) / 100.
      temp_shift = weather_data%tmpinc(topology_data%hru_sub(k), indices_data%i_mo)
      water_flux_data%subp(k) = water_flux_data%subp(k) * pcp_factor
      if (water_flux_data%subp(k) < 0.) water_flux_data%subp(k) = 0.
      if (control_data%nstep > 0) then
        do ii = 1, control_data%nstep
          weather_data%rainsub(k, ii) = weather_data%rainsub(k, ii) * pcp_factor
          if (weather_data%rainsub(k, ii) < 0.) weather_data%rainsub(k, ii) = 0.
        end do
      end if
      weather_data%tmx(k) = weather_data%tmx(k) + temp_shift
      weather_data%tmn(k) = weather_data%tmn(k) + temp_shift
      weather_data%tmpav(k) = weather_data%tmpav(k) + temp_shift
      weather_data%hru_ra(k) = weather_data%hru_ra(k) + weather_data%radinc(topology_data%hru_sub(k), indices_data%i_mo)
      weather_data%hru_ra(k) = max(0., weather_data%hru_ra(k))
      weather_data%rhd(k) = weather_data%rhd(k) + weather_data%huminc(topology_data%hru_sub(k), indices_data%i_mo)
      weather_data%rhd(k) = max(0.01, weather_data%rhd(k))
      weather_data%rhd(k) = min(0.99, weather_data%rhd(k))
    end do

    ! Elevation Adjustments !!
    do k = 1, topology_data%nhru
      if (weather_data%elevb(1, topology_data%hru_sub(k)) > 0. .and. &
        weather_data%elevb_fr(1, topology_data%hru_sub(k)) > 0.) then
        ! Determine temperature and precipitation for individual bands
        ratio = 0.
        do ib = 1, 10
          if (weather_data%elevb_fr(ib, topology_data%hru_sub(k)) < 0.) exit
          tdif = 0.
          pdif = 0.
          if (weather_data%tmpsim == 1) then
            tdif = (weather_data%elevb(ib, topology_data%hru_sub(k)) - &
              dfloat(weather_data%elevt(weather_data%itgage(topology_data%hru_sub(k))))) * weather_data%tlaps(topology_data%hru_sub(k)) / 1000.
          else
            tdif = (weather_data%elevb(ib, topology_data%hru_sub(k)) - weather_data%welev(topology_data%hru_sub(k))) &
              * weather_data%tlaps(topology_data%hru_sub(k)) / 1000.
          end if
          if (weather_data%pcpsim == 1) then
            pdif = (weather_data%elevb(ib, topology_data%hru_sub(k)) - &
              dfloat(weather_data%elevp(weather_data%irgage(topology_data%hru_sub(k))))) * weather_data%plaps(topology_data%hru_sub(k)) / 1000.
          else
            pdif = (weather_data%elevb(ib, topology_data%hru_sub(k)) - weather_data%welev(topology_data%hru_sub(k))) &
              * weather_data%plaps(topology_data%hru_sub(k)) / 1000.
          end if
          weather_data%tavband(ib, k) = weather_data%tmpav(k) + tdif
          weather_data%tmxband(ib, k) = weather_data%tmx(k) + tdif
          weather_data%tmnband(ib, k) = weather_data%tmn(k) + tdif
          if (water_flux_data%subp(k) > 0.01) then
            weather_data%pcpband(ib, k) = water_flux_data%subp(k) + pdif
            if (weather_data%pcpband(ib, k) < 0.) weather_data%pcpband(ib, k) = 0.
          end if
          ratio = ratio + pdif * weather_data%elevb_fr(ib, topology_data%hru_sub(k))
        end do
        ! Determine fraction change in precipitation for HRU
        if (water_flux_data%subp(k) >= 0.01) then
          ratio = ratio / water_flux_data%subp(k)
        else
          ratio = 0.
        end if
        ! Determine new overall temperature and precipitation values
        ! For HRU
        weather_data%tmpav(k) = 0.
        weather_data%tmx(k) = 0.
        weather_data%tmn(k) = 0.
        water_flux_data%subp(k) = 0.
        do ib = 1, 10
          if (weather_data%elevb_fr(ib, topology_data%hru_sub(k)) < 0.) exit
          weather_data%tmpav(k) = weather_data%tmpav(k) + weather_data%tavband(ib, k) * weather_data%elevb_fr(ib, topology_data%hru_sub(k))
          weather_data%tmx(k) = weather_data%tmx(k) + weather_data%tmxband(ib, k) * weather_data%elevb_fr(ib, topology_data%hru_sub(k))
          weather_data%tmn(k) = weather_data%tmn(k) + weather_data%tmnband(ib, k) * weather_data%elevb_fr(ib, topology_data%hru_sub(k))
          water_flux_data%subp(k) = water_flux_data%subp(k) + weather_data%pcpband(ib, k) * weather_data%elevb_fr(ib, topology_data%hru_sub(k))
        end do
        if (control_data%nstep > 0) then
          do ii = 1, control_data%nstep
            if (weather_data%rainsub(k, ii) > 0.01) then
              weather_data%rainsub(k, ii) = weather_data%rainsub(k, ii) + ratio * weather_data%rainsub(k, ii)
              if (weather_data%rainsub(k, ii) < 0.) weather_data%rainsub(k, ii) = 0.
            end if
          end do
        end if
      end if
    end do


    return
    5000 format (i4, i3, f5.1)
    5100 format (7x, f5.1)
  end subroutine clicon
end module swat_weather
