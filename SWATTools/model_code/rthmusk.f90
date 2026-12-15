module swat_rthmusk_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_qman_kernel, only: qman
  use parm, only: control_data, hydrology_data, indices_data, output_data, sediment_data, &
    & topology_data, water_flux_data, water_state_data, watershed_data
  implicit none
  private
  public :: rthmusk
contains

  subroutine rthmusk

    !> @brief This subroutine routes flow through a reach using the Muskingum method at a given time step
    !!
    !! @param[in] hydrology_data%ch_d(:)
    !!     average depth of main channel (units: m)
    !! @param[in] hydrology_data%ch_k(2,:)
    !!     effective hydraulic conductivity of main channel alluvium (units: mm/hr)
    !! @param[in] sediment_data%ch_l2(:)
    !!     length of main channel (units: km)
    !! @param[in] hydrology_data%ch_n(2,:)
    !!     Manning's "n" value for the main channel
    !! @param[in] hydrology_data%ch_s(2,:)
    !!     average slope of main channel (units: m/m)
    !! @param[in] hydrology_data%ch_w(2,:)
    !!     average width of main channel (units: m)
    !! @param[in] hydrology_data%chside(:)
    !!     change in horizontal distance per unit change in vertical distance on channel side
    !!     slopes; always set to 2 (slope=1/2)
    !! @param[in] indices_data%curyr
    !!     current year of simulation (consecutive)
    !! @param[in] water_flux_data%evrch
    !!     Reach evaporation adjustment factor. Evaporation from the reach is multiplied by EVRCH.
    !!     This variable was created to limit the evaporation predicted in arid regions.
    !! @param[in,out] water_flux_data%flwin(:)
    !!     flow into reach on previous day (units: m^3 H2O)
    !! @param[in,out] water_flux_data%flwout(:)
    !!     flow out of reach on previous day (units: m^3 H2O)
    !! @param[in] indices_data%i
    !!     current day of simulation
    !! @param[in] control_data%id1
    !!     first day of simulation in year
    !! @param[in] control_data%idt
    !!     operational time step (units: minutes)
    !! @param[in] topology_data%inum1
    !!     reach number
    !! @param[in] topology_data%inum2
    !!     inflow hydrograph storage location number
    !! @param[in] watershed_data%msk_co1
    !!     calibration coefficient to control impact of the storage time constant for the reach at
    !!     bankfull depth (phi(10,:) upon the storage time constant for the reach used in the
    !!     Muskingum flow method
    !! @param[in] watershed_data%msk_co2
    !!     calibration coefficient to control impact of the storage time constant for the reach at
    !!     0.1 bankfull depth (phi(13,:) upon the storage time constant for the reach used in the
    !!     Muskingum flow method
    !! @param[in] watershed_data%msk_x
    !!     weighting factor controlling relative importance of inflow rate and outflow rate in
    !!     determining storage on reach
    !! @param[in] water_flux_data%pet_day
    !!     potential evapotranspiration for the day (units: mm H2O)
    !! @param[in] hydrology_data%phi(1,:)
    !!     cross-sectional area of flow in channel at bankfull depth (units: m^2)
    !! @param[in] hydrology_data%phi(5,:)
    !!     flow rate when reach is at bankfull depth (units: m^3/s)
    !! @param[in] hydrology_data%phi(6,:)
    !!     bottom width of main channel (units: m)
    !! @param[in] hydrology_data%phi(10,:)
    !!     storage time constant for reach at bankfull depth (ratio of storage to discharge) (units:
    !!     hr)
    !! @param[in] hydrology_data%phi(13,:)
    !!     storage time constant for reach at 0.1 bankfull depth (low flow) (ratio of storage to
    !!     discharge) (units: hr)
    !! @param[in,out] water_state_data%rchstor(:)
    !!     water stored in reach (units: m^3 H2O)
    !! @param[in] hydrology_data%rnum1
    !!     fraction of overland flow
    !! @param[in] hydrology_data%varoute(2,:)
    !!     water flowing into reach on day (units: m^3 H2O)
    !! @param[out] hydrology_data%hdepth(:)
    !!     depth of flow during time step (units: m)
    !! @param[out] hydrology_data%hharea(:)
    !!     cross-sectional area of flow for time step (units: m^2)
    !! @param[out] water_state_data%hhstor(:)
    !!     water stored in reach at end of time step (units: m^3 H2O)
    !! @param[out] output_data%hhtime(:)
    !!     flow travel time for time step (units: hr)
    !! @param[out] hydrology_data%hrchwtr(:)
    !!     water stored in reach at beginning of time step (units: m^3 H2O)
    !! @param[out] water_flux_data%hrtevp(:)
    !!     evaporation from reach during time step (units: m^3 H2O)
    !! @param[out] water_flux_data%hrttlc(:)
    !!     transmission losses from reach during time step (units: m^3 H2O)
    !! @param[out] hydrology_data%hrtwtr(:)
    !!     water leaving reach during time step (units: m^3 H2O)
    !! @param[out] water_flux_data%hsdti(:)
    !!     average flow rate during time step (units: m^3/s)
    !! @param[out] hydrology_data%rchdep
    !!     depth of flow on day (units: m)
    !! @param[out] hydrology_data%rhy(:)
    !!     main channel hydraulic radius (units: m H2O)
    !! @param[out] water_flux_data%rtevp
    !!     evaporation from reach on day (units: m^3 H2O)
    !! @param[out] hydrology_data%rttime
    !!     reach travel time (units: hr)
    !! @param[out] water_flux_data%rttlc
    !!     transmission losses from reach on day (units: m^3 H2O)
    !! @param[out] hydrology_data%rtwtr
    !!     water leaving reach on day (units: m^3 H2O)
    !! @param[out] water_flux_data%sdti
    !!     average flow on day in reach (units: m^3/s)
    !! @par Local definitions
    !! - c: inverse of channel side slope c1 | c2 | c3 |
    !! - c4: (units: m^3 H2O)
    !! - det: time step (units: hr)
    !! - ii: counter (Number of operational step during day)
    !! - jrch: reach number
    !! - p: wetted perimeter (units: m)
    !! - rh: hydraulic radius (units: m)
    !! - tbase: flow duration (fraction of 1 hr)
    !! - control_data%nstep: number of steps in a day
    !! - topw: top width of main channel (units: m)
    !! - vol: volume of water in reach at beginning of day (units: m^3 H2O)
    !! - wtrin: water entering reach on day (units: m^3 H2O)
    !! - xkm: storage time constant for the reach on current day (units: hr)
    !! - yy: variable to hold intermediate calculation value
    !! @par Called routines
    !! - Intrinsic: Sqrt
    !! - SWAT: Qman
    !!

    ! Code provided by Dr. Valentina Krysanova, Pottsdam Institute for
    ! Climate Impact Research, Germany
    ! Modified by N.Kannan, Blackland Research Center, Temple, USA


    ! Local variables
    integer(int64) :: jrch, ii
    real(real64) :: xkm, det, yy, c1, c2, c3, c4, wtrin, p, vol, c
    real(real64) :: tbase, topw

    jrch = topology_data%inum1
    water_flux_data%hrtevp = 0

    ! Compute storage time constant for reach
    xkm = 0.
    xkm = hydrology_data%phi(10, jrch) * watershed_data%msk_co1 + hydrology_data%phi(13, jrch) * watershed_data%msk_co2

    det = control_data%idt / 60.

    ! Compute coefficients
    yy = 0.
    c1 = 0.
    c2 = 0.
    c3 = 0.
    c4 = 0.
    yy = 2. * xkm * (1. - watershed_data%msk_x) + det
    c1 = (det - 2. * xkm * watershed_data%msk_x) / yy
    c2 = (det + 2. * xkm * watershed_data%msk_x) / yy
    c3 = (2. * xkm * (1. - watershed_data%msk_x) - det) / yy
    c4 = hydrology_data%phi(5, jrch) * sediment_data%ch_l2(jrch) * det / yy

    do ii = 1, control_data%nstep  ! Begin time step loop
      ! Water entering reach on day
      wtrin = 0.
      wtrin = hydrology_data%hhvaroute(2, topology_data%inum2, ii) * (1. - hydrology_data%rnum1)

      ! Compute water leaving reach at the end of time step
      if (indices_data%curyr == 1 .and. indices_data%i == control_data%id1 .and. ii == 1) then
        hydrology_data%hrtwtr(ii) = c1 * wtrin + c2 * water_state_data%rchstor(jrch) + &
          c3 * water_state_data%rchstor(jrch) + c4
      else
        hydrology_data%hrtwtr(ii) = c1 * wtrin + c2 * water_flux_data%flwin(jrch) + c3 * water_flux_data%flwout(jrch)
      end if
      if (hydrology_data%hrtwtr(ii) < 1.e-12) hydrology_data%hrtwtr(ii) = 0.

      ! Define flow parameters for current time step
      water_flux_data%flwin(jrch) = 0.
      water_flux_data%flwout(jrch) = 0.
      water_flux_data%flwin(jrch) = wtrin
      water_flux_data%flwout(jrch) = hydrology_data%hrtwtr(ii)
      ! Calculate volume of water in reach
      vol = 0.
      if (ii == 1) then
        hydrology_data%hrchwtr(ii) = water_state_data%rchstor(jrch)
        vol = wtrin + water_state_data%rchstor(jrch)
      else
        hydrology_data%hrchwtr = water_state_data%hhstor(ii-1)
        vol = wtrin + water_state_data%hhstor(ii-1)
      end if
      vol = max(vol, 1.e-14)  ! Changed from e-4 to e-14 for urban modeing by J.Jeong 4/21/2008

      ! Calculate cross-sectional area of flow
      hydrology_data%hharea(ii) = vol / (sediment_data%ch_l2(jrch) * 1000.)

      ! Calculate depth of flow
      c = 0.
      c = hydrology_data%chside(jrch)
      if (hydrology_data%hharea(ii) <= hydrology_data%phi(1, jrch)) then
        hydrology_data%hdepth(ii) = sqrt(hydrology_data%hharea(ii) / c + hydrology_data%phi(6, jrch) * hydrology_data%phi(6, jrch) &
          / (4. * c * c)) - hydrology_data%phi(6, jrch) / (2. * c)
        if (hydrology_data%hdepth(ii) < 0.) hydrology_data%hdepth(ii) = 0.
      else
        hydrology_data%hdepth(ii) = sqrt((hydrology_data%hharea(ii) - hydrology_data%phi(1, jrch)) / 4. + 25. * &
          hydrology_data%ch_w(2, jrch) * hydrology_data%ch_w(2, jrch) / 64.) - 5. * hydrology_data%ch_w(2, jrch) / 8.
        if (hydrology_data%hdepth(ii) < 0.) hydrology_data%hdepth(ii) = 0.
        hydrology_data%hdepth(ii) = hydrology_data%hdepth(ii) + hydrology_data%ch_d(jrch)
      end if

      ! Calculate wetted perimeter
      p = 0.
      if (hydrology_data%hdepth(ii) <= hydrology_data%ch_d(jrch)) then
        p = hydrology_data%phi(6, jrch) + 2. * hydrology_data%hdepth(ii) * sqrt(1. + c * c)
      else
        p = hydrology_data%phi(6, jrch) + 2. * hydrology_data%ch_d(jrch) * sqrt(1. + c * c) + &
          4. * hydrology_data%ch_w(2, jrch) + 2. * (hydrology_data%hdepth(ii) - hydrology_data%ch_d(jrch)) * sqrt(17.)
      end if

      ! Calculate hydraulic radius
      hydrology_data%rhy(ii) = 0.
      if (p > 0.01) then
        hydrology_data%rhy(ii) = hydrology_data%hharea(ii) / p
      else
        hydrology_data%rhy(ii) = 0.
      end if

      ! Calculate flow in reach [m3/s]
      water_flux_data%hsdti(ii) = qman(hydrology_data%hharea(ii), hydrology_data%rhy(ii), hydrology_data%ch_n(2, jrch), hydrology_data%ch_s(2, jrch))

      ! Calculate travel time[hour]
      if (water_flux_data%hsdti(ii) > 1.e-4) then
        output_data%hhtime(ii) = sediment_data%ch_l2(jrch) * hydrology_data%hharea(ii) / (3.6 * water_flux_data%hsdti(ii))
        if (output_data%hhtime(ii) < 1.) then
          hydrology_data%rttime = hydrology_data%rttime + output_data%hhtime(ii)
        else
          hydrology_data%rttime = hydrology_data%rttime + 1.
        end if
      end if

      ! Calculate transmission losses
      ! Transmission losses are ignored if ch_k(2,jrch) is set to zero
      ! In .rte file
      if (output_data%hhtime(ii) < 1.) then
        water_flux_data%hrttlc(ii) = hydrology_data%ch_k(2, jrch) * sediment_data%ch_l2(jrch) * p * output_data%hhtime(ii)
      else
        water_flux_data%hrttlc(ii) = hydrology_data%ch_k(2, jrch) * sediment_data%ch_l2(jrch) * p
      end if
      water_flux_data%hrttlc(ii) = min(hydrology_data%hrtwtr(ii), water_flux_data%hrttlc(ii))
      hydrology_data%hrtwtr(ii) = hydrology_data%hrtwtr(ii) - water_flux_data%hrttlc(ii)
      water_flux_data%rttlc = water_flux_data%rttlc + water_flux_data%hrttlc(ii)

      if (hydrology_data%hrtwtr(ii) > 0.) then
        ! Calculate flow duration
        tbase = 0.
        tbase = output_data%hhtime(ii)
        if (tbase > 1.) tbase = 1.

        ! Calculate width of channel at water level
        topw = 0.
        if (hydrology_data%hdepth(ii) <= hydrology_data%ch_d(jrch)) then
          topw = hydrology_data%phi(6, jrch) + 2. * hydrology_data%hdepth(ii) * hydrology_data%chside(jrch)
        else
          topw = 5. * hydrology_data%ch_w(2, jrch) + 2. * (hydrology_data%hdepth(ii)-hydrology_data%ch_d(jrch)) * 4.
        end if

        ! Calculate evaporation
        if (output_data%hhtime(ii) < 1.) then
          water_flux_data%hrtevp(ii) = water_flux_data%evrch * water_flux_data%pet_day/control_data%nstep * sediment_data%ch_l2(jrch) * topw * &
            output_data%hhtime(ii)
        else
          water_flux_data%hrtevp(ii) = water_flux_data%evrch * water_flux_data%pet_day/control_data%nstep * sediment_data%ch_l2(jrch) * topw
        end if
        if (water_flux_data%hrtevp(ii) < 0.) water_flux_data%hrtevp(ii) = 0.
        water_flux_data%hrtevp(ii) = min(hydrology_data%hrtwtr(ii), water_flux_data%hrtevp(ii))
        hydrology_data%hrtwtr(ii) = hydrology_data%hrtwtr(ii) - water_flux_data%hrtevp(ii)
        water_flux_data%rtevp = water_flux_data%rtevp + water_flux_data%hrtevp(ii)
      end if

      ! Set volume of water in channel at end of hour
      if (ii == 1) then
        water_state_data%hhstor(ii) = water_state_data%rchstor(jrch) + wtrin - hydrology_data%hrtwtr(ii) - water_flux_data%hrtevp(ii) - &
          water_flux_data%hrttlc(ii)
      else
        water_state_data%hhstor(ii) = water_state_data%hhstor(ii-1) + wtrin - hydrology_data%hrtwtr(ii) - water_flux_data%hrtevp(ii) - &
          water_flux_data%hrttlc(ii)
      end if
      if (water_state_data%hhstor(ii) < 0.) then
        hydrology_data%hrtwtr(ii) = hydrology_data%hrtwtr(ii) + water_state_data%hhstor(ii)
        water_state_data%hhstor(ii) = 0.
        if (hydrology_data%hrtwtr(ii) < 0.) hydrology_data%hrtwtr(ii) = 0.
      end if

    end do  ! End time step loop

    ! Calculate amount of water in channel at end of day
    if (water_state_data%hhstor(control_data%nstep) < 10.) then
      hydrology_data%hrtwtr(control_data%nstep) = hydrology_data%hrtwtr(control_data%nstep)+water_state_data%hhstor(control_data%nstep)
      water_state_data%hhstor(control_data%nstep) = 0.
    end if
    if (hydrology_data%hrtwtr(control_data%nstep) < 0.) hydrology_data%hrtwtr(control_data%nstep) = 0.

    ! Daily average values
    ! Set volume of water in reach at end of day
    water_state_data%rchstor(jrch) = water_state_data%hhstor(control_data%nstep)
    ! Calculate total amount of water leaving reach
    hydrology_data%rtwtr = sum(hydrology_data%hrtwtr)
    ! Calculate average flow cross-sectional area
    hydrology_data%rcharea = sum(hydrology_data%hharea) / control_data%nstep
    ! Calculate average flow depth
    hydrology_data%rchdep = sum(hydrology_data%hdepth) / control_data%nstep
    ! Calculate average flow rate
    water_flux_data%sdti = sum(water_flux_data%hsdti) / control_data%nstep

    return
  end subroutine rthmusk
end module swat_rthmusk_kernel
