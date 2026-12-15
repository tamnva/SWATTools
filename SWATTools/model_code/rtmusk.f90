module swat_rtmusk_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_qman_kernel, only: qman
  use parm, only: control_data, hydrology_data, indices_data, sediment_data, topology_data, &
    & water_flux_data, water_state_data, watershed_data
  implicit none
  private
  public :: rtmusk
contains

  subroutine rtmusk

    !> @brief This subroutine routes a daily flow through a reach using the Muskingum method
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
    !!     potential evapotranspiration (units: mm H2O)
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
    !! @param[in] hydrology_data%rnum1
    !!     fraction of overland flow
    !! @param[in,out] water_state_data%rchstor(:)
    !!     water stored in reach (units: m^3 H2O)
    !! @param[in] hydrology_data%varoute(2,:)
    !!     water flowing into reach on day (units: m^3 H2O)
    !! @param[out] hydrology_data%rcharea
    !!     cross-sectional area of flow (units: m^2)
    !! @param[out] hydrology_data%rchdep
    !!     depth of flow on day (units: m)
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
    !! - det: time step (24 hours) (units: hr)
    !! - jrch: reach number
    !! - nn: number of subdaily computation points for stable routing in the muskingum routing
    !! - nn: method
    !! - p: wetted perimeter (units: m)
    !! - rh: hydraulic radius (units: m)
    !! - tbase: flow duration (fraction of 24 hr)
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
    ! Modified by Balaji Narasimhan
    ! Spatial Sciences Laboratory, Texas A&M University

    ! Local variables
    real(real64) :: aaa, vc

    integer(int64) :: jrch, nn, ii
    real(real64) :: xkm, det, yy, c1, c2, c3, c4, wtrin, p, vol, c, rh
    real(real64) :: topw, msk1, msk2, detmax, detmin, qinday, qoutday
    real(real64) :: volrt, maxrt, adddep, addp, addarea
    real(real64) :: rttlc1, rttlc2, rtevp1, rtevp2, sum_rttlc, sum_rtevp

    jrch = topology_data%inum1
    qinday = 0; qoutday = 0

    det = 24.
    sum_rttlc = 0.0
    sum_rtevp = 0.0

    ! Water entering reach on day
    wtrin = 0.
    wtrin = hydrology_data%varoute(2, topology_data%inum2) * (1. - hydrology_data%rnum1)

    ! Compute storage time constant for reach (msk_co1 + msk_co2 = 1.)
    msk1 = watershed_data%msk_co1 / (watershed_data%msk_co1 + watershed_data%msk_co2)
    msk2 = watershed_data%msk_co2 / (watershed_data%msk_co1 + watershed_data%msk_co2)
    watershed_data%msk_co1 = msk1
    watershed_data%msk_co2 = msk2
    xkm = 0.
    xkm = hydrology_data%phi(10, jrch) * watershed_data%msk_co1 + hydrology_data%phi(13, jrch) * watershed_data%msk_co2

    ! Muskingum numerical stability -Jaehak Jeong, 2011
    ! Check numerical stability
    detmax = 2.* xkm * (1.- watershed_data%msk_x)
    detmin = 2.* xkm * watershed_data%msk_x

    ! Discretize time interval to meet the stability criterion
    if (det>detmax) then
      if (det/2.<=detmax) then
        det = 12; nn = 2
      else if (det/4.<=detmax) then
        det = 6; nn = 4
      else
        det = 1; nn = 24
      end if
    else
      det = 24; nn = 1
    end if

    ! Inflow during a sub time interval
    wtrin = wtrin / nn

    ! Iterate for the day
    do ii=1, nn

      ! Calculate volume of water in reach
      vol = 0.
      vol = wtrin + water_state_data%rchstor(jrch)

      ! Find average flowrate in a sub time interval
      volrt = vol / (86400. / nn)

      ! Find maximum flow capacity of the channel at bank full
      c = 0.
      c = hydrology_data%chside(jrch)
      p = hydrology_data%phi(6, jrch) + 2. * hydrology_data%ch_d(jrch) * sqrt(1. + c * c)
      rh = hydrology_data%phi(1, jrch) / p
      maxrt = qman(hydrology_data%phi(1, jrch), rh, hydrology_data%ch_n(2, jrch), hydrology_data%ch_s(2, jrch))

      water_flux_data%sdti = 0.
      hydrology_data%rchdep = 0.
      p = 0.
      rh = 0.
      vc = 0.

      ! If average flowrate is greater than than the channel capacity at bank full
      ! Then simulate flood plain flow else simulate the regular channel flow
      if (volrt > maxrt) then
        hydrology_data%rcharea = hydrology_data%phi(1, jrch)
        hydrology_data%rchdep = hydrology_data%ch_d(jrch)
        p = hydrology_data%phi(6, jrch) + 2. * hydrology_data%ch_d(jrch) * sqrt(1. + c * c)
        rh = hydrology_data%phi(1, jrch) / p
        water_flux_data%sdti = maxrt
        adddep = 0
        ! Find the crossectional area and depth for volrt
        ! By iteration method at 1cm interval depth
        ! Find the depth until the discharge rate is equal to volrt
        do while (water_flux_data%sdti < volrt)
          adddep = adddep + 0.01
          addarea = hydrology_data%rcharea + ((hydrology_data%ch_w(2, jrch) * 5) + 4 * adddep) * adddep
          addp = p + (hydrology_data%ch_w(2, jrch) * 4) + 2. * adddep * sqrt(1. + 4 * 4)
          rh = addarea / addp
          water_flux_data%sdti = qman(addarea, rh, hydrology_data%ch_n(2, jrch), hydrology_data%ch_s(2, jrch))
        end do
        hydrology_data%rcharea = addarea
        hydrology_data%rchdep = hydrology_data%ch_d(jrch) + adddep
        p = addp
        water_flux_data%sdti = volrt
      else
        ! Find the crossectional area and depth for volrt
        ! By iteration method at 1cm interval depth
        ! Find the depth until the discharge rate is equal to volrt
        do while (water_flux_data%sdti < volrt)
          hydrology_data%rchdep = hydrology_data%rchdep + 0.01
          hydrology_data%rcharea = (hydrology_data%phi(6, jrch) + c * hydrology_data%rchdep) * hydrology_data%rchdep
          p = hydrology_data%phi(6, jrch) + 2. * hydrology_data%rchdep * sqrt(1. + c * c)
          rh = hydrology_data%rcharea / p
          water_flux_data%sdti = qman(hydrology_data%rcharea, rh, hydrology_data%ch_n(2, jrch), hydrology_data%ch_s(2, jrch))
        end do
        water_flux_data%sdti = volrt
      end if

      ! Calculate top width of channel at water level
      topw = 0.
      if (hydrology_data%rchdep <= hydrology_data%ch_d(jrch)) then
        topw = hydrology_data%phi(6, jrch) + 2. * hydrology_data%rchdep * c
      else
        topw = 5 * hydrology_data%ch_w(2, jrch) + 2. * (hydrology_data%rchdep - hydrology_data%ch_d(jrch)) * 4.
      end if

      if (water_flux_data%sdti > 0) then

        ! Calculate velocity and travel time
        vc = water_flux_data%sdti / hydrology_data%rcharea
        hydrology_data%vel_chan(jrch) = vc
        hydrology_data%rttime = sediment_data%ch_l2(jrch) * 1000. / (3600. * vc)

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

        ! Compute water leaving reach on day
        if (indices_data%curyr == 1 .and. indices_data%i == control_data%id1) then
          water_flux_data%flwin(jrch) = water_state_data%rchstor(jrch)
          water_flux_data%flwout(jrch) = water_state_data%rchstor(jrch)
        end if

        hydrology_data%rtwtr = c1 * wtrin + c2 * water_flux_data%flwin(jrch) + c3 * water_flux_data%flwout(jrch)
        if (hydrology_data%rtwtr < 0.) hydrology_data%rtwtr = 0.

        hydrology_data%rtwtr = min(hydrology_data%rtwtr, (wtrin + water_state_data%rchstor(jrch)))

        ! Calculate amount of water in channel at end of day
        water_state_data%rchstor(jrch) = water_state_data%rchstor(jrch) + wtrin - hydrology_data%rtwtr
        ! Add if statement to keep rchstor from becoming negative
        if (water_state_data%rchstor(jrch) < 0.0) water_state_data%rchstor(jrch) = 0.0

        ! Transmission and evaporation losses are proportionally taken from the
        ! Channel storage and from volume flowing out

        ! Calculate transmission losses
        water_flux_data%rttlc = 0.

        if (hydrology_data%rtwtr > 0.) then

          ! Total time in hours to clear the water

          water_flux_data%rttlc = det * hydrology_data%ch_k(2, jrch) * sediment_data%ch_l2(jrch) * p
          rttlc2 = water_flux_data%rttlc * water_state_data%rchstor(jrch) / (hydrology_data%rtwtr + water_state_data%rchstor(jrch))

          if (water_state_data%rchstor(jrch) <= rttlc2) then
            rttlc2 = min(rttlc2, water_state_data%rchstor(jrch))
            water_state_data%rchstor(jrch) = water_state_data%rchstor(jrch) - rttlc2
            rttlc1 = water_flux_data%rttlc - rttlc2
            if (hydrology_data%rtwtr <= rttlc1) then
              rttlc1 = min(rttlc1, hydrology_data%rtwtr)
              hydrology_data%rtwtr = hydrology_data%rtwtr - rttlc1
            else
              hydrology_data%rtwtr = hydrology_data%rtwtr - rttlc1
            end if
          else
            water_state_data%rchstor(jrch) = water_state_data%rchstor(jrch) - rttlc2
            rttlc1 = water_flux_data%rttlc - rttlc2
            if (hydrology_data%rtwtr <= rttlc1) then
              rttlc1 = min(rttlc1, hydrology_data%rtwtr)
              hydrology_data%rtwtr = hydrology_data%rtwtr - rttlc1
            else
              hydrology_data%rtwtr = hydrology_data%rtwtr - rttlc1
            end if
          end if
          water_flux_data%rttlc = rttlc1 + rttlc2

          sum_rttlc = sum_rttlc + water_flux_data%rttlc
        end if

        ! Calculate evaporation
        water_flux_data%rtevp = 0.
        if (hydrology_data%rtwtr > 0.) then
          aaa = water_flux_data%evrch * water_flux_data%pet_day / (1000.0 * nn)

          if (hydrology_data%rchdep <= hydrology_data%ch_d(jrch)) then
            water_flux_data%rtevp = aaa * sediment_data%ch_l2(jrch) * 1000. * topw
          else
            if (aaa <=  (hydrology_data%rchdep - hydrology_data%ch_d(jrch))) then
              water_flux_data%rtevp = aaa * sediment_data%ch_l2(jrch) * 1000. * topw
            else
              water_flux_data%rtevp = (hydrology_data%rchdep - hydrology_data%ch_d(jrch))
              water_flux_data%rtevp = water_flux_data%rtevp + (aaa - (hydrology_data%rchdep - hydrology_data%ch_d(jrch)))
              topw = hydrology_data%phi(6, jrch) + 2. * hydrology_data%ch_d(jrch) * c
              water_flux_data%rtevp = water_flux_data%rtevp * sediment_data%ch_l2(jrch) * 1000. * topw
            end if
          end if

          rtevp2 = water_flux_data%rtevp * water_state_data%rchstor(jrch) / (hydrology_data%rtwtr + water_state_data%rchstor(jrch))

          if (water_state_data%rchstor(jrch) <= rtevp2) then
            rtevp2 = min(rtevp2, water_state_data%rchstor(jrch))
            water_state_data%rchstor(jrch) = water_state_data%rchstor(jrch) - rtevp2
            rtevp1 = water_flux_data%rtevp - rtevp2
            if (hydrology_data%rtwtr <= rtevp1) then
              rtevp1 = min(rtevp1, hydrology_data%rtwtr)
              hydrology_data%rtwtr = hydrology_data%rtwtr - rtevp1
            else
              hydrology_data%rtwtr = hydrology_data%rtwtr - rtevp1
            end if
          else
            water_state_data%rchstor(jrch) = water_state_data%rchstor(jrch) - rtevp2
            rtevp1 = water_flux_data%rtevp - rtevp2
            if (hydrology_data%rtwtr <= rtevp1) then
              rtevp1 = min(rtevp1, hydrology_data%rtwtr)
              hydrology_data%rtwtr = hydrology_data%rtwtr - rtevp1
            else
              hydrology_data%rtwtr = hydrology_data%rtwtr - rtevp1
            end if
          end if
          water_flux_data%rtevp = rtevp1 + rtevp2
        end if
        sum_rtevp = sum_rtevp + water_flux_data%rtevp
        ! Define flow parameters for current iteration
        water_flux_data%flwin(jrch) = 0.
        water_flux_data%flwout(jrch) = 0.
        water_flux_data%flwin(jrch) = wtrin
        water_flux_data%flwout(jrch) = hydrology_data%rtwtr

        ! Define flow parameters for current day
        qinday = qinday + wtrin
        qoutday = qoutday + hydrology_data%rtwtr

        ! Total outflow for the day
        hydrology_data%rtwtr = qoutday

      else
        hydrology_data%rtwtr = 0.
        water_flux_data%sdti = 0.
        water_state_data%rchstor(jrch) = 0.
        hydrology_data%vel_chan(jrch) = 0.
        water_flux_data%flwin(jrch) = 0.
        water_flux_data%flwout(jrch) = 0.
      end if

    end do

    ! Precipitation on reach is not calculated because area of HRUs
    ! In subbasin sums up to entire subbasin area (including channel
    ! Area) so precipitation is accounted for in subbasin loop

    ! Volinprev(jrch) = wtrin
    ! Qoutprev(jrch) = rtwtr

    water_flux_data%rttlc = sum_rttlc
    water_flux_data%rtevp = sum_rtevp

    if (hydrology_data%rtwtr < 0.) hydrology_data%rtwtr = 0.
    if (water_state_data%rchstor(jrch) < 0.) water_state_data%rchstor(jrch) = 0.

    if (water_state_data%rchstor(jrch) < 10.) then
      hydrology_data%rtwtr = hydrology_data%rtwtr + water_state_data%rchstor(jrch)
      water_state_data%rchstor(jrch) = 0.
    end if

    return
  end subroutine rtmusk
end module swat_rtmusk_kernel
