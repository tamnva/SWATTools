module swat_rtday_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_qman_kernel, only: qman
  use parm, only: hydrology_data, sediment_data, topology_data, water_flux_data, water_state_data
  implicit none
  private
  public :: rtday
contains

  subroutine rtday

    !> @brief This subroutine routes the daily flow through the reach using a Variable storage coefficient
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
    !! @param[in] water_flux_data%evrch
    !!     Reach evaporation adjustment factor. Evaporation from the reach is multiplied by EVRCH.
    !!     This variable was created to limit the evaporation predicted in arid regions.
    !! @param[in] topology_data%inum1
    !!     reach number
    !! @param[in] topology_data%inum2
    !!     inflow hydrograph storage location number
    !! @param[in] water_flux_data%pet_day
    !!     potential evapotranspiration (units: mm H2O)
    !! @param[in] hydrology_data%phi(1,:)
    !!     cross-sectional area of flow in channel at bankfull depth (units: m^2)
    !! @param[in] hydrology_data%phi(6,:)
    !!     bottom width of main channel (units: m)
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
    !! - det: time step (24 hours) (units: hr)
    !! - c: inverse of channel side slope
    !! - jrch: reach number
    !! - p: wetted perimeter (units: m)
    !! - rh: hydraulic radius (units: m)
    !! - scoef: Storage coefficient (fraction of water in reach flowing out on day)
    !! - topw: top width of main channel (units: m)
    !! - vol: volume of water in reach at beginning of day (units: m^3 H2O)
    !! - wtrin: amount of water flowing into reach on day (units: m^3 H2O)
    !! @par Called routines
    !! - Intrinsic: Sqrt, Min
    !! - SWAT: Qman
    !!
    !!  Modified by Balaji Narasimhan
    !!  Spatial Sciences Laboratory, Texas A&M University

    ! Local variables
    integer(int64) :: jrch
    real(real64) :: wtrin, scoef, p, topw, vol, c, rh
    real(real64) :: volrt, maxrt, adddep, addp, addarea, vc, aaa
    real(real64) :: rttlc1, rttlc2, rtevp1, rtevp2, det

    jrch = topology_data%inum1

    wtrin = 0.
    wtrin = hydrology_data%varoute(2, topology_data%inum2) * (1. - hydrology_data%rnum1)

    ! Calculate volume of water in reach
    vol = 0.
    vol = wtrin + water_state_data%rchstor(jrch)

    ! Find average flowrate in a day
    volrt = vol / 86400.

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

    ! Time step of simulation (in hour)
    det = 24.

    if (water_flux_data%sdti > 0.) then
      ! Calculate velocity and travel time
      vc = water_flux_data%sdti / hydrology_data%rcharea
      hydrology_data%vel_chan(jrch) = vc
      hydrology_data%rttime = sediment_data%ch_l2(jrch) * 1000. / (3600. * vc)

      ! Calculate volume of water leaving reach on day
      scoef = 0.
      hydrology_data%rtwtr = 0.
      scoef =  det / (hydrology_data%rttime + det)
      if (scoef > 1.) scoef = 1.
      hydrology_data%rtwtr = scoef * (wtrin + water_state_data%rchstor(jrch))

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
      end if

      ! Calculate evaporation
      water_flux_data%rtevp = 0.
      if (hydrology_data%rtwtr > 0.) then

        aaa = water_flux_data%evrch * water_flux_data%pet_day / 1000.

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

    else
      hydrology_data%rtwtr = 0.
      water_flux_data%sdti = 0.
      water_state_data%rchstor(jrch) = 0.
      hydrology_data%vel_chan(jrch) = 0.
      water_flux_data%flwin(jrch) = 0.
      water_flux_data%flwout(jrch) = 0.
    end if

    ! Precipitation on reach is not calculated because area of HRUs
    ! In subbasin sums up to entire subbasin area (including channel
    ! Area) so precipitation is accounted for in subbasin loop

    ! Volinprev(jrch) = wtrin
    ! Qoutprev(jrch) = rtwtr

    if (hydrology_data%rtwtr < 0.) hydrology_data%rtwtr = 0.
    if (water_state_data%rchstor(jrch) < 0.) water_state_data%rchstor(jrch) = 0.

    if (water_state_data%rchstor(jrch) < 10.) then
      hydrology_data%rtwtr = hydrology_data%rtwtr + water_state_data%rchstor(jrch)
      water_state_data%rchstor(jrch) = 0.
    end if

    return
  end subroutine rtday
end module swat_rtday_kernel
