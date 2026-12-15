module swat_rthvsc_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_hqdav_kernel, only: hqdav
  use parm, only: control_data, hydrology_data, output_data, sediment_data, topology_data, &
    & water_flux_data, water_state_data
  implicit none
  private
  public :: rthvsc
contains

  subroutine rthvsc()

    !> @brief This subroutine routes flow at any required time step through the reach
    !!
    !! @details
    !! Using a variable storage coefficient
    !! Routing method: Enhanced Variable Storage routing (Jeong et al., 2014) adopted from APEX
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
    !! @param[in] hydrology_data%dthy
    !!     time interval for flood routing (units: hour)
    !! @param[in] water_flux_data%evrch
    !!     Reach evaporation adjustment factor. Evaporation from the reach is multiplied by EVRCH.
    !!     This variable was created to limit the evaporation predicted in arid regions.
    !! @param[in] hydrology_data%hhvaroute(2,:,:)
    !!     water (units: m^3 H2O)
    !! @param[in] control_data%idt
    !!     model operational time step (units: min)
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
    !! @param[in,out] water_state_data%rchstor(:)
    !!     water stored in reach (units: m^3 H2O)
    !! @param[in] hydrology_data%rnum1
    !!     fraction of overland flow
    !! @param[out] hydrology_data%hdepth(:)
    !!     depth of flow during time step (units: m)
    !! @param[out] hydrology_data%hharea(:)
    !!     cross-sectional area of flow (units: m^2)
    !! @param[out] water_state_data%hhstor(:)
    !!     water stored in reach at end of time step (units: m^3 H2O)
    !! @param[out] output_data%hhtime(:)
    !!     flow travel time for time step (units: hr)
    !! @param[out] hydrology_data%hrchwtr(:)
    !!     water stored in reach at beginning of time step (units: m^3 H2O)
    !! @param[out] water_flux_data%hrtevp(:)
    !!     evaporation losses for hour (units: m^3 H2O)
    !! @param[out] water_flux_data%hrttlc(:)
    !!     transmission losses for hour (units: m^3 H2O)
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
    !! - c: inverse of channel side slope
    !! - ii: counter (hour)
    !! - inhyd: inflow hydrograph storage location number
    !! - jrch: reach number
    !! - p: wetted perimeter (units: m)
    !! - control_data%nstep: No. of steps in a day (depends on model operational time step)
    !! - topw: width of channel at water level (units: m)
    !! - vol: volume of water in reach (units: m^3 H2O)
    !! - wtrin: water entering reach during hour (units: m^3 H2O)
    !! @par Called routines
    !! - Intrinsic: Sum, Min, Sqrt
    !! - SWAT: Qman
    !!

    ! Local variables
    integer(int64) :: i1, iiy, it, k
    real(real64) :: adi, dd, gb, gl, gq, q1, qi1, qo1, qo2, sia, smo, sthy, t1, t2, tt, v, xl3, xls, xlt
    real(real64) :: xx

    integer(int64) :: jrch, ii, inhyd, j
    real(real64) :: wtrin, c, p
    real(real64) :: topw
    real(real64), dimension(control_data%nstep*100) :: qms, qmsi
    real(real64) :: ai, aii, ao, cbw, chw, fpw, g1, qi2, sss, xflo, zch, zi, zii, zo

    qms = 0.
    qmsi = 0.
    water_flux_data%hrtevp = 0.
    water_flux_data%hrttlc = 0.

    jrch = topology_data%inum1
    inhyd = topology_data%inum2

    if (sum(hydrology_data%qhy(:, inhyd, hydrology_data%ihx(1)))==0.) return

    ii = 1
    do j = 1, 4
      ii = ii - 1
      do k = 1, control_data%nstep+1  ! Number of time steps a day
        ii = ii + 1
        qmsi(ii) = hydrology_data%qhy(k, inhyd, hydrology_data%ihx(j))  ! Inflow from upstream during dt for the day, m^3/s
      end do
    end do

    if (sum(qmsi(1:control_data%nstep))<=0.01) then
      if (sum(hydrology_data%qhy(1:control_data%nstep, topology_data%ihout, hydrology_data%ihx(1)))<=0.01) then
        ! No new inflow or outflow from previous days
        return
      else
        ! No new inflow for routing during today but there exists continuing outflow from yesterday.
        ii = 1
        do j = 1, 4
          ii = ii - 1
          do k = 1, control_data%nstep+1
            ii = ii + 1
            qms(ii) = hydrology_data%qhy(k, topology_data%ihout, hydrology_data%ihx(j))
          end do
        end do
      end if

    else
      ! New inflow coming from upstream today which needs to be routed.

      qi1 = hydrology_data%qhy(1, inhyd, hydrology_data%ihx(1))  ! M3/s  !inflow at timestep 1 of the current day
      qo1 = hydrology_data%qhy(1, topology_data%ihout, hydrology_data%ihx(1))  ! Outflow at timestep 1 of the current day that is predicted previous day

      zch = hydrology_data%phi(7, jrch)  ! Channel depth,m
      cbw = hydrology_data%phi(6, jrch)  ! Channel bottom width, m
      xl3 = sediment_data%ch_l2(jrch) / 3.6
      xlt = xl3 / hydrology_data%dthy
      xls = 1000.* sediment_data%ch_l2(jrch) * hydrology_data%ch_s(2, jrch)
      hydrology_data%rchx(jrch) = sqrt(hydrology_data%ch_s(2, jrch)) / hydrology_data%ch_n(2, jrch)
      sss = sqrt(hydrology_data%rcss(jrch) * hydrology_data%rcss(jrch) + 1.)

      adi = 0.
      sthy=0.
      ! ROUTE UNTIL OUTFLOW IS GREATER THAN 0.
      if (water_state_data%rchstor(jrch)>0.001.and.qo1>0.0001) then
        ii = 1
        qi2 = qi1
        qi1 = hydrology_data%qhy(control_data%nstep, inhyd, hydrology_data%ihx(4))  ! Inflow during the previous time step (last time step of previous day), m3/s
        sthy = water_state_data%rchstor(jrch) / (hydrology_data%dthy * 3600.)
      else

        do ii = 1, hydrology_data%nhy(jrch)  ! Routing starts when inflow > 0.
          i1 = ii - 1
          qi2 = qmsi(ii)  ! Inflow at the current timestep; m3/s
          adi = adi + qi2
          call hqdav(ai, cbw, qi2, sss, zch, zi, chw, fpw, jrch)  ! INPUT:CBW,QI2,SSS,ZCH output: AI,ZI,CHW,FPW
          dd = sqrt((xls+zi)/xls)
          xflo = qi2 / dd
          call hqdav(aii, cbw, xflo, sss, zch, zii, chw, fpw, jrch)
          smo = 2. * adi - qi2
          xflo = smo - xlt * aii
          if (xflo > 0.)exit
          qms(ii) = 0.
          sthy = sthy + qi2
          qi1 = qi2
        end do

      end if
      iiy=0

      ! Calculate discharge rate using variable storage coefficient
      do
        i1 = ii - 1
        qi2 = qmsi(ii)
        sia = .5 * (qi1 + qi2) + sthy  ! SIA=Ia+S1/dt
        g1 = (qi1 + qi2 + qo1) / 3.
        gb = max(qi1, qi2, qo1)
        gl = 0.
        call hqdav(ai, cbw, qi2, sss, zch, zi, chw, fpw, jrch)
        if (iiy == 0) then
          v = max(.1, qi2/ai)
          t1 = xl3 / v
          iiy = 1
        end if
        do it = 1, 20
          call hqdav(ao, cbw, g1, sss, zch, zo, chw, fpw, jrch)
          xx = max(.75, (xls+zi-zo)/xls)
          dd = sqrt(xx)
          v = max(.05, (qi2+g1)*dd/(ai+ao))
          t2 = xl3 / v
          tt = .5 * (t1 + t2)
          c = min(.99, 2.*hydrology_data%dthy/(2.*tt+hydrology_data%dthy))
          q1 = c * sia  ! Q1 is outflow m3/s Eq(15) in Jeong et al. (2014)
          gq = q1 - g1
          if (abs(gq/(g1+0.0001)) < .001) exit
          if (gq > 0.) then
            gl = g1
          else
            gb = g1
          end if
          g1 = .5 * (gb + gl)+0.0001
          if (gb-gl < .001)exit
        end do
        qo2 = max(.0001, g1)
        qms(ii) = qo2
        sthy = sia - qo2
        t1 = t2
        if (ii > hydrology_data%nhy(jrch)) then
          qmsi(ii) = .9 * qmsi(i1)
          if (qms(i1) <= 1.) exit
        end if
        ii = ii + 1
        qi1 = qi2
        qo1 = qo2
      end do
      hydrology_data%nhy(jrch) = ii - 1
    end if

    ii = 0
    do k = 1, control_data%nstep+1
      ii = ii + 1
      hydrology_data%qhy(k, topology_data%ihout, hydrology_data%ihx(1)) = qms(ii)
    end do
    do j = 2, 4
      ii = ii - 1
      do k = 1, control_data%nstep+1
        ii = ii + 1
        hydrology_data%qhy(k, topology_data%ihout, hydrology_data%ihx(j)) = qms(ii)
      end do
    end do

    do ii = 1, control_data%nstep
      ! Discharge, m3
      hydrology_data%hrtwtr(ii) = qms(ii) * hydrology_data%dthy * 3600.

      call hqdav(ai, cbw, qms(ii), sss, zch, zi, chw, fpw, jrch)  ! INPUT:CBW,Q,SSS,ZCH output: AI,ZI,CHW,FPW

      ! Flow depth, m
      hydrology_data%hdepth(ii) = zi

      ! Cross-sectional area of flow, m2
      hydrology_data%hharea(ii) = ai

      ! Calculate wetted perimeter
      c = hydrology_data%chside(jrch)
      if (hydrology_data%hdepth(ii) <= hydrology_data%ch_d(jrch)) then
        p = hydrology_data%phi(6, jrch) + 2. * hydrology_data%hdepth(ii) * sqrt(1. + c * c)
      else
        p = hydrology_data%phi(6, jrch) + 2. * hydrology_data%ch_d(jrch) * sqrt(1. + c * c) + 4. * &
          hydrology_data%ch_w(2, jrch) + 2. * (hydrology_data%hdepth(ii) - hydrology_data%ch_d(jrch)) * sqrt(17.)
      end if

      ! Calculate hydraulic radius
      if (p > 0.01) then
        hydrology_data%rhy(ii) = hydrology_data%hharea(ii) / p
      else
        hydrology_data%rhy(ii) = 0.
      end if

      ! Rate of flow in reach, m3/s
      water_flux_data%hsdti(ii) = qms(ii)

      if (water_flux_data%hsdti(ii) > 0.) then

        ! Calculate travel time
        output_data%hhtime(ii) = sediment_data%ch_l2(jrch) * hydrology_data%hharea(ii) / (3.6 * water_flux_data%hsdti(ii))
        if (output_data%hhtime(ii) < 1.) then
          hydrology_data%rttime = hydrology_data%rttime + output_data%hhtime(ii)
        else
          hydrology_data%rttime = hydrology_data%rttime + 1.
        end if

        ! Calculate transmission losses
        if (output_data%hhtime(ii) < 1.) then
          water_flux_data%hrttlc(ii) = hydrology_data%ch_k(2, jrch) * sediment_data%ch_l2(jrch) * p * output_data%hhtime(ii)
        else
          water_flux_data%hrttlc(ii) = hydrology_data%ch_k(2, jrch) * sediment_data%ch_l2(jrch) * p
        end if
        water_flux_data%hrttlc(ii) = min(hydrology_data%hrtwtr(ii), water_flux_data%hrttlc(ii))
        hydrology_data%hrtwtr(ii) = hydrology_data%hrtwtr(ii) - water_flux_data%hrttlc(ii)

        ! Calculate evaporation
        if (hydrology_data%hrtwtr(ii) > 0.) then

          ! Calculate width of channel at water level
          if (hydrology_data%hdepth(ii) <= hydrology_data%ch_d(jrch)) then
            topw = hydrology_data%phi(6, jrch) + 2. * hydrology_data%hdepth(ii) * hydrology_data%chside(jrch)
          else
            topw = 5. * hydrology_data%ch_w(2, jrch) + 8. * (hydrology_data%hdepth(ii) - hydrology_data%ch_d(jrch))
          end if

          if (output_data%hhtime(ii) < 1.) then
            water_flux_data%hrtevp(ii) = water_flux_data%evrch * water_flux_data%pet_day/control_data%nstep * sediment_data%ch_l2(jrch) * topw * output_data%hhtime(ii)
          else
            water_flux_data%hrtevp(ii) = water_flux_data%evrch * water_flux_data%pet_day/control_data%nstep * sediment_data%ch_l2(jrch) * topw
          end if

          if (water_flux_data%hrtevp(ii) < 0.) water_flux_data%hrtevp(ii) = 0.
          water_flux_data%hrtevp(ii) = min(hydrology_data%hrtwtr(ii), water_flux_data%hrtevp(ii))
          hydrology_data%hrtwtr(ii) = hydrology_data%hrtwtr(ii) - water_flux_data%hrtevp(ii)
        end if

        ! Set volume of water in channel at end of time step
        wtrin = qmsi(ii) * hydrology_data%dthy * 3600.
        if (ii == 1) then
          water_state_data%hhstor(ii) = water_state_data%rchstor(jrch) + wtrin - hydrology_data%hrtwtr(ii) - &
            water_flux_data%hrtevp(ii) - water_flux_data%hrttlc(ii)
        else
          water_state_data%hhstor(ii) = water_state_data%hhstor(ii-1) + wtrin - hydrology_data%hrtwtr(ii) - &
            water_flux_data%hrtevp(ii) - water_flux_data%hrttlc(ii)
        end if
        if (water_state_data%hhstor(ii) < 0.) then
          hydrology_data%hrtwtr(ii) = hydrology_data%hrtwtr(ii) + water_state_data%hhstor(ii)
          water_state_data%hhstor(ii) = 0.
          if (hydrology_data%hrtwtr(ii) < 1.e-12) hydrology_data%hrtwtr(ii) = 0.
        end if

      end if

    end do  ! End of sub-daily loop

    ii = 0
    do k = 1, control_data%nstep
      ii = ii + 1
      water_flux_data%hsdti(ii) = max(0., hydrology_data%hrtwtr(ii) / (hydrology_data%dthy * 3600.))  ! M3 -> m3/s
      hydrology_data%qhy(k, topology_data%ihout, hydrology_data%ihx(1)) = water_flux_data%hsdti(ii)
      water_flux_data%rtevp = water_flux_data%rtevp + water_flux_data%hrtevp(ii)
      water_flux_data%rttlc = water_flux_data%rttlc + water_flux_data%hrttlc(ii)
    end do

    ! Calculation of daily average values

    ! Set volume of water in reach at end of day
    water_state_data%rchstor(jrch) = water_state_data%hhstor(control_data%nstep)
    ! Calculate total amount of water leaving reach
    hydrology_data%rtwtr = sum(hydrology_data%hrtwtr)
    ! Calculate average flow area
    hydrology_data%rcharea = sum (hydrology_data%hharea) / control_data%nstep
    ! Calculate average flow depth
    hydrology_data%rchdep = sum(hydrology_data%hdepth) / control_data%nstep
    ! Calculate average flow rate
    water_flux_data%sdti = sum(water_flux_data%hsdti) / control_data%nstep

    return
  end subroutine rthvsc
end module swat_rthvsc_kernel
