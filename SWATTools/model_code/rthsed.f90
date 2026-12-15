module swat_rthsed_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_ttcoef_kernel, only: ttcoef
  use parm, only: control_data, hydrology_data, nitrogen_data, output_data, phosphorus_data, &
    & sediment_data, topology_data, water_flux_data, water_state_data, weather_data
  implicit none
  private
  public :: rthsed
contains

  subroutine rthsed

    !> @brief This subroutine routes sediment from subbasin to basin outlets
    !!
    !! @details
    !! On a sub-daily timestep
    !! @param[in] sediment_data%ch_cov1(:)
    !!     channel erodibility factor (0.0-1.0) 0 non-erosive channel 1 no resistance to erosion
    !! @param[in] sediment_data%ch_cov2(:)
    !!     channel bed cover factor (0.0-1.0) 0 channel is completely protected from erosion by
    !!     cover 1 no vegetative cover on channel
    !! @param[in,out] hydrology_data%ch_d(:)
    !!     average depth of main channel (units: m)
    !! @param[in] sediment_data%ch_di(:)
    !!     initial depth of main channel (units: m)
    !! @param[in] sediment_data%ch_d50
    !!     median particle diameter of main channel (units: mm)
    !! @param[in] hydrology_data%ch_li(:)
    !!     initial length of main channel (units: km)
    !! @param[in] hydrology_data%ch_n(2,:)
    !!     Manning's "n" value for the main channel
    !! @param[in,out] hydrology_data%ch_s(2,:)
    !!     average slope of main channel (units: m/m)
    !! @param[in] hydrology_data%ch_si(:)
    !!     initial slope of main channel (units: m/m)
    !! @param[in,out] hydrology_data%ch_w(2,:)
    !!     average width of main channel (units: m)
    !! @param[in] hydrology_data%ch_wdr(:)
    !!     channel width to depth ratio (units: m/m)
    !! @param[in] hydrology_data%hdepth(:)
    !!     depth of flow on day (units: m)
    !! @param[in] water_state_data%hhstor(:)
    !!     water stored in reach at end of time step (units: m^3 H2O)
    !! @param[in] hydrology_data%hrtwtr(:)
    !!     water leaving reach during time step (units: m^3 H2O)
    !! @param[in] water_flux_data%hsdti(:)
    !!     average flow rate during time step (units: m^3/s)
    !! @param[in] control_data%ideg
    !!     channel degredation code 0: do not compute channel degradation 1: compute channel
    !!     degredation (downcutting and widening)
    !! @param[in] topology_data%inum1
    !!     reach number
    !! @param[in] topology_data%inum2
    !!     inflow hydrograph storage location number
    !! @param[in] hydrology_data%phi(5,:)
    !!     flow rate when reach is at bankfull depth (units: m^3/s)
    !! @param[in] sediment_data%prf(:)
    !!     Reach peak rate adjustment factor for sediment routing in the channel. Allows impact of
    !!     peak flow rate on sediment routing and channel reshaping to be taken into account
    !! @param[in] hydrology_data%rhy(:)
    !!     main channel hydraulic radius (units: m H2O)
    !! @param[in] hydrology_data%rnum1
    !!     fraction of overland flow
    !! @param[in] water_flux_data%sdti
    !!     average flow on day in reach (units: m^3/s)
    !! @param[in,out] sediment_data%sedst(:)
    !!     amount of sediment stored in reach (units: metric tons)
    !! @param[in] sediment_data%sig_g
    !!     geometric standard deviation of particle sizes for the main channel
    !! @param[in] sediment_data%spcon
    !!     linear parameter for calculating sediment reentrained in channel sediment routing
    !! @param[in] sediment_data%spexp
    !!     exponent parameter for calculating sediment reentrained in channel sediment routing
    !! @param[in] hydrology_data%varoute(3,:)
    !!     sediment (units: metric tons)
    !! @param[out] hydrology_data%peakr
    !!     peak runoff rate in channel (units: m^3/s)
    !! @param[out] sediment_data%sedrch
    !!     sediment transported out of channel on day (units: metric tons)
    !! @par Local definitions
    !! - dat2: change in channel depth during time step (units: m)
    !! - deg: sediment reentrained in water by channel degradation (units: metric tons)
    !! - dep: sediment deposited on river bottom (units: metric tons)
    !! - depdeg: depth of degradation/deposition from original (units: m)
    !! - depnet: dot | (units: metric tons)
    !! - ii: counter
    !! - jrch: reach number
    !! - qin: water in reach during time step (units: m^3 H2O)
    !! - vc: flow velocity in reach (units: m/s)
    !! - sedcon: sediment concentration (units: mg/L)
    !! - shrstrss: critical shear stress for bed erosion
    !! - Reynolds_g: grain Reynolds number
    !! @par Called routines
    !! - Intrinsic: Max
    !! - SWAT: ttcoef
    !! - Code modified by J.Jeong and N.Kannan for urban sub-hourly sediment modeling
    !! - And by Balagi for bank erosion.
    !! - Brownlie (1981) bed load model and Yang (1973, 1984) model added.
    !!


    ! Local variables
    integer(int64) :: jrch, ii
    real(real64) :: qin, qdin, sedin, vc, cyin, cych, depnet, deg, dep
    real(real64) :: depdeg, dot, ycoeff, reynolds_g, visco_h2o, tmpw
    real(real64) :: channel_d50, particle_specific_gravity, fr_g, fr_gc
    real(real64) :: log10sedcon, sedcon, deg24, dep24
    real(real64) :: vfall, coefa, coefb, coefc, coefd, coefe

    real(real64) :: thbase,  shear_stress, vshear, deg1, deg2, d_fract, dat2

    jrch = 0; deg24=0.; dep24=0
    jrch = topology_data%inum1
    channel_d50 = sediment_data%ch_d50 / 1000.  ! Unit change mm->m
    particle_specific_gravity = 2.65
    sedin = 0.

    do ii = 1, control_data%nstep

      if (hydrology_data%hrtwtr(ii)>0. .and. hydrology_data%hdepth(ii)>0.) then

        ! Initialize water in reach during time step
        qin = 0.
        sedin = 0.
        qin = hydrology_data%hrtwtr(ii) + water_state_data%hhstor(ii)

        if (qin > 0.01) then

          ! Initialize sediment in reach during time step
          if (ii == 1) then
            sedin = hydrology_data%hhvaroute(3, topology_data%inum2, ii) * (1. - hydrology_data%rnum1) + sediment_data%sedst(jrch)
          else
            sedin = hydrology_data%hhvaroute(3, topology_data%inum2, ii) * (1. - hydrology_data%rnum1) + sediment_data%hsedst(ii-1)
          end if

          if (sedin < 1.e-6) sedin = 0.
          ! Initialize reach peak runoff rate
          ! Hydrology_data%peakr = prf(ii) * hsdti(ii)      commented by nbs 082714
          hydrology_data%peakr = sediment_data%prf(jrch) * water_flux_data%hsdti(ii)

          ! Calculate flow velocity
          vc = 0.
          if (hydrology_data%hharea(ii) < .010) then
            vc = 0.01
          else
            vc = hydrology_data%peakr / hydrology_data%hharea(ii)
          end if
          if (vc > 5.) vc = 5.

          thbase = 0.
          thbase = sediment_data%ch_l2(jrch) * 1000. / (3600. * 24. * vc)
          if (thbase > 1.) thbase = 1.

          ! JIMMY'S NEW IMPROVED METHOD for sediment transport

          cyin = 0.
          cych = 0.
          depnet = 0.
          deg = 0.
          dep = 0.
          if (sedin < 1e-6) sedin = 0.
          cyin = sedin / qin  ! Tons/m3

          ! Water temperature (Celsius)
          tmpw = weather_data%sub_hhwtmp(jrch, ii)

          ! Water viscosity (m2/s) using 3rd order polynomial interpolation
          visco_h2o = -3.e-6 * tmpw ** 3 + 0.0006 * tmpw ** 2 - &
            0.0469 * tmpw + 1.7517
          visco_h2o = visco_h2o * 1.e-6

          ! Use either Brownlie or Yang Model for bead load calculation
          select case (sediment_data%sed_ch)
          case (0)
            ! Bagnold's (1977) stream power
            cych = sediment_data%spcon(jrch) * vc ** sediment_data%spexp(jrch)
          case (1)
            ! Brownlie Model
            ! Grain Reynolds number
            reynolds_g = sqrt(9.81 * channel_d50 ** 3) / visco_h2o

            ! Critical shear stress for grain Froude number
            ycoeff = (sqrt(particle_specific_gravity - 1.) * &
              reynolds_g) ** (-0.6)
            shear_stress = 0.22 * ycoeff + 0.06 * 10 ** (-7.7 * ycoeff)

            ! Critical grain Froude number
            fr_gc = 4.596 * shear_stress ** 0.5293 * hydrology_data%ch_s(2, jrch) ** (-0.1405) &
              * sediment_data%sig_g ** (-0.1606)

            ! Grain Froude number
            fr_g = vc / sqrt((particle_specific_gravity - 1.) * &
              9.81 * (sediment_data%ch_d50 / 1000.))

            ! Sediment concentration at the channel outlet [ppm, or g/m3]
            if (fr_g>fr_gc) then
              sedcon = 7115 * 1.268 * (fr_g - fr_gc) ** 1.978 * &
                hydrology_data%ch_s(2, jrch) ** 0.6601 * (hydrology_data%rhy(ii) / channel_d50) ** (-0.3301)
            else
              sedcon = 0.
            end if
            cych = sedcon * 1.e-6  ! Tons/m3

          case (2)
            ! Yang Model
            ! Particle fall velocity
            vfall = 9.81 * channel_d50 ** 2 * (particle_specific_gravity - 1.) &
              / (18.* visco_h2o)

            ! Shear velocity
            vshear = sqrt(9.81 * hydrology_data%rhy(ii) * hydrology_data%ch_s(2, jrch))

            coefa = vfall * channel_d50 / visco_h2o
            coefe = vshear * channel_d50 / visco_h2o

            if (coefe<70) then
              if (coefe<1.2) coefe = 1.2
              coefb = 2.5 / (log10(coefe) - 0.06) + 0.66
            else if(coefe>=70) then
              coefb = 2.05
            else
              write(*, *) 'Error in implementing Yang erosion model'
            end if

            coefc = vshear / vfall
            coefd = vc * hydrology_data%ch_s(2, jrch) / vfall - coefb * hydrology_data%ch_s(2, jrch)
            if (coefd<=0) coefd = 1.e-6

            if (sediment_data%ch_d50<=2.0) then  ! In millimeter
              ! Use sand equation (1973)
              log10sedcon = 5.435 - 0.286 * log10(coefa) - 0.457 * &
                log10(coefc) +(1.799 - 0.409 *log10(coefa) - 0.314 * &
                log10(coefc)) * log10(coefd)

            else if(sediment_data%ch_d50>2.0) then
              ! Use gravel equation (1984)
              log10sedcon = 6.681 - 0.633 * log10(coefa) - 4.816 * &
                log10(coefc) +(2.784 - 0.305 *log10(coefa) - 0.282 * &
                log10(coefc)) * log10(coefd)
            end if
            sedcon = 10 ** log10sedcon  ! Ppm
            cych = sedcon * 1.e-6  ! Tons/m3
          end select

          depnet = qin * (cych - cyin)
          if (abs(depnet) < 1.e-6) depnet = 0.

          ! Tbase is multiplied so that erosion is proportional to the traveltime,
          ! Which is directly related to the length of the channel
          ! Otherwise for the same discharge rate and sediment deficit
          ! The model will erode more sediment per unit length of channel
          ! From a small channel than a larger channel. Modification made by Balaji Narasimhan
          if (depnet > 1.e-6) then
            deg = depnet * thbase
            ! First the deposited material will be degraded before channel bed
            if (deg >= sediment_data%depch(jrch)) then
              deg1 = sediment_data%depch(jrch)
              deg2 = (deg - deg1) * sediment_data%ch_cov1(jrch) * sediment_data%ch_cov2(jrch)
              sediment_data%depch(jrch) = 0.
            else
              deg1 = deg
              deg2 = 0.
              sediment_data%depch(jrch) = sediment_data%depch(jrch) - deg1
            end if
            dep = 0.
          else
            dep = -depnet * thbase
            deg = 0.
            deg1 = 0.
            deg2 = 0.
          end if
          sediment_data%hsedyld(ii) = sedin + deg1 + deg2 - dep
          if (sediment_data%hsedyld(ii) < 1.e-12) sediment_data%hsedyld(ii) = 0.

          d_fract = hydrology_data%hrtwtr(ii) / qin
          if (d_fract > 1.) d_fract = 1.

          sediment_data%hsedyld(ii) = sediment_data%hsedyld(ii) * d_fract

          ! In this default sediment routing sediment is not tracked by particle size
          sediment_data%rch_san = 0.
          sediment_data%rch_sil = sediment_data%rch_sil + sediment_data%hsedyld(ii)  ! All are assumed to silt part
          sediment_data%rch_cla = 0.
          sediment_data%rch_sag = 0.
          sediment_data%rch_lag = 0.
          sediment_data%rch_gra = 0.

          sediment_data%hsedst(ii) = sedin + deg1 + deg2 - dep - sediment_data%hsedyld(ii)
          if (sediment_data%hsedst(ii) < 1.e-12) sediment_data%hsedst(ii) = 0.
          sediment_data%depch(jrch) = sediment_data%depch(jrch) + dep
          sediment_data%sedst(jrch) = sediment_data%hsedst(ii)

          deg24 = deg24 + deg2
          dep24 = dep24 + dep
        else
          sediment_data%hsedst(ii) = sedin
          sediment_data%sedst(jrch) = sediment_data%hsedst(ii)
        end if
      end if
    end do

    ! Bank erosion
    output_data%rchdy(55, jrch) = 0.
    ! Channel Degredation
    output_data%rchdy(56, jrch) = deg24
    ! Channel Deposition
    output_data%rchdy(57, jrch) = dep24
    ! Floodplain Deposition
    output_data%rchdy(58, jrch) = 0.
    ! Total suspended sediments
    output_data%rchdy(59, jrch) = 0.

    ! Organic nitrogen and Organic Phosphorus contribution from channel erosion
    nitrogen_data%ch_orgn(jrch) = deg24 * nitrogen_data%ch_onco(jrch) * 1000.
    phosphorus_data%ch_orgp(jrch) = deg24 * phosphorus_data%ch_opco(jrch) * 1000.

    qdin = 0.
    qdin = hydrology_data%rtwtr + water_state_data%rchstor(jrch)

    if ((hydrology_data%rtwtr == 0. .and. hydrology_data%rchdep == 0.) .or. qdin <= 0.01) then
      sediment_data%sedrch = 0.
      sediment_data%rch_san = 0.
      sediment_data%rch_sil = 0.
      sediment_data%rch_cla = 0.
      sediment_data%rch_sag = 0.
      sediment_data%rch_lag = 0.
      sediment_data%rch_gra = 0.
      ! Bank erosion
      output_data%rchdy(55, jrch) = 0.
      ! Channel Degredation
      output_data%rchdy(56, jrch) = 0.
      ! Channel Deposition
      output_data%rchdy(57, jrch) = 0.
      ! Floodplain Deposition
      output_data%rchdy(58, jrch) = 0.
      ! Total suspended sediments
      output_data%rchdy(59, jrch) = 0.

    end if

    ! Compute changes in channel dimensions
    if ((hydrology_data%rtwtr > 0. .and. hydrology_data%rchdep > 0.) .or. qdin > 0.01) then
      if (control_data%ideg == 1) then
        qdin = 0.

        qdin = hydrology_data%rtwtr + water_state_data%rchstor(jrch)
        depdeg = 0.
        depdeg = hydrology_data%ch_d(jrch) - sediment_data%ch_di(jrch)
        if (depdeg < hydrology_data%ch_si(jrch) * hydrology_data%ch_li(jrch) * 1000.) then
          if (qdin > 1400000.) then
            dot = 0.

            dot = 358.6 * hydrology_data%rchdep * hydrology_data%ch_s(2, jrch) * sediment_data%ch_cov1(jrch)
            dat2 = 1.

            dat2 =  dat2 * dot
            hydrology_data%ch_d(jrch) = hydrology_data%ch_d(jrch) + dat2
            hydrology_data%ch_w(2, jrch) = hydrology_data%ch_wdr(jrch) * hydrology_data%ch_d(jrch)
            hydrology_data%ch_s(2, jrch) = hydrology_data%ch_s(2, jrch) - dat2 / (sediment_data%ch_l2(jrch) * 1000.)
            hydrology_data%ch_s(2, jrch) = max(.0001, hydrology_data%ch_s(2, jrch))
            call ttcoef(jrch)
          end if
        end if
      end if
    end if

    return
  end subroutine rthsed
end module swat_rthsed_kernel
