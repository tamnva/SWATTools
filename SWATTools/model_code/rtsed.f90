module swat_rtsed_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_ttcoef_kernel, only: ttcoef
  use parm, only: control_data, hydrology_data, indices_data, nitrogen_data, output_data, &
    & phosphorus_data, sediment_data, topology_data, water_flux_data, water_state_data
  implicit none
  private
  public :: rtsed
contains

  subroutine rtsed

    !> @brief This subroutine routes sediment from subbasin to basin outlets
    !!
    !! @details
    !! Deposition is based on fall velocity and degradation on stream
    !! @param[in] sediment_data%ch_cov1(:)
    !!     channel erodibility factor (0.0-1.0) 0 non-erosive channel 1 no resistance to erosion
    !! @param[in] sediment_data%ch_cov2(:)
    !!     channel cover factor (0.0-1.0) 0 channel is completely protected from erosion by cover 1
    !!     no vegetative cover on channel
    !! @param[in,out] hydrology_data%ch_d(:)
    !!     average depth of main channel (units: m)
    !! @param[in] sediment_data%ch_di(:)
    !!     initial depth of main channel (units: m)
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
    !! @param[in] hydrology_data%rchdep
    !!     depth of flow on day (units: m)
    !! @param[in] hydrology_data%rnum1
    !!     fraction of overland flow
    !! @param[in] water_flux_data%sdti
    !!     average flow on day in reach (units: m^3/s)
    !! @param[in,out] sediment_data%sedst(:)
    !!     amount of sediment stored in reach (units: metric tons)
    !! @param[in] sediment_data%spcon
    !!     linear parameter for calculating sediment reentrained in channel sediment routing
    !! @param[in] sediment_data%spexp
    !!     exponent parameter for calculating sediment reentrained in channel sediment routing
    !! @param[in] hydrology_data%varoute(3,:)
    !!     sediment (units: metric tons)
    !! @param[out] hydrology_data%peakr
    !!     peak runoff rate in channel (units: m^3/s)
    !! @param[out] sediment_data%sedrch
    !!     sediment transported out of channel during time step (units: metric tons)
    !! @par Local definitions
    !! - dat2: change in channel depth during time step (units: m)
    !! - deg: sediment reentrained in water by channel degradation (units: metric tons)
    !! - dep: sediment deposited on river bottom (units: metric tons)
    !! - depdeg: depth of degradation/deposition from original (units: m)
    !! - depnet: dot | (units: metric tons)
    !! - jrch: reach number
    !! - qdin: water in reach during time step (units: m^3 H2O)
    !! - vc: flow velocity in reach (units: m/s)
    !! @par Called routines
    !! - Intrinsic: Max
    !! - SWAT: ttcoef
    !!

    ! Local variables
    real(real64) :: dat2, sedinorg, tbase

    integer(int64) :: jrch
    real(real64) :: qdin, sedin, vc, cyin, cych, depnet, deg1, deg2, dep
    real(real64) :: depdeg, dot, outfract, deg

    jrch = topology_data%inum1
    sedin = 0.0

    if (hydrology_data%rtwtr > 0. .and. hydrology_data%rchdep > 0.) then

      ! Initialize water in reach during time step
      qdin = 0.
      qdin = hydrology_data%rtwtr + water_state_data%rchstor(jrch)

      if (qdin > 0.01) then

        ! Initialize sediment in reach during time step
        sedin = 0.
        sedin = hydrology_data%varoute(3, topology_data%inum2) * (1. - hydrology_data%rnum1) + sediment_data%sedst(jrch)
        sedinorg = sedin
        ! Initialize reach peak runoff rate
        hydrology_data%peakr = sediment_data%prf(jrch) * water_flux_data%sdti

        ! Calculate flow velocity
        vc = 0.
        if (hydrology_data%rchdep < .010) then
          vc = 0.01
        else
          vc = hydrology_data%peakr / hydrology_data%rcharea
        end if
        if (vc > 5.) vc = 5.

        tbase = sediment_data%ch_l2(jrch) * 1000. / (3600. * 24. * vc)
        ! Tbase = prf(jrch)                 !!!!!!!! commented to match r610

        if (tbase > 1.) tbase = 1.

        ! JIMMY'S NEW IMPROVED METHOD for sediment transport
        cyin = 0.
        cych = 0.
        depnet = 0.
        deg = 0.
        deg1 = 0.
        deg2 = 0.
        dep = 0.
        cyin = sedin / qdin
        cych = sediment_data%spcon(jrch) * vc ** sediment_data%spexp(jrch)
        depnet = qdin * (cych - cyin)
        ! Depnet = rtwtr * (cych - cyin)   !!!!!!!commented to match rev610
        if (abs(depnet) < 1.e-6) depnet = 0.

        ! Tbase is multiplied so that erosion is proportional to the traveltime,
        ! Which is directly related to the length of the channel
        ! Otherwise for the same discharge rate and sediment deficit
        ! The model will erode more sediment per unit length of channel
        ! From a small channel than a larger channel. Modification made by Balaji Narasimhan

        if (depnet > 1.e-6) then
          deg = depnet  ! * tbase      !!!!commented to match rev610
          ! First the deposited material will be degraded before channel bed
          if (deg >= sediment_data%depch(jrch)) then
            deg1 = sediment_data%depch(jrch)
            deg2 = (deg - deg1) * sediment_data%ch_erodmo(jrch, indices_data%i_mo)*sediment_data%ch_cov2(jrch)
          else
            deg1 = deg
            deg2 = 0.
          end if
          dep = 0.
        else
          dep = -depnet  ! * tbase
          deg = 0.
          deg1 = 0.
          deg2 = 0.
        end if

        sediment_data%depch(jrch) = sediment_data%depch(jrch) + dep - deg1
        if (sediment_data%depch(jrch) < 1.e-6) sediment_data%depch(jrch) = 0.

        sedin = sedin + deg1 + deg2 - dep
        if (sedin < 1.e-6) sedin = 0.

        outfract = hydrology_data%rtwtr / qdin
        if (outfract > 1.) outfract = 1.

        sediment_data%sedrch = sedin * outfract
        if (sediment_data%sedrch < 1.e-6) sediment_data%sedrch = 0.

        sediment_data%sedst(jrch) = sedin - sediment_data%sedrch
        if (sediment_data%sedst(jrch) < 1.e-6) sediment_data%sedst(jrch) = 0.

        ! Mass balance tests
        ! Ambalsed = sedinorg + deg1 + deg2 - dep - sedrch - sedst(jrch)

        ! In this default sediment routing sediment is not tracked by particle size
        sediment_data%rch_san = 0.
        sediment_data%rch_sil = sediment_data%sedrch  ! As particles are not tracked by size, the sediments
        sediment_data%rch_cla = 0.  ! In reach is assumed to be silt for mass conservation
        sediment_data%rch_sag = 0.
        sediment_data%rch_lag = 0.
        sediment_data%rch_gra = 0.

        ! Bank erosion
        output_data%rchdy(55, jrch) = 0.
        ! Channel Degredation
        output_data%rchdy(56, jrch) = deg1 + deg2
        ! Channel Deposition
        output_data%rchdy(57, jrch) = dep
        ! Floodplain Deposition
        output_data%rchdy(58, jrch) = 0.
        ! Total suspended sediments
        output_data%rchdy(59, jrch) = sediment_data%sedrch / hydrology_data%rtwtr * 1.e6

        ! Organic nitrogen and Organic Phosphorus contribution from channel erosion
        ! Nitrogen_data%ch_orgn(jrch) = deg2 * ch_onco(jrch) * 1000.
        ! Phosphorus_data%ch_orgp(jrch) = deg2 * ch_opco(jrch) * 1000.

        nitrogen_data%ch_orgn(jrch) = deg2 * nitrogen_data%ch_onco(jrch) / 1000.
        phosphorus_data%ch_orgp(jrch) = deg2 * phosphorus_data%ch_opco(jrch) / 1000.

        ! Compute changes in channel dimensions
        if (control_data%ideg == 1) then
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

      else
        sediment_data%sedrch = 0.
        sediment_data%rch_san = 0.
        sediment_data%rch_sil = 0.
        sediment_data%rch_cla = 0.
        sediment_data%rch_sag = 0.
        sediment_data%rch_lag = 0.
        sediment_data%rch_gra = 0.
        sediment_data%sedst(jrch) = sedin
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

      end if  ! End of qdin > 0.01 loop

    end if  ! End of rtwtr and rchdep > 0 loop

    return
  end subroutine rtsed
end module swat_rtsed_kernel
