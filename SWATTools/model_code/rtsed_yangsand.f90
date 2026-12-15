module swat_rtsed_yangsand_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_ttcoef_kernel, only: ttcoef
  use parm, only: control_data, hydrology_data, nitrogen_data, output_data, phosphorus_data, &
    & sediment_data, topology_data, water_flux_data, water_state_data
  implicit none
  private
  public :: rtsed_yangsand
contains

  subroutine rtsed_yangsand

    !> @brief This subroutine routes sediment from subbasin to basin outlets
    !!
    !! @details
    !! Deposition is based on fall velocity and degradation on stream
    !! @param[in] sediment_data%ch_cov1(:)
    !!     channel bank cover factor (0.0-1.0) 0 channel is completely protected from erosion by
    !!     cover 1 no vegetative cover on channel
    !! @param[in] sediment_data%ch_cov2(:)
    !!     channel bed cover factor (0.0-1.0) 0 channel is completely protected from erosion by
    !!     cover 1 no vegetative cover on channel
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
    !!	Modification to the original SWAT sediment routine
    !!	By Balaji Narasimhan and Peter Allen
    !!  Yang's Sand and gravel equation combined with Einsteins deposition equation
    !!  Plus particle size tracking.

    ! Local variables
    real(real64) :: alog10cychppm, c, cychppm, cychv, cychw, dat2, deg1, deg1cla, deg1gra, deg1lag
    real(real64) :: deg1sag, deg1san, deg1sil, degremain, pbank, pbed, rh, sedinorg, sfbank, topw
    real(real64) :: var1, var2, var3, var4, var5, var56, var6, vcla, vgra, vlag, vsag, vsan, vsh
    real(real64) :: vsil, w50

    integer(int64) :: jrch
    real(real64) :: qdin, sedin, vc, cyin, cych, depnet, deg, dep, tbase
    real(real64) :: depdeg, dot, x, tbank, tbed, asinea, tou
    real(real64) :: sanin, silin, clain, sagin, lagin, grain, outfract
    real(real64) :: depsan, depsil, depcla, depsag, deplag, depgra
    real(real64) :: degsan, degsil, degcla, deggra, degrte
    real(real64) :: bnksan, bnksil, bnkcla, bnkgra, pdep, bedsize
    real(real64) :: bnkrte, adddep, fpratio, watdep, bnkrt, bedrt, effbnkbed

    jrch = topology_data%inum1

    if (hydrology_data%rtwtr > 0. .and. hydrology_data%rchdep > 0.) then

      ! Initialize water in reach during time step
      qdin = 0.
      qdin = hydrology_data%rtwtr + water_state_data%rchstor(jrch)

      ! Initialize sediment in reach during time step
      sedin = 0.
      sanin = 0.
      silin = 0.
      clain = 0.
      sagin = 0.
      lagin = 0.
      sedin = hydrology_data%varoute(3, topology_data%inum2) * (1. - hydrology_data%rnum1) + sediment_data%sedst(jrch)
      sanin = hydrology_data%varoute(23, topology_data%inum2) * (1. - hydrology_data%rnum1) + sediment_data%sanst(jrch)
      silin = hydrology_data%varoute(24, topology_data%inum2) * (1. - hydrology_data%rnum1) + sediment_data%silst(jrch)
      clain = hydrology_data%varoute(25, topology_data%inum2) * (1. - hydrology_data%rnum1) + sediment_data%clast(jrch)
      sagin = hydrology_data%varoute(26, topology_data%inum2) * (1. - hydrology_data%rnum1) + sediment_data%sagst(jrch)
      lagin = hydrology_data%varoute(27, topology_data%inum2) * (1. - hydrology_data%rnum1) + sediment_data%lagst(jrch)
      grain = hydrology_data%varoute(28, topology_data%inum2) * (1. - hydrology_data%rnum1) + sediment_data%grast(jrch)
      sedinorg = sedin

      if (qdin > 0.01) then

        ! Initialize reach peak runoff rate
        hydrology_data%peakr = 1. * water_flux_data%sdti  ! Prf(jrch) = 1.0

        ! Calculate peak flow velocity
        vc = 0.
        if (hydrology_data%rcharea < .010) then
          vc = 0.01
        else
          vc = hydrology_data%peakr / hydrology_data%rcharea
        end if

        if (vc > 5.) vc = 5.

        tbase = 0.
        tbase = sediment_data%ch_l2(jrch) * 1000. / (3600. * 24. * vc)
        if (tbase > 1.) tbase = 1.

        ! JIMMY'S NEW IMPROVED METHOD for sediment transport
        cyin = 0.
        cych = 0.
        depnet = 0.
        deg = 0.

        deg1 = 0.
        deg1san = 0.
        deg1sil = 0.
        deg1cla = 0.
        deg1sag = 0.
        deg1lag = 0.
        deg1gra = 0.

        degrte = 0.
        degremain = 0.
        deggra = 0.
        degsan = 0.
        degsil = 0.
        degcla = 0.
        bnksan = 0.
        bnksil = 0.
        bnkcla = 0.
        bnkgra = 0.
        bnkrte = 0.
        dep = 0.
        depsan = 0.
        depsil = 0.
        depcla = 0.
        depsag = 0.
        deplag = 0.
        depgra = 0.
        watdep = 0.
        bnkrt = 0.
        bedrt = 0.
        effbnkbed = 0.

        c = hydrology_data%chside(jrch)
        pbed = hydrology_data%phi(6, jrch)
        pbank = 2. * hydrology_data%rchdep * sqrt(1. + c * c)
        rh = hydrology_data%rcharea / (pbed + pbank)

        topw = 0.
        if (hydrology_data%rchdep <= hydrology_data%ch_d(jrch)) then
          topw = hydrology_data%phi(6, jrch) + 2. * hydrology_data%rchdep * c
          fpratio = 0.
          watdep = hydrology_data%rchdep
        else
          topw = 5 * hydrology_data%ch_w(2, jrch) + 2. * (hydrology_data%rchdep - hydrology_data%ch_d(jrch)) * 4.
          adddep = hydrology_data%rchdep - hydrology_data%ch_d(jrch)
          ! Area Ratio of water in flood plain to total cross sectional area
          fpratio = (hydrology_data%rcharea - hydrology_data%phi(1, jrch) - hydrology_data%ch_w(2, jrch)*adddep)/hydrology_data%rcharea
          fpratio = max(0., fpratio)
          watdep = hydrology_data%ch_d(jrch)
        end if

        ! Applied Bank Shear Stress
        ! Equations from Eaton and Millar (2004)
        sfbank = 10**(-1.4026 * log10((pbed/pbank) + 1.5) + 2.247)

        tou = 9800. * hydrology_data%rchdep * hydrology_data%ch_s(2, jrch)

        asinea = 1. / sqrt((1.**2) + (c**2))

        tbank = tou * (sfbank/100.) * (topw + pbed) * asinea/ (4.*hydrology_data%rchdep)

        tbed  = tou * (1. - (sfbank/100.)) * (topw/(2.*pbed) + 0.5)

        ! Potential Bank Erosion rate in metric tons per day
        ! Assumed on an average Only one bank eroding due to meandering of channel
        bnkrte = sediment_data%ch_bnk_kd(jrch) * (tbank - sediment_data%tc_bnk(jrch)) * 1e-06
        if (bnkrte < 0.) bnkrte = 0.
        bnkrte = bnkrte * sediment_data%ch_l2(jrch) * 1000.* (watdep * sqrt(1. + c * c)) &
          * sediment_data%ch_bnk_bd(jrch) * 86400.

        ! Potential Bed degradation rate in metric tons per day
        degrte = sediment_data%ch_bed_kd(jrch) * (tbed - sediment_data%tc_bed(jrch)) * 1e-06
        if (degrte < 0.) degrte = 0.
        degrte = degrte * sediment_data%ch_l2(jrch) * 1000.* hydrology_data%phi(6, jrch) &
          * sediment_data%ch_bed_bd(jrch) * 86400.

        ! Relative potential for bank/bed erosion
        if (bnkrte + degrte > 1.e-6) then
          bnkrt = bnkrte / (bnkrte + degrte)
        else
          bnkrt = 1.0
        end if
        bnkrt = min(1.0, bnkrt)
        ! Relative potential for bed erosion
        bedrt = 1. - bnkrt

        ! Incoming sediment concentration
        cyin = sedin/qdin

        ! Shear velocity
        vsh = sqrt(9.81 * rh * hydrology_data%ch_s(2, jrch))

        var1 = vsh * sediment_data%ch_bed_d50(jrch) * 1e-006 / 1.16e-6

        if (var1 < 70) then
          if (var1 < 1.2) var1 = 1.2
          var2 = 2.5/(log10(var1) - 0.06)
        end if

        if (var1 >= 70) then
          var2 = 2.05
        end if

        ! Settling velocity for ch_d50(jrch) particle size
        w50 = 411.0 * ((sediment_data%ch_bed_d50(jrch)/1000.)**2.) / (3600.)

        var3 = w50 * sediment_data%ch_bed_d50(jrch) * 1e-006 / 1.16e-6

        var4 = vsh / w50

        var5 = vc * hydrology_data%ch_s(2, jrch) / w50

        var6 = var2 * hydrology_data%ch_s(2, jrch)

        var56 = var5 - var6

        ! This needs to be checked for accuracy
        if (var56 <= 0.) var56 = 1e-06

        bedsize = sediment_data%ch_bed_d50(jrch)/1000.
        if (bedsize <= 2.) then
          ! Yangs sand equation for particles less than 2 mm (2000 mircometer)
          alog10cychppm = 5.435 - 0.286*log10(var3) - 0.457*log10(var4) &
            +(1.799 - 0.409*log10(var3) - 0.314*log10(var4)) &
            *log10(var56)
        end if

        if (bedsize > 2.) then
          ! Yangs gravel equation for particles between 2mm and 10mm
          alog10cychppm = 6.681 - 0.633*log10(var3) - 4.816*log10(var4) &
            +(2.784 - 0.305*log10(var3) - 0.282*log10(var4)) &
            *log10(var56)
        end if

        ! Concentration in ppm by weight
        cychppm = 10**alog10cychppm

        ! Concentration by weight
        cychw = cychppm / 1e+06

        ! Concentration by volume
        cychv = (cychw / (cychw + (1. - cychw)*2.65))

        ! Concentration in metric Tons / m^3
        cych =  cychv * 2.65

        ! Potential sediment Transport capacity
        depnet = qdin * (cych - cyin)

        if (depnet .le. 1.e-6) then
          depnet = 0.
          bnkrte = 0.
          degrte = 0.
        else
          ! First the deposited material will be degraded before channel bed or bank erosion
          if (depnet >= sediment_data%depch(jrch)) then
            ! Effective erosion
            effbnkbed = depnet - sediment_data%depch(jrch)
            ! Effective bank erosion
            if (effbnkbed*bnkrt <= bnkrte) bnkrte = effbnkbed*bnkrt
            bnksan = bnkrte * sediment_data%ch_bnk_san(jrch)
            bnksil = bnkrte * sediment_data%ch_bnk_sil(jrch)
            bnkcla = bnkrte * sediment_data%ch_bnk_cla(jrch)
            bnkgra = bnkrte * sediment_data%ch_bnk_gra(jrch)

            ! Effective bed erosion
            if (effbnkbed*bedrt <= degrte) degrte = effbnkbed*bedrt
            degsan = degrte * sediment_data%ch_bed_san(jrch)
            degsil = degrte * sediment_data%ch_bed_sil(jrch)
            degcla = degrte * sediment_data%ch_bed_cla(jrch)
            deggra = degrte * sediment_data%ch_bed_gra(jrch)

            deg1 = sediment_data%depch(jrch)
            deg1san = sediment_data%depsanch(jrch)
            deg1sil = sediment_data%depsilch(jrch)
            deg1cla = sediment_data%depclach(jrch)
            deg1sag = sediment_data%depsagch(jrch)
            deg1lag = sediment_data%deplagch(jrch)
            deg1gra = sediment_data%depgrach(jrch)

            sediment_data%depch(jrch) = 0.
            sediment_data%depsanch(jrch) = 0.
            sediment_data%depsilch(jrch) = 0.
            sediment_data%depclach(jrch) = 0.
            sediment_data%depsagch(jrch) = 0.
            sediment_data%deplagch(jrch) = 0.
            sediment_data%depgrach(jrch) = 0.

          else

            bnkrte = 0.
            degrte = 0.
            degsan = 0.
            degsil = 0.
            degcla = 0.
            deggra = 0.
            bnksan = 0.
            bnksil = 0.
            bnkcla = 0.
            bnkgra = 0.

            sediment_data%depch(jrch) = sediment_data%depch(jrch) - depnet
            deg1 = depnet

            if (sediment_data%depclach(jrch) >= depnet) then
              sediment_data%depclach(jrch) = sediment_data%depclach(jrch) - depnet
              deg1cla = depnet
              degremain = 0.
            else
              degremain = depnet - sediment_data%depclach(jrch)
              deg1cla = sediment_data%depclach(jrch)
              sediment_data%depclach(jrch) = 0.
              if (sediment_data%depsilch(jrch) >= degremain) then
                sediment_data%depsilch(jrch) = sediment_data%depsilch(jrch) - degremain
                deg1sil = degremain
                degremain = 0.
              else
                degremain = degremain - sediment_data%depsilch(jrch)
                deg1sil = sediment_data%depsilch(jrch)
                sediment_data%depsilch(jrch) = 0.
                if (sediment_data%depsagch(jrch) >= degremain) then
                  sediment_data%depsagch(jrch) = sediment_data%depsagch(jrch) - degremain
                  deg1sag = degremain
                  degremain = 0.
                else
                  degremain = degremain - sediment_data%depsagch(jrch)
                  deg1sag = sediment_data%depsagch(jrch)
                  sediment_data%depsagch(jrch) = 0.
                  if (sediment_data%depsanch(jrch) >= degremain) then
                    sediment_data%depsanch(jrch) = sediment_data%depsanch(jrch) - degremain
                    deg1san = degremain
                    degremain = 0.
                  else
                    degremain = degremain - sediment_data%depsanch(jrch)
                    deg1san = sediment_data%depsanch(jrch)
                    sediment_data%depsanch(jrch) = 0.
                    if (sediment_data%deplagch(jrch) >= degremain) then
                      sediment_data%deplagch(jrch) = sediment_data%deplagch(jrch) - degremain
                      deg1lag = degremain
                      degremain = 0.
                    else
                      degremain = degremain - sediment_data%deplagch(jrch)
                      deg1lag = sediment_data%deplagch(jrch)
                      sediment_data%deplagch(jrch) = 0.
                      if (sediment_data%depgrach(jrch) >= degremain) then
                        sediment_data%depgrach(jrch) = sediment_data%depgrach(jrch) - degremain
                        deg1gra = degremain
                        degremain = 0.
                      else
                        degremain = degremain - sediment_data%depgrach(jrch)
                        deg1gra = sediment_data%depgrach(jrch)
                        sediment_data%depgrach(jrch) = 0.
                      end if
                    end if
                  end if
                end if
              end if
            end if

          end if

        end if

        if (sediment_data%depch(jrch) < 1.e-6) then
          sediment_data%depch(jrch) = 0.
          sediment_data%depsanch(jrch) = 0.
          sediment_data%depsilch(jrch) = 0.
          sediment_data%depclach(jrch) = 0.
          sediment_data%depsagch(jrch) = 0.
          sediment_data%deplagch(jrch) = 0.
          sediment_data%depgrach(jrch) = 0.
        end if

        ! Fall velocity Based on equation 1.36 from SWRRB manual
        vgra = 411.0 * ((2.00)**2.) / (3600.)
        vsan = 411.0 * ((0.20)**2.) / (3600.)
        vsil = 411.0 * ((0.01)**2.) / (3600.)
        vcla = 411.0 * ((0.002)**2.) / (3600.)
        vsag = 411.0 * ((0.03)**2.) / (3600.)
        vlag = 411.0 * ((0.50)**2.) / (3600.)

        ! Deposition calculated based on Einstein Equation
        x = 0.

        ! Gravel deposition
        x = 1.055 * 1000. * sediment_data%ch_l2(jrch) * vgra / (vc * hydrology_data%rchdep)
        if (x > 20.) x = 20.
        pdep = min((1. - exp(-x)), 1.)
        depgra = grain * pdep

        ! Sand deposition
        x = 1.055 * 1000. * sediment_data%ch_l2(jrch) * vsan / (vc * hydrology_data%rchdep)
        if (x > 20.) x = 20.
        pdep = min((1. - exp(-x)), 1.)
        depsan = sanin * pdep

        ! Silt deposition
        x = 1.055 * 1000. * sediment_data%ch_l2(jrch) * vsil / (vc * hydrology_data%rchdep)
        if (x > 20.) x = 20.
        pdep = min((1. - exp(-x)), 1.)

        depsil = silin * pdep

        ! Clay deposition
        x = 1.055 * 1000. * sediment_data%ch_l2(jrch) * vcla / (vc * hydrology_data%rchdep)
        if (x > 20.) x = 20.
        pdep = min((1. - exp(-x)), 1.)

        depcla = clain * pdep

        ! Small aggregates deposition
        x = 1.055 * 1000. * sediment_data%ch_l2(jrch) * vsag / (vc * hydrology_data%rchdep)
        if (x > 20.) x = 20.
        pdep = min((1. - exp(-x)), 1.)

        depsag = sagin * pdep

        ! Large aggregates deposition
        x = 1.055 * 1000. * sediment_data%ch_l2(jrch) * vlag / (vc * hydrology_data%rchdep)
        if (x > 20.) x = 20.
        pdep = min((1. - exp(-x)), 1.)

        deplag = lagin * pdep

        dep = depsan + depsil + depcla + depsag + deplag + depgra

        ! Particles deposited on Floodplain (only silt and clay type particles)
        sediment_data%depfp(jrch)    = sediment_data%depfp(jrch) + (depsil + depcla) * fpratio
        sediment_data%depsilfp(jrch) = sediment_data%depsilfp(jrch) + depsil * fpratio
        sediment_data%depclafp(jrch) = sediment_data%depclafp(jrch) + depcla * fpratio

        ! Remaining is deposited in the channel
        sediment_data%depch(jrch)    = sediment_data%depch(jrch) + dep - (depsil + depcla)*fpratio
        sediment_data%depsilch(jrch) = sediment_data%depsilch(jrch) + depsil * (1. - fpratio)
        sediment_data%depclach(jrch) = sediment_data%depclach(jrch) + depcla * (1. - fpratio)
        sediment_data%depsanch(jrch) = sediment_data%depsanch(jrch) + depsan
        sediment_data%depsagch(jrch) = sediment_data%depsagch(jrch) + depsag
        sediment_data%deplagch(jrch) = sediment_data%deplagch(jrch) + deplag
        sediment_data%depgrach(jrch) = sediment_data%depgrach(jrch) + depgra

        sedin  = sedin + degrte + bnkrte + deg1    - dep
        grain  = grain + deggra + bnkgra + deg1gra - depgra
        sanin  = sanin + degsan + bnksan + deg1san - depsan
        silin  = silin + degsil + bnksil + deg1sil - depsil
        clain  = clain + degcla + bnkcla + deg1cla - depcla
        sagin  = sagin + deg1sag - depsag
        lagin  = lagin + deg1lag - deplag

        if (sedin  < 1.e-6) then
          sedin = 0.
          sanin = 0.
          silin = 0.
          clain = 0.
          sagin = 0.
          lagin = 0.
          grain = 0.
        end if

        outfract = hydrology_data%rtwtr / qdin
        if (outfract > 1.) outfract = 1.

        sediment_data%sedrch =  sedin * outfract
        sediment_data%rch_san = sanin * outfract
        sediment_data%rch_sil = silin * outfract
        sediment_data%rch_cla = clain * outfract
        sediment_data%rch_sag = sagin * outfract
        sediment_data%rch_lag = lagin * outfract
        sediment_data%rch_gra = grain * outfract

        if (sediment_data%sedrch  < 1.e-6) then
          sediment_data%sedrch = 0.
          sediment_data%rch_san = 0.
          sediment_data%rch_sil = 0.
          sediment_data%rch_cla = 0.
          sediment_data%rch_sag = 0.
          sediment_data%rch_lag = 0.
          sediment_data%rch_gra = 0.
        end if

        sediment_data%sedst(jrch) = sedin - sediment_data%sedrch
        sediment_data%sanst(jrch) = sanin - sediment_data%rch_san
        sediment_data%silst(jrch) = silin - sediment_data%rch_sil
        sediment_data%clast(jrch) = clain - sediment_data%rch_cla
        sediment_data%sagst(jrch) = sagin - sediment_data%rch_sag
        sediment_data%lagst(jrch) = lagin - sediment_data%rch_lag
        sediment_data%grast(jrch) = grain - sediment_data%rch_gra

        if (sediment_data%sedst(jrch) < 1.e-6) then
          sediment_data%sedst(jrch) = 0.
          sediment_data%sanst(jrch) = 0.
          sediment_data%silst(jrch) = 0.
          sediment_data%clast(jrch) = 0.
          sediment_data%sagst(jrch) = 0.
          sediment_data%lagst(jrch) = 0.
          sediment_data%grast(jrch) = 0.
        end if
        ! Bank erosion
        output_data%rchdy(55, jrch) = bnkrte
        ! Channel Degredation
        output_data%rchdy(56, jrch) = degrte
        ! Channel Deposition (Only new deposits during the current time step)
        if (sediment_data%depch(jrch) >= sediment_data%depprch(jrch)) then
          output_data%rchdy(57, jrch) = sediment_data%depch(jrch) - sediment_data%depprch(jrch)
        else
          output_data%rchdy(57, jrch) = 0.
        end if
        ! Floodplain Deposition (Only new deposits during the current time step)
        if (sediment_data%depfp(jrch) >= sediment_data%depprfp(jrch)) then
          output_data%rchdy(58, jrch) = sediment_data%depfp(jrch) - sediment_data%depprfp(jrch)
        else
          output_data%rchdy(58, jrch) = 0.
        end if
        ! Total suspended sediments (only silt and clay)
        output_data%rchdy(59, jrch) = (sediment_data%rch_sil + sediment_data%rch_cla)/hydrology_data%rtwtr * 1.e6

        ! Deposition during the previous time step
        sediment_data%depprch(jrch) = sediment_data%depch(jrch)  ! Channel
        sediment_data%depprfp(jrch) = sediment_data%depfp(jrch)  ! Flood plain

        ! Organic nitrogen and Organic Phosphorus contribution from channel erosion
        ! Only bank erosion is assumed to contribute to channel erosion
        nitrogen_data%ch_orgn(jrch) = bnkrte * nitrogen_data%ch_onco(jrch) / 1000.
        phosphorus_data%ch_orgp(jrch) = bnkrte * phosphorus_data%ch_opco(jrch) / 1000.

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

        sediment_data%sedst(jrch) = sedin
        sediment_data%sanst(jrch) = sanin
        sediment_data%silst(jrch) = silin
        sediment_data%clast(jrch) = clain
        sediment_data%sagst(jrch) = sagin
        sediment_data%lagst(jrch) = lagin
        sediment_data%grast(jrch) = grain

      end if  ! End of qdin > 0.01 loop

    end if  ! End of rtwtr and rchdep > 0 loop

    return
  end subroutine rtsed_yangsand
end module swat_rtsed_yangsand_kernel
