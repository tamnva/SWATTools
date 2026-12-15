module swat_bmp_sand_filter_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_bmp_sed_pond_kernel, only: pipeflow
  use swat_log_normal_kernel, only: log_normal
  use parm, only: conservation_data, control_data, topology_data, water_flux_data, weather_data
  implicit none
  private
  public :: bmp_sand_filter
contains

  subroutine bmp_sand_filter(kk, flw, sed)

    !> @brief This subroutine routes water and sediment through sand filters in the subbasin
    !!
    !! @param[in] topology_data%hru_sub(:)
    !!     subbasin in which HRU/reach is located
    !! @param[in] i_mo
    !!     current month of simulation
    !! @param[out] sediment_data%pnd_sed(:)
    !!     ratio of sediment to water in pond (units: kg/L)
    !! @par Local definitions
    !! - sb: subbasin or reach number
    !! - kk: filter id number in the subbasin
    !! @par Called routines
    !! - Intrinsic: Min
    !! - SWAT: pipeflow coded in bmp_sed_pond.f90
    !!

    implicit none

    ! Input variables
    integer(int64), intent(in) :: kk

    ! In out variables
    real(real64), dimension(4, 0:control_data%nstep), intent(inout) :: flw, sed

    ! Local variables
    integer(int64) :: sb, ii
    real(real64) :: tsa, ffsa, vfiltr, mxvol, pdia, ksat, por, dp, dc, pden, alp, &
      wetfsh, whd, sub_ha, dt, qcms, effct, effl, effg, effbr, vpipe, phead, hpnd, &
      tmpw, qloss, fsat, qpipe, mu, splw, hweir, tst, kb, qintns, qq, &
      qfiltr, sloss, spndconc, sedpnd, qpndi, qpnde, sedrmeff, sed_removed, &
      sedconc, qevap, hrd, qrchg
    real(real64), dimension(:) :: qpnd(0:control_data%nstep), qsw(0:control_data%nstep), qin(0:control_data%nstep), &
      qout(0:control_data%nstep), fc(0:control_data%nstep), f(0:control_data%nstep)
    real(real64) :: sedoutc

    sb = topology_data%inum1
    sub_ha = topology_data%da_ha * topology_data%sub_fr(sb)
    dt = dfloat(control_data%idt) / 60.  ! Time interval in hours
    qin = 0.; qout = 0.;qevap=0
    flw(2, :) = 0.; sed(2, :) = 0.;f=0; qrchg = 0
    qpnd = 0.; qsw = 0.; qpndi = 0.; qpnde = 0.; fc = 0.;qfiltr = 0.
    kb = 1.38e-16  ! Boltzmann constant, g-cm^2/s^2-K

    ! Initialize parameters, coefficients, etc
    tsa = conservation_data%ft_sa(sb, kk)  ! Total surface area of filter (m^2)
    if (tsa>sub_ha*10000.*0.5) tsa = sub_ha*10000.*0.5  ! Sandfilter should be smaller than 0.5 times the subbasin area
    ffsa = conservation_data%ft_fsa(sb, kk)  ! Fraction of infiltration bed in the filtration basin (m2/m2)
    mxvol = conservation_data%ft_h(sb, kk) / 1000. * tsa  ! Max. capacity of the basin (m^3)
    pdia = conservation_data%ft_pd(sb, kk)  ! Outflow orifice pipe diameter (mm)
    splw = conservation_data%ft_bpw(sb, kk)  ! Spillway overflow weir width (m)
    ksat = conservation_data%ft_k(sb, kk)  ! Saturated hydraulic conductivity (mm/hr)
    por = conservation_data%ft_por(sb, kk)  ! Filter porosity
    dp = conservation_data%ft_dp(sb, kk) / 10.  ! Median diameter of TSS particle (cm)
    dc = conservation_data%ft_dc(sb, kk) / 10.  ! Median diameter of filter media (cm)
    pden = conservation_data%tss_den(sb, kk)  ! Density of tss particle (g/cm3)
    alp = conservation_data%ft_alp(sb, kk)  ! Filter attachment efficiency (0-1)
    vfiltr = conservation_data%ft_dep(sb, kk) / 1000. * tsa * ffsa * por  ! Actual volume of filter column (m^3)

    ! Wetting front suction head (mm)
    wetfsh = 10. * exp(6.5309 - 7.32561 * por + 3.809479 * por ** 2 - &
      0.049837 * por * 100. + 0.001608 * por ** 2 * 100. ** 2 - &
      0.000799 * 100. ** 2 * por)

    ! Get initial values from previous day
    qpnd(0) = conservation_data%ft_qpnd(sb, kk)
    qsw(0) = conservation_data%ft_qsw(sb, kk)
    qin(0) = conservation_data%ft_qin(sb, kk)
    qout(0) = conservation_data%ft_qout(sb, kk)
    sedpnd = conservation_data%ft_sedpnd(sb, kk)
    fc(0) = conservation_data%ft_fc(sb, kk)

    do ii=1, control_data%nstep
      qloss = 0.

      qin(ii) = flw(1, ii) * 10. * (sub_ha - tsa / 10000.) + &
        weather_data%precipdt(ii) * tsa / 1000.  ! M^3
      qout(ii) = qout(ii-1)
      if (qin(ii)>0.5) then
        qin(ii)=qin(ii)
      end if

      if (qin(ii)<0.001.and.qpnd(ii-1)<0.001) then

        if (qsw(ii-1)<0.001) then
          ! No flow
          qout(ii) = 0.
          qloss = 0.
        else
          qout(ii) = ksat * dt * qsw(ii-1) / vfiltr / 1000.* tsa &
            * ffsa  ! M^3

          ! Outflow control
          if (conservation_data%sf_ptp(sb, kk)==1) then
            phead = (qsw(ii-1)/(tsa*ffsa)/por) * 1000.  ! Mm
            qpipe = pipeflow(pdia, phead) * dt *3600.  ! M^3

            ! Recalculate water balance if orifice pipe limits outflow
            if (qout(ii) > qpipe) qout(ii) = qpipe
          end if

          qsw(ii) = max(0., qsw(ii - 1) - qout(ii))  ! M^3
        end if

      else
        qpnd(ii) = qpnd(ii-1) + qin(ii)  ! M^3
        hpnd = qpnd(ii) / tsa * 1000.  ! Ponding depth on the filter surface, mm

        ! Spillway overflow
        if (hpnd > conservation_data%ft_h(sb, kk)) then
          qloss = max(0., qpnd(ii) - mxvol)  ! Weir outflow
          hpnd = conservation_data%ft_h(sb, kk)
          qpnd(ii) = max(0., qpnd(ii) - qloss)
        end if
        qpndi = qpnd(ii) + qsw(ii-1)

        ! Estimate unsaturated filter flow
        if (qsw(ii-1)<0.99*vfiltr) then

          if (qpnd(ii)>0) then
            whd = (wetfsh + hpnd)
            tst = ksat
            do  ! Green and ampt infiltration
              fc(ii) = fc(ii - 1) + ksat * dt + whd * log((tst + whd) &
                / (fc(ii - 1) + whd))
              if (abs(fc(ii) - tst) < 0.001) then
                exit
              else
                tst = fc(ii)
              end if
            end do

            ! Infiltration rate
            f(ii) = ksat * (1 + whd / fc(ii))  ! Mm/hr

            ! Water infiltrated, m^3
            qfiltr = f(ii) * dt / 1000. * tsa * ffsa

            ! Infiltration limited by the total available water
            if (qfiltr > qpnd(ii)) then
              qfiltr = qpnd(ii)
              qpnd(ii) = 0.
            else
              qpnd(ii) = qpnd(ii) - qfiltr
            end if
            hpnd = qpnd(ii) / tsa * 1000.  ! Mm

            ! Update soil water
            qsw(ii) = qsw(ii-1) + qfiltr

          else
            f(ii) = 0.
            qfiltr = 0.
          end if

          ! Soil water no more than saturation
          if (qsw(ii) > vfiltr) then
            hrd = qsw(ii) / vfiltr
            qout(ii) = ksat * hrd * dt / 1000. * tsa * ffsa  ! M3
            qsw(ii) = qsw(ii) - qout(ii)
            qpnd(ii) = qpndi - qsw(ii) - qout(ii)
          else
            if (qpnd(ii)>=qpnd(ii-1).and.qout(ii-1)<0.001) then
              ! Rising hydrograph, no outflow
              qout(ii) = 0.
            else
              ! Receding or continuing hydrograph
              qout(ii) = ksat * qsw(ii) / vfiltr * dt / 1000. &
                * tsa * ffsa  ! M3
              if (qout(ii)>qout(ii-1)) qout(ii) = qout(ii-1)
              qsw(ii) = qsw(ii) - qout(ii)
            end if
          end if

        else

          ! Darcy flow when saturated
          qfiltr = ksat * (hpnd + conservation_data%ft_dep(sb, kk)) / &
            conservation_data%ft_dep(sb, kk) * dt / 1000. * tsa * ffsa
          qout(ii) = qfiltr
          qpnd(ii) = qpnd(ii) - qfiltr

          if (qpnd(ii)<0) then
            qpnd(ii) = 0.
            qsw(ii) = qsw(ii-1)+qin(ii)+qpnd(ii-1)-qfiltr
            qfiltr = qin(ii) + qpnd(ii-1)
          else
            qsw(ii) = vfiltr
            qfiltr = qout(ii)
          end if
        end if

        ! Evapotranspiration loss
        qevap = tsa * water_flux_data%sub_etday(sb) / 1000. / 1440. * control_data%idt  ! M^3
        if (qevap<1e-6) qevap = 0.
        qpnd(ii) = qpnd(ii) - qevap
        if (qpnd(ii)<0) then
          qpnd(ii) = 0.
          qevap = 0.
        end if

        ! Check if orifice pipe limits outflow in case outflow control exists
        if (conservation_data%sf_ptp(sb, kk)==1) then
          phead = (qsw(ii)/(tsa*ffsa)/por + qpnd(ii)/tsa) * 1000.  ! Mm
          qpipe = pipeflow(pdia, phead) * dt *3600.  ! M^3

          ! Recalculate water balance if orifice pipe limits outflow
          if (qout(ii) > qpipe) then
            qout(ii) = qpipe  ! M^3
            if (qout(ii)<qin(ii)+qpnd(ii-1)+qsw(ii-1)) then
              if (qout(ii)<qin(ii)+qpnd(ii-1)) then
                qfiltr = qout(ii)
              else
                qfiltr = qin(ii) + qpnd(ii-1)
              end if
              qsw(ii) = qsw(ii-1) + qfiltr - qout(ii)
              qpnd(ii) = qin(ii) + qpnd(ii-1) - qfiltr
            else
              qout(ii) = qin(ii) + qpnd(ii-1) + qsw(ii-1)
              qfiltr = qin(ii) + qpnd(ii-1)
              qsw(ii) = 0.
              qpnd(ii) = 0.
            end if

            qloss = max(0., qpnd(ii) - mxvol)
            qpnd(ii) = max(0., qpnd(ii) - qloss)
          end if

        end if
        qpnde = qpnd(ii) + qsw(ii)

      end if

      ! No outlet control: all the infiltration water is added to shallow aquifer recharge for next day\
      if (conservation_data%sf_ptp(sb, kk)==0) then
        conservation_data%bmp_recharge(sb) = conservation_data%bmp_recharge(sb) &
          + qout(ii) / (sub_ha*10000.- tsa) *1000.
        qrchg = qout(ii)
        qout(ii) = 0.  ! Effluent from the filter unit (through-flow+overflow), normalized to subbasin area
      end if

      ! Store the flow output
      flw(1, ii) = qin(ii) / (sub_ha *10000. - tsa) * 1000.  ! Mm
      flw(2, ii) = qout(ii) / (sub_ha*10000.- tsa) *1000.  ! Mm
      flw(3, ii) = qloss / (sub_ha *10000. - tsa) * 1000.  ! Mm
      flw(4, ii) = qrchg / (sub_ha *10000. - tsa) * 1000.  ! Mm

      ! --------------------------------------------------------------------------------------
      ! TSS removal
      sloss = 0.; sedrmeff = 0.

      ! Sediment bypass in spillway overflow
      if (qloss>0) then
        if (qin(ii)>0) then
          sedconc = sed(1, ii) / qin(ii)  ! Tons/m3
        else
          sedconc = sedpnd / qpnd(ii)  ! Tons/m3
        end if
        sloss = sedconc * qloss  ! Tons
        sedpnd = sedpnd + sed(1, ii) - sloss  ! Tons
        sed(3, ii) = sloss

      end if

      if (qpndi>0.001) then
        spndconc = sedpnd / qpndi  ! Tons/m^3
      else
        spndconc = 0.
      end if

      if (qout(ii)<0.001) then
        ! No outflow through filter media
        sed(2, ii) = 0.
      else
        if (conservation_data%sfsedstdev>0) then
          ! Calculate sediment yield using effluent probability method
          call log_normal(conservation_data%sfsedmean, conservation_data%sfsedstdev, sedoutc)
          sed(2, ii) = sedoutc * qout(ii) / 1.e6  ! Tons
          sed(2, ii) = max(0., sed(2, ii))
        else
          ! Calculate sediment filtration and yield using Yao et al. (1971)
          ! Water temperature, C
          tmpw = weather_data%sub_hhwtmp(sb, ii)
          ! Water viscosity (g/cm-s) using 3rd order polynomial interpolation
          mu = -3.e-6 * tmpw ** 3 + 0.0006 * tmpw ** 2 - &
            0.0469 * tmpw + 1.7517
          mu = mu * 1.e-2

          ! Filter flow, cm/s
          qcms = qout(ii) / (tsa * ffsa) * 100. / dt / 3600.

          if (qcms > 0.001) then
            ! Sedimentation efficiency
            effg = (pden - 1) * 981 * dp ** 2 / (18 * mu * qcms)
            if (effg<0.001) effg = 0.001
            ! Brownian motion efficiency
            effbr = 0.905 * (kb * (tmpw+273.) / (mu * dp * dc * &
              qcms)) ** 0.6667
          else
            effg = 0.999
            effbr = 0.999
          end if

          ! Interception efficiency
          effl = 1.5 * (dp / dc) ** 2

          if (effl > 0.999) effl = 0.99
          if (effg > 0.999) effg = 0.99
          if (effbr > 0.999) effbr = 0.99

          ! Contact efficiency
          effct = effl + effg + effbr
          if (effct > 0.999) effct = 0.99

          ! Sediment removal efficiency
          sedrmeff = 1. - exp(-1.5 * (1. - por) * alp * effct * &
            conservation_data%ft_dep(sb, kk) / conservation_data%ft_dc(sb, kk))
          ! Sediment removed during the time step, tons
          sed_removed =  spndconc * qout(ii) * sedrmeff
          sed(2, ii) = sed_removed

        end if
        sedpnd = max(0., sedpnd - sed(2, ii))  ! Tons

        ! Write cumulative amount of sediment removed
        conservation_data%ft_sed_cumul(sb, kk) = conservation_data%ft_sed_cumul(sb, kk) + sed_removed  ! Tons
      end if

    end do

    ! Store end-of-day values for next day
    conservation_data%ft_qpnd(sb, kk) = qpnd(control_data%nstep)
    conservation_data%ft_qsw(sb, kk) = qsw(control_data%nstep)
    conservation_data%ft_qin(sb, kk) = qin(control_data%nstep)
    conservation_data%ft_qout(sb, kk) = qout(control_data%nstep)
    conservation_data%ft_sedpnd(sb, kk) = sedpnd
    conservation_data%ft_fc(sb, kk) = fc(control_data%nstep)

    return
  end subroutine bmp_sand_filter
end module swat_bmp_sand_filter_kernel
