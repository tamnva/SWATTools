module swat_bmp_sed_pond_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: conservation_data, control_data, topology_data, water_flux_data, weather_data
  implicit none
  private
  public :: bmp_sed_pond
  public :: pipeflow
contains

  subroutine bmp_sed_pond(kk, flw, sed)

    !> @brief This subroutine routes water and sediment through a sedimentation pond in the subbasin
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
    !!

    implicit none

    ! Input variables
    integer(int64), intent(in) :: kk

    ! In out variables
    real(real64), dimension(4, 0:control_data%nstep), intent(inout) :: flw, sed

    ! Local variables
    integer(int64) :: sb, ii
    real(real64) :: tsa, mxvol, pdia, ksat, dp, sub_ha, mxh, hweir, phead
    real(real64) :: qin, qout, qpnd, qpndi, sweir, spndconc, sedpnde, sedpndi, hpnd
    real(real64) :: qweir, qtrns, qpipe, splw, sedconcweir, td, ksed, qevap

    sb = topology_data%inum1
    sub_ha = topology_data%da_ha * topology_data%sub_fr(sb)
    qin = 0.; qout = 0.; sedpndi = 0.; sedpnde = 0.
    flw(2, :) = 0.; sed(2, :) = 0.

    ! Initialize parameters, coefficients, etc
    tsa = conservation_data%sp_sa(sb, kk)  ! Total surface area of pond (m^2)
    mxvol = conservation_data%sp_pvol(sb, kk)  ! Max. capacity of the basin (m^3)
    mxh = conservation_data%sp_pvol(sb, kk) / conservation_data%sp_sa(sb, kk)  ! Max. depth of water, m
    splw = conservation_data%sp_bpw(sb, kk)  ! Spillway overflow weir width (m)
    pdia = conservation_data%sp_pd(sb, kk)  ! Outflow orifice pipe diameter (mm)
    ksat = conservation_data%sp_k(sb, kk)  ! Saturated hydraulic conductivity (mm/hr)
    dp = conservation_data%sp_dp(sb, kk) * 1000.  ! Median particle size of TSS, micrometer

    ! Get initial values from previous day
    qpnd = conservation_data%sp_qi(sb, kk)  ! M^3
    spndconc = conservation_data%sp_sedi(sb, kk)
    qevap = 0

    do ii=1, control_data%nstep
      qweir = 0.; qtrns = 0.; qpipe = 0.
      qin = flw(1, ii) * 10. * (sub_ha - tsa / 10000.) + &
        weather_data%precipdt(ii) * tsa / 1000.  ! M^3
      qpndi = qpnd + qin  ! M^3
      hpnd = qpndi / tsa  ! Ponding depth on the filter surface, m

      if (qin<0.001.and.qpndi<0.001) then
        ! No inflow/outflow during this time step
        flw(2, ii) = 0.
      else
        ! Spillway overflow
        if (hpnd > mxh) then
          hweir = max(0., hpnd - mxh)  ! Water depth over weir crest, m
          ! Weir overflow, m^3
          qweir = 3.33 * splw * hweir ** 1.5 * &
            control_data%idt * 60.
          hpnd = max(0., (qpndi - qweir) / tsa)  ! M
          ! Overflow amount is no larger than surplus water above spillway height
          if (qweir>qpndi-mxvol) then
            qweir = max(0., qpndi - mxvol)  ! Weir outflow
            hpnd = mxh
          end if
          qpnd = max(0., qpndi - qweir)
        else
          qpnd = qpndi
        end if

        ! Transmission loss through infiltration
        qtrns = ksat * tsa / 1000./ 60. * control_data%idt
        qpnd = qpnd - qtrns
        conservation_data%bmp_recharge(sb) = conservation_data%bmp_recharge(sb) &
          + qtrns / (sub_ha*10000.- tsa) *1000.

        if (qpnd<0) then
          qpnd = 0.
          qtrns = 0.
        end if

        ! Evapotranspiration loss
        qevap = tsa * water_flux_data%sub_etday(sb) / 1000. / 1440. * control_data%idt  ! M^3
        if (qevap<1e-6) qevap = 0.
        qpnd = qpnd - qevap
        if (qpnd<0) then
          qpnd = 0.
          qevap = 0.
        end if

        ! Outflow through orifice pipe
        hpnd = qpnd / tsa  ! M
        phead = max(0., hpnd * 1000. - pdia / 2.)  ! Mm
        qpipe = pipeflow(pdia, phead) * control_data%idt *60.  ! M^3

        ! Update out flow, m^3
        qout = qpipe
        qpnd = max(0., qpnd - qout)

        ! Outflow normalized to subbasin area, mm
        flw(1, ii) = qin / ((sub_ha - tsa / 10000.) *10.)
        flw(2, ii) = qout / ((sub_ha - tsa / 10000.) *10.)  ! Mm
        flw(3, ii) = qweir / ((sub_ha - tsa / 10000.) *10.)  ! Mm
        flw(4, ii) = qtrns / (sub_ha *10000. - tsa) * 1000.  ! Mm
      end if

      ! ---------------------------------------------------------
      ! TSS removal
      sweir = 0.

      ! Sediment bypass through spillway overflow, tons
      if (qweir>0.001) then
        if (qin>0.001) then
          sedconcweir = sed(1, ii) / qin  ! Tons/m3
        else
          sedconcweir = spndconc  ! Tons/m3
        end if
        sweir = sedconcweir * qweir  ! Tons
        sedpndi = sedpnde + sed(1, ii) - sweir  ! Tons
        spndconc = sedpndi / qpndi  ! Tons/m3
      else

        if (qpndi>0.001) then
          sedpndi = sedpnde + sed(1, ii)  ! Tons
          spndconc = sedpndi / qpndi  ! Tons/m3
        else
          sedpndi = 0
          spndconc = 0
        end if

      end if

      ! Sediment conc at the beginning of the time step
      spndconc = spndconc * 1.e6  ! Mg/l

      ! Estimate TSS removal due to sedimentation
      if (spndconc>conservation_data%sp_sede(sb, kk)) then
        ksed = min(134.8, 41.1 * hpnd ** (-0.999))  ! Decay coefficient, Huber et al. 2006
        td = qpnd / qpipe / control_data%nstep  ! Detention time, day
        spndconc = (spndconc - conservation_data%sp_sede(sb, kk)) * exp(-ksed * td) + &
          conservation_data%sp_sede(sb, kk)
      end if

      ! Sediment coming out of the pond
      sed(2, ii) = spndconc * qpipe * 1.e-6  ! Tons
      sedpnde = spndconc * qpnd * 1.e-6  ! Tons
      sed(3, ii) = sweir

      ! Total sediment removed from the pond, tons
      conservation_data%sp_sed_cumul(sb, kk) = conservation_data%sp_sed_cumul(sb, kk) + sedpndi - sedpnde


    end do

    ! Store end-of-day values for next day
    conservation_data%sp_qi(sb, kk) = qpnd
    conservation_data%sp_sedi(sb, kk) = spndconc

    return
  end subroutine bmp_sed_pond

  ! -------------------------------------------------------------------------------
  function pipeflow(d, h)
    ! This function calculates orifice pipe flow and returns flow rate (m3/s)
    ! Input variables
    real(real64), intent(in) :: d, h

    ! Local variables
    real(real64) :: dia, hdepth, pipeflow, area

    dia = d / 1000.  ! M
    hdepth = h / 1000.  ! M

    area = dia **2 / 4 * 3.14159  ! M2
    pipeflow = 0.6 * area * (19.6 * hdepth) ** 0.5  ! M3/s
  end function pipeflow
end module swat_bmp_sed_pond_kernel
