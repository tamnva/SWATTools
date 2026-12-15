module swat_bmp_ri_pond_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: conservation_data, control_data, topology_data, water_flux_data, weather_data
  implicit none
  private
  public :: bmp_ri_pond
contains

  subroutine bmp_ri_pond(kk, riflw, rised)

    !> @brief This subroutine routes water through a retention irrigation pond in the subbasin
    !!
    !! @param[in,out] flw(:,:)
    !!     stormwater runoff coming in/out of pond at a time step (units: mm)
    !! @param[in] kk
    !!     pond id number in the subbasin
    !! @param[in,out] conservation_data%ri_sed(:)
    !!     total sediment deposited in the pond (units: tons)
    !! @param[in,out] sed(:,:)
    !!     overland flow sediment coming in/out of pond at a time step (units: mm)
    !! @par Local definitions
    !! - sb: subbasin or reach number
    !! - ii: time step
    !! @par Called routines
    !! - Intrinsic: Min
    !!

    implicit none

    ! Input variables
    integer(int64), intent(in) :: kk

    ! In out variables
    real(real64), dimension(4, 0:control_data%nstep), intent(inout) :: riflw, rised

    ! Local variables
    integer(int64) :: sb, ii
    real(real64) :: tsa, mxvol, ksat, sub_ha, mxh
    real(real64) :: qin, qout, qpnd, hpnd, qet
    real(real64) :: qseep, qpump
    real(real64) :: sedconc, sedpndi, sedpnde, ksed, td, sedpump
    real(real64), dimension(0:control_data%nstep) :: inflw, insed, outflw, outsed

    sb = topology_data%inum1
    sub_ha = topology_data%da_ha * topology_data%sub_fr(sb)
    qin = 0.; qout = 0.
    outflw = 0.; outsed = 0.

    ! Initialize parameters, coefficients, etc
    tsa = conservation_data%ri_sa(sb, kk)  ! Total surface area of pond (m^2)
    mxvol = conservation_data%ri_vol(sb, kk)  ! Max. capacity of the basin (m^3)
    mxh = conservation_data%ri_dep(sb, kk)  ! Max. depth of water, m
    ksat = conservation_data%ri_k(sb, kk)  ! Saturated hydraulic conductivity (mm/hr)

    ! Get initial values from previous day
    qpnd = conservation_data%ri_qi(sb, kk)  ! M^3
    sedpnde =  conservation_data%ri_sedi(sb, kk)
    inflw(:) = riflw(1, :)
    insed(:) = rised(1, :)

    do ii=1, control_data%nstep

      qout = 0.

      qin = inflw(ii) * 10. * (sub_ha - tsa / 10000.) + &
        weather_data%precipdt(ii) * tsa / 1000.  ! M^3

      ! Update ponded water volume
      qpnd = qpnd + qin

      ! Bypass flow when pond is full
      if (qpnd>mxvol) then
        qout = qpnd - mxvol  ! M3
        outflw(ii) = qout
        outsed(ii) = insed(ii) * qout / qin  ! Tons
        qpnd = mxvol
      end if

      ! Initial sediment
      sedpndi = sedpnde + insed(ii)
      if (qpnd>0) then
        sedconc = sedpndi / qpnd * 1.e6  ! Mg/l
      else
        sedconc = 0.
      end if

      ! Transmission loss through infiltration
      qseep = ksat * tsa / 1000./ 60. * control_data%idt  ! M^3
      conservation_data%bmp_recharge(sb) = conservation_data%bmp_recharge(sb) &
        + qseep / (sub_ha*10000.- tsa) *1000.

      ! Evapotranspiration loss
      qet = conservation_data%ri_evrsv(sb, kk) * tsa * water_flux_data%pet_day / 1000. / 1440. * control_data%idt  ! M^3

      ! Water pumped for irrigation
      qpump =  max(0., conservation_data%ri_pmpvol(kk, ii))

      ! Mass balance
      qpnd = qpnd - qseep - qet - qpump
      if (qpnd<0) qpnd = 0
      hpnd = qpnd / (mxvol / mxh)

      ! Estimate TSS removal due to sedimentation
      if (sedconc>12.) then  ! Assume 12mg/l as equilibrium concentration, , Huber et al. 2006
        ksed = min(134.8, 41.1 * hpnd ** (-0.999))  ! Decay coefficient, Huber et al. 2006
        td = 1. / control_data%nstep  ! Detention time, day
        sedconc = (sedconc - 12.) * exp(-ksed * td) + 12.
      end if

      ! Sediment pumped
      sedpump = qpump * sedconc / 1.e6  ! Tons

      ! Sediment deposition
      sedpnde = qpnd *sedconc / 1.e6  ! Tons

      conservation_data%ri_sed_cumul(sb, kk) = conservation_data%ri_sed(sb, kk) + sedpndi - sedpnde

      riflw(1, ii) = qin / (sub_ha *10000. - tsa) * 1000.  ! Mm
      riflw(2, ii) = outflw(ii) / (sub_ha *10000. - tsa) * 1000.
      riflw(3, ii) = qpump / (sub_ha *10000. - tsa) * 1000.
      riflw(4, ii) = qseep / (sub_ha *10000. - tsa) * 1000.
      rised(3, :) = sedpump
      rised(2, :) = outsed(:)
    end do

    ! Store end-of-day values for next day
    conservation_data%ri_qi(sb, kk) = qpnd
    conservation_data%ri_qloss(kk, 1) = qet
    conservation_data%ri_qloss(kk, 2) = qseep
    conservation_data%ri_sedi(sb, kk) = sedpnde

    return
  end subroutine bmp_ri_pond
end module swat_bmp_ri_pond_kernel
