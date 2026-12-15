module swat_lid_greenroof_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_etpot_kernel, only: etpot
  use parm, only: conservation_data, control_data, hydrology_data, topology_data, water_flux_data
  implicit none
  private
  public :: lid_greenroof
contains

  subroutine lid_greenroof(sb, j, k, kk, lid_prec)

    !> @brief Simulate green roof processes
    !!
    !! @param[in] sb
    !!     Subbasin number
    !! @param[in] j
    !!     HRU number
    !! @param[in] k
    !!     Subdaily time index
    !! @param[in] kk
    !!     LID index in *.lid files
    !! @param[in] lid_prec
    !!     Precipitation depth a LID receives in a simulation time interval (units: mm)
    !! @param[in] control_data%idt
    !!     Simulation time interval for sub-daily modeling (units: minutes)
    !! @param[in] ihru
    !!     HRU number
    !! @param[in] control_data%nstep
    !!     Number of time intervals for a day
    !! @param[in] conservation_data%urblu(:)
    !!     Urban land type identification number from urban.dat
    !! @param[in] lid_ksat
    !!     Saturated hydraulic conductivity of the amended soil layer (units: mm/hr)
    !! @param[in] lid_por
    !!     Porosity of the amended soil layer expressed as a fraction of the total volume
    !! @param[in] lid_fc
    !!     Amount of water held in the amended soil layer at the field capacity, expressed as a
    !!     fraction of the total volume (units: mm/mm H2O)
    !! @param[in] lid_wp
    !!     Amount of water held in the amended soil layer at the wilting point, expressed as a
    !!     fraction of the total volume (units: mm/mm H2O)
    !! @param[in] lid_soldpt
    !!     Depth of the amended soil layer (units: m)
    !! @param[in] lid_etcoef
    !!     Evapotranspiration ceofficient
    !! @param[in] conservation_data%lid_vgcl
    !!     van Genuchten equation's coefficient, l
    !! @param[in] conservation_data%lid_vgcm
    !!     van Genuchten equation's coefficient, m
    !! @param[in] conservation_data%lid_cumr_last
    !!     Cumulative amount of rainfall at the last time step in a day (units: mm H2O)
    !! @param[in] conservation_data%lid_cuminf_last
    !!     Cumulative amount of water infiltrated into the amended soil layer at the last time step
    !!     in a day (units: mm H2O)
    !! @param[in] conservation_data%lid_f_last
    !!     Potential infiltration rate of the amended soil layer at the last time step in a day
    !!     (units: mm/mm H2O)
    !! @param[in] conservation_data%lid_excum_last
    !!     Cumulative amount of excess rainfall at the last time step in a day (units: mm H2O)
    !! @param[in] conservation_data%lid_sw_last
    !!     Soil water content of the amended soil layer at the last time step in a day (units: mm/mm
    !!     H2O)
    !! @param[out] conservation_data%lid_qsurf
    !!     Depth of runoff generated on a LID in a given time interval (units: mm H2O)
    !! @par Local definitions
    !! - dt: Time interval in hours (units: hour)
    !! - lid_cumr: Cumulative amount of rainfall a LID receives in a time interval (units: mm H2O)
    !! - lid_excum: Cumulative amount of excess rainfall at a time step in a day (units: mm H2O)
    !! - lid_exinc: Amount of excess rainfall (units: mm H2O)
    !! - lid_re_sw: Relative soil water content of the amended soil layer considering its porosity
    !! - lid_re_sw: and wilting point
    !! - lid_adj_ksat: Adjusted saturated hydraulic conductivity of the amended soil layer (units:
    !! - lid_adj_ksat: mm/hr)
    !! - lid_et: Amount of soil water evapotranspirated into the air in a time interval (units: mm
    !! - lid_et: H2O)
    !! - lid_sw: Soil water content of the amended soil layer at a time step (units: mm/mm H2O)
    !! - lid_f: Potential infiltration rate at a time step (units: mm/hr)
    !! - lid_cumf: Cumulative amount of water infiltrated into the amended soil layer at a time step
    !! - lid_cumf: (units: mm H2O)
    !! - lid_qinf: Amount of rainfall infiltrated into the amended soil layer in a time interval
    !! - lid_qinf: (units: mm H2O)
    !! - lid_qseep: Amount of rainfall seeped out of the amended soil layer in a time interval
    !! - lid_qseep: (units: mm H2O)
    !! - whd: Wetting front suction head (units: mm/mm H2O)
    !! - tst: A temporary variable (cumulative amount of infiltrated water) for the interative
    !! - tst: calculation for solving the Green-Ampt equation (units: mm H2O)
    !! - cvwc: Change in volumetric water content across the wetting front (units: mm/mm H2O)
    !! - lid_usat_ratio: A ratio of unsaturated hydraulic conductivity to saturated hydraulic
    !! - lid_usat_ratio: conductivity
    !! - lid_hydeff: Hydraulic efficiency factor (considering clogging up and anisotropy ratio)
    !! - lid_f1: Potential amount of water that can be infiltrated into the amended soil layer at a
    !! - lid_f1: time step (units: mm H2O)
    !! @par Called routines
    !! - None
    !! - Intrinsic: Log
    !!

    implicit none

    ! Input variables
    integer(int64), intent(in) :: sb, j, k, kk
    real(real64), intent(in) :: lid_prec

    ! Local variables
    real(real64) :: lid_ksat, lid_por, lid_fc, lid_wp, whd, tst, cvwc, &
      lid_usat_ratio, lid_excum, lid_exinc, lid_et, lid_qinf, lid_qseep, dt, &
      lid_re_sw, lid_adj_ksat, lid_sw, lid_f, lid_cuminf, lid_soldpt, lid_f1
    real(real64) :: lid_cumr, lid_etcoef, lid_hydeff

    ! Load input data read from ".lid"
    lid_ksat = conservation_data%gr_ksat(sb, kk)
    lid_por = conservation_data%gr_por(sb, kk)
    lid_fc = conservation_data%gr_fc(sb, kk)
    lid_wp = conservation_data%gr_wp(sb, kk)
    lid_soldpt = conservation_data%gr_soldpt(sb, kk)
    lid_etcoef = conservation_data%gr_etcoef(sb, kk)
    lid_hydeff = conservation_data%gr_hydeff(sb, kk)

    dt = dfloat(control_data%idt) / 60.
    lid_exinc = 0.

    ! Initialize parameters and coefficients for green roof modeling
    lid_sw = conservation_data%lid_sw_last(j, 1)
    lid_f = conservation_data%lid_f_last(j, 1)
    lid_cuminf = conservation_data%lid_cuminf_last(j, 1)
    lid_excum = conservation_data%lid_excum_last(j, 1)
    lid_cumr = conservation_data%lid_cumr_last(j, 1)

    if (lid_prec > 0) then

      lid_cumr = lid_cumr + lid_prec
      whd = hydrology_data%wfsh(j)
      lid_adj_ksat = (56.82 * lid_ksat ** 0.286) &
        / (1. + 0.051 * exp(0.062 * hydrology_data%cnday(j))) - 2.

      if (lid_adj_ksat <= 0.) lid_adj_ksat = 0.001

      lid_re_sw = (lid_sw - lid_wp)/(lid_por - lid_wp)
      lid_usat_ratio = (lid_re_sw**conservation_data%lid_vgcl) * ((1-(1-lid_re_sw &
        **(conservation_data%lid_vgcl/conservation_data%lid_vgcm))**conservation_data%lid_vgcm)**2)
      cvwc = (1 - (lid_sw-lid_wp)/lid_fc)*(0.95*lid_por)
      if (cvwc < 0) cvwc = 0.001*0.95*lid_por
      tst = lid_adj_ksat * dt

      ! Calculate infiltration using the Green-Ampt equation
      do
        lid_f1 = 0.
        lid_f1 = conservation_data%lid_cuminf_last(j, 1) + lid_adj_ksat * dt &
          + whd * cvwc &
          * log((tst + whd * cvwc) / (conservation_data%lid_cuminf_last(j, 1) + whd * &
          cvwc))
        if (abs(lid_f1 - tst) < 0.001) then
          lid_f = lid_adj_ksat * (1 + (whd * cvwc)/lid_f1)
          lid_qinf = lid_f * dt
          if (lid_f > (lid_prec / dt)) then
            lid_cuminf = conservation_data%lid_cuminf_last(j, 1) + lid_prec
            lid_qinf = lid_prec
          else
            lid_cuminf = conservation_data%lid_cuminf_last(j, 1) + lid_qinf
          end if
          lid_excum = lid_cumr - lid_cuminf
          lid_exinc = lid_excum - conservation_data%lid_excum_last(j, 1)
          exit
        else
          tst = lid_f1
        end if
      end do
    else
      if (k == control_data%nstep+1) then
        lid_cumr = 0
        lid_cuminf = 0
        lid_excum = 0
      else
        lid_cumr = conservation_data%lid_cumr_last(j, 1)
        lid_cuminf = conservation_data%lid_cuminf_last(j, 1)
        lid_excum = conservation_data%lid_excum_last(j, 1)
      end if
      lid_f = 0.
      lid_qinf = 0.
      lid_exinc = 0.
      lid_re_sw = max(0., (lid_sw - lid_wp)/(lid_por - lid_wp))
      lid_usat_ratio = (lid_re_sw**conservation_data%lid_vgcl) * ((1-(1-lid_re_sw &
        **(conservation_data%lid_vgcl/conservation_data%lid_vgcm))**conservation_data%lid_vgcm)**2)
    end if

    ! Calculate amount of soil water seeped through the amended soil layer
    lid_qseep = lid_ksat * lid_usat_ratio * lid_hydeff
    lid_qseep = lid_qseep * dt

    ! Calculate amount of soil water evapotranspirated into the air
    call etpot()
    lid_et = lid_etcoef * water_flux_data%pet_day / 1440. * dfloat(control_data%idt)

    ! Update soil water content of the amended soil layer considering infiltration, seepage, and evapotranspiration
    lid_sw = conservation_data%lid_sw_last(j, 1) + (lid_qinf - lid_qseep - lid_et) / &
      (lid_soldpt * 1000)
    if (lid_sw < lid_wp) lid_sw = lid_wp
    if (lid_sw > lid_por) lid_sw = lid_por

    ! Calculate the depth of direct runoff generated in the green roof areas
    conservation_data%lid_qsurf(j, 1) = (lid_exinc + lid_qseep) * conservation_data%lid_farea(j, 1) &
      * conservation_data%fcimp(conservation_data%urblu(j)) * topology_data%hru_ha(j) * 10.  ! M3
    conservation_data%lid_qsurf(j, 1) = conservation_data%lid_qsurf(j, 1) / (10. * topology_data%hru_ha(j))  ! M3 to mm

    conservation_data%lid_sw_last(j, 1) = lid_sw
    conservation_data%lid_cumr_last(j, 1) = lid_cumr
    conservation_data%lid_cuminf_last(j, 1) = lid_cuminf
    conservation_data%lid_f_last(j, 1) = lid_f
    conservation_data%lid_excum_last(j, 1) = lid_excum
    conservation_data%lid_qsurf_curday(j, 1) = conservation_data%lid_qsurf_curday(j, 1) + conservation_data%lid_qsurf(j, 1)
    conservation_data%lid_str_curday(j, 1) = lid_sw * conservation_data%lid_farea(j, 1) * conservation_data%fcimp(conservation_data%urblu(j)) &
      * topology_data%hru_ha(j) * 10.  ! M3

    return
  end subroutine lid_greenroof
end module swat_lid_greenroof_kernel
