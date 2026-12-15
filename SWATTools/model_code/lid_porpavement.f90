module swat_lid_porpavement_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: conservation_data, control_data, hydrology_data, topology_data
  implicit none
  private
  public :: lid_porpavement
contains

  subroutine lid_porpavement(sb, j, k, kk, lid_prec)

    !> @brief Simulate porous pavement processes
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
    !! @param[in] conservation_data%lid_sw_last
    !!     Soil water content of the amended soil layer at the last time step in a day (units: mm/mm
    !!     H2O)
    !! @param[in] lid_drcoef
    !!     Drainage coefficient (ratio of drainage rate to percolation rate)
    !! @param[out] conservation_data%lid_qsurf
    !!     Depth of runoff generated on a LID in a given time interval (units: mm H2O)
    !! @par Local definitions
    !! - dt: Time interval in hours (units: hour)
    !! - lid_qperc: Amount of soil water percolated through the amended soil layer (units: mm H2O)
    !! - lid_cumr: Cumulative amount of rainfall a LID receives in a time interval (units: mm H2O)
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
    !! - lid_qdrain: Amount of rainfall going out of the drainage pipe in a time interval (units: mm
    !! - lid_qdrain: H2O)
    !! - whd: Wetting front suction head (units: mm/mm H2O)
    !! - tst: A temporary variable (cumulative amount of infiltrated water) for the interative
    !! - tst: calculation for solving the Green-Ampt equation (units: mm H2O)
    !! - cvwc: Change in volumetric water content across the wetting front (units: mm/mm H2O)
    !! - lid_usat_ratio: Anisotropic ratio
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
    real(real64) :: lid_ksat, lid_por, lid_fc, lid_wp, lid_wetfsh, whd, &
      tst, cvwc, lid_usat_ratio, lid_qinf, lid_perc, lid_qperc, lid_qdrain, &
      dt, lid_re_sw, lid_adj_ksat, lid_sw, lid_f, lid_cuminf, lid_soldpt, &
      lid_f1, lid_vinf, lid_sw_depth, lid_swe, lid_sw_depth0, &
      lid_qbypass, lid_cumqperc, lid_vol, lid_vdrain, diff
    real(real64) :: lid_cumr, lid_drcoef, lid_hydeff, rto, curp

    rto = 0.5
    lid_ksat = conservation_data%pv_ksat(sb, kk)
    lid_por = conservation_data%pv_grvpor(sb, kk)
    lid_fc = conservation_data%pv_fc(sb, kk)
    lid_wp = conservation_data%pv_wp(sb, kk)
    lid_soldpt = conservation_data%pv_grvdep(sb, kk)  ! Mm
    lid_drcoef = conservation_data%pv_drcoef(sb, kk)
    lid_vol = conservation_data%pv_grvdep(sb, kk) * conservation_data%pv_grvpor(sb, kk)  ! Mm
    lid_hydeff = conservation_data%pv_hydeff(sb, kk)

    dt = dfloat(control_data%idt) / 60.

    ! Initialize parameters and coefficients
    lid_sw = conservation_data%lid_sw_last(j, 4)
    lid_f = conservation_data%lid_f_last(j, 4)
    lid_cuminf = conservation_data%lid_cuminf_last(j, 4)
    lid_cumr = conservation_data%lid_cumr_last(j, 4)
    lid_cumqperc = conservation_data%lid_cumqperc_last(j, 4)

    ! Update soil water content in the porus media of the pavement
    lid_sw = lid_sw + lid_prec / lid_soldpt
    lid_sw_depth = lid_sw * lid_soldpt  ! Mm
    lid_sw_depth0 = lid_sw_depth

    if (lid_sw_depth > lid_vol) then
      lid_qbypass = lid_sw_depth - lid_vol  ! Mm HRU area normalized
      lid_sw_depth = lid_vol
      lid_sw = conservation_data%pv_grvpor(sb, kk)
    else
      lid_qbypass = 0.
    end if
    lid_cumr = lid_cumr + lid_prec - lid_qbypass  ! Mm on the pavement
    lid_qbypass = lid_qbypass * conservation_data%lid_farea(j, 4) * conservation_data%fcimp(conservation_data%urblu(j))  ! Mm HRU area normalized

    if (lid_sw > lid_wp) then

      whd = hydrology_data%wfsh(j) + lid_sw_depth
      lid_adj_ksat = (56.82 * lid_ksat ** 0.286) &
        / (1. + 0.051 * exp(0.062 * hydrology_data%cnday(j))) - 2.
      if (lid_adj_ksat <= 0.) lid_adj_ksat = 0.001
      lid_re_sw = max(0., (lid_sw - lid_wp)/(lid_por - lid_wp))
      lid_re_sw = min(0.99, lid_re_sw)
      lid_usat_ratio = (lid_re_sw**conservation_data%lid_vgcl) * ((1-(1-lid_re_sw &
        **(conservation_data%lid_vgcl/conservation_data%lid_vgcm))**conservation_data%lid_vgcm)**2)

      cvwc = (1 - (lid_sw-lid_wp)/lid_fc)*(0.95*lid_por)
      if (cvwc < 0) cvwc = 0.001*0.95*lid_por
      tst = lid_adj_ksat * dt
      do
        lid_f1 = 0.
        lid_f1 = conservation_data%lid_cuminf_last(j, 4) + lid_adj_ksat * dt &
          + whd * cvwc * log((tst + whd * cvwc) / &
          (conservation_data%lid_cuminf_last(j, 4) + whd * cvwc))
        if (abs(lid_f1 - tst) < 0.001) then
          lid_f = lid_adj_ksat * (1 + (whd * cvwc)/lid_f1)
          lid_qinf = lid_f * dt  ! (mm)
          if (lid_qinf > lid_sw_depth) then
            lid_cuminf = conservation_data%lid_cuminf_last(j, 4) + lid_sw_depth
            lid_qinf = lid_sw_depth
          else
            lid_cuminf = conservation_data%lid_cuminf_last(j, 4) + lid_qinf
          end if
          exit
        else
          tst = lid_f1
        end if
      end do
      if (k == control_data%nstep+1) then
        curp = lid_cumr
        lid_cumr = 0
        lid_cuminf = 0
      end if
    else
      if (k == control_data%nstep+1) then
        curp = lid_cumr
        lid_cumr = 0
        lid_cuminf = 0
      else
        lid_cuminf = conservation_data%lid_cuminf_last(j, 4)
      end if
      lid_re_sw = max(0., (lid_sw - lid_wp)/(lid_por - lid_wp))
      lid_usat_ratio = (lid_re_sw**conservation_data%lid_vgcl) * ((1-(1-lid_re_sw &
        **(conservation_data%lid_vgcl/conservation_data%lid_vgcm))**conservation_data%lid_vgcm)**2)
      lid_f = 0.
      lid_qinf = 0.
    end if

    ! Lateral drainage (mm)
    lid_perc = lid_ksat * lid_usat_ratio * lid_hydeff * dt
    lid_qdrain = lid_perc * lid_drcoef  ! Mm

    ! Vertical percolation (mm)
    lid_qperc = lid_qinf

    ! Update  water content in the porous pavement (mm)
    lid_swe = lid_sw - (lid_qperc + lid_qdrain) / lid_soldpt
    if (lid_swe < lid_wp) then
      if (lid_qperc + lid_qdrain>0) then
        rto = lid_qdrain / (lid_qperc + lid_qdrain)
      end if

      lid_qdrain = max(0., (lid_sw-lid_wp) * lid_soldpt * rto)
      lid_qperc = max(0., (lid_sw-lid_wp)*lid_soldpt*(1.-rto))
    end if
    lid_sw = lid_sw - (lid_qperc + lid_qdrain) / lid_soldpt
    if (lid_sw > lid_por) lid_sw = lid_por
    lid_sw_depth = lid_sw * lid_soldpt  ! Mm

    ! Mass balance
    diff = (lid_sw_depth0-lid_sw_depth-lid_qperc-lid_qdrain) &
      * conservation_data%lid_farea(j, 4) * conservation_data%fcimp(conservation_data%urblu(j)) - lid_qbypass  ! Mm

    lid_cumqperc = lid_cumqperc + lid_qperc
    lid_vdrain = lid_qdrain * conservation_data%lid_farea(j, 4) * conservation_data%fcimp(conservation_data%urblu(j)) &
      * topology_data%hru_ha(j) * 10.  ! M3

    ! Total discharge volume normalized to the entire HRU (mm)
    conservation_data%lid_qsurf(j, 4) = lid_qbypass + lid_vdrain / ( topology_data%hru_ha(j) * 10.)


    if (k == control_data%nstep+1) then
      conservation_data%lid_sw_add(j, 4) = lid_cumqperc * conservation_data%lid_farea(j, 4) &
        * conservation_data%fcimp(conservation_data%urblu(j))  ! Mm normalized by HRU's area
      lid_cumqperc = 0.
    end if
    conservation_data%lid_str_curday(j, 4) = max(0., diff*topology_data%hru_ha(j) * 10.)  ! M3
    conservation_data%lid_sw_last(j, 4) = lid_sw
    conservation_data%lid_cumr_last(j, 4) = lid_cumr
    conservation_data%lid_cuminf_last(j, 4) = lid_cuminf
    conservation_data%lid_f_last(j, 4) = lid_f
    conservation_data%lid_cumqperc_last(j, 4) = lid_cumqperc
    conservation_data%lid_qsurf_curday(j, 4) = conservation_data%lid_qsurf_curday(j, 4)+conservation_data%lid_qsurf(j, 4)
    return
  end subroutine lid_porpavement
end module swat_lid_porpavement_kernel
