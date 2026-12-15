module swat_lid_raingarden_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_etpot_kernel, only: etpot
  use parm, only: conservation_data, control_data, hydrology_data, topology_data, water_flux_data
  implicit none
  private
  public :: lid_raingarden
contains

  subroutine lid_raingarden(sb, j, k, kk, lid_prec)

    !> @brief Simulate rain garden processes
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
    !! @param[in] Cumulative amount of rainfall a LID receives in a time interval_last
    !!     Cumulative amount of excess rainfall at the last time step in a day (units: mm H2O)
    !! @param[in] conservation_data%lid_sw_last
    !!     Soil water content of the amended soil layer at the last time step in a day (units: mm/mm
    !!     H2O)
    !! @param[in] lid_pet
    !!     Amount of potential evapotranspiration in a time interval (units: mm)
    !! @param[in] lid_oheight
    !!     Height of the bottom of an orifice pipe from the rain garden soil surface (units: m)
    !! @param[in] lid_odia
    !!     Diameter of the orifice pipe (units: m)
    !! @param[in] lid_vol
    !!     Volume of the rain garden storage (units: m3)
    !! @param[in] lid_barea
    !!     Bottom area of the rain garden storage (units: m2)
    !! @param[in] lid_sarea
    !!     Surface area of the rain garden storage (units: m2)
    !! @param[in] plen
    !!     Length of the orifice pipe (units: m)
    !! @param[in] mann
    !!     Manning's coefficient (units: m1/3)
    !! @param[in] mloss
    !!     Minor loss coefficient
    !! @param[in] coeff_C
    !!     Discharge coefficient
    !! @param[in] pipe_slp
    !!     Slope of the orifice pipe
    !! @param[out] conservation_data%lid_qsurf
    !!     Depth of runoff generated on a LID in a given time interval (units: mm H2O)
    !! @par Local definitions
    !! - dt: Time interval in hours (units: hour)
    !! - lid_perc: Amount of soil water percolated through the amended soil layer (units: mm H2O)
    !! - lid_cumr: Cumulative amount of rainfall a LID receives in a time interval (units: mm H2O)
    !! - Cumulative amount of rainfall a LID receives in a time interval: Cumulative amount of
    !! - Cumulative amount of rainfall a LID receives in a time interval: excess rainfall at a time
    !! - Cumulative amount of rainfall a LID receives in a time interval: step in a day (units: mm
    !! - Cumulative amount of rainfall a LID receives in a time interval: H2O)
    !! - lid_re_sw: Relative soil water content of the amended soil layer considering its porosity
    !! - lid_re_sw: and wilting point
    !! - lid_adj_ksat: Adjusted saturated hydraulic conductivity of the amended soil layer (units:
    !! - lid_adj_ksat: mm/hr)
    !! - lid_et: Amount of soil water evapotranspirated into the air in a time interval (units: mm
    !! - lid_et: H2O)
    !! - lid_vet: Volume of soil water evapotranspirated into the air in a time interval (units: m3
    !! - lid_vet: H2O)
    !! - lid_pet: Volume of soil water evapotranspirated into the air at the potential
    !! - lid_pet: evapotranspiration rate in a time interval (units: m3 H2O)
    !! - lid_sw: Soil water content of the amended soil layer at a time step (units: mm/mm H2O)
    !! - lid_f: Potential infiltration rate at a time step (units: mm/hr)
    !! - lid_cumf: Cumulative amount of water infiltrated into the amended soil layer at a time step
    !! - lid_cumf: (units: mm H2O)
    !! - lid_qinf: Amount of rainfall infiltrated into the amended soil layer in a time interval
    !! - lid_qinf: Lid_vinf (units: mm H2O)
    !! - lid_qseep: Amount of rainfall seeped out of the amended soil layer in a time interval
    !! - lid_qseep: (units: mm H2O)
    !! - whd: Wetting front suction head (units: mm/mm H2O)
    !! - tst: A temporary variable (cumulative amount of infiltrated water) for the interative
    !! - tst: calculation for solving the Green-Ampt equation (units: mm H2O)
    !! - cvwc: Change in volumetric water content across the wetting front (units: mm/mm H2O)
    !! - lid_usat_ratio: Anisotropic ratio
    !! - lid_hydeff: Hydraulic efficiency factor (considering clogging up and anisotropy ratio)
    !! - lid_f1: Potential amount of water that can be infiltrated into the amended soil layer at a
    !! - lid_f1: time step (units: mm H2O)
    !! - lid_str: Volume of stored water in the rain garden storage (units: m3)
    !! - lid_str_depth: Depth of stored water in the rain garden storage (units: m)
    !! - lid_odepth: Depth of water discharging through an orifice (units: mm)
    !! - lid_vorifice: Volume of water discharging through the orifice (units: m3)
    !! - lid_qbypass: Volume of water bypassinig the raingarden (units: m3)
    !! - lid_bypass: Depth of water bypassinig the raingarden (units: mm H2O)
    !! - lid_qorifice: Discharge rate of the orifice flow (units: cms)
    !! - lid_dorifice: Depth of water discharging through the orifice (units: mm)
    !! - lid_ostr: Volume of water stored below the orifice bottom (units: m3)
    !! - parea: Crossectional area of flow discharging through the orifice pipe (partially filled
    !! - parea: pipe) (units: ft2)
    !! - rh: Intermediate variable for orifice discharge calculation
    !! - kf: Intermediate variable for orifice discharge calculation
    !! - hdep_ratio: Fraction of the depth of water discharging through the orifice to the
    !! - hdep_ratio: crossectional area of the orifice pipe
    !! - n_partial: Intermediate variable for orifice discharge calculation
    !! - mann_n: Manning's coefficient for partially filled flow in the orifice pipe (units: m1/3)
    !! - prad_ft: Intermediate variable for orifice discharge calculation
    !! - hdep_ft: Intermediate variable for orifice discharge calculation
    !! - cangle: Intermediate variable for orifice discharge calculation
    !! - carea_ft2: Intermediate variable for orifice discharge calculation
    !! - wperi_ft: Intermediate variable for orifice discharge calculation
    !! - hyd_rad_ft: Intermediate variable for orifice discharge calculation
    !! @par Called routines
    !! - None
    !!

    implicit none

    ! Input variables
    integer(int64), intent(in) :: sb, j, k, kk
    real(real64), intent(in) :: lid_prec

    ! Local variables
    real(real64) :: lid_ksat, lid_por, lid_fc, lid_wp, lid_wetfsh, whd, &
      tst, cvwc, lid_usat_ratio, lid_qinf, lid_perc, lid_qperc, dt, &
      lid_re_sw, lid_adj_ksat, lid_sw, lid_f, lid_cuminf, lid_soldpt, &
      lid_f1, lid_str, lid_vinf, lid_str_depth, lid_vet, &
      lid_vorifice, lid_qbypass, lid_bypass, lid_pet, lid_cumqperc, &
      lid_vpet, lid_odepth, lid_vol, lid_oheight, lid_odia, lid_qorifice, &
      lid_dorifice, lid_ostr
    real(real64) :: lid_cumr, lid_et, lid_etcoef, lid_barea, &
      lid_sarea, plen, mann, mloss, coeff_c, pipe_slp, parea, rh, kf, &
      hdep_ratio, n_partial, mann_n, prad_ft, hdep_ft, cangle, carea_ft2, &
      wperi_ft, hyd_rad_ft, lid_hydeff

    lid_ksat = conservation_data%rg_ksat(sb, kk)
    lid_por = conservation_data%rg_por(sb, kk)
    lid_fc = conservation_data%rg_fc(sb, kk)
    lid_wp = conservation_data%rg_wp(sb, kk)
    lid_soldpt = conservation_data%rg_soldpt(sb, kk)
    lid_etcoef = conservation_data%rg_etcoef(sb, kk)
    lid_sarea = conservation_data%lid_farea(j, 2) * conservation_data%fcimp(conservation_data%urblu(j)) * &
      topology_data%hru_ha(j) * 10000. * conservation_data%rg_sarea(sb, kk)  ! M2
    lid_barea = conservation_data%lid_farea(j, 2) * conservation_data%fcimp(conservation_data%urblu(j)) * &
      topology_data%hru_ha(j) * 10000. * conservation_data%rg_sarea(sb, kk)
    lid_vol = conservation_data%rg_sth(sb, kk) * lid_sarea
    lid_oheight = conservation_data%rg_oheight(sb, kk) * 1000.
    lid_odia = conservation_data%rg_odia(sb, kk)
    lid_ostr = conservation_data%rg_oheight(sb, kk) * lid_barea
    lid_hydeff = conservation_data%rg_hydeff(sb, kk)

    dt = dfloat(control_data%idt) / 60.

    ! Initialize parameters and coefficients for rain garden modeling
    lid_sw = conservation_data%lid_sw_last(j, 2)
    lid_f = conservation_data%lid_f_last(j, 2)
    lid_cuminf = conservation_data%lid_cuminf_last(j, 2)
    lid_cumr = conservation_data%lid_cumr_last(j, 2)
    lid_str = conservation_data%lid_str_last(j, 2)
    lid_cumqperc = conservation_data%lid_cumqperc_last(j, 2)

    lid_str = lid_str + (lid_prec / 1000.) * &
      (conservation_data%lid_farea(j, 2) * conservation_data%fcimp(conservation_data%urblu(j)) * topology_data%hru_ha(j) * 10000.)

    lid_qbypass = lid_str - lid_vol
    if (lid_qbypass > 0.) lid_str = lid_vol
    if (lid_qbypass < 0.) lid_qbypass = 0.
    lid_bypass = lid_qbypass / (topology_data%hru_ha(j) * 10.)

    lid_str_depth = lid_str / ((lid_sarea + lid_barea)/2) * 1000.

    if (lid_str_depth > 0.) then

      lid_cumr = lid_cumr + lid_prec
      whd = hydrology_data%wfsh(j) + lid_str_depth
      lid_adj_ksat = (56.82 * lid_ksat ** 0.286) &
        / (1. + 0.051 * exp(0.062 * hydrology_data%cnday(j))) - 2.
      if (lid_adj_ksat <= 0.) lid_adj_ksat = 0.001
      lid_re_sw = (lid_sw - lid_wp)/(lid_por - lid_wp)
      lid_usat_ratio = (lid_re_sw**conservation_data%lid_vgcl) * ((1-(1-lid_re_sw &
        **(conservation_data%lid_vgcl/conservation_data%lid_vgcm))**conservation_data%lid_vgcm)**2)
      cvwc = (1 - (lid_sw-lid_wp)/lid_fc)*(0.95*lid_por)
      if (cvwc < 0) cvwc = 0.001*0.95*lid_por
      tst = lid_adj_ksat * dt
      do
        lid_f1 = 0.
        lid_f1 = conservation_data%lid_cuminf_last(j, 2) + lid_adj_ksat * dt &
          + whd * cvwc * log((tst + whd * cvwc) / &
          (conservation_data%lid_cuminf_last(j, 2) + whd * cvwc))
        if (abs(lid_f1 - tst) < 0.001) then
          lid_f = lid_adj_ksat * (1 + (whd * cvwc)/lid_f1)
          lid_qinf = lid_f * dt
          if (lid_qinf > lid_str_depth) then
            lid_cuminf = conservation_data%lid_cuminf_last(j, 2) + lid_str_depth
            lid_qinf = lid_str_depth
          else
            lid_cuminf = conservation_data%lid_cuminf_last(j, 2) + lid_qinf
          end if
          exit
        else
          tst = lid_f1
        end if
      end do
      if (k == control_data%nstep+1) then
        lid_cumr = 0
        lid_cuminf = 0
      else
        lid_cumr = conservation_data%lid_cumr_last(j, 2)
        lid_cuminf = conservation_data%lid_cuminf_last(j, 2)
      end if
    else
      if (k == control_data%nstep+1) then
        lid_cumr = 0
        lid_cuminf = 0
      else
        lid_cumr = conservation_data%lid_cumr_last(j, 2)
        lid_cuminf = conservation_data%lid_cuminf_last(j, 2)
      end if
      lid_re_sw = max(0., (lid_sw - lid_wp)/(lid_por - lid_wp))
      lid_usat_ratio = (lid_re_sw**conservation_data%lid_vgcl) * ((1-(1-lid_re_sw &
        **(conservation_data%lid_vgcl/conservation_data%lid_vgcm))**conservation_data%lid_vgcm)**2)
      lid_f = 0.
      lid_qinf = 0.
    end if

    lid_vinf = lid_qinf / 1000.0 * lid_barea

    ! Amount of water going out through an orifice (mm)
    plen = 5.0  ! M
    mann = 0.012  ! Concrete surface
    mloss = 0.1  ! Minor loss
    coeff_c = 0.611
    pipe_slp = 0.0005
    lid_qorifice = 0.
    if (conservation_data%rg_orifice(sb, kk)==1) then  ! There exists an orifice pipe for drainage
      if (lid_str_depth > lid_oheight) then
        lid_odepth = lid_str_depth - lid_oheight
        if (lid_odepth >= 1.0 * lid_odia) then
          parea = 3.14159 * (3.2808 * lid_odia) ** 2 / 4.  ! Ft^2
          rh = 3.2808 * lid_odia / 4.  ! Ft
          kf = 29. * plen * mann ** 2 / rh ** 1.33
          lid_qorifice = parea * ((64.4 * 3.2808 * lid_odepth) / &
            (1.+ kf + mloss)) ** 0.5  ! Cfs
          lid_qorifice = lid_qorifice / 35.31  ! M3/s
        else
          hdep_ratio = lid_odepth / lid_odia
          if (lid_odepth < 0.5 * lid_odia) then
            if (hdep_ratio <= 0.03) then
              n_partial = 1.0 + hdep_ratio / 0.3
            else if (0.03 < hdep_ratio .and. hdep_ratio <= 0.10) then
              n_partial = 1.1 + (hdep_ratio - 0.03) * 12 / 7
            else if (0.10 < hdep_ratio .and. hdep_ratio <= 0.20) then
              n_partial = 1.22 + (hdep_ratio - 0.1) * 0.6
            else if (0.20 < hdep_ratio .and. hdep_ratio <= 0.30) then
              n_partial = 1.29
            else
              n_partial = 1.29 - (hdep_ratio - 0.3) * 0.2
            end if
            mann_n = mann * n_partial
            prad_ft = lid_odia / 2 * 3.2808  ! Ft
            hdep_ft = lid_odepth * 3.2808  ! Ft
            cangle = 2 * acos((prad_ft - hdep_ft)/prad_ft)
            carea_ft2 = prad_ft ** 2 * (cangle - sin(cangle)) / 2  ! Ft2
            wperi_ft = prad_ft * cangle  ! Ft
            hyd_rad_ft = carea_ft2 / wperi_ft  ! Ft
            lid_qorifice = 1.49 / mann_n * carea_ft2 * pipe_slp ** 0.5 &
              * (hyd_rad_ft ** 2) ** 0.33333  ! Cfs
          else
            n_partial = 1.25 - (hdep_ratio - 0.5) * 0.5
            mann_n = mann * n_partial
            prad_ft = lid_odia / 2 * 3.2808  ! Ft
            hdep_ft = 2 * prad_ft - lid_odepth * 3.2808  ! Ft
            cangle = 2 * acos((prad_ft - hdep_ft)/prad_ft)
            carea_ft2 = 3.14159 * prad_ft ** 2 - prad_ft ** 2 * &
              (cangle - sin(cangle)) / 2  ! Ft2
            wperi_ft = 2 * 3.14159 * prad_ft - prad_ft * cangle  ! Ft
            hyd_rad_ft = carea_ft2 / wperi_ft  ! Ft
            lid_qorifice = 1.49 / mann_n * carea_ft2 * pipe_slp ** 0.5 &
              * (hyd_rad_ft ** 2) ** 0.33333  ! Cfs
            lid_qorifice = lid_qorifice / 35.31  ! M3/s
          end if
        end if
        lid_vorifice = lid_qorifice * dfloat(control_data%idt) * 60  ! M3
      else
        lid_vorifice = 0.
      end if

    else
      lid_vorifice=0.
    end if
    if (lid_vorifice > (lid_str - lid_ostr)) lid_vorifice = &
      lid_str - lid_ostr
    if (lid_vorifice < 0.) lid_vorifice = 0.
    lid_dorifice = lid_vorifice / (topology_data%hru_ha(j) * 10.)  ! Mm

    ! Amount of water seeped out of the amended soil layer (mm)
    lid_perc = lid_ksat * lid_usat_ratio * lid_hydeff
    lid_qperc = lid_perc * dt  ! Convert mm/hr to mm
    lid_cumqperc = lid_cumqperc + lid_qperc
    if (k == control_data%nstep+1) then
      conservation_data%lid_sw_add(j, 2) = lid_cumqperc * conservation_data%lid_farea(j, 2) &
        * conservation_data%fcimp(conservation_data%urblu(j))  ! Mm normalized by HRU's area
      lid_cumqperc = 0.
    end if

    ! Amount of soil water evapotranspirated into the air (mm)
    call etpot()
    lid_et = lid_etcoef * water_flux_data%pet_day / 1440. * dfloat(control_data%idt)
    lid_vet = lid_et / 1000.0 * lid_sarea  ! M3
    lid_pet = water_flux_data%pet_day / 1440. * dfloat(control_data%idt)
    lid_vpet = lid_pet / 1000.0 * lid_sarea  ! M3

    ! Update soil water content of the amended soil layer (mm)
    if (lid_str_depth < 0.1) then
      lid_sw = conservation_data%lid_sw_last(j, 2) + (lid_qinf - lid_qperc - lid_et) / &
        (lid_soldpt * 1000)
    else
      lid_sw = conservation_data%lid_sw_last(j, 2) + (lid_qinf - lid_qperc) / &
        (lid_soldpt * 1000)
    end if
    if (lid_sw < lid_wp) lid_sw = lid_wp
    if (lid_sw > lid_fc) lid_sw = lid_fc

    ! Amount of water that becomes surface runoff (mm)
    conservation_data%lid_qsurf(j, 2) = lid_bypass + lid_dorifice

    ! Update the water storage
    if (lid_str_depth < 0.1) then
      lid_str = lid_str - lid_vinf - lid_vorifice
    else
      lid_str = lid_str - lid_vinf - lid_vorifice - lid_vpet
    end if
    if (lid_str < 0) lid_str = 0.

    conservation_data%lid_str_curday(j, 2) = conservation_data%lid_str_curday(j, 2) &  ! Cumulative water volume stored today, m3
      + max(0., lid_str - conservation_data%lid_str_last(j, 2))

    ! Assign the calculated soil water content of the amended soil layer, accumulated infiltration depth
    conservation_data%lid_sw_last(j, 2) = lid_sw
    conservation_data%lid_cumr_last(j, 2) = lid_cumr
    conservation_data%lid_cuminf_last(j, 2) = lid_cuminf
    conservation_data%lid_f_last(j, 2) = lid_f
    conservation_data%lid_str_last(j, 2) = lid_str
    conservation_data%lid_cumqperc_last(j, 2) = lid_cumqperc
    conservation_data%lid_qsurf_curday(j, 2) = conservation_data%lid_qsurf_curday(j, 2)+conservation_data%lid_qsurf(j, 2)

    return
  end subroutine lid_raingarden
end module swat_lid_raingarden_kernel
