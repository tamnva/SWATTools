module swat_bmp_wet_pond_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: conservation_data, control_data, hydrology_data, indices_data, topology_data, &
    & water_flux_data, weather_data
  implicit none
  private
  public :: bmp_wet_pond
  public :: ext_dpth
  public :: pipe_discharge
  public :: wpnd_depth
contains

  subroutine bmp_wet_pond

    !> @brief Run wet pond processes
    !!
    !! @param[in] conservation_data%wtp_evrsv
    !!     detention pond evaporation coefficient
    !! @param[in,out] hydrology_data%hhvaroute(2,:,:)
    !!     water (units: m^3 H2O)
    !! @param[in,out] hydrology_data%hhvaroute(3,:,:)
    !!     sediment or suspended solid load (units: metric tons)
    !! @param[in] indices_data%i_mo
    !!     current month of simulation
    !! @param[in] water_flux_data%sub_subp_dt(:,:)
    !!     precipitation for time step in subbasin (units: mm H2O)
    !! @param[in] wtp_pvol(:
    !!     volume of permanent pool including forebay (units: m^3 H2O)
    !! @par Local definitions
    !! - ii: time step counter
    !! - k: weir stage counter
    !! - titldum: dummy string (units: NA)
    !! @par Called routines
    !! - SWAT: surf_seep,surf_evap,water_depth
    !! - Intrinsic: Log,exp
    !!

    implicit none

    ! Local variables
    integer(int64) :: ii, sb
    real(real64) :: qin, qout, qpnd, sedin, sedout, sedpnd, spndconc
    real(real64) :: rf, imc, pndwdth, seep, evap, rain, seepa, surfa
    real(real64) :: a1, b1, qdepth, hdep_ext, usettle, tmpw, mu, qhyd, dp
    real(real64) :: alpha, beta, vol, hp, tvol, ht, decayexp, qweir, sedweir, coeff_r

    sb = topology_data%inum1
    qout=0.; sedout=0.; qdepth=0.
    dp = conservation_data%wtp_dp(sb) * 0.1  ! Cm

    if (control_data%iyr<conservation_data%wtp_iyr(sb).or.(control_data%iyr==conservation_data%wtp_iyr(sb).and.indices_data%i_mo<conservation_data%wtp_imo(sb))) &
      then
      return
    end if

    ! Estimate Pond Volume using Austin Design Manual if not entered by user
    ! COA Environmental Criteria Manual Chapter 1.6.6 and Table 1-9
    if (conservation_data%wtp_dim(sb)==0) then
      imc = conservation_data%subdr_ickm(topology_data%ihout) / conservation_data%subdr_km(topology_data%ihout)  ! Fraction impervious cover
      rf = 0.5463 * imc ** 2 + 0.328 * imc + 0.0296
      conservation_data%wtp_pvol(sb) = 0.162 * rf * (conservation_data%subdr_km(topology_data%ihout) * 247.11)  ! Ac-feet
      conservation_data%wtp_pvol(sb) = conservation_data%wtp_pvol(sb) * 1233.4  ! M3
      if (conservation_data%wtp_pvol(sb)<3000) conservation_data%wtp_pvol(sb) = 3000.  ! Minimum area 21780ft2 * depth 5ft gives ~3000m3
      conservation_data%wtp_pdepth(sb) = 2.  ! M
      conservation_data%wtp_sdslope(sb) = 4.  ! H:v
      conservation_data%wtp_lenwdth(sb) = 2.  ! L:w
      conservation_data%wtp_pdia(sb) = 0.1524  ! M (=6inch )
      conservation_data%wtp_plen(sb) = 5.  ! M
      conservation_data%wtp_pmann(sb) = 0.012  ! Concrete surface
      conservation_data%wtp_ploss(sb) = 0.1  ! Minor loss

      call ext_dpth(conservation_data%wtp_extdepth(sb))
    end if

    alpha = conservation_data%wtp_lenwdth(sb)
    beta = conservation_data%wtp_sdslope(sb)
    hp = conservation_data%wtp_pdepth(sb)
    vol = conservation_data%wtp_pvol(sb)

    ! Pond width at the bottom
    a1 = 3. * beta * hp * (alpha + 1.)
    b1 = 12. * alpha * (3.* vol / hp - 4.* beta**2 * hp**2)
    pndwdth = (- a1 + sqrt(a1**2 + b1)) / (6.* alpha)  ! M

    ! Surface area of the permanent pool
    surfa = conservation_data%wtp_pvol(sb) / conservation_data%wtp_pdepth(sb)  ! M2,

    ! Pond volume (permanent pool + extended detention
    ht = hp + conservation_data%wtp_extdepth(sb)
    a1 = 2.* beta * ht
    tvol = (alpha * pndwdth **2 + (pndwdth + a1) * (alpha * &
      pndwdth + a1) + (pndwdth * (alpha * pndwdth + a1) + alpha * &
      pndwdth * (pndwdth + a1)) / 2.) * ht / 3.

    ! Get initial values from previous day
    qpnd = conservation_data%wtp_qi(sb)  ! M^3
    sedpnd = conservation_data%wtp_sedi(sb) * qpnd / 1.e6  ! Tons

    ! Iterate for subdaily flow/sediment routing
    do ii=1, control_data%nstep

      qout = 0.; spndconc = 0.
      qin = hydrology_data%hhvaroute(2, topology_data%ihout, ii)  ! M^3
      qpnd =  qin + qpnd  ! M^3
      sedin = hydrology_data%hhvaroute(3, topology_data%ihout, ii)  ! Tons

      ! Overflow to emergency outlet
      if (qpnd>tvol) then
        qweir = qpnd - tvol
        qpnd = tvol
        sedweir = sedin * qweir / qin
        sedpnd = sedpnd + sedin - sedweir
      else
        qweir = 0.
        sedweir = 0.
        sedpnd = sedin + sedpnd  ! Tons
      end if
      if (qpnd>1e-6) then
        spndconc = sedpnd / qpnd * 1.e6  ! Initial sed conc, mg/l
        if (spndconc<conservation_data%wtp_sede(sb)) spndconc = conservation_data%wtp_sede(sb)
      else
        cycle
      end if

      ! Estimate water depth, m
      call wpnd_depth(qpnd, pndwdth, beta, alpha, qdepth)
      hdep_ext = qdepth - hp
      if (hdep_ext<0) hdep_ext = 0.

      ! Calculate outflow
      if (hdep_ext>0.) then
        ! Use stage-discharge relationship if available
        if (conservation_data%wtp_stagdis(sb)==1) then
          select case (conservation_data%wtp_sdtype(sb))
          case(1)  ! 1 is exponential function
            qout = conservation_data%wtp_sdc1(sb) * exp(conservation_data%wtp_sdexp(sb) * qdepth) + &
              conservation_data%wtp_sdintc(sb)
          case(2)  ! 2 is Linear function
            qout = conservation_data%wtp_sdc1(sb) * qdepth + conservation_data%wtp_sdintc(sb)
          case(3)  ! 3 is logarthmic function
            qout = conservation_data%wtp_sdc1(sb) * log(qdepth) + conservation_data%wtp_sdintc(sb)
          case(4)  ! 4 is power function
            qout = conservation_data%wtp_sdc1(sb) * (qdepth**3) + conservation_data%wtp_sdc2(sb) * &
              (qdepth**2) + conservation_data%wtp_sdc3(sb) * qdepth + conservation_data%wtp_sdintc(sb)
          case(5)
            qout = conservation_data%wtp_sdc1(sb) * (qdepth**conservation_data%wtp_sdexp(sb)) + &
              conservation_data%wtp_sdintc(sb)  ! M3/s
          end select
        else
          ! Discharge out of extended detention storage through inverted PVC pipe
          call pipe_discharge(conservation_data%wtp_pdia(sb), conservation_data%wtp_plen(sb), &
            hdep_ext, conservation_data%wtp_pmann(sb), conservation_data%wtp_ploss(sb), qout)  ! M3/s

        end if
        qout = qout * control_data%idt * 60.  ! M3/s ->m^3
        ! No outflow from the permanent pool
        if (qout>qpnd-conservation_data%wtp_pvol(sb)) qout = qpnd - conservation_data%wtp_pvol(sb)
        if (qout<0) qout = 0.
      else
        ! No discharge from the permanent pool
        qout = 0.
      end if

      ! Seepage, evaporation and rainfall
      a1 = conservation_data%wtp_lenwdth(sb)
      b1 = conservation_data%wtp_sdslope(sb) ** 2 + 1.
      seepa = a1 * pndwdth ** 2 + 2. * (a1 + 1) * pndwdth * qdepth * &
        b1 ** 0.5 + 5.64 * qdepth ** 2 * b1 * conservation_data%wtp_sdslope(sb)  ! M2
      b1 = 2.* beta * qdepth  ! Jeong 05/22/14
      surfa = (a1 * pndwdth + b1) * (pndwdth + b1)  ! M2

      seep = conservation_data%wtp_k(sb) / 1000. / 60. * control_data%idt *  seepa  ! M3
      evap = conservation_data%wtp_evrsv(sb) * weather_data%sub_pet(sb) / 1000. * surfa  ! M3
      rain = water_flux_data%sub_subp_dt(sb, ii) / 1000. * surfa  ! M3

      ! Mass balance for flow
      qpnd = qpnd + rain - seep - evap - qout
      if (qpnd<0) qpnd = 0.

      ! ----------------------------------------------------------------------------------
      ! Sediment removal
      tmpw = weather_data%sub_hhwtmp(sb, ii)
      ! Water viscosity (g/cm-s) using 3rd order polynomial interpolation
      mu = -3.e-6 * tmpw ** 3 + 0.0006 * tmpw ** 2 - 0.0469 * &
        tmpw + 1.7517
      mu = mu * 1.e-2
      ! Settling velocity, cm/s
      usettle = 0.7 * 981. / 18. * 1.6 / mu * dp ** 2  ! Ro,s=1.6g/cm3, g=981cm/s
      b1 = 2.* beta * qdepth
      surfa = (a1 * pndwdth + b1) * (pndwdth + b1)  ! M2

      if (qout>0.) then
        ! WERF equation
        qhyd = qout / control_data%idt / 60. / surfa * 100.  ! M3/s / m2 * 100 = cm/s
        coeff_r = (1.+ usettle / &
          (qhyd * conservation_data%wtp_hydeff(sb))) ** (-conservation_data%wtp_hydeff(sb))
        spndconc = spndconc * coeff_r  ! Mg/l
        sedpnd = spndconc * qpnd * 1e-6  ! Tons, amount sediment in the pond at the end of the time step
        ! Sediment conc no less than the minimum value
        if (spndconc<conservation_data%wtp_sede(sb)) spndconc = conservation_data%wtp_sede(sb)
      else
        ! SWAT sediment equation for ponds
        decayexp = exp(-7.667e-3 * control_data%idt / 60. * dp)
        spndconc = (spndconc - conservation_data%wtp_sede(sb)) * decayexp + &
          conservation_data%wtp_sede(sb)
        sedpnd = spndconc * qpnd * 1e-6  ! Tons
      end if

      ! Sediment coming out of the pond
      sedout = spndconc * qout * 1e-6  ! Tons

      qout = qout + qweir
      sedout = sedout + sedweir

      ! Store flow/sediment out of the pond at the subbasin outlet
      hydrology_data%hhvaroute(2, topology_data%ihout, ii) = max(0., qout)
      hydrology_data%hhvaroute(3, topology_data%ihout, ii) = max(0., sedout)

    end do

    ! Store end-of-day values for next day
    conservation_data%wtp_qi(sb) = qpnd  ! M^3
    if (qpnd>0.1.and.sedpnd>0.000001) then
      conservation_data%wtp_sedi(sb) = sedpnd / qpnd * 1.e6  ! Tons
    else
      conservation_data%wtp_sedi(sb) = 0
    end if
    if (conservation_data%wtp_sedi(sb)<conservation_data%wtp_sede(sb))  conservation_data%wtp_sedi(sb) = conservation_data%wtp_sede(sb)

  end subroutine bmp_wet_pond

  ! -------------------------------------------------------------------
  subroutine ext_dpth(hmax)
    implicit none

    ! Output variables
    real(real64), intent(out) :: hmax

    ! Local variables
    real(real64), dimension(40) :: cumrain=(/0., 0.006, 0.012, 0.019, 0.026, 0.034, &
      0.043, 0.053, 0.064, 0.077, 0.092, 0.11, 0.134, 0.166, 0.212, 0.287, 0.384, &
      0.542, 0.802, 1.262, 1.462, 1.587, 1.688, 1.746, 1.784, 1.811, 1.832, &
      1.849, 1.863, 1.875, 1.885, 1.894, 1.902, 1.91, 1.917, 1.924, 1.93, 1.93, &
      1.93, 1.93/)
    real(real64) :: ia, ss, plen, inflow, outflow, pndvol, wdth, pndarea, hdep
    real(real64) :: pdia, hvol, alpha
    real(real64), dimension(40) :: fa
    integer(int64) :: ii, sb

    sb = topology_data%inum1
    fa=0; inflow=0.

    ss = 1000. / conservation_data%sub_cn2(sb) - 10.
    plen = conservation_data%wtp_plen(sb) * 3.2808  ! Ft
    pdia = conservation_data%wtp_pdia(sb) * 3.2808  ! Ft
    ! Volume of permanent pool
    pndvol = conservation_data%wtp_pvol(sb) * 3.2808 ** 3  ! Ft^3
    ! Pond width at the bottom of the pond
    wdth = ((140.3**2 - 4*(5828.2-0.072 * pndvol))**0.5 - 140.3) / 2.  ! Ft
    ! Pond area at the top of permanent pool
    pndarea = (wdth + 187.) * (2*wdth + 187.)  ! Ft^2
    alpha = conservation_data%wtp_lenwdth(sb)

    hmax=0.
    do ii=1, 40
      if (hvol<0) hvol = 0.
      ! Calculate surface runoff
      ia = 0.2 * ss
      if (ia>cumrain(ii)) then
        ia = cumrain(ii)
        fa(ii) = 0
      else
        fa(ii) = ss * (cumrain(ii) - ia) / (cumrain(ii) - ia + ss)
      end if
      if (ii>=2) inflow = fa(ii) - fa(ii-1)  ! Inches

      ! Calculate max water depth in extended detention
      inflow = inflow * conservation_data%subdr_km(sb) * 8.97e5  ! Inch-km2 ->ft^3
      hvol = hvol + inflow  ! Ft^3

      call wpnd_depth(hvol, wdth, conservation_data%wtp_sdslope(sb), alpha, hdep)
      if (hdep>hmax) hmax = hdep

      ! Compute discharge from outlet pipe
      call pipe_discharge(pdia, plen, hdep, conservation_data%wtp_pmann(sb), conservation_data%wtp_ploss(sb), &
        outflow)

      outflow = outflow * 35.31 * 300.  ! M3/s ->ft^3 per 5 minutes
      if (outflow>hvol) outflow = hvol
      hvol = hvol - outflow

    end do

    hmax = hmax / 3.2808  ! Meter

  end subroutine ext_dpth
  ! -------------------------------------------------------------------

  subroutine wpnd_depth(hvol, width, slp, lenwdth, hdep)
    ! Calculate ponding depth using Newton's method
    implicit none
    ! Input variables
    real(real64), intent(in) :: hvol, width, slp, lenwdth

    ! Output variables
    real(real64), intent(out) :: hdep

    ! Local variables
    real(real64) :: dfn, fn, alp, ll

    alp = lenwdth
    ll = width
    hdep = 0.1; fn = 100
    do while (abs(fn)>0.1)
      fn = alp * ll ** 2 * hdep + slp * ll * (1.+ alp) * hdep ** 2 + &
        4. / 3.* slp ** 2 * hdep ** 3 - hvol
      dfn = alp * ll ** 2 + 2. * slp * ll * (1.+ alp) * hdep + 4.* &
        slp ** 2 * hdep ** 2
      hdep = hdep - fn / dfn
    end do
  end subroutine wpnd_depth

  ! -------------------------------------------------------------------

  subroutine pipe_discharge(pdia, plen, hdep, mann, mloss, outflow)
    ! Calculate discharge from extended detention through pvc pipe,m3/s
    implicit none
    ! Input variables
    real(real64), intent(in) :: pdia, plen, hdep, mann, mloss

    ! Output variables
    real(real64), intent(out) :: outflow

    ! Local variables
    real(real64) :: parea, kf, rh

    parea = 3.14159 * (3.2808 * pdia) ** 2 / 4.  ! Ft^2
    rh = 3.2808 * pdia / 4.  ! Ft
    kf = 29. * plen * mann ** 2 / rh ** 1.33
    outflow = parea * ((64.4 * 3.2808 * hdep) / (1.+ kf + mloss)) &
      ** 0.5  ! Cfs
    outflow = outflow / 35.31  ! M3/s

  end subroutine pipe_discharge
end module swat_bmp_wet_pond_kernel
