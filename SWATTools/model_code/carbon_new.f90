module swat_carbon_new_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_ndenit_kernel, only: ndenit
  use parm, only: carbon_data, control_data, indices_data, management_data, nitrogen_data, &
    & phosphorus_data, plant_data, soil_data, topology_data, water_state_data
  implicit none
  private
  public :: carbon
  public :: fcgd
  public :: fcnnew
  public :: fcx
  public :: fhc
  public :: fnetmin
  public :: fof
  public :: fsol_cdec
  public :: ftilf
  public :: fwf
contains

  subroutine carbon
    ! This code simulates organic C, N, and P cycling in the soil
    ! The code was developed by Armen R. Kemanian and Stefan Julich
    ! It has been adapted from Kemanian and Stockle (2010) (European Journal of Agronomy 32:22-29)
    ! And crafted to accomodate to SWAT conventions
    ! Plant residues and manure residues are decomposed separately
    ! For convenience, the denitrification subroutine is called from here
    ! March 2009: testing has been minimal and further adjustments are expected
    ! Manuscript describing this subroutine to be submitted to Ecological Modelling (September, 2010)
    ! Use with caution and report anomalous results to akemanian@psu.edu, and jeff.arnold@ars.usda.edu, stefan.julich@tudor.lu

    !
    ! Cmup_kgh       kg/ha    current soil carbon for first soil layer
    ! Cmtot_kgh      kg/ha    current soil carbon integrated - aggregating
    ! All soil layers

    ! Local variables
    ! Cx = saturated soil carbon concentration (%) (Hassink and Whitmore, 1997)
    ! Decf = decomposition factor
    ! Net_N = nitrogen net mineralization
    ! Net_P = phosphorus net mineralization
    ! Rnet_N, rnet_P, mnet_N, mnet_P for residue and manure respectively
    ! Sol_cdec = carbon decomposition (CO2)
    ! Tilf = tillage factor
    ! Resc_hum = humified carbon residue
    ! Manc_hum = humified carbon manure

    real(real64) :: ffman, ffres

    ! Private variables
    real(real64) :: cx, decf, rhc, mhc, sol_cdec, tilf
    real(real64) :: resc_hum, manc_hum
    real(real64) :: xx, xx1, xx2, xx3, xx4, csf
    real(real64) :: rdc, mdc, wdn, cdg, sut
    real(real64) :: cnsoil, cpsoil, npsoil
    real(real64) :: cnres, cpres, cnman, cpman, rcnnew, mcnnew
    real(real64) :: sol_thick, sol_mass, sol_cmass, sol_nmass
    real(real64) :: net_n, net_p, rnet_n, rnet_p, mnet_n, mnet_p
    real(real64) :: wc, fc, wf, of, void
    real(real64) :: sat, ffres1, ffres2, ffman1, ffman2

    ! Mass balance variables
    real(real64) :: sum_c_i, sum_n_i, sum_p_i
    real(real64) :: sum_c_f, sum_n_f, sum_p_f
    real(real64) :: bal_c, bal_n, bal_p

    ! Output variables for soil profile
    real(real64) :: cmass_pro, nmass_pro, sol_orgp_pro
    real(real64) :: sol_rsd_pro, sol_fon_pro, sol_fop_pro
    real(real64) :: sol_mc_pro, sol_mn_pro, sol_mp_pro
    real(real64) :: sol_no3_pro, sol_solp_pro, sol_nh3_pro
    real(real64) :: sol_cdec_pro, wdn_pro, net_n_pro, soln_net_min
    real(real64) :: soln_net_min_pro

    integer(int64) :: j, k, kk

    j = 0; wdn = 0
    j = indices_data%ihru

    ! Initialize
    cmass_pro = 0.
    nmass_pro = 0.
    sol_orgp_pro = 0.
    sol_rsd_pro = 0.
    sol_fon_pro = 0.
    sol_fop_pro = 0.
    sol_mc_pro = 0.
    sol_mn_pro = 0.
    sol_mp_pro = 0.
    sol_no3_pro = 0.
    sol_nh3_pro = 0.
    sol_solp_pro = 0.
    sol_cdec_pro = 0.
    wdn_pro = 0.
    net_n_pro = 0.
    soln_net_min = 0.
    soln_net_min_pro=0.

    ! Zero new carbon variables for output.hru
    carbon_data%cmup_kgh(j) = 0.
    carbon_data%cmtot_kgh(j) = 0.
    ! Zero new carbon variables for output.hru

    if (carbon_data%sol_cbn(1, j) == 0.) return

    do k = 1, soil_data%sol_nly(j)

      sum_c_i = 0.
      sum_n_i = 0.
      sum_p_i = 0.

      rdc = 0.
      mdc = 0.
      rhc  = 0.
      mhc = 0.
      sol_cdec = 0.
      resc_hum = 0.
      manc_hum = 0.
      rnet_n = 0.
      rnet_p = 0.
      mnet_n = 0.
      mnet_p = 0.
      net_n = 0.
      net_p = 0.

      rcnnew = 0.
      mcnnew = 0.

      wc = 0.
      fc = 0.
      wf = 0.
      of = 0.
      void = 0.
      cdg = 0.
      sut = 0.
      csf = 0.

      ffres = 0.
      ffres1 = 0.
      ffres2 = 0.

      ffman = 0.
      ffman1 = 0.
      ffman2 = 0.

      if (k == 1) then
        sol_thick = soil_data%sol_z(k, j)
      else
        sol_thick = soil_data%sol_z(k, j) - soil_data%sol_z(k-1, j)
      end if

      ! Soil carbon and nitrogen mass
      sol_mass = (sol_thick / 1000.) * 10000. * soil_data%sol_bd(k, j) &
        * 1000. * (1- soil_data%sol_rock(k, j) / 100.)
      sol_cmass = sol_mass * (carbon_data%sol_cbn(k, j) / 100.)
      sol_nmass = sol_mass * (carbon_data%sol_n(k, j) / 100.)

      ! Sum initial C,N,P for mass balance
      sum_c_i = sol_cmass + 0.43 * plant_data%sol_rsd (k, j) + carbon_data%sol_mc(k, j)
      sum_n_i = sol_nmass + nitrogen_data%sol_no3(k, j) + nitrogen_data%sol_nh3(k, j) + nitrogen_data%sol_fon(k, j) &
        + carbon_data%sol_mn(k, j)
      sum_p_i = phosphorus_data%sol_orgp(k, j) + phosphorus_data%sol_solp(k, j) + phosphorus_data%sol_fop(k, j) &
        + carbon_data%sol_mp(k, j)

      kk = k
      if (k == 1) kk = 2

      if (soil_data%sol_tmp(kk, j) > 0. .and. water_state_data%sol_st(kk, j) > 0.) then
        ! Microbial processes if temp > 0 C
        ! Microbial processes if water > pwp

        ! Compute soil water factor - sut
        fc = soil_data%sol_fc(kk, j) + soil_data%sol_wpmm(kk, j)  ! Units mm
        wc = water_state_data%sol_st(kk, j) + soil_data%sol_wpmm(kk, j)  ! Units mm
        sat = soil_data%sol_ul(kk, j) + soil_data%sol_wpmm(kk, j)  ! Units mm
        void = soil_data%sol_por(kk, j) * (1. - wc / sat)

        wf = fwf(fc, wc, soil_data%sol_wpmm(kk, j))
        of = fof(void, soil_data%sol_por(kk, j))
        sut = wf * of

        ! Compute soil temperature factor - cdg
        cdg = fcgd(soil_data%sol_tmp(kk, j))

        ! Compute combined factor
        xx = 0.
        ! Xx = sqrt(cdg * sut)
        xx = (cdg * sut) ** carbon_data%cf(j)
        if (xx < 0.) xx = 0.
        if (xx > 1.) xx = 1.
        csf = xx

        wdn = 0.
        if (cdg > 0. .and. void <= 0.1) then
          call ndenit(k, j, cdg, wdn, void)
        end if
        nitrogen_data%wshd_dnit = nitrogen_data%wshd_dnit + wdn * topology_data%hru_dafr(j)
        nitrogen_data%wdntl = nitrogen_data%wdntl + wdn

        ! Calculate soil carbon 'decomposition'
        ! Tillage factor
        tilf = ftilf(management_data%tillagef(k, j), wc, sat)
        ! Saturated carbon concentration (%)
        cx = fcx(soil_data%sol_clay(k, j))
        ! Soil carbon decomposition
        sol_cdec=fsol_cdec(carbon_data%sol_cbn(k, j), cx, carbon_data%cfdec(j), &
          tilf, csf, sol_cmass)

        ! Residue and manure decomposition and N and P mineralization
        cnsoil = carbon_data%sol_cbn(k, j) / carbon_data%sol_n(k, j)
        if (phosphorus_data%sol_orgp(k, j) < .01) then
          npsoil = 25.
        else
          npsoil = (sol_mass * carbon_data%sol_n(k, j) / 100.)/ phosphorus_data%sol_orgp(k, j)
        end if
        ! Phosphorus_data%sol_orgp(k,j) = dmin1(sol_orgp(k,j), 25.)  !commented 110118 Armen K
        cpsoil = cnsoil * npsoil

        if (plant_data%sol_rsd(k, j) > 0.00001) then

          ! This IF STATEMENT preserved in case residues with different properties are considered

          ! Residue decomposition
          rdc = 0.05 * csf * plant_data%sol_rsd(k, j)

          ! Humification factor
          rhc = fhc(soil_data%sol_clay(k, j), carbon_data%sol_cbn(k, j), cx) * carbon_data%cfh(j)

          if (nitrogen_data%sol_fon(k, j) < .01) then
            cnres = 15.
          else
            cnres = 0.43 * plant_data%sol_rsd(k, j) / nitrogen_data%sol_fon(k, j)
          end if
          cnres = dmax1(cnres, 15.)

          if (phosphorus_data%sol_fop(k, j) < .01) then
            cpres = 400.
          else
            cpres = 0.43 * plant_data%sol_rsd(k, j) / phosphorus_data%sol_fop(k, j)
          end if
          cpres = dmax1(cpres, 400.)

          ! CN of new organic matter (humified residue)
          rcnnew = fcnnew(nitrogen_data%sol_no3(k, j), sol_mass, cnres, 1.1d+02)  ! 110.)

          ! N mineralization / immobilization
          xx1 = plant_data%sol_rsd(k, j)
          xx2 = nitrogen_data%sol_no3(k, j) + nitrogen_data%sol_nh3(k, j)
          rnet_n = fnetmin(rdc, cnres, rcnnew, rhc, ffres1, xx1, xx2, 4.3d-01)

          ! P mineralization / immobilization
          xx2 = phosphorus_data%sol_solp(k, j)
          rnet_p = fnetmin(rdc, cpres, cpsoil, rhc, ffres2, xx1, xx2, 4.3d-01)

          ! Check if P limits N mineralization and re-adjust
          if (ffres2 < ffres1) then
            rnet_n = rdc * 0.43 * (1. / cnres - rhc / rcnnew)
            ffres = ffres2
          else
            ffres = ffres1
          end if
        end if

        ! Manure decomposition and N and P mineralization
        if (carbon_data%sol_mc(k, j) > 0.00001 .and. carbon_data%sol_mp(k, j) > 0.00001) then

          ! Residue decomposition
          ! Decomposition rate about 1/2 of residue
          mdc = 0.025 * csf * carbon_data%sol_mc(k, j)

          ! Humification factor
          mhc = 1.6 * fhc(soil_data%sol_clay(k, j), carbon_data%sol_cbn(k, j), cx)

          cnman = carbon_data%sol_mc(k, j) / carbon_data%sol_mn(k, j)
          cpman = carbon_data%sol_mc(k, j) / carbon_data%sol_mp(k, j)

          ! CN of new organic matter (humified manure)
          mcnnew = fcnnew(nitrogen_data%sol_no3(k, j), sol_mass, cnman, 5.5d+01)

          ! N mineralization / immobilization
          xx1 = carbon_data%sol_mc(k, j)
          xx2 = nitrogen_data%sol_no3(k, j) + nitrogen_data%sol_nh3(k, j)
          mnet_n = fnetmin(mdc, cnman, mcnnew, mhc, ffman1, xx1, xx2, 1.0d+00)

          ! P mineralization / immobilization
          xx2 = phosphorus_data%sol_solp(k, j)
          mnet_p = fnetmin(mdc, cpman, cpsoil, mhc, ffman2, xx1, xx2, 1.0d+00)

          ! Check if P or N limit mineralization and re-adjust
          if (ffman2 < ffman1) then
            mnet_n = mdc * (1. / cnman - mhc / mcnnew)
            ffman = ffman1
          else
            ffman = ffman2
          end if
        end if

        ! Check if sufficient mineral N for both residue and manure decomposition
        if ((nitrogen_data%sol_no3(k, j) + nitrogen_data%sol_nh3(k, j)) > 0.) then
          xx = (rnet_n + mnet_n) / (nitrogen_data%sol_no3(k, j) + nitrogen_data%sol_nh3(k, j))
          if (xx < -1.) then
            rdc = -rdc / xx
            rnet_n = -rnet_n / xx
            rnet_p = -rnet_p / xx
            ffres = -ffres / xx

            mdc = -mdc / xx
            mnet_n = -mnet_n / xx
            mnet_p = -mnet_p / xx
            ffman = -ffman / xx
          end if
        end if

        ! Check if sufficient mineral P for both residue and manure decomposition
        if (phosphorus_data%sol_solp(k, j) > 0.) then
          xx = (rnet_p + mnet_p) / phosphorus_data%sol_solp(k, j)
          if (xx < -1.) then
            rdc = -rdc / xx
            rnet_n = -rnet_n / xx
            rnet_p = -rnet_p / xx
            ffres = -ffres / xx

            mdc = -mdc / xx
            mnet_n = -mnet_n / xx
            mnet_p = -mnet_p / xx
            ffman = -ffman / xx
          end if
        end if

        resc_hum = rhc * rdc * 0.43
        manc_hum = mhc * mdc
        net_n = rnet_n + mnet_n
        net_p = rnet_p + mnet_p
        if (resc_hum == 0.) rcnnew = 1000.
        if (manc_hum == 0.) mcnnew = 1000.

        ! C N P pools update
        sol_cmass = sol_cmass + resc_hum + manc_hum - sol_cdec
        carbon_data%sol_cbn(k, j) = 100. * sol_cmass / sol_mass

        sol_nmass = sol_nmass - sol_cdec / cnsoil &
          + resc_hum / rcnnew + manc_hum / mcnnew

        ! April 2010 output net_min
        soln_net_min=-(- sol_cdec / cnsoil &
          + resc_hum / rcnnew + manc_hum / mcnnew)
        carbon_data%sol_n(k, j) = 100. * sol_nmass / sol_mass
        nitrogen_data%sol_orgn(k, j) = sol_nmass  ! For output
        phosphorus_data%sol_orgp(k, j) = phosphorus_data%sol_orgp(k, j) - sol_cdec / cpsoil &
          + (resc_hum + manc_hum) / cpsoil

        if (ffres > 1.) ffres = 1.

        plant_data%sol_rsd(k, j) = plant_data%sol_rsd(k, j) * (1. - ffres)
        nitrogen_data%sol_fon(k, j) = nitrogen_data%sol_fon(k, j) * (1. - ffres)
        phosphorus_data%sol_fop(k, j) = phosphorus_data%sol_fop(k, j) * (1. - ffres)

        if (ffman > 1.) ffman = 1.

        carbon_data%sol_mc(k, j) = carbon_data%sol_mc(k, j) * (1. - ffman)
        carbon_data%sol_mn(k, j) = carbon_data%sol_mn(k, j) * (1. - ffman)
        carbon_data%sol_mp(k, j) = carbon_data%sol_mp(k, j) * (1. - ffman)

        ! Sol_cdec * (1. / CNsoil)

        ! Add positive n-mineralization to ammonia pool in the layer
        if (rnet_n>0.) nitrogen_data%sol_nh3(k, j) = nitrogen_data%sol_nh3(k, j) + rnet_n
        if (mnet_n>0.) nitrogen_data%sol_nh3(k, j) = nitrogen_data%sol_nh3(k, j) + mnet_n

        if (rnet_n<0.) then
          if (abs(rnet_n) < nitrogen_data%sol_nh3(k, j)) then
            nitrogen_data%sol_nh3(k, j) = nitrogen_data%sol_nh3(k, j) + rnet_n
          else
            xx4 = nitrogen_data%sol_nh3(k, j) + rnet_n
            nitrogen_data%sol_nh3(k, j) = 0.
            nitrogen_data%sol_no3(k, j) = nitrogen_data%sol_no3(k, j) + xx4
          end if
        end if

        if (mnet_n<0.) then
          if (abs(mnet_n) < nitrogen_data%sol_nh3(k, j)) then
            nitrogen_data%sol_nh3(k, j) = nitrogen_data%sol_nh3(k, j) + mnet_n
          else
            xx4 = nitrogen_data%sol_nh3(k, j) + mnet_n
            nitrogen_data%sol_nh3(k, j) = 0.
            nitrogen_data%sol_no3(k, j) = nitrogen_data%sol_no3(k, j) + xx4
          end if
        end if

        nitrogen_data%sol_nh3(k, j) = nitrogen_data%sol_nh3(k, j) + sol_cdec * (1. / cnsoil)

        phosphorus_data%sol_solp(k, j) = phosphorus_data%sol_solp(k, j) + net_p + &
          sol_cdec * (1. / cpsoil)

        nitrogen_data%wshd_rmn = nitrogen_data%wshd_rmn + net_n * topology_data%hru_dafr(j)
        phosphorus_data%wshd_rmp = phosphorus_data%wshd_rmp + net_p * topology_data%hru_dafr(j)

        if (plant_data%sol_rsd(k, j) < 1e-10) plant_data%sol_rsd(k, j) = 1e-10
        if (nitrogen_data%sol_fon(k, j) < 1e-11) nitrogen_data%sol_fon(k, j) = 1e-11
        if (phosphorus_data%sol_fop(k, j) < 1e-12) phosphorus_data%sol_fop(k, j) = 1e-12
        if (carbon_data%sol_mc(k, j) < 1e-10) carbon_data%sol_mc(k, j) = 1e-10
        if (carbon_data%sol_mn(k, j) < 1e-11) carbon_data%sol_mn(k, j) = 1e-11
        if (carbon_data%sol_mp(k, j) < 1e-12) carbon_data%sol_mp(k, j) = 1e-12
        if (nitrogen_data%sol_no3(k, j) < 1e-12) nitrogen_data%sol_no3(k, j) = 1e-12

      end if

      ! Balance file cswat_balance
      sum_c_f = sol_cmass + 0.43 * plant_data%sol_rsd(k, j) + sol_cdec &
        + (1. - rhc) * rdc * 0.43 + carbon_data%sol_mc(k, j) + (1. - mhc) * mdc
      sum_n_f = sol_nmass + nitrogen_data%sol_no3(k, j) + nitrogen_data%sol_nh3(k, j) + nitrogen_data%sol_fon(k, j) &
        + carbon_data%sol_mn(k, j) + wdn
      sum_p_f = phosphorus_data%sol_orgp(k, j) + phosphorus_data%sol_solp(k, j) + phosphorus_data%sol_fop(k, j) &
        + carbon_data%sol_mp(k, j)

      bal_c = sum_c_i - sum_c_f
      bal_n = sum_n_i - sum_n_f
      bal_p = sum_p_i - sum_p_f

      ! Carbon outputs for .hru file
      if (k == 1) carbon_data%cmup_kgh(j) = sol_cmass
      carbon_data%cmtot_kgh(j) = carbon_data%cmtot_kgh(j) + sol_cmass
      ! Carbon outputs for .hru file

      cmass_pro = cmass_pro + sol_cmass
      nmass_pro = nmass_pro + sol_nmass
      sol_rsd_pro = sol_rsd_pro + plant_data%sol_rsd(k, j)
      sol_cdec_pro = sol_cdec_pro + sol_cdec
      sol_fon_pro = sol_fon_pro + nitrogen_data%sol_fon(k, j)
      sol_no3_pro = sol_no3_pro + nitrogen_data%sol_no3(k, j)
      sol_nh3_pro = sol_nh3_pro + nitrogen_data%sol_nh3(k, j)
      sol_orgp_pro = sol_orgp_pro + phosphorus_data%sol_orgp(k, j)
      sol_fop_pro = sol_fop_pro + phosphorus_data%sol_fop(k, j)
      sol_solp_pro = sol_solp_pro + phosphorus_data%sol_solp(k, j)
      sol_mc_pro = sol_mc_pro + carbon_data%sol_mc(k, j)
      sol_mn_pro = sol_mn_pro + carbon_data%sol_mn(k, j)
      sol_mp_pro = sol_mp_pro + carbon_data%sol_mp(k, j)
      wdn_pro = wdn_pro + wdn
      net_n_pro = net_n_pro + net_n
      soln_net_min_pro = soln_net_min_pro + soln_net_min

    end do

    ! Writing daily profile output

    write (100, 9002) control_data%iyr, indices_data%i, j, cmass_pro, sol_rsd_pro, sol_mc_pro

    9002 format(i4,';', i3,';', i4,';', f11.3,';', f11.3,';', f11.3)

    return
  end subroutine carbon

  ! LOCAL FUNCTIONS
  real(real64) function fwf(fc, wc, pwp)
    ! Input variables
    real(real64), intent (in) :: fc, wc, pwp

    ! Local variables
    real(real64) :: xx2
    xx2 = 0.
    if (wc <= pwp) then
      xx2 = 0.4 * wc / pwp
    else if (wc <= fc) then
      xx2 = 0.4 + 0.6 * (wc - pwp)/(fc - pwp)
    else
      xx2 = 1.
    end if

    ! Fwf = (1. + (1. - xx2) / (1. - 0.75)) * (xx2 / 1.) ** (1./ (1. - 0.75))
    fwf = (1. + (1. - xx2) / 0.25) * (xx2) ** 4.
  end function fwf

  real(real64) function fof(void, por)
    ! Input variables
    real(real64), intent (in) :: void, por

    ! Local variables
    real(real64) :: xx3
    xx3 = 0.
    if (void >= 0.1) then
      xx3 = 0.2 + 0.8 * (void - 0.1) / (por - 0.1)
    else
      xx3 = 0.2 * void / 0.1
    end if
    fof = 0.5 + 0.5 * xx3 / (xx3 + exp(-20. * xx3))
  end function fof

  real(real64) function fcgd(xx)
    ! Input variables
    real(real64), intent (in) :: xx

    ! Local variables
    real(real64) :: qq, tn, top, tx
    tn = -5.
    top = 35.
    tx = 50.
    qq = (tn - top)/(top - tx)
    fcgd = ((xx-tn)**qq)*(tx-xx)/(((top-tn)**qq)*(tx-top))
    if (fcgd < 0.) fcgd = 0.
  end function fcgd

  real(real64) function ftilf(tillage, wc, sat)
    ! Input variables
    real(real64), intent (in) :: wc, sat

    ! In out variables
    real(real64), intent (in out) :: tillage
    ! Tillage factor effect on decomposition
    ! Tillage factor returns to baseline (=1) based on WC
    tillage = tillage * (1. - 0.02 * wc/sat)
    if (tillage < 0.) tillage = 0.
    ftilf = 1. + tillage
  end function ftilf

  real(real64) function fcx(pclay)
    ! Input variables
    real(real64), intent (in) :: pclay
    ! Saturated soil carbon concentration (%) from Hassink and Whitmore 1997
    fcx = 2.11 + 0.0375 * pclay
  end function fcx

  real(real64) function fsol_cdec(pcarbon, cx, cfdec, tilf, csf, sol_cmass)
    ! Input variables
    real(real64), intent (in) :: pcarbon, cx, cfdec, tilf, csf, sol_cmass

    ! Local variables
    real(real64) :: decf
    ! Decomposition adjustment by current SOC
    decf = (pcarbon / cx) ** 0.5
    ! Maximum soil carbon decomposition = 0.045 kg C / kg C per year
    fsol_cdec = cfdec / 365. * decf * tilf * csf * sol_cmass
  end function fsol_cdec

  real(real64) function fcnnew(yy1, yy2, cnpool, yy5)
    ! Input variables
    real(real64), intent(in) :: yy1, yy2, cnpool
    real(real64), intent(in) :: yy5

    ! Local variables
    real(real64) :: yy3, yy4
    ! CN ratio of newly formed organic matter
    ! Based on CN or decomposing residue and nitrate in soil
    ! The same approach used for crop residues and manure
    ! CNpool = the CN of decomposing pool
    ! Yy1 = the layer nitrate mass
    ! Yy2 = the layer soil mass
    ! Yy3 = nitrate concentration g/g
    ! Yy4 = correction factor based on CN of decomposing pool
    ! Yy5 = input-dependent constant to correct CN ratio

    yy3 = yy1 / yy2
    yy4 = 5.5 * (1. - 1. / (1. + (cnpool / yy5)**3.))
    fcnnew = 8.5 + yy4 * (0.5 + 0.5 / (1. + (yy3 / 8e-6)**3.))
  end function fcnnew

  real(real64) function fhc(pclay, pcarbon, cx)
    ! Input variables
    real(real64), intent(in) :: pclay, pcarbon, cx
    ! Maximum and actual humification factor
    ! Hx = maximum humification factor
    ! Hf = humification adjustment factor
    ! Pclay = %clay
    ! Pcarbon = %carbon
    ! Cx = saturated soil carbon, %

    ! Local variables
    real(real64) :: hx, hf

    hx = 0.09 + 0.09 * (1. - exp(-5.5 * pclay / 100.))
    ! Humification adjustment by current SOC
    if (pcarbon > cx) then
      hf = 0.
    else
      hf = 1. - (pcarbon / cx) ** 6.
    end if
    fhc = hx * hf
  end function fhc

  real(real64) function fnetmin(poold, r1, r2, hc, dummy, poolm, xinorg, cc1)
    ! Input variables
    real(real64), intent(in) :: r1, r2, hc, poolm, xinorg, cc1

    ! In out variables
    real(real64), intent(in out) :: poold, dummy

    ! Local variables
    real(real64) :: xx
    ! This function computes net mineralization
    ! R1 = CN or CP ratio of decomposing pool
    ! R2 = CN or CP ratio of receiving pool
    ! Hc = humification rate
    ! Dummy = fraction of pool being decomposed
    ! Poolm = current mass of pool being decomposed
    ! Poold = mass of pool decomposed
    ! Xinorg = mass of NO3 or P in solution
    ! Xx = net mineralization of N or P
    ! Cc1 = pool's carbon fraction

    xx = 0.
    xx = poold * cc1 * (1. / r1 - hc / r2)

    if (xx > 0.) then
      dummy = poold / poolm
    else if (abs(xx)< xinorg) then
      ! Net mineralization is positive or
      ! Immobilization not consuming all mineral N or P
      dummy = poold / poolm
    else
      ! Immobilization, consuming all mineral N or P
      xx = -xinorg
      poold = xx / cc1 * 1. / (1. / r1 - hc / r2)
      dummy = poold / poolm
    end if

    fnetmin = xx
  end function fnetmin
end module swat_carbon_new_kernel
