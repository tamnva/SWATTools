module swat_bmpinit_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: conservation_data, control_data, indices_data, topology_data
  implicit none
  private
  public :: bmpinit
contains

  subroutine bmpinit

    !> @brief This subroutine sets default values for urban bmp parameters
    !!
    !! @param[in] conservation_data%dtp_onoff(:)
    !!     sub-basin detention pond is associated with
    !! @param[in] dtp_iy(:)
    !!     year of the simulation that the reservoir becomes operational
    !! @param[in] conservation_data%dtp_imo(:)
    !!     month the reservoir becomes operational
    !! @param[in] conservation_data%dtp_evrsv
    !!     detention pond evaporation coefficient
    !! @param[in] conservation_data%dtp_numweir(:)
    !!     Total number of weirs in the BMP
    !! @param[in] conservation_data%dtp_numstage(:)
    !!     Total number of stages in the weir
    !! @param[in] conservation_data%dtp_lwratio(:)
    !!     Ratio of length to width of water back up
    !! @param[in] conservation_data%dtp_totwrwid(:)
    !!     Total constructed width of the detention wall across the creek (units: m)
    !! @param[in] conservation_data%dtp_stagdis(:)
    !!     0=use weir/orifice discharge equation to calculate outflow, 1=use stage-dicharge
    !!     relationship
    !! @param[in] conservation_data%dtp_reltype(:)
    !!     Equations for Stage-Discharge relationship,1=exponential function, 2=linear,
    !!     3=logarithmic, 4=cubic, 5=power
    !! @param[in] conservation_data%dtp_intcept(:)
    !!     Intercept used in regression equations
    !! @param[in] conservation_data%dtp_expont(:)
    !!     Exponent used in the exponential equation
    !! @param[in] conservation_data%dtp_coef1(:)
    !!     Coefficient of 3rd degree in the polynomial equation
    !! @param[in] conservation_data%dtp_coef2(:)
    !!     Coefficient of 2nd degree in the polynomial equation
    !! @param[in] conservation_data%dtp_coef3(:)
    !!     Coefficient of 1st degree in the polynomial equation
    !! @param[in] conservation_data%dtp_dummy1(:)
    !!     Dummy variable, backs up space (Rename for use)
    !! @param[in] conservation_data%dtp_dummy2(:)
    !!     Dummy variable, backs up space (Rename for use)
    !! @param[in] conservation_data%dtp_dummy3(:)
    !!     Dummy variable, backs up space (Rename for use)
    !! @param[in] conservation_data%dtp_weirtype(:,:)
    !!     Type of weir: 1=rectangular and 2=circular
    !! @param[in] conservation_data%dtp_weirdim(:,:)
    !!     Weir dimensions, 1=read user input, 0=use model calculation
    !! @param[in] conservation_data%dtp_wdratio(:,:)
    !!     Width depth ratio of rectangular weirs
    !! @param[in] conservation_data%dtp_depweir(:,:)
    !!     Depth of rectangular wier at different stages (units: m)
    !! @param[in] conservation_data%dtp_diaweir(:,:)
    !!     Diameter of orifice hole at different stages (units: m)
    !! @param[in] conservation_data%dtp_addon(:,:)
    !!     The distance between spillway levels (units: m)
    !! @param[in] conservation_data%dtp_flowrate(:,:)
    !!     Maximum discharge from each stage of the weir/hole (units: m3/sec)
    !! @param[in] conservation_data%dtp_cdis(:,:)
    !!     Discharge coeffieicne for weir/orifice flow
    !! @param[in] conservation_data%dtp_retperd(:,:)
    !!     Return period at different stages (units: years)
    !! @param[in] conservation_data%dtp_pcpret(:,:)
    !!     precipitation for different return periods (not used) (units: mm)
    !! @param[out] hydrology_data%res_out(:,:,:)
    !!     measured average daily outflow from the reservoir for the month (needed if IRESCO=1)
    !!     (read in as m**3/s and converted to m**3/day) (units: m**3/day)
    !! @par Local definitions
    !! - eof: end of file flag
    !! - k: counter
    !! - lnvol: variable to hold denominator value
    !! - mon: counter
    !! - titldum: title line in .det file (not used in program) (units: NA)
    !! - resmto: name of reservoir outflow file (needed if IDETCO = 2) (units: NA)
    !!

    implicit none
    ! Local variables
    integer(int64) :: j, k, eof, kk
    real(real64) :: hwq, wqv, sub_ha, bmpfr_sf, bmpfr_ri, qstg, hstg

    eof = 0; bmpfr_sf=0.; bmpfr_ri=0.; hstg = 0.; qstg=0.
    sub_ha = topology_data%sub_km(indices_data%i) * 100.

    ! Detention pond
    ! ----------------
    if (conservation_data%dtp_onoff(indices_data%i)==1) then
      if (conservation_data%dtp_imo(indices_data%i)<=0)      conservation_data%dtp_imo(indices_data%i) = 1
      if (conservation_data%dtp_iyr(indices_data%i)<=1000)   conservation_data%dtp_iyr(indices_data%i) = control_data%iyr
      if (conservation_data%dtp_evrsv(indices_data%i)<=0)    conservation_data%dtp_evrsv(indices_data%i) = 0.1
      if (conservation_data%dtp_lwratio(indices_data%i)>1)   conservation_data%dtp_lwratio(indices_data%i) = 1
      if (conservation_data%dtp_numweir(indices_data%i)<=0)  conservation_data%dtp_numweir(indices_data%i) = 1
      if (conservation_data%dtp_numstage(indices_data%i)<=0) conservation_data%dtp_numstage(indices_data%i) = 1
      if (conservation_data%dtp_numstage(indices_data%i)>1) then
        do k=2, conservation_data%dtp_numstage(indices_data%i)
          if (conservation_data%dtp_weirtype(indices_data%i, k)==1) conservation_data%dtp_addon(indices_data%i, k) = 0.
        end do
      end if

      ! Estimating design flow rate if not entered by user
      do k=1, conservation_data%dtp_numstage(indices_data%i)
        if (conservation_data%dtp_flowrate(indices_data%i, k)<=0.0) then
          conservation_data%dtp_flowrate(indices_data%i, k) = 0.5 * 1000.0 * conservation_data%dtp_pcpret(indices_data%i, k) &
            * conservation_data%subdr_km(indices_data%i) / (control_data%idt*60.)
        end if

        if (conservation_data%dtp_flowrate(indices_data%i, k)<0) then
          print *,"Error.. Could not estimate emergency spillway volume"
          print *,"Please enter necessary data in *.pnd input file"
          print *,"for subbasin : ", indices_data%i
        end if
      end do

      ! Separate cumulative flow information to individual weir
      do k=2, conservation_data%dtp_numstage(indices_data%i)
        conservation_data%dtp_flowrate(indices_data%i, k) = conservation_data%dtp_flowrate(indices_data%i, k) / conservation_data%dtp_numweir(indices_data%i)
      end do

      ! Estimate weir dimensions based on existing data
      do k=1, conservation_data%dtp_numstage(indices_data%i)
        if (conservation_data%dtp_weirdim(indices_data%i, k)==0) then  ! Estimating weir dimensions
          if (conservation_data%dtp_weirtype(indices_data%i, k)==2) then  ! Choosing weir type
            conservation_data%dtp_diaweir(indices_data%i, k)=(0.479081 * conservation_data%dtp_flowrate(indices_data%i, k) &
              / conservation_data%dtp_cdis(indices_data%i, k))**0.4
          else  ! Rectangular weir
            if (k==1) then
              hstg = conservation_data%dtp_depweir(indices_data%i, k)
              conservation_data%dtp_wrwid(indices_data%i, k) = conservation_data%dtp_flowrate(indices_data%i, k) &
                / (1.84*conservation_data%dtp_cdis(indices_data%i, k)*hstg**1.5)
            else
              qstg = 0.
              do j=1, k-1
                hstg = sum(conservation_data%dtp_depweir(indices_data%i, j:k))
                qstg = conservation_data%dtp_cdis(indices_data%i, k) * 1.84 &
                  * conservation_data%dtp_wrwid(indices_data%i, j) * hstg ** 1.5  ! M3/s
                conservation_data%dtp_flowrate(indices_data%i, k) = max(0., conservation_data%dtp_flowrate(indices_data%i, k)-qstg)

              end do
              conservation_data%dtp_wrwid(indices_data%i, k) = conservation_data%dtp_flowrate(indices_data%i, k) &
                / (1.84*conservation_data%dtp_cdis(indices_data%i, k)*conservation_data%dtp_depweir(indices_data%i, k)**1.5)
            end if
          end if
        else  ! Read user-entered data
          if (conservation_data%dtp_weirtype(indices_data%i, k)==1) then
            conservation_data%dtp_wrwid(indices_data%i, k) = conservation_data%dtp_wdratio(indices_data%i, k) * conservation_data%dtp_depweir(indices_data%i, k)
          end if
        end if
      end do
      ! Divide rectangular weirs into multiple single stage weirs
      do k = 2, conservation_data%dtp_numstage(indices_data%i)
        conservation_data%dtp_addon(indices_data%i, k) = conservation_data%dtp_addon(indices_data%i, k-1) + conservation_data%dtp_depweir(indices_data%i, k-1)
      end do

      ! Weir depth from the top to the bottom of each stage
      do k = conservation_data%dtp_numstage(indices_data%i), 2, -1
        conservation_data%dtp_depweir(indices_data%i, k-1) = conservation_data%dtp_depweir(indices_data%i, k) + conservation_data%dtp_depweir(indices_data%i, k-1)
      end do
    end if

    ! Wet pond
    ! ----------
    if (conservation_data%wtp_onoff(indices_data%i)==1) then
      if (conservation_data%wtp_imo(indices_data%i)<=0)      conservation_data%wtp_imo(indices_data%i) = 1
      if (conservation_data%wtp_iyr(indices_data%i)<=1000)   conservation_data%wtp_iyr(indices_data%i) = control_data%iyr
      if (conservation_data%wtp_k(indices_data%i) <=0)       conservation_data%wtp_k(indices_data%i) = 0.01
      if (conservation_data%wtp_evrsv(indices_data%i)<=0)    conservation_data%wtp_evrsv(indices_data%i) = 0.01
      if (conservation_data%wtp_evrsv(indices_data%i)>1)     conservation_data%wtp_evrsv(indices_data%i) = 0.99
      if (conservation_data%wtp_sdslope(indices_data%i)<3)   conservation_data%wtp_sdslope(indices_data%i) = 3.  ! COA Manual 1.6.6.C
      if (conservation_data%wtp_lenwdth(indices_data%i)<2)   conservation_data%wtp_lenwdth(indices_data%i) = 2.  ! COA Manual 1.6.6.C
      if (conservation_data%wtp_pdia(indices_data%i)<=0)     conservation_data%wtp_pdia(indices_data%i) = 0.1524  ! Meter(=6inches), COA Manual 1.6.6
      if (conservation_data%wtp_plen(indices_data%i)<=2)     conservation_data%wtp_plen(indices_data%i) = 2  ! Meter
      if (conservation_data%wtp_pmann(indices_data%i)<=0)    conservation_data%wtp_pmann(indices_data%i) = 0.012  ! Concrete surface
      if (conservation_data%wtp_ploss(indices_data%i)<=0)    conservation_data%wtp_ploss(indices_data%i) = 0
    end if

    ! Fraction runoff that directly enters the channel
    if (conservation_data%num_sf(indices_data%i)>=1) then
      do kk=1, conservation_data%num_sf(indices_data%i)
        bmpfr_sf = bmpfr_sf + conservation_data%sf_fr(indices_data%i, kk)
      end do
    end if
    if (conservation_data%num_ri(indices_data%i)>=1) then
      do kk=1, conservation_data%num_ri(indices_data%i)
        bmpfr_ri = bmpfr_ri + conservation_data%ri_fr(indices_data%i, kk)
      end do
    end if
    if (bmpfr_sf>1.or.bmpfr_ri>1) then
      write (*, *) " "
      write (*, *) "Urban BMP Warning!!"
      write (*, *) "In subbasin ", indices_data%i
      write (*, *) "The fraction runoff draining to urban BMPs"
      write (*, *) " are larger than one, so the fraction values"
      write (*, *) " were automatically reassigned"
      write (*, *) " "
      do kk=1, conservation_data%num_sf(indices_data%i)
        conservation_data%sf_fr(indices_data%i, kk) = conservation_data%sf_fr(indices_data%i, kk) / bmpfr_sf
      end do
      do kk=1, conservation_data%num_sf(indices_data%i)
        conservation_data%ri_fr(indices_data%i, kk) = conservation_data%ri_fr(indices_data%i, kk) / bmpfr_ri
      end do
      bmpfr_sf = 1.; bmpfr_ri=1.
    end if

    ! Retention-Irrigation
    ! ---------------------
    do k=1, conservation_data%num_ri(indices_data%i)
      ! Skip the pond that has zero inflow
      if (conservation_data%ri_fr(indices_data%i, k)==0) cycle

      ! Determine water quality volume for defult pond sizes
      ! City of Austin Design Guideline 1.6.9.2 Table 1-12
      ! Retention-Irrigation for Barton Springs Zone

      hwq = (1.8 * conservation_data%sub_ha_imp(indices_data%i) / conservation_data%sub_ha_urb(indices_data%i) + 0.6)  ! Inches
      wqv = hwq / 12. * conservation_data%sub_ha_urb(indices_data%i) * conservation_data%ri_fr(indices_data%i, k) * 107639.104167  ! Ft3

      if (conservation_data%ri_dim(indices_data%i, k)==0) then
        ! Determine pond size automatically based on City of Austin's Design Guideline 1.6
        conservation_data%ri_vol(indices_data%i, k) = wqv * 0.028317  ! M3
        conservation_data%ri_dep(indices_data%i, k)=1.5  ! Assume 1.5m as default retention pond depth
        conservation_data%ri_sa(indices_data%i, k) = conservation_data%ri_vol(indices_data%i, k) / conservation_data%ri_dep(indices_data%i, k)
        conservation_data%ri_dd (indices_data%i, k)=60.0  ! Drawdown time, hr
        conservation_data%ri_k(indices_data%i, k)=2.5
        conservation_data%ri_evrsv(indices_data%i, k)=0.6
      else
        ! Evaluate unit variables provided by user
        if (conservation_data%ri_sa(indices_data%i, k)<1.or.conservation_data%ri_vol(indices_data%i, k)<1) then
          ! City of Austin Design Guideline 1.6.5
          conservation_data%ri_vol(indices_data%i, k) = wqv * 0.028317  ! M3
          conservation_data%ri_sa(indices_data%i, k) = conservation_data%ri_vol(indices_data%i, k) / conservation_data%ri_dep(indices_data%i, k)
        end if

        conservation_data%ri_dep(indices_data%i, k) = conservation_data%ri_vol(indices_data%i, k) / conservation_data%ri_sa(indices_data%i, k)
        if (conservation_data%ri_dd(indices_data%i, k)<=0) conservation_data%ri_dd (indices_data%i, k)=72.0
        if (conservation_data%ri_k(indices_data%i, k) <=0 ) conservation_data%ri_k(indices_data%i, k)=2.5
        if (conservation_data%ri_evrsv(indices_data%i, k) <=0 ) conservation_data%ri_evrsv(indices_data%i, k)=0.1
        if (conservation_data%ri_dep(indices_data%i, k)<=1) conservation_data%ri_dep(indices_data%i, k)=1.
      end if

      ! Draw down time [number of time step]
      conservation_data%ri_ndt(indices_data%i, k) = (conservation_data%ri_dd(indices_data%i, k) - 12.) * 60 / control_data%idt  ! Minus the first dry 12 hours no-pumping

      ! Pumping rate that empties the basin in 72 hours with initial 12 hour of no operatrion
      conservation_data%ri_pumpv(indices_data%i, k) = conservation_data%ri_vol(indices_data%i, k) / conservation_data%ri_ndt(indices_data%i, k)  ! M3/dt

      if (conservation_data%ri_im(indices_data%i, k)<0.or.conservation_data%ri_im(indices_data%i, k)>12) conservation_data%ri_im(indices_data%i, k) = 0
      if (conservation_data%ri_iy(indices_data%i, k)<1000.and.conservation_data%ri_iy(indices_data%i, k)>0) conservation_data%ri_iy(indices_data%i, k) = 0
      if (conservation_data%ri_iy(indices_data%i, k)==0) conservation_data%ri_iy(indices_data%i, k) = control_data%iyr
      if (conservation_data%ri_im(indices_data%i, k)==0) conservation_data%ri_im(indices_data%i, k) = 1

      write(77779,'(a11,i5)') 'Subbasin #:', indices_data%i  ! Bmp_sedfil.out
      write(77779,'(a46)') ''
      write(77779,'(a10,i5)') 'RI #:', k  ! Bmp_sedfil.out
      write(77779,'(a17,f10.1,a4)') 'Total volume =', conservation_data%ri_vol(indices_data%i, k),'m^3'
      write(77779,'(a17,f10.1,a4)') 'Surface area =', conservation_data%ri_sa(indices_data%i, k),'m^2'
      write(77779,'(a17,f10.1,a3)') 'Drawdown time =', conservation_data%ri_dd (indices_data%i, k),'hr'
      write(77779,'(a17)') ''

    end do

    ! Sedimentation-Filtration
    ! ---------------------

    do k=1, conservation_data%num_sf(indices_data%i)
      write(77778,'(a11,i5)') 'Subbasin #:', indices_data%i  ! Bmp_sedfil.out
      write(77778,'(a46)') ''
      write(77778,'(a10,i5)') 'SED-FIL #:', k  ! Bmp_sedfil.out
      ! Determine water quality volume for defult pond sizes
      ! City of Austin Design Guideline 1.6.2
      hwq = (0.5 + conservation_data%sub_ha_imp(indices_data%i) / conservation_data%sub_ha_urb(indices_data%i) - 0.2)  ! Inches
      wqv = hwq / 12. * conservation_data%sub_ha_urb(indices_data%i) * conservation_data%sf_fr(indices_data%i, k) * 107639.104167  ! Ft3

      if (conservation_data%sf_dim(indices_data%i, k)==0) then
        write(77778,'(a46)') 'This SED-FIL size is automatically' &
          // ' estimated based on WQV.'
        ! Determine pond size automatically based on City of Austin's Design Guideline 1.6
        if (conservation_data%sf_typ(indices_data%i, k)==1.or.conservation_data%sf_typ(indices_data%i, k)==3) then
          ! Full scale or sedimentation basin only
          conservation_data%sp_pvol(indices_data%i, k) = wqv * 0.028317  ! M3
          conservation_data%sp_sa(indices_data%i, k) = conservation_data%sp_pvol(indices_data%i, k) / 1.5  ! Assume 1.5m depth for sed pond
          conservation_data%sp_pd(indices_data%i, k) = sqrt(4. * 2. * conservation_data%sp_sa(indices_data%i, k) * 1.5**0.5 &
            / (0.6 * 172800. * 19.6**0.5) / 3.14159) * 1000.  ! Mm
          conservation_data%ft_sa(indices_data%i, k) = wqv/(7.+2.33*4.) * 0.093  ! M2
          conservation_data%ft_fsa(indices_data%i, k) = 1.

        else
          ! Partial scale
          conservation_data%ft_sa(indices_data%i, k) = wqv * 0.028317  ! M3
          ! Wqv/(4.+1.33*4.) * 0.093

        end if
        conservation_data%sp_bpw(indices_data%i, k) = 10.  ! M overflow weir width
        conservation_data%ft_pd(indices_data%i, k) = 1524.  ! Mm
        conservation_data%ft_dep(indices_data%i, k) = 420.  ! Mm
        conservation_data%ft_h(indices_data%i, k) = 1200.  ! Mm

      else
        ! Evaluate unit variables given by users
        if (conservation_data%sf_typ(indices_data%i, k)>3) conservation_data%sf_typ(indices_data%i, k) = 1
        if (conservation_data%sp_sa(indices_data%i, k)<1) then
          ! City of Austin Design Guideline 1.6.5
          conservation_data%sp_pvol(indices_data%i, k) = wqv * 0.028317  ! M3
          conservation_data%sp_sa(indices_data%i, k) = conservation_data%sp_pvol(indices_data%i, k) / 1.5  ! Assume 1.5m depth for sed pond
        end if
        if (conservation_data%sp_pd(indices_data%i, k)<0.1) conservation_data%sp_pd(indices_data%i, k) = 152.4  ! Mm diameter, equivalent to 6in
        if (conservation_data%ft_h(indices_data%i, k)<5) conservation_data%ft_h(indices_data%i, k) = 1200.  ! Mm
        if (conservation_data%ft_sa(indices_data%i, k)<1) then
          if (conservation_data%sf_typ(indices_data%i, k)==1) then
            conservation_data%ft_sa(indices_data%i, k) = wqv/(7.+2.33*conservation_data%ft_h(indices_data%i, k)/304.8) * 0.093  ! M2
            conservation_data%ft_fsa(indices_data%i, k) = 1.
          else
            conservation_data%ft_sa(indices_data%i, k) = wqv * 0.028317  ! M3
            conservation_data%ft_fsa(indices_data%i, k) = 1. /(4.+1.33*conservation_data%ft_h(indices_data%i, k)/304.8)
          end if
        end if
      end if

      ! Outflow control
      if (conservation_data%sp_qfg(indices_data%i, k)==0) then
        conservation_data%sp_pd(indices_data%i, k) = sqrt(4. * 2. * conservation_data%sp_sa(indices_data%i, k) * 1.5**0.5 &
          / (0.6 * 172800. * 19.6**0.5) / 3.14159) * 1000.  ! Mm
      end if
      if (conservation_data%ft_qfg(indices_data%i, k)==0) then
        conservation_data%ft_pd(indices_data%i, k) = sqrt(4. * 2. * conservation_data%ft_sa(indices_data%i, k) * 1.5**0.5 &
          / (0.6 * 172800. * 19.6**0.5) / 3.14159) * 1000.  ! Mm
      end if

      ! Orifice pipe for sand filter should be equal or larger than
      ! Sedimentation pond outlet pipe for full-type SedFils
      if (conservation_data%ft_pd(indices_data%i, k)<conservation_data%sp_pd(indices_data%i, k)) conservation_data%ft_pd(indices_data%i, k) = conservation_data%sp_pd(indices_data%i, k)

      if (conservation_data%ft_dep(indices_data%i, k)<100) conservation_data%ft_dep(indices_data%i, k) = 100.
      if (conservation_data%sf_ptp(indices_data%i, k)>1) conservation_data%sf_ptp(indices_data%i, k) = 1
      if (conservation_data%sp_pd(indices_data%i, k)<10) conservation_data%sp_pd(indices_data%i, k) = 10.  ! Min 10mm dia
      if (conservation_data%ft_k(indices_data%i, k)<1) conservation_data%ft_k(indices_data%i, k) = 1.
      if (conservation_data%ft_dp(indices_data%i, k)<0.0001) conservation_data%ft_dp(indices_data%i, k) = 0.02
      if (conservation_data%ft_dc(indices_data%i, k)<0.01) conservation_data%ft_dc(indices_data%i, k) = 0.762
      if (conservation_data%ft_por(indices_data%i, k)<0.1) conservation_data%ft_por(indices_data%i, k) = 0.45
      if (conservation_data%tss_den(indices_data%i, k)<0.5) conservation_data%tss_den(indices_data%i, k) = 0.5
      if (conservation_data%ft_alp(indices_data%i, k)<0.1) conservation_data%ft_alp(indices_data%i, k) = 0.1
      if (conservation_data%sf_im(indices_data%i, k)<0.or.conservation_data%sf_im(indices_data%i, k)>12) conservation_data%sf_im(indices_data%i, k) = 0
      if (conservation_data%sf_iy(indices_data%i, k)<1000.and.conservation_data%sf_iy(indices_data%i, k)>0) conservation_data%sf_iy(indices_data%i, k) = 0
      if (conservation_data%sf_iy(indices_data%i, k)==0) conservation_data%sf_iy(indices_data%i, k) = control_data%iyr
      if (conservation_data%sf_im(indices_data%i, k)==0) conservation_data%sf_im(indices_data%i, k) = 1
      if (conservation_data%ft_fsa(indices_data%i, k)==0) conservation_data%ft_fsa(indices_data%i, k) = 0.85
      if (conservation_data%sf_typ(indices_data%i, k)==1) conservation_data%ft_fsa(indices_data%i, k) = 1

      if (conservation_data%sf_typ(indices_data%i, k)==1) then
        write(77778,'(a37)') 'Full type sed-fil selected'
      else if (conservation_data%sf_typ(indices_data%i, k)==2) then
        write(77778,'(a40)') 'Partial type sed-fil selected'
      else
        write(77778,'(a43)') 'Sedimentation pond only selected'
      end if
      if (conservation_data%sf_typ(indices_data%i, k)==1.or.conservation_data%sf_typ(indices_data%i, k)==3) then
        write(77778,'(a18)') 'Sedimentation pond'
        write(77778,'(a17,f10.1,a4)') 'Total volume =', conservation_data%sp_pvol(indices_data%i, k),'m^3'
        write(77778,'(a17,f10.1,a4)') 'Surface area =', conservation_data%sp_sa(indices_data%i, k),'m^2'
        write(77778,'(a17,f10.1,a3)') 'Drain Pipe Dia =', conservation_data%sp_pd(indices_data%i, k),'mm'
        write(77778,'(a17)') ''
      end if
      if (conservation_data%sf_typ(indices_data%i, k)==1.or.conservation_data%sf_typ(indices_data%i, k)==2) then
        write(77778,'(a11)') 'Sand Filter'
        write(77778,'(a17,f10.1,a4)') 'Surface area =', conservation_data%ft_sa(indices_data%i, k),'m^2'
        write(77778,'(a17,f10.1,a3)') 'Max ponding =', conservation_data%ft_h(indices_data%i, k),'mm'
        write(77778,'(a17,f10.1,a3)') 'Filter depth =', conservation_data%ft_dep(indices_data%i, k),'mm'
        write(77778,'(a17,f10.1,a3)') 'Drain Pipe Dia =', conservation_data%ft_pd(indices_data%i, k),'mm'
        write(77778,'(a17)') ''
      end if
    end do

    return
  end subroutine bmpinit
end module swat_bmpinit_kernel
