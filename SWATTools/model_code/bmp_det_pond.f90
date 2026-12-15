module swat_bmp_det_pond_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: conservation_data, control_data, hydrology_data, indices_data, topology_data, &
    & water_flux_data
  implicit none
  private
  public :: bmp_det_pond
contains

  subroutine bmp_det_pond

    !> @brief The purpose of this program is to read in data from the detention pond
    !!
    !! @details
    !! Input file (.dtp) and perform computations
    !! @param[in] conservation_data%dtp_evrsv
    !!     detention pond evaporation coefficient
    !! @param[in] conservation_data%dtp_weirtype(:)
    !!     Type of weir: 1 rectangular and 2 circular
    !! @param[in] conservation_data%dtp_numweir(:)
    !!     Total number of weirs in the BMP
    !! @param[in] conservation_data%dtp_numstage(:)
    !!     Total number of stages in the weir
    !! @param[in] conservation_data%dtp_wdratio(:,:)
    !!     Width depth ratio (rectangular wier) at different stages
    !! @param[in] conservation_data%dtp_depweir(:,:)
    !!     Depth of rectangular wier at different stages (units: m)
    !! @param[in] conservation_data%dtp_diaweir(:,:)
    !!     Diameter of circular wier at different stages (units: m)
    !! @param[in] conservation_data%dtp_retperd(:,:)
    !!     Return period at different stages (units: years)
    !! @param[in] conservation_data%dtp_pcpret(:,:)
    !!     precipitation for different return periods (not used) (units: mm)
    !! @param[in] conservation_data%dtp_cdis(:,:)
    !!     coeffieicne of discharge at different stages
    !! @param[in,out] hydrology_data%hhvaroute(2,:,:)
    !!     water (units: m^3 H2O)
    !! @param[in,out] hydrology_data%hhvaroute(3,:,:)
    !!     sediment or suspended solid load (units: metric tons)
    !! @param[in] indices_data%i_mo
    !!     current month of simulation
    !! @param[in] water_flux_data%sub_subp_dt(:,:)
    !!     precipitation for time step in subbasin (units: mm H2O)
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
    integer(int64) :: ii, k, sb
    real(real64) :: qin, qout, qpnd, qpnd_last, sedin, sedout, sedpnd, spndconc, &
      qdepth, sedpnd_last, &
      watdepact, qstage, backup_length, seep_sa, evap_sa, pcp_vol, &
      evap_vol, seep_vol, warea, pi, qovmax, qaddon, depaddon

    pi = 3.14159
    sb = topology_data%inum1
    qout=0.;qpnd_last=0.;sedout=0.;depaddon=0.;sedpnd_last=0.

    if (control_data%iyr<conservation_data%dtp_iyr(sb) .or. &
      (control_data%iyr==conservation_data%dtp_iyr(sb) .and. indices_data%i_mo<conservation_data%dtp_imo(sb))) then
      return
    end if

    ! Get initial values from previous day
    qpnd = conservation_data%dtp_ivol(sb)  ! M^3
    sedpnd = conservation_data%dtp_ised(sb)  ! Tons

    ! Storage capacity under addon
    qaddon = conservation_data%dtp_addon(sb, 1)**3./(3.*conservation_data%dtp_lwratio(sb)*hydrology_data%ch_s(2, sb)**2.)  ! M3 Note: V = d^3 / (3*R*S^2) |Modify by J. Osorio (3/19/2013)

    ! Iterate for subdaily flow/sediment routing
    do ii=1, control_data%nstep

      if (ii==1) qpnd_last=conservation_data%dtp_ivol(sb)

      qout = 0.; qovmax = 0; depaddon = 0.
      qin = hydrology_data%hhvaroute(2, topology_data%ihout, ii)  ! M^3
      sedin = hydrology_data%hhvaroute(3, topology_data%ihout, ii)  ! Tons

      ! Estimate water depth
      qdepth = (3.*qpnd*conservation_data%dtp_lwratio(sb)*hydrology_data%ch_s(2, sb)**2)**0.33333

      ! Skip to next time step if no ponding occurs

      if (conservation_data%dtp_stagdis(sb)==0) then
        ! Calculate weir outflow
        do k = 1, conservation_data%dtp_numstage(sb)
          qstage = 0.

          ! Calculate weir discharge

          if (conservation_data%dtp_weirtype(sb, k)==2) then
            ! Circular weir
            conservation_data%dtp_depweir(sb, k) = conservation_data%dtp_diaweir(sb, k) + conservation_data%dtp_addon(sb, k)

            if (qdepth>conservation_data%dtp_depweir(sb, k)) then
              ! Fully submerged
              qdepth = qdepth - conservation_data%dtp_depweir(sb, k)
              watdepact = qdepth + conservation_data%dtp_diaweir(sb, k) / 2
              warea = 3.14159 * conservation_data%dtp_diaweir(sb, k) ** 2 / 4.

              ! Orifice equation
              qstage = conservation_data%dtp_cdis(sb, k) * 0.6 * warea * &
                sqrt(19.6 * watdepact)  ! M3/s/unit
              qstage = qstage * conservation_data%dtp_numweir(sb) * 60. * control_data%idt  ! M^3
            else
              ! Partially submerged
              watdepact = max(qdepth - conservation_data%dtp_addon(sb, k), 0.)
              conservation_data%dtp_wrwid(sb, k) = conservation_data%dtp_diaweir(sb, k) * 0.667

              ! Weir/orifice discharge
              qstage = conservation_data%dtp_cdis(sb, k) * 1.84 * conservation_data%dtp_wrwid(sb, k) * &
                watdepact ** 1.5  ! M3/s
              qstage = qstage * conservation_data%dtp_numweir(sb) * 60. * control_data%idt  ! M^3
            end if

          else
            ! Rectangular weir
            watdepact = max(qdepth - conservation_data%dtp_addon(sb, k), 0.)

            ! Estimate weir/orifice discharge
            qstage = conservation_data%dtp_cdis(sb, k) * 1.84 * conservation_data%dtp_wrwid(sb, k) * &
              watdepact ** 1.5  ! M3/s     The Bureau of Reclamation, in their Water Measurement Manual, SI units
            qstage = qstage * conservation_data%dtp_numweir(sb) * 60. * control_data%idt  ! M^3

          end if

          qout = qout + qstage
        end do

        ! Limit total outflow amount less than available water above addon
        if (qout>qpnd-qaddon) qout = max(qpnd - qaddon, 0.)

        ! Flow over the emergency weir
        watdepact = qdepth - (conservation_data%dtp_depweir(sb, 1) + conservation_data%dtp_addon(sb, 1))
        if (conservation_data%dtp_weirtype(sb, k)==1 .and. watdepact>0.) then
          qstage = conservation_data%dtp_cdis(sb, k) * 1.84 * &
            conservation_data%dtp_totwrwid(sb) * (watdepact ** 1.5) * 60. * control_data%idt  ! M3/s
          qout = qout + qstage
        end if

      else
        ! Use stage-discharge relationship if available
        if (conservation_data%dtp_stagdis(sb)==1) then
          select case (conservation_data%dtp_reltype(sb))
          case(1)  ! 1 is exponential function
            qout = conservation_data%dtp_coef1(sb) * exp(conservation_data%dtp_expont(sb) * qdepth) + &
              conservation_data%dtp_intcept(sb)
          case(2)  ! 2 is Linear function
            qout = conservation_data%dtp_coef1(sb) * qdepth + conservation_data%dtp_intcept(sb)
          case(3)  ! 3 is logarthmic function
            qout = conservation_data%dtp_coef1(sb) * log(qdepth) + conservation_data%dtp_intcept(sb)
          case(4)  ! 4 is power function
            qout = conservation_data%dtp_coef1(sb) * (qdepth**3) + conservation_data%dtp_coef2(sb) * &
              (qdepth**2) + conservation_data%dtp_coef3(sb) * qdepth + conservation_data%dtp_intcept(sb)
          case(5)
            qout = conservation_data%dtp_coef1(sb)*(qdepth**conservation_data%dtp_expont(sb))+ &
              conservation_data%dtp_intcept(sb)
          end select
          qout = qout * 60. * control_data%idt
        end if  ! End of stage-discharge calculation
      end if

      ! Check mass balance for flow
      if (qout>qpnd) then  ! No detention occurs
        qout = qpnd
        qpnd = 0.
      else  ! Detention occurs
        ! Estimating surface area of water
        backup_length = qdepth / hydrology_data%ch_s(2, sb)
        seep_sa = backup_length/conservation_data%dtp_lwratio(sb) &
          + (4. * conservation_data%dtp_lwratio(sb) * qdepth**2) / 3.  ! Note: SSA = w + (4*l*d^2)/(3*w) |Modify by J. Osorio (3/20/2013)
        evap_sa = (2. * backup_length**2) / (3. * conservation_data%dtp_lwratio(sb))  ! Note: ESA = 2 * w * l / 3 |Modify by J. Osorio (3/20/2013)

        ! Converting surface area to hectares (ha)
        seep_sa = seep_sa / 10000.0
        evap_sa = evap_sa / 10000.0

        ! Estimate rainfall, evapotranspiration, and seepage
        pcp_vol  = 10.0 * water_flux_data%sub_subp_dt(sb, ii) * evap_sa  ! M^3
        evap_vol = 10.0 * conservation_data%dtp_evrsv(sb) * water_flux_data%pet_day * evap_sa  ! M^3
        seep_vol = 10.0 * hydrology_data%ch_k(2, sb) * seep_sa * control_data%idt / 60.  ! M^3

        ! Check mass balance for water in the pond
        qpnd = qpnd_last + qin + pcp_vol - qout - evap_vol &
          - seep_vol
        if (qpnd<0) qpnd = 0.
      end if

      if (qpnd>1e-6) then
        spndconc = sedpnd / qpnd  ! Initial sed conc, tons/m3
      else
        spndconc = 0
      end if

      qpnd_last=qpnd

      ! Mass balance for sediment
      sedout = spndconc * qout  ! Tons
      sedpnd = sedpnd_last + sedin - sedout
      if (sedout > sedpnd) then
        sedout = sedpnd
        sedpnd = 0
      end if

      sedpnd_last=sedpnd

      ! Store flow/sediment out of the pond at the subbasin outlet
      hydrology_data%hhvaroute(2, topology_data%ihout, ii) = max(0., qout)
      hydrology_data%hhvaroute(3, topology_data%ihout, ii) = max(0., sedout)

      write (33333,'(8f10.2,4f10.6)') qin, &
        qpnd, qout, qstage, pcp_vol, evap_vol, seep_vol, sedin, sedpnd, sedout

    end do  ! Outermost do loop ends here

    ! Store end-of-day values for next day
    conservation_data%dtp_ivol(sb) = qpnd  ! M^3
    conservation_data%dtp_ised(sb) = sedpnd  ! Tons

  end subroutine bmp_det_pond
end module swat_bmp_det_pond_kernel
