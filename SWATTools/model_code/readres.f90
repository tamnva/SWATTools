module swat_readres_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_caps_kernel, only: caps
  use parm, only: control_data, hydrology_data, indices_data, management_data, output_data, &
    & sediment_data, topology_data, water_flux_data, water_state_data, watershed_data
  implicit none
  private
  public :: readres
contains

  subroutine readres

    !> @brief The purpose of this subroutine is to read in data from the reservoir
    !!
    !! @details
    !! Input file (.res)
    !! @param[in] indices_data%i
    !!     reservoir number
    !! @param[in] control_data%nbyr
    !!     number of calendar years simulated
    !! @param[out] hydrology_data%br1(:)
    !!     1st shape parameter for reservoir surface area equation
    !! @param[out] hydrology_data%br2(:)
    !!     2nd shape parameter for reservoir surface area equation
    !! @param[out] water_flux_data%evrsv(:)
    !!     lake evaporation coefficient
    !! @param[out] management_data%iflod1r(:)
    !!     beginning month of non-flood season (needed if IRESCO=2)
    !! @param[out] management_data%iflod2r(:)
    !!     ending month of non-flood season (needed if IRESCO=2)
    !! @param[out] topology_data%iresco(:)
    !!     outflow simulation code: 0 compute outflow for uncontrolled reservoir with average annual
    !!     release rate 1 measured monthly outflow 2 simulated controlled outflow-target release 3
    !!     measured daily outflow 4 stage/volume/outflow relationship
    !! @param[out] control_data%iyres(:)
    !!     year of the simulation that the reservoir becomes operational
    !! @param[out] management_data%mores(:)
    !!     month the reservoir becomes operational
    !! @param[out] management_data%ndtargr(:)
    !!     number of days to reach target storage from current reservoir storage (needed if
    !!     IRESCO=2) (units: days)
    !! @param[out] hydrology_data%oflowmn(:,:)
    !!     minimum daily ouflow for the month (read in as m^3/s and converted to m^3/day) (units:
    !!     m^3/day)
    !! @param[out] hydrology_data%oflowmx(:,:)
    !!     maximum daily ouflow for the month (read in as (units: m^3/day)
    !! @param[out] hydrology_data%oflowmn_fps
    !!     minimum reservoir outflow as a fraction of the principal spillway volume (0-1) m^3/s and
    !!     converted to m^3/day) (units: fraction)
    !! @param[out] hydrology_data%res_esa(:)
    !!     reservoir surface area when reservoir is filled to emergency spillway (units: ha)
    !! @param[out] water_state_data%res_evol(:)
    !!     volume of water needed to fill the reservoir to the emergency spillway (read in as 10^4
    !!     m^3 and converted to m^3) (units: m**3)
    !! @param[out] hydrology_data%res_k(:)
    !!     hydraulic conductivity of the reservoir bottom (units: mm/hr)
    !! @param[out] sediment_data%res_nsed(:)
    !!     normal amount of sediment in reservoir (read in as mg/L and convert to kg/L) (units:
    !!     kg/L)
    !! @param[out] hydrology_data%res_psa(:)
    !!     reservoir surface area when reservoir is filled to principal spillway (units: ha)
    !! @param[out] water_state_data%res_pvol(:)
    !!     volume of water needed to fill the reservoir to the principal spillway (read in as 10^4
    !!     m^3 and converted to m^3) (units: m**3)
    !! @param[out] hydrology_data%res_rr(:)
    !!     average daily principal spillway release volume (read in as a release rate in m^3/s and
    !!     converted to m^3/day) (units: m**3/day)
    !! @param[out] sediment_data%res_sed(:)
    !!     amount of sediment in reservoir (read in as mg/L and converted to kg/L) (units: kg/L)
    !! @param[out] topology_data%res_sub(:)
    !!     number of subbasin reservoir is in (weather for the subbasin is used for the reservoir)
    !! @param[out] water_state_data%res_vol(:)
    !!     reservoir volume (read in as 10^4 m^3 and converted to m^3) (units: m**3)
    !! @param[out] hydrology_data%res_out(:,:,:)
    !!     measured average daily outflow from the reservoir for the month (needed if IRESCO=1)
    !!     (read in as m**3/s and converted to m**3/day) (units: m**3/day)
    !! @param[out] sedstlr(:)
    !!     sediment settling rate
    !! @param[out] hydrology_data%starg(:,:)
    !!     monthly target reservoir storage (needed if IRESCO=2) (read in as 10^4 m^3 and converted
    !!     to m^3) (units: m**3)
    !! @param[out] hydrology_data%starg_fps
    !!     target volume as a fraction of the principal spillway volume (.1-5) Wshd_resfr (units:
    !!     fraction)
    !! @param[out] sediment_data%wshd_ressed
    !!     total amount of suspended sediment in reservoirs in the watershed (units: metric tons)
    !! @param[out] watershed_data%wshd_resv
    !!     total volume of water in all reservoirs in the watershed (units: m**3)
    !! @param[out] hydrology_data%wuresn(:,:)
    !!     average amount of water withdrawn from reservoir each month for consumptive water use
    !!     (read in as 10^4 m^3 and converted to m^3) (units: m**3)
    !! @param[out] hydrology_data%wurtnf(:)
    !!     fraction of water removed from the reservoir via WURESN which is returned and becomes
    !!     flow from the reservoir outlet
    !! @par Local definitions
    !! - eof: end of file flag
    !! - j: counter
    !! - lnvol: variable to hold denominator value
    !! - mon: counter
    !! - titldum: title line in .res file (not used in program) (units: NA)
    !! - res_d50: median particle diameter of sediment (units: micrometers)
    !! - resdayo: name of daily reservoir outflow file (needed if IRESCO = 3) (units: NA)
    !! - resdif: difference in volume held in reservoir at emergency spillway and at principal
    !! - resdif: spillway (units: m^3 H2O)
    !! - resmono: name of monthly reservoir outflow file (needed if IRESCO = 1) (units: NA)
    !! - targ: target reservoir volume (units: 10^4 m^3 H2O)
    !! @par Called routines
    !! - SWAT: readlwq, caps
    !! - Intrinsic: Log10
    !!

    ! Local variables
    real(real64) :: res_d50mm

    character (len=80) :: titldum
    character (len=13) :: resdayo, resmono
    integer(int64) :: eof, mon, j
    real(real64) :: resdif, targ, lnvol, res_d50

    ! Initialize local variables
    resdayo = ""
    resmono = ""
    eof = 0
    res_d50 = 0.

    ! Read in data from .res file
    do
      read (105, 1000, iostat=eof) titldum
      if (eof < 0) exit
      read (105, *, iostat=eof) topology_data%res_sub(indices_data%i)
      if (eof < 0) exit
      read (105, *, iostat=eof) management_data%mores(indices_data%i)
      if (eof < 0) exit
      read (105, *, iostat=eof) control_data%iyres(indices_data%i)
      if (eof < 0) exit
      read (105, *, iostat=eof) hydrology_data%res_esa(indices_data%i)
      if (eof < 0) exit
      read (105, *, iostat=eof) water_state_data%res_evol(indices_data%i)
      if (eof < 0) exit
      read (105, *, iostat=eof) hydrology_data%res_psa(indices_data%i)
      if (eof < 0) exit
      read (105, *, iostat=eof) water_state_data%res_pvol(indices_data%i)
      if (eof < 0) exit
      read (105, *, iostat=eof) water_state_data%res_vol(indices_data%i)
      if (eof < 0) exit
      read (105, *, iostat=eof) sediment_data%res_sed(indices_data%i)
      if (eof < 0) exit
      read (105, *, iostat=eof) sediment_data%res_nsed(indices_data%i)
      if (eof < 0) exit
      read (105, *, iostat=eof) res_d50
      if (eof < 0) exit
      read (105, *, iostat=eof) hydrology_data%res_k(indices_data%i)
      if (eof < 0) exit
      read (105, *, iostat=eof) topology_data%iresco(indices_data%i)
      if (eof < 0) exit
      read (105, 1000, iostat=eof) titldum
      if (eof < 0) exit
      read (105, *, iostat=eof) (hydrology_data%oflowmx(mon, indices_data%i), mon = 1, 6)
      if (eof < 0) exit
      read (105, 1000, iostat=eof) titldum
      if (eof < 0) exit
      read (105, *, iostat=eof) (hydrology_data%oflowmx(mon, indices_data%i), mon = 7, 12)
      if (eof < 0) exit
      read (105, 1000, iostat=eof) titldum
      if (eof < 0) exit
      read (105, *, iostat=eof) (hydrology_data%oflowmn(mon, indices_data%i), mon = 1, 6)
      if (eof < 0) exit
      read (105, 1000, iostat=eof) titldum
      if (eof < 0) exit
      read (105, *, iostat=eof) (hydrology_data%oflowmn(mon, indices_data%i), mon = 7, 12)
      if (eof < 0) exit
      read (105, *, iostat=eof) hydrology_data%res_rr(indices_data%i)
      if (eof < 0) exit
      read (105, 1100, iostat=eof) resmono
      if (eof < 0) exit
      read (105, *, iostat=eof) management_data%iflod1r(indices_data%i)
      if (eof < 0) exit
      read (105, *, iostat=eof) management_data%iflod2r(indices_data%i)
      if (eof < 0) exit
      read (105, *, iostat=eof) management_data%ndtargr(indices_data%i)
      if (eof < 0) exit
      read (105, 1000, iostat=eof) titldum
      if (eof < 0) exit
      read (105, *, iostat=eof) (hydrology_data%starg(mon, indices_data%i), mon = 1, 6)
      if (eof < 0) exit
      read (105, 1000, iostat=eof) titldum
      if (eof < 0) exit
      read (105, *, iostat=eof) (hydrology_data%starg(mon, indices_data%i), mon = 7, 12)
      if (eof < 0) exit
      read (105, 1100, iostat=eof) resdayo
      if (eof < 0) exit
      read (105, 1000, iostat=eof) titldum
      if (eof < 0) exit
      read (105, *, iostat=eof) (hydrology_data%wuresn(mon, indices_data%i), mon = 1, 6)
      if (eof < 0) exit
      read (105, 1000, iostat=eof) titldum
      if (eof < 0) exit
      read (105, *, iostat=eof) (hydrology_data%wuresn(mon, indices_data%i), mon = 7, 12)
      if (eof < 0) exit
      read (105, *, iostat=eof) hydrology_data%wurtnf(indices_data%i)
      if (eof < 0) exit
      read (105, *, iostat=eof) water_flux_data%evrsv(indices_data%i)
      if (eof < 0) exit
      read (105, *, iostat=eof) hydrology_data%oflowmn_fps(indices_data%i)
      if (eof < 0) exit
      read (105, *, iostat=eof) hydrology_data%starg_fps(indices_data%i)
      if (eof < 0) exit
      read (105, *, iostat=eof) control_data%nostep
      if (eof < 0) exit
      read (105, *, iostat=eof) hydrology_data%weirc(indices_data%i)
      if (eof < 0) exit
      read (105, *, iostat=eof) hydrology_data%weirk(indices_data%i)
      if (eof < 0) exit
      read (105, *, iostat=eof) hydrology_data%weirw(indices_data%i)
      if (eof < 0) exit
      read (105, *, iostat=eof) hydrology_data%acoef(indices_data%i)
      if (eof < 0) exit
      read (105, *, iostat=eof) hydrology_data%bcoef(indices_data%i)
      if (eof < 0) exit
      read (105, *, iostat=eof) hydrology_data%ccoef(indices_data%i)
      if (eof < 0) exit
      ! Code added for C. Ikenberry to swicth from new (1) to old (0) equations in resnut.f
      read (105, *, iostat=eof) topology_data%ires_nut
      if (eof < 0) exit
      exit
    end do

    ! Set default values
    if (topology_data%res_sub(indices_data%i) <= 0) topology_data%res_sub(indices_data%i) = 1
    if (management_data%ndtargr(indices_data%i) <= 0) management_data%ndtargr(indices_data%i) = 15
    if (res_d50 <= 0) res_d50 = 10.
    if (control_data%nostep <= 0) control_data%nostep = 24
    if (hydrology_data%weirc(indices_data%i) <= 0) hydrology_data%weirc(indices_data%i) = 1.
    if (hydrology_data%weirk(indices_data%i) <= 0) hydrology_data%weirk(indices_data%i) = 150000.0
    if (hydrology_data%weirw(indices_data%i) <= 0) hydrology_data%weirw(indices_data%i) = 2.0
    if (hydrology_data%acoef(indices_data%i) <= 0) hydrology_data%acoef(indices_data%i) = 1.0
    if (hydrology_data%bcoef(indices_data%i) <= 0) hydrology_data%bcoef(indices_data%i) = 1.75
    if (hydrology_data%ccoef(indices_data%i) <= 0) hydrology_data%ccoef(indices_data%i) = 1.0
    if (water_state_data%res_pvol(indices_data%i) + water_state_data%res_evol(indices_data%i) > 0.) then
      if (water_state_data%res_pvol(indices_data%i) <= 0) water_state_data%res_pvol(indices_data%i) = 0.9 * water_state_data%res_evol(indices_data%i)
    else
      if (water_state_data%res_pvol(indices_data%i) <= 0) water_state_data%res_pvol(indices_data%i) = 60000.0
    end if
    if (water_state_data%res_evol(indices_data%i) <= 0.0) water_state_data%res_evol(indices_data%i) = 1.11 * water_state_data%res_pvol(indices_data%i)
    if (hydrology_data%res_psa(indices_data%i) <= 0.0) hydrology_data%res_psa(indices_data%i) = 0.08 * water_state_data%res_pvol(indices_data%i)
    if (hydrology_data%res_esa(indices_data%i) <= 0.0) hydrology_data%res_esa(indices_data%i) = 1.5 * hydrology_data%res_psa(indices_data%i)
    targ = 0.
    targ = water_state_data%res_pvol(indices_data%i) + 0.1 * (water_state_data%res_evol(indices_data%i) - water_state_data%res_pvol(indices_data%i))
    if (water_state_data%res_vol(indices_data%i) < 0.0) water_state_data%res_vol(indices_data%i) = 0.0
    if (water_flux_data%evrsv(indices_data%i) <= 0.) water_flux_data%evrsv(indices_data%i) = 0.6

    ! Convert units
    water_state_data%res_evol(indices_data%i) = water_state_data%res_evol(indices_data%i) * 10000.  ! 10**4 m**3 => m**3
    water_state_data%res_pvol(indices_data%i) = water_state_data%res_pvol(indices_data%i) * 10000.  ! 10**4 m**3 => m**3
    water_state_data%res_vol(indices_data%i) = water_state_data%res_vol(indices_data%i) * 10000.  ! 10**4 m**3 => m**3
    hydrology_data%res_rr(indices_data%i) = hydrology_data%res_rr(indices_data%i) * 86400.  ! M**3/s => m**3/day
    sediment_data%res_sed(indices_data%i) = sediment_data%res_sed(indices_data%i) * 1.e-6  ! Mg/L => ton/m^3
    res_d50mm = res_d50 / 1000.  ! Micrometers to millimeters

    sediment_data%res_san(indices_data%i) = sediment_data%res_sed(indices_data%i) * 0.
    sediment_data%res_sil(indices_data%i) = sediment_data%res_sed(indices_data%i) * 1.
    sediment_data%res_cla(indices_data%i) = sediment_data%res_sed(indices_data%i) * 0.
    sediment_data%res_sag(indices_data%i) = sediment_data%res_sed(indices_data%i) * 0.
    sediment_data%res_lag(indices_data%i) = sediment_data%res_sed(indices_data%i) * 0.
    sediment_data%res_gra(indices_data%i) = 0.

    sediment_data%res_nsed(indices_data%i) = sediment_data%res_nsed(indices_data%i) * 1.e-6  ! Mg/L => ton/m^3

    sediment_data%velsetlr(indices_data%i) = 24. * 411. * res_d50mm ** 2.

    do mon = 1, 12
      hydrology_data%wuresn(mon, indices_data%i) = hydrology_data%wuresn(mon, indices_data%i) * 10000.  ! 10**4 m**3 => m**3
      hydrology_data%starg(mon, indices_data%i) = hydrology_data%starg(mon, indices_data%i) * 10000.  ! 10**4 m**3 => m**3
      hydrology_data%oflowmx(mon, indices_data%i) = hydrology_data%oflowmx(mon, indices_data%i) * 86400.  ! M**3/s => m**3/day
      hydrology_data%oflowmn(mon, indices_data%i) = hydrology_data%oflowmn(mon, indices_data%i) * 86400.  ! M**3/s => m**3/day
    end do

    if (hydrology_data%starg_fps(indices_data%i) < 1.e-6) hydrology_data%starg_fps(indices_data%i) = 1.
    hydrology_data%starg_fps(indices_data%i) = hydrology_data%starg_fps(indices_data%i) * water_state_data%res_pvol(indices_data%i)
    hydrology_data%oflowmn_fps(indices_data%i) = hydrology_data%oflowmn_fps(indices_data%i) * water_state_data%res_pvol(indices_data%i)


    ! Open daily reservoir outflow file
    if (topology_data%iresco(indices_data%i) == 3) then
      call caps(resdayo)
      open (350+indices_data%i, file=resdayo)
      read (350+indices_data%i, 1000) titldum
    end if

    ! Initialize watershed reservoir parameters
    output_data%wshd_resfr = output_data%wshd_resfr + 1.  ! Need to check this and modify (??)
    watershed_data%wshd_resv = watershed_data%wshd_resv + water_state_data%res_vol(indices_data%i)
    sediment_data%wshd_ressed = sediment_data%wshd_ressed + water_state_data%res_vol(indices_data%i) * sediment_data%res_sed(indices_data%i)

    ! Calculate shape parameters for surface area equation
    resdif = 0.
    resdif = water_state_data%res_evol(indices_data%i) - water_state_data%res_pvol(indices_data%i)
    if ((hydrology_data%res_esa(indices_data%i) - hydrology_data%res_psa(indices_data%i)) > 0. .and. resdif > 0.) then
      lnvol = 0.
      lnvol = log10(water_state_data%res_evol(indices_data%i)) - log10(water_state_data%res_pvol(indices_data%i))
      if (lnvol > 1.e-4) then
        hydrology_data%br2(indices_data%i) = (log10(hydrology_data%res_esa(indices_data%i)) - log10(hydrology_data%res_psa(indices_data%i))) / lnvol
      else
        hydrology_data%br2(indices_data%i) = (log10(hydrology_data%res_esa(indices_data%i)) - log10(hydrology_data%res_psa(indices_data%i))) / 0.001
      end if
      if (hydrology_data%br2(indices_data%i) > 0.9) then
        hydrology_data%br2(indices_data%i) = 0.9
        hydrology_data%br1(indices_data%i) = hydrology_data%res_psa(indices_data%i)/(water_state_data%res_pvol(indices_data%i) ** 0.9)
      else
        hydrology_data%br1(indices_data%i) = hydrology_data%res_esa(indices_data%i)/(water_state_data%res_evol(indices_data%i) ** hydrology_data%br2(indices_data%i))
      end if
    else
      hydrology_data%br2(indices_data%i) = 0.9
      hydrology_data%br1(indices_data%i) = hydrology_data%res_psa(indices_data%i)/(water_state_data%res_pvol(indices_data%i) ** 0.9)
    end if

    ! Calculate sediment settling rate
    if (control_data%ievent== 0) then
      sediment_data%sed_stlr(indices_data%i) = exp(-.184 * res_d50)
    else
      sediment_data%sed_stlr(indices_data%i) = exp(-.184 * res_d50 / control_data%nstep)  ! Urban modeling by J.Jeong
    end if
    ! Xx = res_stlr_co * res_d50
    ! Sediment_data%sed_stlr(i) = Exp(-xx)

    ! Read in monthly release data
    if (topology_data%iresco(indices_data%i) == 1) then
      call caps(resmono)
      open (101, file=resmono)
      read (101, 1000) titldum
      do j = 1, control_data%nbyr+2
        read (101, *, iostat=eof) (hydrology_data%res_out(indices_data%i, mon, j), mon = 1, 12)
        if (eof < 0) exit
        do mon = 1, 12
          ! Convert m**3/s => m**3/day
          hydrology_data%res_out(indices_data%i, mon, j) = hydrology_data%res_out(indices_data%i, mon, j) * 86400.
        end do
      end do
      close (101)
    end if

    close (105)

    return
    1000 format (a80)
    1100 format (a13)
  end subroutine readres
end module swat_readres_kernel
