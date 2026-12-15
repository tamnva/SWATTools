module swat_surq_greenampt_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_lids_kernel, only: lids
  use parm, only: conservation_data, control_data, hydrology_data, indices_data, input_data, &
    & management_data, soil_data, topology_data, water_flux_data, water_state_data, weather_data
  implicit none
  private
  public :: surq_greenampt
contains

  subroutine surq_greenampt

    !> @brief Predicts daily runoff given breakpoint precipitation and snow melt
    !!
    !! @details
    !! Using the Green & Ampt technique
    !! @param[in] control_data%idt
    !!     length of time step used to report precipitation data for sub-daily modeling (units:
    !!     minutes)
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] control_data%iyr
    !!     year being simulated (eg 1980) (units: year)
    !! @param[in] control_data%nstep
    !!     max number of time steps per day
    !! @param[in,out] hydrology_data%newrti(:)
    !!     infiltration rate for last time step from the previous day (units: mm/hr)
    !! @param[in] control_data%nstep
    !!     number of rainfall time steps for day
    !! @param[in] weather_data%precipdt(:)
    !!     precipitation for the time step during day (units: mm H2O)
    !! @param[in] soil_data%sol_k(1,:)
    !!     saturated hydraulic conductivity of 1st soil layer (units: mm/hr)
    !! @param[in] soil_data%sol_por(:,:)
    !!     total porosity of soil layer expressed as a fraction of the total volume
    !! @param[in] soil_data%sol_sumfc(:)
    !!     amount of water held in the soil profile at field capacity (units: mm H2O)
    !! @param[in] water_state_data%sol_sw(:)
    !!     amount of water stored in soil profile on any given day (units: mm H2O)
    !! @param[in,out] management_data%swtrg(:)
    !!     rainfall event flag: 0: no rainfall event over midnight 1: rainfall event over midnight
    !! @param[in] hydrology_data%wfsh(:)
    !!     average capillary suction at wetting front (units: mm)
    !! @param[out] water_flux_data%hhqday(:)
    !!     surface runoff generated each hour of day in HRU (units: mm H2O)
    !! @param[out] water_flux_data%surfq(:)
    !!     surface runoff for the day in HRU (units: mm H2O)
    !! @par Local definitions
    !! - adj_hc: adjusted hydraulic conductivity (units: mm/hr)
    !! - cuminf(:): cumulative infiltration for day (units: mm H2O)
    !! - cumr(:): cumulative rainfall for day (units: mm H2O)
    !! - dthet: initial moisture deficit (units: mm/mm)
    !! - excum(:): cumulative runoff for day (units: mm H2O)
    !! - exinc(:): runoff for time step (units: mm H2O)
    !! - f1: test value for cumulative infiltration (units: mm H2O)
    !! - j: HRU number
    !! - k: counter
    !! - kk: hour of day in which runoff is generated (units: hour)
    !! - psidt: suction at wetting front*initial moisture deficit (units: mm)
    !! - rateinf(:): infiltration rate for time step (units: mm/hr)
    !! - rintns(:): rainfall intensity (units: mm/hr)
    !! - soilw: amount of water in soil profile (units: mm H2O)
    !! - tst: test value for cumulative infiltration (units: mm H2O)
    !! @par Called routines
    !! - Intrinsic: Sum, Exp, real*8, Mod
    !!


    ! Local variables
    integer(int64) :: j, k, kk, sb, ii, ida
    real(real64) :: adj_hc, dthet, soilw, psidt, tst, f1
    real(real64) :: urban_prec
    real(real64), dimension (control_data%nstep+1) :: cumr, cuminf, excum, exinc, rateinf
    real(real64), dimension (control_data%nstep+1) :: rintns
    ! Array location #1 is for last time step of prev day

    j = indices_data%ihru
    sb = topology_data%hru_sub(j)
    ida=control_data%iida

    ! Reset values for day
    cumr = 0.
    cuminf = 0.
    excum = 0.
    exinc = 0.
    rateinf = 0.
    rintns = 0.

    ! Calculate effective hydraulic conductivity
    adj_hc = 0.
    adj_hc = (56.82 * soil_data%sol_k(1, j) ** 0.286) &
      / (1. + 0.051 * exp(0.062 * hydrology_data%cnday(j))) - 2.
    if (adj_hc <= 0.) adj_hc = 0.001

    dthet = 0.
    if (management_data%swtrg(j) == 1) then
      management_data%swtrg(j) = 0
      dthet = 0.001 * soil_data%sol_por(1, j) * 0.95
      rateinf(1) = hydrology_data%newrti(j)
      hydrology_data%newrti(j) = 0.
    else
      soilw = 0.
      if (water_state_data%sol_sw(j) >= soil_data%sol_sumfc(j)) then
        soilw = 0.999 * soil_data%sol_sumfc(j)
      else
        soilw = water_state_data%sol_sw(j)
      end if
      dthet = (1. - soilw / soil_data%sol_sumfc(j)) * soil_data%sol_por(1, j) * 0.95
      rateinf(1) = 2000.
    end if

    psidt = 0.
    psidt = dthet * hydrology_data%wfsh(j)

    k = 1
    rintns(1) = 60. * weather_data%precipdt(2) / dfloat(control_data%idt)  ! Urban 60./idt  NK Feb 4,08

    do k = 2, control_data%nstep+1
      ! Calculate total amount of rainfall during day for time step
      cumr(k) = cumr(k-1) + weather_data%precipdt(k)
      ! And rainfall intensity for time step
      rintns(k) = 60. * weather_data%precipdt(k+1) / dfloat(control_data%idt)  ! Urban 60./idt NK Feb 4,08

      ! If rainfall intensity is less than infiltration rate
      ! Everything will infiltrate
      if (rateinf(k-1) >= rintns(k-1)) then
        cuminf(k) = cuminf(k-1) + rintns(k-1) * dfloat(control_data%idt) / 60.  ! Urban 60./idt NK Feb 4,08
        if (excum(k-1) > 0.) then
          excum(k) = excum(k-1)
          exinc(k) = 0.
        else
          excum(k) = 0.
          exinc(k) = 0.
        end if
      else
        ! If rainfall intensity is greater than infiltration rate
        ! Find cumulative infiltration for time step by successive
        ! Substitution
        tst = 0.
        tst = adj_hc * dfloat(control_data%idt) / 60.  ! Urban 60./idt NK Feb 4,08
        do
          f1 = 0.
          f1 = cuminf(k-1) + adj_hc * dfloat(control_data%idt) / 60. + &
            psidt * log((tst + psidt)/(cuminf(k-1) + psidt))
          if (abs(f1 - tst) <= 0.001) then
            cuminf(k) = f1
            excum(k) = cumr(k) - cuminf(k)
            exinc(k) = excum(k) - excum(k-1)
            if (exinc(k) < 0.) exinc(k) = 0.
            water_flux_data%hhqday(k-1) = exinc(k)
            exit
          else
            tst = f1
          end if
        end do
      end if

      ! Urban Impervious cover
      if (conservation_data%iurban(j)>0) then
        ! Runoff from pervious area
        water_flux_data%hhqday(k-1) = water_flux_data%hhqday(k-1) * (1.- conservation_data%fcimp(conservation_data%urblu(j)))

        ! Add runoff from a LID and its upstream drainage areas (green roof, rain garden, cistern, and porous pavement)
        urban_prec = max(0., weather_data%precipdt(k) - hydrology_data%abstinit)
        do kk=1, conservation_data%nlid(sb)
          if (conservation_data%lid_onoff(sb, kk)==1.and. &
            conservation_data%lid_lunam(sb, kk)==input_data%urbname(conservation_data%urblu(j))) then
            call lids(sb, j, k, kk, urban_prec)
            exit
          end if
        end do

        conservation_data%lid_qsurf_total = 0.
        conservation_data%lid_farea_sum = 0.
        do ii = 1, 4
          if (conservation_data%lid_farea(j, ii) > 0) then
            if (ii==1) then
              if (conservation_data%cs_grcon(sb, kk)==0) then
                conservation_data%lid_farea_sum = conservation_data%lid_farea_sum + conservation_data%lid_farea(j, ii)
                conservation_data%lid_qsurf_total = conservation_data%lid_qsurf_total + conservation_data%lid_qsurf(j, ii)  ! Jaehak 2021. lid_qsurf is mm normalized to the entire HRU.
              end if
            else
              conservation_data%lid_farea_sum = conservation_data%lid_farea_sum + conservation_data%lid_farea(j, ii)
              conservation_data%lid_qsurf_total = conservation_data%lid_qsurf_total + conservation_data%lid_qsurf(j, ii)
            end if
          end if
        end do

        conservation_data%ubnrunoff(k-1) = urban_prec * conservation_data%fcimp(conservation_data%urblu(j)) &
          * (1 - conservation_data%lid_farea_sum) + conservation_data%lid_qsurf_total  ! Lid_qsurf is mm normalized to the entire HRU.
      else
        conservation_data%ubnrunoff(k-1) = 0.
      end if

      if (conservation_data%ubnrunoff(k-1)<0)  conservation_data%ubnrunoff(k-1) = 0.

      ! Daily total runoff
      water_flux_data%surfq(j) = water_flux_data%surfq(j) + water_flux_data%hhqday(k-1) + conservation_data%ubnrunoff(k-1)

      ! Calculate new rate of infiltration
      rateinf(k) = adj_hc * (psidt / (cuminf(k) + 1.e-6) + 1.)

      ! Adjust initial abstraction for the next time steop. Jaehak 2021
      if (weather_data%precipdt(k)>0) then
        hydrology_data%abstinit = max(hydrology_data%abstinit - weather_data%precipdt(k), 0.)
      else
        hydrology_data%abstinit = min(hydrology_data%iabstr, hydrology_data%abstinit + water_flux_data%pet_day / control_data%nstep)
      end if

    end do

    if (sum(weather_data%precipdt) > 12.) then
      management_data%swtrg(j) = 1
      hydrology_data%newrti(j) = rateinf(control_data%nstep)
    end if

    return
    5000 format(//,'Excess rainfall calculation for day ', i3,' of year ', &
      i4,' for sub-basin', i4,'.', /)
    5001 format(t2,'Time', t9,'Incremental', t22,'Cumulative', t35,'Rainfall', &
      t45,'Infiltration', t59,'Cumulative', t71,'Cumulative', t82, &
      'Incremental', /, t2,'Step', t10,'Rainfall', t23,'Rainfall', &
      t35,'Intensity', t49,'Rate', t58,'Infiltration', t73,'Runoff', &
      t84,'Runoff', /, t12,'(mm)', t25,'(mm)', t36,'(mm/h)', t48, &
      '(mm/h)', t62,'(mm)', t74,'(mm)', t85,'(mm)', /)
    5002 format(i5, t12, f5.2, t24, f6.2, t36, f6.2, t47, f7.2, t61, f6.2, t73, f6.2, &
      t84, f6.2)
  end subroutine surq_greenampt
end module swat_surq_greenampt_kernel
