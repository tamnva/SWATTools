module swat_urbanhr_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_sweep_kernel, only: sweep
  use parm, only: conservation_data, control_data, hydrology_data, indices_data, management_data, &
    & nitrogen_data, phosphorus_data, plant_data, sediment_data, topology_data, water_flux_data
  implicit none
  private
  public :: urbanhr
contains

  subroutine urbanhr

    !> @brief This subroutine computes loadings from urban areas using the A build-up/wash-off algorithm at subdaily time intervals
    !!
    !! @param[in] weather_data%al5
    !!     fraction of daily rainfall that occurs during 0.5h highest intensity
    !! @param[in] conservation_data%curbden(:)
    !!     curb length density in HRU (units: km/ha)
    !! @param[in] conservation_data%dirtmx(:)
    !!     maximum amount of solids allowed to build up on impervious surfaces (units: kg/curb km)
    !! @param[in] conservation_data%fimp(:)
    !!     fraction of HRU area that is impervious (both directly and indirectly connected) (units:
    !!     fraction)
    !! @param[in] topology_data%hru_km(:)
    !!     area of HRU in square kilometers (units: km^2)
    !! @param[in] control_data%iida
    !!     day being simulated (current julian date) (units: julian date)
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] management_data%isweep(:,:,:)
    !!     date of street sweeping operation (units: julian date)
    !! @param[in] conservation_data%iurban(:)
    !!     urban simulation code: 0 no urban sections in HRU 1 urban sections in HRU, simulate using
    !!     USGS regression equations 2 urban sections in HRU, simulate using build up/wash off
    !!     algorithm
    !! @param[in] management_data%nro(:)
    !!     sequence number of year in rotation
    !! @param[in] management_data%nsweep(:)
    !!     sequence number of street sweeping operation within the year
    !! @param[in] hydrology_data%peakr
    !!     peak runoff rate (units: m^3/s)
    !! @param[in] weather_data%precipday
    !!     precipitation for the day in HRU (units: mm H2O)
    !! @param[in,out] nitrogen_data%sedorgn(:)
    !!     amount of organic nitrogen in surface runoff in HRU for the day (units: kg N/ha)
    !! @param[in,out] phosphorus_data%sedorgp(:)
    !!     amount of organic phosphorus in surface runoff in HRU for the day (units: kg P/ha)
    !! @param[in,out] sediment_data%sedyld(:)
    !!     daily soil loss caused by water erosion (units: metric tons)
    !! @param[in] water_flux_data%surfq(:)
    !!     surface runoff for the day in HRU (units: mm H2O)
    !! @param[in,out] nitrogen_data%surqno3(:)
    !!     amount of NO3-N in surface runoff in HRU for the day (units: kg N/ha)
    !! @param[in,out] phosphorus_data%surqsolp(:)
    !!     amount of soluble phosphorus in surface runoff in HRU for the day (units: kg P/ha)
    !! @param[in] hydrology_data%tconc(:)
    !!     time of concentration (units: hr)
    !! @param[in] conservation_data%thalf(:)
    !!     time for the amount of solids on impervious areas to build up to 1/2 the maximum level
    !!     (units: days)
    !! @param[in] nitrogen_data%tnconc(:)
    !!     concentration of total nitrogen in suspended solid load from impervious areas (units: mg
    !!     N/kg sed)
    !! @param[in] nitrogen_data%tno3conc(:)
    !!     concentration of NO3-N in suspended solid load from impervious areas (units: mg NO3-N/kg
    !!     sed)
    !! @param[in] phosphorus_data%tpconc(:)
    !!     concentration of total phosphorus in suspended solid load from impervious areas (units:
    !!     mg P/kg sed)
    !! @param[in] conservation_data%twash(:)
    !!     time that solids have built-up on streets (units: days)
    !! @param[in] conservation_data%urbcoef(:)
    !!     wash-off coefficient for removal of constituents from an impervious surface (units: 1/mm)
    !! @param[in,out] sediment_data%ubntss(:)
    !!     TSS loading from urban impervious cover (units: metric tons)
    !! @param[in] conservation_data%urblu(:)
    !!     urban land type identification number from urban database
    !! @par Local definitions
    !! - cod: carbonaceous biological oxygen demand of surface runoff from urban area (units: kg)
    !! - dirt: amount of solids built up on impervious surfaces (units: kg/curb km)
    !! - dirto: amount of solids built up on impervious surfaces at the beginning of time step
    !! - dirto: (units: kg/ha)
    !! - j: HRU number
    !! - sus_sol: suspended solid loading in surface runoff from urban area (units: kg)
    !! - tn: total nitrogen in surface runoff from urban area (units: kg)
    !! - tp: total phosphorus in surface runoff from urban area (units: kg)
    !! - urbk: (units: 1/hr)
    !! @par Called routines
    !! - Intrinsic: Exp, Max, Log
    !! - SWAT: Regres, sweep
    !!

    ! Local variables
    real(real64) :: tno3

    real(real64) :: sus_sol, tn, tp, urbk, dirto, qdt
    real(real64) :: dirt
    integer(int64) :: j, k

    j = indices_data%ihru

    do k = 1, control_data%nstep

      select case (conservation_data%iurban(j))

      case (1, 2)  ! Build-up/wash-off algorithm

        ! Rainy day: no build-up, street cleaning allowed

        qdt = conservation_data%ubnrunoff(k) * 60./ dfloat(control_data%idt)  ! Urban runoff in mm/hr
        if (qdt > 0.025 .and. water_flux_data%surfq(j) > 0.1) then  ! SWMM : 0.001 in/hr (=0.0254mm/hr)

          ! Calculate amount of dirt on streets prior to wash-off
          dirt = 0.
          dirto = 0.
          dirto = conservation_data%dirtmx(conservation_data%urblu(j)) * conservation_data%twash(j) / &
            (conservation_data%thalf(conservation_data%urblu(j)) + conservation_data%twash(j))

          ! Calculate wash-off of solids
          urbk = 0.  ! Peakr -> hhqday for subdaily time steps 6/19/09 JJ
          urbk = conservation_data%urbcoef(conservation_data%urblu(j)) * qdt

          dirt = dirto * exp (- urbk * dfloat(control_data%idt) / 60.)
          if (dirt < 1.e-6) dirt = 0.0

          ! Set time to correspond to lower amount of dirt
          conservation_data%twash(j) = 0.
          conservation_data%twash(j) = conservation_data%thalf(conservation_data%urblu(j)) * dirt &
            / (conservation_data%dirtmx(conservation_data%urblu(j)) - dirt)
          sus_sol = 0.
          tn = 0.
          tp = 0.
          tno3 = 0.
          ! Amounts are kg/ha
          sus_sol = max(0., (dirto - dirt) * conservation_data%curbden(conservation_data%urblu(j)))
          tn = nitrogen_data%tnconc(conservation_data%urblu(j)) * sus_sol / 1.e6
          tp = phosphorus_data%tpconc(conservation_data%urblu(j)) * sus_sol / 1.e6
          tno3 = nitrogen_data%tno3conc(conservation_data%urblu(j)) * sus_sol / 1.e6

          sediment_data%ubntss(k) = (.001 * sus_sol * topology_data%hru_ha(j)) * conservation_data%fimp(conservation_data%urblu(j))
          nitrogen_data%surqno3(j) = tno3 * conservation_data%fimp(conservation_data%urblu(j)) + nitrogen_data%surqno3(j) * &
            (1. - conservation_data%fimp(conservation_data%urblu(j)))
          nitrogen_data%sedorgn(j) = (tn - tno3) * conservation_data%fimp(conservation_data%urblu(j)) + nitrogen_data%sedorgn(j) * &
            (1. - conservation_data%fimp(conservation_data%urblu(j)))
          phosphorus_data%sedorgp(j) = .75 * tp * conservation_data%fimp(conservation_data%urblu(j)) + phosphorus_data%sedorgp(j) * &
            (1. - conservation_data%fimp(conservation_data%urblu(j)))
          phosphorus_data%surqsolp(j) = .25 * tp * conservation_data%fimp(conservation_data%urblu(j)) + phosphorus_data%surqsolp(j) * &
            (1. - conservation_data%fimp(conservation_data%urblu(j)))
        else
          ! No surface runoff
          conservation_data%twash(j) = conservation_data%twash(j) + control_data%idt / 1440.

          ! Perform street sweeping
          if (management_data%isweep(j) > 0 .and. control_data%iida >= management_data%isweep(j)) then
            call sweep()
          else if (plant_data%phusw(j) > 0.0001) then
            if (plant_data%igro(j) == 0) then
              if (plant_data%phubase(j) > plant_data%phusw(j)) call sweep()
            else
              if (plant_data%phuacc(j) > plant_data%phusw(j)) call sweep()
            end if
          end if
        end if
      end select
      sus_sol=0

      ! Compute evaporation of water (initial dabstraction) from impervious cover
      hydrology_data%init_abstrc(j) = hydrology_data%init_abstrc(j) - water_flux_data%etday / control_data%nstep
      hydrology_data%init_abstrc(j) = max(0., hydrology_data%init_abstrc(j))
    end do

    ! Perform street sweeping
    if (water_flux_data%surfq(j) < 0.1) then
      if (management_data%isweep(j) > 0 .and. control_data%iida >= management_data%isweep(j)) then
        call sweep()
      else if (plant_data%phusw(j) > 0.0001) then
        if (plant_data%igro(j) == 0) then
          if (plant_data%phubase(j) > plant_data%phusw(j)) then
            call sweep()
          end if
        else
          if (plant_data%phuacc(j) > plant_data%phusw(j)) then
            call sweep()
          end if
        end if
      end if
    end if

    return
  end subroutine urbanhr
end module swat_urbanhr_kernel
