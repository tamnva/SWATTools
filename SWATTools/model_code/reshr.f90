module swat_reshr_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, hydrology_data, indices_data, management_data, sediment_data, &
    & soil_data, topology_data, water_flux_data, water_state_data
  implicit none
  private
  public :: reshr
contains

  subroutine reshr

    !> @brief This subroutine routes water and sediment through reservoirs
    !!
    !! @details
    !! Computes evaporation and seepage from the reservoir.
    !! @param[in] hydrology_data%br1(:)
    !!     1st shape parameter for reservoir surface area equation
    !! @param[in] hydrology_data%br2(:)
    !!     2nd shape parameter for reservoir surface area equation
    !! @param[in] indices_data%curyr
    !!     current year of simulation
    !! @param[in] management_data%iflod1r(:)
    !!     beginning month of non-flood season (needed if IRESCO=2)
    !! @param[in] management_data%iflod2r(:)
    !!     ending month of non-flood season (needed if IRESCO=2)
    !! @param[in] topology_data%inum1
    !!     reservoir number
    !! @param[in] topology_data%inum2
    !!     inflow hydrograph location number
    !! @param[in] topology_data%iresco(:)
    !!     outflow simulation code: 0 compute outflow for uncontrolled reservoir with average annual
    !!     release rate 1 measured monthly outflow 2 simulated controlled outflow-target release 3
    !!     measured daily outflow
    !! @param[in] indices_data%i_mo
    !!     current month of simulation
    !! @param[in] management_data%ndtargr(:)
    !!     number of days to reach target storage from current reservoir storage (needed if
    !!     IRESCO=2) (units: days)
    !! @param[in] hydrology_data%oflowmn(:,:)
    !!     minimum daily ouflow for the month (units: m^3/day)
    !! @param[in] hydrology_data%oflowmx(:,:)
    !!     maximum daily ouflow for the month (units: m^3/day)
    !! @param[in] water_flux_data%pet_day
    !!     potential evapotranspiration on day (units: mm H2O)
    !! @param[in] water_state_data%res_evol(:)
    !!     volume of water needed to fill the reservoir to the emergency spillway (units: m**3)
    !! @param[in] hydrology_data%res_k(:)
    !!     hydraulic conductivity of the reservoir bottom (units: mm/hr)
    !! @param[in] sediment_data%res_nsed(:)
    !!     normal amount of sediment in reservoir (units: kg/L)
    !! @param[in] water_state_data%res_pvol(:)
    !!     volume of water needed to fill the reservoir to the principal spillway (units: m**3)
    !! @param[in] hydrology_data%res_rr(:)
    !!     average daily principal spillway release volume (units: m**3/day)
    !! @param[in,out] sediment_data%res_sed(:)
    !!     amount of sediment in reservoir (units: kg/L (ton/m^3))
    !! @param[in] topology_data%res_sub(:)
    !!     number of subbasin reservoir is in
    !! @param[in,out] water_state_data%res_vol(:)
    !!     reservoir volume (units: m^3 H2O)
    !! @param[in] water_flux_data%resflwi
    !!     water entering reservoir on day (units: m^3 H2O)
    !! @param[in] hydrology_data%res_out(:,:,:)
    !!     measured average daily outflow from the reservoir for the month (units: m**3/day)
    !! @param[in] sediment_data%ressedi
    !!     sediment entering reservoir during time step (units: metric tons)
    !! @param[in] water_flux_data%sub_subp(:)
    !!     precipitation for day in subbasin (units: mm H2O)
    !! @param[in] water_flux_data%sub_subp_dt(:,:)
    !!     precipitation for time step in subbasin (units: mm H2O)
    !! @param[in] soil_data%sub_sumfc(:)
    !!     amount of water in subbasin soil at field capacity (units: mm H2O)
    !! @param[in] water_state_data%sub_sw(:)
    !!     amount of water in soil profile in subbasin (units: mm H2O)
    !! @param[in] hydrology_data%starg(:,:)
    !!     monthly target reservoir storage (units: m**3)
    !! @param[in] hydrology_data%wuresn(:,:)
    !!     average amount of water withdrawn from reservoir each month for consumptive water use
    !!     (units: m**3)
    !! @param[in] hydrology_data%wurtnf(:)
    !!     fraction of water removed from the reservoir via WURESN which is returned and becomes
    !!     flow from the reservoir outlet
    !! @param[out] water_flux_data%resev
    !!     evaporation from reservoir on day (units: m^3 H2O)
    !! @param[out] water_flux_data%resflwo
    !!     water leaving reservoir on day (units: m^3 H2O)
    !! @param[out] water_flux_data%respcp
    !!     precipitation on reservoir for day (units: m^3 H2O)
    !! @param[out] hydrology_data%ressa
    !!     surface area of reservoir on day (units: ha)
    !! @param[out] water_flux_data%ressep
    !!     seepage from reservoir on day (units: m^3 H2O)
    !! @par Local definitions
    !! - flw: reservoir outflow for day (units: m^3/s)
    !! - inhyd: inflow hydrograph location number
    !! - jres: reservoir number
    !! - sed: concentration of sediment in reservoir at beginning of day (units: kg/L)
    !! - targ: target reservoir volume for day (units: m^3 H2O)
    !! - vol: volume of water stored in reservoir at beginning of day (units: m^3 H2O)
    !! - vvr: maximum controlled water release for day (units: m^3 H2O)
    !! - xx: variable to hold intermediate calculation result
    !! @par Called routines
    !! - Intrinsic: Min
    !!

    ! Local variables
    integer(int64) :: k

    integer(int64) :: jres, inhyd
    real(real64) :: vol, sed, vvr, targ, xx, flw

    jres = topology_data%inum1
    inhyd = topology_data%inum2

    ! Store initial values
    flw = 0.
    vol = 0.
    sed = 0.
    vol = water_state_data%res_vol(jres)
    sed = sediment_data%res_sed(jres)
    water_flux_data%hhresflwi = 0.
    water_flux_data%hhresflwo = 0.
    sediment_data%hhressedi = 0.
    sediment_data%hhressedo = 0.

    ! Start sub-daily simulation
    do k=1, control_data%nstep

      ! Update inflow to reservoir
      water_flux_data%hhresflwi(k) = hydrology_data%hhvaroute(2, inhyd, k)
      sediment_data%hhressedi(k) = hydrology_data%hhvaroute(3, inhyd, k)

      ! Calculate surface area for day (ha)
      hydrology_data%ressa = hydrology_data%br1(jres) * water_state_data%res_vol(jres) ** hydrology_data%br2(jres)

      ! Calculate water balance for day
      water_flux_data%resev = 6. * water_flux_data%pet_day * hydrology_data%ressa / control_data%nstep  ! Urban modeling by J.Jeong
      water_flux_data%ressep = hydrology_data%res_k(jres) * hydrology_data%ressa * 240./ control_data%nstep  ! Urban modeling by J.Jeong
      water_flux_data%respcp = water_flux_data%sub_subp_dt(topology_data%res_sub(jres), k) * hydrology_data%ressa * 10.  ! Urban modeling by J.Jeong

      ! New water volume for day
      water_state_data%res_vol(jres) = water_state_data%res_vol(jres) + water_flux_data%respcp + water_flux_data%hhresflwi(k) - &
        water_flux_data%resev - water_flux_data%ressep

      ! If reservoir volume is zero
      if (water_state_data%res_vol(jres) < 0.001) then

        ! If volume deficit in reservoir exists, reduce seepage so that reservoir volume is zero
        water_flux_data%ressep = water_flux_data%ressep + water_state_data%res_vol(jres)
        water_state_data%res_vol(jres) = 0.

        ! If seepage is less than volume deficit, take remainder from evaporation
        if (water_flux_data%ressep < 0.) then
          water_flux_data%resev = water_flux_data%resev + water_flux_data%ressep
          water_flux_data%ressep = 0.
        end if
        sediment_data%res_sed(jres) = 0.

      else
        ! If reservoir volume is greater than zero

        ! Compute new sediment concentration in reservoir
        sediment_data%res_sed(jres) = (sediment_data%hhressedi(k) + sed * vol) / water_state_data%res_vol(jres)
        sediment_data%res_sed(jres) = max(0., sediment_data%res_sed(jres))

        ! Determine reservoir outflow
        select case (topology_data%iresco(jres))
        case (0)  ! Uncontrolled reservoir
          vvr = 0.
          if (water_state_data%res_vol(jres) > water_state_data%res_pvol(jres)) then
            vvr = water_state_data%res_vol(jres) - water_state_data%res_pvol(jres)
            if (water_state_data%res_vol(jres) > water_state_data%res_evol(jres)) then
              water_flux_data%hhresflwo(k) = (water_state_data%res_vol(jres) - water_state_data%res_evol(jres))
              vvr = water_state_data%res_evol(jres) - water_state_data%res_pvol(jres)
            end if
            if (hydrology_data%res_rr(jres) > vvr) then
              water_flux_data%hhresflwo(k) = (water_flux_data%hhresflwo(k) + vvr) / control_data%nstep  ! M3
            else
              water_flux_data%hhresflwo(k) = (water_flux_data%hhresflwo(k) + hydrology_data%res_rr(jres)) / control_data%nstep  ! M3
            end if
          end if

        case (1)  ! Use measured monthly outflow
          water_flux_data%hhresflwo(k) = hydrology_data%res_out(jres, indices_data%i_mo, indices_data%curyr) * 86400. / control_data%nstep  ! M3/s -> m3

        case (2)  ! Controlled outflow-target release
          targ = 0.
          if (hydrology_data%starg(indices_data%i_mo, jres) > 0.) then
            targ = hydrology_data%starg(indices_data%i_mo, jres)
          else
            ! Target storage based on flood season and soil water
            if (management_data%iflod2r(jres) > management_data%iflod1r(jres)) then
              if (indices_data%i_mo > management_data%iflod1r(jres) .and. indices_data%i_mo < management_data%iflod2r(jres)) &
                then
                targ = water_state_data%res_evol(jres)
              else
                xx = min(water_state_data%sub_sw(topology_data%res_sub(jres)) / &
                  soil_data%sub_sumfc(topology_data%res_sub(jres)), 1.)
                targ = water_state_data%res_pvol(jres) + .5 * (1. - xx) * &
                  (water_state_data%res_evol(jres) - water_state_data%res_pvol(jres))
              end if
            else
              if (indices_data%i_mo > management_data%iflod1r(jres) .or. indices_data%i_mo < management_data%iflod2r(jres)) &
                then
                targ = water_state_data%res_evol(jres)
              else
                xx = min(water_state_data%sub_sw(topology_data%res_sub(jres)) / &
                  soil_data%sub_sumfc(topology_data%res_sub(jres)), 1.)
                targ = water_state_data%res_pvol(jres) + .5 * (1. - xx) * &
                  (water_state_data%res_evol(jres) - water_state_data%res_pvol(jres))
              end if
            end if
          end if
          if (water_state_data%res_vol(jres) > targ) then
            water_flux_data%hhresflwo(k) = (water_state_data%res_vol(jres) - targ) / management_data%ndtargr(jres) / &
              control_data%nstep
          else
            water_flux_data%hhresflwo(k) = 0.
          end if

        case (3)  ! Use measured daily outflow
          if (k==1) read (350+jres, 5000) flw
          water_flux_data%hhresflwo(k) = 86400. * flw / control_data%nstep  ! M3, urban modeling by J.Jeong
        end select

        ! Check calculated outflow against specified max and min values
        if (water_flux_data%hhresflwo(k)<hydrology_data%oflowmn(indices_data%i_mo, jres)*86400./control_data%nstep) then
          water_flux_data%resflwo = hydrology_data%oflowmn(indices_data%i_mo, jres) * 86400. / control_data%nstep
        end if
        if (water_flux_data%hhresflwo(k)>hydrology_data%oflowmx(indices_data%i_mo, jres)*86400./control_data%nstep.and. &
          hydrology_data%oflowmx(indices_data%i_mo, jres)>0.) then
          water_flux_data%hhresflwo(k) = hydrology_data%oflowmx(indices_data%i_mo, jres) * 86400. / control_data%nstep
        end if

        ! Subtract outflow from reservoir storage
        water_state_data%res_vol(jres) = water_state_data%res_vol(jres) - water_flux_data%hhresflwo(k)
        if (water_state_data%res_vol(jres) < 0.) then
          water_flux_data%hhresflwo(k) = water_flux_data%hhresflwo(k) + water_state_data%res_vol(jres)
          water_state_data%res_vol(jres) = 0.
        end if

        ! Subtract consumptive water use from reservoir storage
        xx = 0.
        xx = hydrology_data%wuresn(indices_data%i_mo, jres) / control_data%nstep  ! Urban modeling by J.Jeong
        water_state_data%res_vol(jres) = water_state_data%res_vol(jres) - xx
        if (water_state_data%res_vol(jres) < 0.) then
          xx = xx + water_state_data%res_vol(jres)
          water_state_data%res_vol(jres) = 0.
        end if
        ! Add spillage from consumptive water use to reservoir outflow
        water_flux_data%hhresflwo(k) = water_flux_data%hhresflwo(k) + xx * hydrology_data%wurtnf(jres)

        ! Compute change in sediment concentration due to settling
        if (sediment_data%res_sed(jres) > sediment_data%res_nsed(jres)) then
          sediment_data%res_sed(jres) = (sediment_data%res_sed(jres) - sediment_data%res_nsed(jres)) * &
            sediment_data%sed_stlr(jres) + sediment_data%res_nsed(jres)
        end if

        ! Compute sediment leaving reservoir
        sediment_data%hhressedo(k) = sediment_data%res_sed(jres) * water_flux_data%hhresflwo(k)

        ! Net change in amount of sediment in reservoir for day
        sediment_data%ressedc = vol * sed + sediment_data%hhressedi(k) - sediment_data%hhressedo(k) &
          - sediment_data%res_sed(jres) * water_state_data%res_vol(jres)

      end if
    end do
    ! Update surface area for day
    hydrology_data%ressa = hydrology_data%br1(jres) * water_state_data%res_vol(jres) ** hydrology_data%br2(jres)
    ! Daily total amount
    water_flux_data%resflwi = sum(water_flux_data%hhresflwi)
    water_flux_data%resflwo = sum(water_flux_data%hhresflwo)
    sediment_data%ressedi = sum(sediment_data%hhressedi)
    sediment_data%ressedo = sum(sediment_data%hhressedo)
    return
    5000 format (f8.2)
  end subroutine reshr
end module swat_reshr_kernel
