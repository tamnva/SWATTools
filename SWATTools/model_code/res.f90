module swat_res_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, hydrology_data, indices_data, management_data, sediment_data, &
    & topology_data, water_flux_data, water_state_data
  implicit none
  private
  public :: res
contains

  subroutine res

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
    !! @param[in] water_flux_data%evrsv(:)
    !!     lake evaporation coefficient
    !! @param[in] management_data%iflod1r(:)
    !!     beginning month of non-flood season (needed if IRESCO=2)
    !! @param[in] management_data%iflod2r(:)
    !!     ending month of non-flood season (needed if IRESCO=2)
    !! @param[in] topology_data%inum1
    !!     reservoir number
    !! @param[in] topology_data%iresco(:)
    !!     outflow simulation code: 0 compute outflow for uncontrolled reservoir with average annual
    !!     release rate 1 measured monthly outflow 2 simulated controlled outflow-target release 3
    !!     measured daily outflow 4 stage/volume/outflow relationship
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
    integer(int64) :: jj
    real(real64) :: res_h, res_h1, res_qi, susp, trapres, velofl, x1

    integer(int64) :: jres
    real(real64) :: vol, sed, vvr, targ, xx, flw
    real(real64) :: san, sil, cla, sag, lag, gra, ndespill
    real(real64) :: inised, finsed, setsed, remsetsed

    jres = topology_data%inum1

    ! Store initial values
    vol = 0.
    sed = 0.
    inised = 0.
    finsed = 0.
    setsed = 0.
    remsetsed = 0.
    trapres = 0.

    vol = water_state_data%res_vol(jres)
    sed = sediment_data%res_sed(jres)

    ! Storage by particle sizes
    san = sediment_data%res_san(jres)
    sil = sediment_data%res_sil(jres)
    cla = sediment_data%res_cla(jres)
    sag = sediment_data%res_sag(jres)
    lag = sediment_data%res_lag(jres)
    gra = sediment_data%res_gra(jres)

    ! Calculate surface area for day
    hydrology_data%ressa = hydrology_data%br1(jres) * water_state_data%res_vol(jres) ** hydrology_data%br2(jres)

    ! Calculate water balance for day
    water_flux_data%resev = 10. * water_flux_data%evrsv(jres) * water_flux_data%pet_day * hydrology_data%ressa
    water_flux_data%ressep = hydrology_data%res_k(jres) * hydrology_data%ressa * 240.
    water_flux_data%respcp = water_flux_data%sub_subp(topology_data%res_sub(jres)) * hydrology_data%ressa * 10.

    ! New water volume for day
    if (topology_data%iresco(jres) /= 5) then
      water_state_data%res_vol(jres) = water_state_data%res_vol(jres) + water_flux_data%respcp + water_flux_data%resflwi - water_flux_data%resev - water_flux_data%ressep
    end if

    ! Subtract consumptive water use from reservoir storage
    xx = 0.
    xx = hydrology_data%wuresn(indices_data%i_mo, jres)
    water_state_data%res_vol(jres) = water_state_data%res_vol(jres) - xx
    if (water_state_data%res_vol(jres) < 0.) then
      xx = xx + water_state_data%res_vol(jres)
      water_state_data%res_vol(jres) = 0.
    end if

    ! If reservoir volume is greater than zero

    ! Determine reservoir outflow
    select case (topology_data%iresco(jres))
    case (0)  ! Uncontrolled reservoir
      vvr = 0.
      if (water_state_data%res_vol(jres) > water_state_data%res_pvol(jres)) then
        vvr = water_state_data%res_vol(jres) - water_state_data%res_pvol(jres)
        if (hydrology_data%res_rr(jres) > vvr) then
          water_flux_data%resflwo = water_flux_data%resflwo + vvr
        else
          water_flux_data%resflwo = water_flux_data%resflwo + hydrology_data%res_rr(jres)
        end if
      end if

    case (1)  ! Use measured monthly outflow
      water_flux_data%resflwo = hydrology_data%res_out(jres, indices_data%i_mo, indices_data%curyr)
      ! This will override the measured outflow! This is just a check
      ! Should really calibrate inflow or check res volumes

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
            targ = water_state_data%res_pvol(jres)
          end if
        else
          if (indices_data%i_mo > management_data%iflod1r(jres) .or. indices_data%i_mo < management_data%iflod2r(jres)) then
            targ = water_state_data%res_evol(jres)
          else
            targ = water_state_data%res_pvol(jres)
          end if
        end if
      end if
      if (water_state_data%res_vol(jres) > targ) then
        water_flux_data%resflwo = (water_state_data%res_vol(jres) - targ) / management_data%ndtargr(jres)
      else
        water_flux_data%resflwo = 0.
      end if

    case (3)  ! Use measured daily outflow
      flw = 0.
      read (350+jres, 5000) flw
      water_flux_data%resflwo = 86400. * flw

    case (4)
      targ = water_state_data%res_pvol(jres) * hydrology_data%starg_fps(jres)
      if (water_state_data%res_vol(jres) > targ) then
        water_flux_data%resflwo = (water_state_data%res_vol(jres) - targ) / management_data%ndtargr(jres)
      else
        water_flux_data%resflwo = 0.
      end if
      if (water_flux_data%resflwo < hydrology_data%oflowmn_fps(jres)) water_flux_data%resflwo = hydrology_data%oflowmn_fps(jres)

    case (5)
      water_flux_data%resflwo = 0.
      do jj = 1, control_data%nostep
        ! Solve quadratic to find new depth
        ! Testing relationship res_vol(jres) = float(jj) * .1 * res_pvol(jres)
        x1 = hydrology_data%bcoef(jres) ** 2 + 4. * hydrology_data%ccoef(jres) * (1. - &
          water_state_data%res_vol(jres) / water_state_data%res_pvol(jres))
        if (x1 < 1.e-6) then
          res_h = 0.
        else
          res_h1 = (-hydrology_data%bcoef(jres) - sqrt(x1)) / (2. * hydrology_data%ccoef(jres))
          res_h = res_h1 + hydrology_data%bcoef(jres)
        end if

        ! Calculate water balance for timestep with new surface area
        hydrology_data%ressa = hydrology_data%res_psa(jres) * (1. + hydrology_data%acoef(jres) * res_h)
        water_flux_data%resev = 10. * water_flux_data%evrsv(jres) * water_flux_data%pet_day * hydrology_data%ressa
        water_flux_data%ressep = hydrology_data%res_k(jres) * hydrology_data%ressa * 240.
        water_flux_data%respcp = water_flux_data%sub_subp(topology_data%res_sub(jres)) * hydrology_data%ressa * 10.

        if (res_h <= 1.e-6) then
          res_qi = 0.
          res_h = 0.
        else
          res_qi = hydrology_data%weirc(jres) * hydrology_data%weirk(jres) * hydrology_data%weirw(jres) * &
            (res_h ** 1.5)
        end  if
        water_flux_data%resflwo = water_flux_data%resflwo + res_qi
        water_state_data%res_vol(jres) = water_state_data%res_vol(jres) + (water_flux_data%respcp + water_flux_data%resflwi - water_flux_data%resev &
          - water_flux_data%ressep) / control_data%nostep
        water_state_data%res_vol(jres) = water_state_data%res_vol(jres) - res_qi
      end do

    end select

    ndespill = management_data%ndtargr(jres)
    if (ndespill <= 0.) ndespill = 10.
    if (water_state_data%res_vol(jres) > water_state_data%res_evol(jres)) then
      water_flux_data%resflwo = water_flux_data%resflwo+(water_state_data%res_vol(jres)-water_state_data%res_evol(jres))/ndespill
    end if

    ! If reservoir volume is zero
    if (water_state_data%res_vol(jres) < 0.001) then

      ! If volume deficit in reservoir exists, reduce seepage so
      ! That reservoir volume is zero
      water_flux_data%ressep = water_flux_data%ressep + water_state_data%res_vol(jres)
      water_state_data%res_vol(jres) = 0.

      ! If seepage is less than volume deficit, take remainder
      ! From evaporation
      if (water_flux_data%ressep < 0.) then
        water_flux_data%resev = water_flux_data%resev + water_flux_data%ressep
        water_flux_data%ressep = 0.
      end if
      sediment_data%res_sed(jres) = 0.

    else

      ! Check calculated outflow against specified max and min values
      if (water_flux_data%resflwo < hydrology_data%oflowmn(indices_data%i_mo, jres)) water_flux_data%resflwo = hydrology_data%oflowmn(indices_data%i_mo, jres)
      if (water_flux_data%resflwo > hydrology_data%oflowmx(indices_data%i_mo, jres) .and. hydrology_data%oflowmx(indices_data%i_mo, jres) > 0.) &
        then
        water_flux_data%resflwo = hydrology_data%oflowmx(indices_data%i_mo, jres)
      end if

      ! Subtract outflow from reservoir storage
      if (topology_data%iresco(jres) /= 5) then
        water_state_data%res_vol(jres) = water_state_data%res_vol(jres) - water_flux_data%resflwo
        if (water_state_data%res_vol(jres) < 0.) then
          water_flux_data%resflwo = water_flux_data%resflwo + water_state_data%res_vol(jres)
          water_state_data%res_vol(jres) = 0.
        end if
      end if

      ! Add spillage from consumptive water use to reservoir outflow
      water_flux_data%resflwo = water_flux_data%resflwo + xx * hydrology_data%wurtnf(jres)

      ! Compute new sediment concentration in reservoir
      if (sediment_data%ressedi < 1.e-6) sediment_data%ressedi = 0.0  ! Nbs 02/05/07
      if (hydrology_data%ressa == 0.) hydrology_data%ressa = 1.e-6  ! MJW added 040711
      velofl = (water_flux_data%resflwo / hydrology_data%ressa) / 10000.  ! M3/d / ha * 10000. = m/d
      ! Velsetl = 1.35      !! for clay particle m/d
      if (velofl > 1.e-6) then
        trapres = sediment_data%velsetlr(jres) / velofl
        if (trapres > 1.) trapres = 1.  ! Set to nres
        susp = 1. - trapres
      else
        susp = 1.
      end if

      if (water_state_data%res_vol(jres) > 0.) then  ! MJW added 040811
        sediment_data%res_sed(jres) = (sediment_data%ressedi * susp + sed * vol) / water_state_data%res_vol(jres)
        sediment_data%res_san(jres) = (sediment_data%ressani + san * vol) / water_state_data%res_vol(jres)
        sediment_data%res_sil(jres) = (sediment_data%ressili + sil * vol) / water_state_data%res_vol(jres)
        sediment_data%res_cla(jres) = (sediment_data%resclai + cla * vol) / water_state_data%res_vol(jres)
        sediment_data%res_sag(jres) = (sediment_data%ressagi + sag * vol) / water_state_data%res_vol(jres)
        sediment_data%res_lag(jres) = (sediment_data%reslagi + lag * vol) / water_state_data%res_vol(jres)
        sediment_data%res_gra(jres) = (sediment_data%resgrai + gra * vol) / water_state_data%res_vol(jres)

        sediment_data%res_sed(jres) = max(1.e-6, sediment_data%res_sed(jres))
        sediment_data%res_san(jres) = max(1.e-6, sediment_data%res_san(jres))
        sediment_data%res_sil(jres) = max(1.e-6, sediment_data%res_sil(jres))
        sediment_data%res_cla(jres) = max(1.e-6, sediment_data%res_cla(jres))
        sediment_data%res_sag(jres) = max(1.e-6, sediment_data%res_sag(jres))
        sediment_data%res_lag(jres) = max(1.e-6, sediment_data%res_lag(jres))
        sediment_data%res_gra(jres) = max(1.e-6, sediment_data%res_gra(jres))
      else
        sediment_data%res_sed(jres) = 1.e-6  ! MJW added 040711
        sediment_data%res_san(jres) = 1.e-6
        sediment_data%res_sil(jres) = 1.e-6
        sediment_data%res_cla(jres) = 1.e-6
        sediment_data%res_sag(jres) = 1.e-6
        sediment_data%res_lag(jres) = 1.e-6
        sediment_data%res_gra(jres) = 1.e-6
      end if

      ! Compute change in sediment concentration due to settling
      if (sediment_data%res_sed(jres) < 1.e-6) sediment_data%res_sed(jres) = 0.0  ! Nbs 02/05/07
      if (sediment_data%res_sed(jres) > sediment_data%res_nsed(jres)) then
        inised = sediment_data%res_sed(jres)
        sediment_data%res_sed(jres) = (sediment_data%res_sed(jres) - sediment_data%res_nsed(jres)) * &
          sediment_data%sed_stlr(jres) + sediment_data%res_nsed(jres)
        finsed = sediment_data%res_sed(jres)
        setsed = inised - finsed

        if (sediment_data%res_gra(jres) >= setsed) then
          sediment_data%res_gra(jres) = sediment_data%res_gra(jres) - setsed
          remsetsed = 0.
        else
          remsetsed = setsed - sediment_data%res_gra(jres)
          sediment_data%res_gra(jres) = 0.
          if (sediment_data%res_lag(jres) >= remsetsed) then
            sediment_data%res_lag(jres) = sediment_data%res_lag(jres) - remsetsed
            remsetsed = 0.
          else
            remsetsed = remsetsed - sediment_data%res_lag(jres)
            sediment_data%res_lag(jres) = 0.
            if (sediment_data%res_san(jres) >= remsetsed) then
              sediment_data%res_san(jres) = sediment_data%res_san(jres) - remsetsed
              remsetsed = 0.
            else
              remsetsed = remsetsed - sediment_data%res_san(jres)
              sediment_data%res_san(jres) = 0.
              if (sediment_data%res_sag(jres) >= remsetsed) then
                sediment_data%res_sag(jres) = sediment_data%res_sag(jres) - remsetsed
                remsetsed = 0.
              else
                remsetsed = remsetsed - sediment_data%res_sag(jres)
                sediment_data%res_sag(jres) = 0.
                if (sediment_data%res_sil(jres) >= remsetsed) then
                  sediment_data%res_sil(jres) = sediment_data%res_sil(jres) - remsetsed
                  remsetsed = 0.
                else
                  remsetsed = remsetsed - sediment_data%res_sil(jres)
                  sediment_data%res_sil(jres) = 0.
                  if (sediment_data%res_cla(jres) >= remsetsed) then
                    sediment_data%res_cla(jres) = sediment_data%res_cla(jres) - remsetsed
                    remsetsed = 0.
                  else
                    remsetsed = remsetsed - sediment_data%res_cla(jres)
                    sediment_data%res_cla(jres) = 0.
                  end if
                end if
              end if
            end if
          end if
        end if

      end if

      ! Compute sediment leaving reservoir
      sediment_data%ressedo = sediment_data%res_sed(jres) * water_flux_data%resflwo
      sediment_data%ressano = sediment_data%res_san(jres) * water_flux_data%resflwo
      sediment_data%ressilo = sediment_data%res_sil(jres) * water_flux_data%resflwo
      sediment_data%resclao = sediment_data%res_cla(jres) * water_flux_data%resflwo
      sediment_data%ressago = sediment_data%res_sag(jres) * water_flux_data%resflwo
      sediment_data%reslago = sediment_data%res_lag(jres) * water_flux_data%resflwo
      sediment_data%resgrao = sediment_data%res_gra(jres) * water_flux_data%resflwo

      ! Net change in amount of sediment in reservoir for day
      sediment_data%ressedc = vol * sed + sediment_data%ressedi - sediment_data%ressedo - sediment_data%res_sed(jres) * &
        water_state_data%res_vol(jres)

    end if

    ! Update surface area for day
    hydrology_data%ressa = hydrology_data%br1(jres) * water_state_data%res_vol(jres) ** hydrology_data%br2(jres)

    return
    5000 format (f8.2)
  end subroutine res
end module swat_res_kernel
