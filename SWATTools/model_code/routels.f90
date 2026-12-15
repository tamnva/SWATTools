module swat_routels_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_percmain_kernel, only: percmain
  use parm, only: hydrology_data, indices_data, sediment_data, septic_data, soil_data, topology_data, &
    & water_flux_data, water_state_data
  implicit none
  private
  public :: routels
contains

  subroutine routels(iru_sub)

    !> @brief Routine purpose.
    !!
    !! @param[in] topology_data%icodes(:)
    !!     routing command code: 0 = finish 9 = save 1 = subbasin 10 = recday 2 = route 11 = reccnst
    !!     3 = routres 12 = structure 4 = transfer 13 = 5 = add 14 = saveconc 6 = rechour 15 = 7 =
    !!     recmon 16 = autocal 8 = recyear 17 = routing unit
    !! @param[in] topology_data%ihouts(:)
    !!     outflow hydrograph storage location
    !! @param[in] topology_data%inum1s(:)
    !!     routing unit number - runon
    !! @param[in] topology_data%inum2s(:)
    !!     inflow hydrograph number number
    !! @param[in] topology_data%inum3s(:)
    !!     subbasin number
    !! @param[in] topology_data%inum4s(:)
    !!     not used in this command
    !! @param[in] hydrology_data%rnum1s(:)
    !!     drainage area of routing unit in km2
    !!
    ! Input variables
    integer(int64), intent(in) :: iru_sub

    ! Local variables
    integer(int64) :: ii, jj, kk, lyr, nh3, no3
    real(real64) :: cy, dakm, dep, dr, dr_er, dstor, frac, gwqrunon, orgn, orgp, qs, sed, slbp
    real(real64) :: surfqout, trancap, trt, vs, xslat, xx
    real(real64) :: latqout, gwqout, latqrunon, surfqrunon, latqlyr

    ! Compute infiltration from surface runon to next landscape unit
    real(real64) :: ls_overq, ls_latq, ls_gwq

    ! Initialize local routing accumulators for each routing-unit call.
    dstor = 0.
    latqout = 0.
    gwqout = 0.

    ! Water

    if (topology_data%inum5 == 0 .or. topology_data%inum8 == 0) then
      ls_overq = 0.
      surfqrunon = 0.
      surfqout = 0.
      if (topology_data%inum5 == 0) then
        ls_overq = hydrology_data%varoute(29, topology_data%inum2) * hydrology_data%rnum1
      end if
      if (topology_data%inum8 == 0) then
        ls_overq = ls_overq + hydrology_data%varoute(31, topology_data%inum2) * hydrology_data%rnum1
      end if
      ! Sediment
      sed = hydrology_data%varoute(3, topology_data%inum2) * hydrology_data%rnum1
      ! Use surface runoff (mm) for eiq - m3/(10 * 100*km2) = mm
      hydrology_data%ru_eiq(topology_data%inum3, topology_data%inum1) = ls_overq / (1000. * hydrology_data%daru_km(topology_data%inum3, topology_data%inum1))
      trancap = hydrology_data%ru_ktc(topology_data%inum3, topology_data%inum1) * hydrology_data%ru_c(topology_data%inum3, topology_data%inum1) * &
        hydrology_data%ru_eiq(topology_data%inum3, topology_data%inum1) * hydrology_data%ru_k(topology_data%inum3, topology_data%inum1) * &
        hydrology_data%ru_a(topology_data%inum3, topology_data%inum1)**1.4 * hydrology_data%ru_ovs(topology_data%inum3, topology_data%inum1)**1.4
      trancap = trancap * hydrology_data%daru_km(topology_data%inum3, topology_data%inum1) * 100.  ! T/ha -> t
      if (sed > trancap) then
        hydrology_data%varoute(3, topology_data%ihout) = trancap
        dr = hydrology_data%varoute(3, topology_data%ihout) / sed
      else
        hydrology_data%varoute(3, topology_data%ihout) = sed
        dr = 1.
      end if

      ! Organic nitrogen
      orgn = hydrology_data%varoute(4, topology_data%inum2) * hydrology_data%rnum1
      cy = hydrology_data%varoute(3, topology_data%inum2) / (hydrology_data%varoute(2, topology_data%inum2) + 1.e-6)
      if (cy > .01) then
        sediment_data%enratio = .78 * cy ** (-.2468)
      else
        sediment_data%enratio = 3.
      end if
      sediment_data%enratio = min(sediment_data%enratio, 3.)
      dr_er = dr * sediment_data%enratio
      dr_er = min(dr_er, 1.)
      hydrology_data%varoute(4, topology_data%ihout) = orgn * dr_er

      ! Organic phosphorus
      orgp = hydrology_data%varoute(5, topology_data%inum2) * hydrology_data%rnum1
      hydrology_data%varoute(5, topology_data%ihout) = orgp * dr_er

      ! Nitrate (& nitrite)
      no3 = (hydrology_data%varoute(6, topology_data%inum2) + hydrology_data%varoute(15, topology_data%inum2)) * hydrology_data%rnum1
      ! Soluble phosphorus
      slbp = hydrology_data%varoute(7, topology_data%inum2) * hydrology_data%rnum1
      ! Soluble pesticide not routed
      ! Sorbed pesticide not routed
      ! Chlorophyll-a not routed
      ! Ammonium
      nh3 = hydrology_data%varoute(14, topology_data%inum2) * hydrology_data%rnum1
      ! CBOD not routed
      ! Dissolved oxygen not routed
      ! Persistent bacteria not routed
      ! Less persistent bacteria not routed

      ! Dstor = rnum1

      ! Compute infiltration from surface runon to next landscape unit
      if (ls_overq > 1.e-6) then
        do kk = 1, topology_data%hrutot(topology_data%inum3)
          jj= topology_data%hru1(topology_data%inum3) + kk - 1
          if (iru_sub == 0) then
            frac = topology_data%hru_fr(jj)
            dakm = topology_data%sub_km(topology_data%inum3)
          else
            frac = hydrology_data%hru_rufr(topology_data%inum1, kk)
            dakm = hydrology_data%daru_km(topology_data%inum3, topology_data%inum1)
          end if
          if (frac > 1.e-9) then
            xx = frac * dakm * 100.  ! Km2*100 = ha
            surfqrunon = ls_overq / (10. * xx)

            if (water_state_data%pot_volxmm(jj) > 1.e-6) then
              water_state_data%pot_vol(jj) = water_state_data%pot_vol(jj) + surfqrunon
            else

              ! Add surface runon to soil layers - use percmain like rainfall infiltration
              qs = surfqrunon / 24.
              vs = (qs ** .4) * (hydrology_data%hru_slp(jj) ** .3) / (hydrology_data%ov_n(jj) ** .6)
              trt = hydrology_data%slsubbsn(jj) / (3600. * vs)
              water_flux_data%inflpcp = soil_data%sol_k(1, jj) * trt + dstor
              water_flux_data%inflpcp = min (water_flux_data%inflpcp, surfqrunon)
              surfqout = surfqout + (surfqrunon - water_flux_data%inflpcp) * 10. * xx
              indices_data%ihru = jj
              water_flux_data%latq(jj) = 0.
              septic_data%sepbtm(jj) = 0.
              water_flux_data%qtile = 0.
              call percmain()
              latqout = latqout + water_flux_data%latq(jj) * 10. * xx
              gwqout = gwqout + septic_data%sepbtm(jj) * 10. * xx
            end if
          end if
        end do
        hydrology_data%varoute(29, topology_data%ihout) = hydrology_data%varoute(29, topology_data%ihout) + surfqout
        hydrology_data%varoute(30, topology_data%ihout) = hydrology_data%varoute(30, topology_data%ihout) + latqout
        hydrology_data%varoute(32, topology_data%ihout) = hydrology_data%varoute(32, topology_data%ihout) + gwqout
        hydrology_data%varoute(2, topology_data%ihout) = hydrology_data%varoute(2, topology_data%ihout) + surfqout + latqout + &
          gwqout
      end if
    end if

    ! Compute lateral flow to next landscape unit
    if (topology_data%inum6 == 0) then
      ls_latq = hydrology_data%varoute(30, topology_data%inum2) * hydrology_data%rnum1
      latqout = 0.
      latqrunon = 0.
      if (ls_latq > 1.e-9) then
        do kk = 1, topology_data%hrutot(topology_data%inum3)
          jj= topology_data%hru1(topology_data%inum3) + kk - 1
          if (iru_sub == 0) then
            frac = topology_data%hru_fr(jj)
            dakm = topology_data%sub_km(topology_data%inum3)
          else
            frac = hydrology_data%hru_rufr(topology_data%inum1, kk)
            dakm = hydrology_data%daru_km(topology_data%inum3, topology_data%inum1)
          end if
          if (frac > 1.e-9) then
            xx = frac * dakm * 100.  ! Km2*100 = ha
            latqrunon = ls_latq / (10. * xx)
            jj= topology_data%hru1(topology_data%inum3) + kk - 1
            ! Put in soil layers - weighted by depth of soil layer
            dep = 0.
            xslat = 0.
            do lyr = 1, soil_data%sol_nly(jj)
              latqlyr = ((soil_data%sol_z(lyr, jj)-dep) / soil_data%sol_z(soil_data%sol_nly(jj), jj)) &
                * latqrunon
              dep = soil_data%sol_z(lyr, jj)
              water_state_data%sol_st(lyr, jj) = water_state_data%sol_st(lyr, jj) + latqlyr
              if (water_state_data%sol_st(lyr, jj) > soil_data%sol_ul(lyr, jj)) then
                xslat = xslat + (water_state_data%sol_st(lyr, jj) - soil_data%sol_ul(lyr, jj))
                water_state_data%sol_st(lyr, jj) = soil_data%sol_ul(lyr, jj)
              end if
            end do
            ! Add excess water to next landscape unit
            latqout = latqout + xslat * 10. * xx
          end if
        end do
        hydrology_data%varoute(30, topology_data%ihout) = hydrology_data%varoute(30, topology_data%ihout) + latqout
        hydrology_data%varoute(2, topology_data%ihout) = hydrology_data%varoute(2, topology_data%ihout) + latqout
      end if
    end if

    ! Compute groundwater flow to next landscape unit -
    ! Used the next day in gwmod - routed with recharge
    if (topology_data%inum7 == 0) then
      ls_gwq = hydrology_data%varoute(32, topology_data%inum2) * hydrology_data%rnum1
      if (ls_gwq > 1.e-6) then
        gwqout = 0.
        gwqrunon = 0.
        do kk = 1, topology_data%hrutot(topology_data%inum3)
          jj= topology_data%hru1(topology_data%inum3) + kk - 1
          if (iru_sub == 0) then
            frac = topology_data%hru_fr(jj)
            dakm = topology_data%sub_km(topology_data%inum3)
          else
            frac = hydrology_data%hru_rufr(topology_data%inum1, kk)
            dakm = hydrology_data%daru_km(topology_data%inum3, topology_data%inum1)
          end if
          if (frac > 1.e-9) then
            xx = frac * dakm * 100.  ! Km2*100 = ha
            gwqrunon = ls_gwq / (10. * xx)
            jj= topology_data%hru1(topology_data%inum3) + kk - 1
            hydrology_data%gwq_ru(jj) = gwqrunon
          end if
        end do
      end if
    end if

    do ii = 29, topology_data%mvaro
      hydrology_data%varoute(ii, topology_data%inum2) = 0.
    end do

    return
  end subroutine routels
end module swat_routels_kernel
