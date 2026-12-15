module swat_percmain_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_drains_kernel, only: drains
  use swat_origtile_kernel, only: origtile
  use swat_percmacro_kernel, only: percmacro
  use swat_percmicro_kernel, only: percmicro
  use swat_sat_excess_kernel, only: sat_excess
  use parm, only: conservation_data, control_data, hydrology_data, indices_data, nitrogen_data, &
    & phosphorus_data, septic_data, soil_data, topology_data, water_flux_data, water_state_data, &
    & watershed_data, weather_data
  implicit none
  private
  public :: percmain
contains

  subroutine percmain

    !> @brief This subroutine is the master soil percolation component.
    !!
    !! @details
    !! Drainmod tile equations 08/2006
    !! New water table depth equations 01/2009
    !! @param[in] hydrology_data%dep_imp(:)
    !!     depth to impervious layer Drainmod tile equations 08/2006 (units: mm)
    !! @param[in] control_data%icrk
    !!     crack flow code 1 simulate crack flow in watershed
    !! @param[in] water_flux_data%inflpcp
    !!     amount of precipitation that infiltrates into soil (enters soil) (units: mm H2O)
    !! @param[in] indices_data%ihru
    !!     HRU number Drainmod tile equations 01/2006
    !! @param[in] hydrology_data%itdrn
    !!     tile drainage equations flag/code 1 simulate tile flow using subroutine drains(wt_shall)
    !!     0 simulate tile flow using subroutine origtile(wt_shall,d)
    !! @param[in] hydrology_data%iwtdn
    !!     water table depth algorithms flag/code 1 simulate wt_shall using subroutine new water
    !!     table depth routine 0 simulate wt_shall using subroutine original water table depth
    !!     routine
    !! @param[in] hydrology_data%ismax
    !!     maximum depressional storage selection flag/code 1 dynamic stmaxd computed as a function
    !!     of random roughness and rain intensity by depstor.f 0 static stmaxd read from .bsn for
    !!     the global value or .sdr for specific hrus Drainmod tile equations 01/2006
    !! @param[in] soil_data%sol_fc(:,:)
    !!     amount of water available to plants in soil layer at field capacity (fc - wp) (units: mm
    !!     H2O)
    !! @param[in] soil_data%sol_nly(:)
    !!     number of layers in soil profile
    !! @param[in,out] water_state_data%sol_st(:,:)
    !!     amount of water stored in the soil layer on the current day (less wp water) (units: mm
    !!     H2O)
    !! @param[in] soil_data%sol_ul(:,:)
    !!     amount of water held in the soil layer at saturation (units: mm H2O)
    !! @param[in] watershed_data%voltot
    !!     total volume of cracks expressed as depth per unit area (units: mm)
    !! @param[in] water_state_data%wat_tbl(:)
    !!     water table based on depth from soil surface (units: mm)
    !! @param[out] c
    !!     a factor used to convert airvol to wtd
    !! @param[out] deep_p
    !!     total thickness of soil profile in HRU (units: mm)
    !! @param[out] dg
    !!     soil layer thickness in HRU New water table depth equations 01/2009 (units: mm)
    !! @param[out] soil_data%flat(:,:)
    !!     lateral flow storage array (units: mm H2O)
    !! @param[out] water_flux_data%latlyr
    !!     lateral flow in soil layer for the day (units: mm H2O)
    !! @param[out] water_flux_data%latq(:)
    !!     total lateral flow in soil profile for the day in HRU (units: mm H2O)
    !! @param[out] hydrology_data%lyrtile
    !!     drainage tile flow in soil layer for day New water table depth equations 01/2009 (units:
    !!     mm H2O)
    !! @param[out] ne_p
    !!     effective porosity in HRU for all soil profile layers (units: mm/hr)
    !! @param[out] ne_w
    !!     effective porosity in HRU for soil layers above wtd New water table depth equations
    !!     01/2009 (units: mm/hr)
    !! @param[out] water_flux_data%qtile
    !!     drainage tile flow in soil profile for the day (units: mm H2O)
    !! @param[out] septic_data%sepday
    !!     micropore percolation from soil layer (units: mm H2O)
    !! @param[out] septic_data%sepbtm(:)
    !!     percolation from bottom of soil profile for the day in HRU (units: mm H2O)
    !! @param[out] soil_data%sol_prk(:,:)
    !!     percolation storage array (units: mm H2O)
    !! @param[out] water_state_data%sol_sw(:)
    !!     amount of water stored in the soil profile on current day (units: mm H2O)
    !! @param[out] water_state_data%sw_excess
    !!     amount of water in excess of field capacity stored in soil layer on the current day New
    !!     water table depth equations 01/2009 (units: mm H2O)
    !! @param[out] wat
    !!     shallow water table depth below the soil surface to up to impervious layer New water
    !!     table depth equations 01/2009 (units: mm H2O)
    !! @param[out] water_state_data%wt_shall
    !!     shallow water table depth above the impervious layer (units: mm H2O)
    !! @par Local definitions
    !! - j: HRU number
    !! - j1: counter
    !! - w2: (units: mm)
    !! - y1: dummy variable for wat (units: mm)
    !! @par Called routines
    !! - Intrinsic: Max
    !! - SWAT: percmacro, percmicro, drains(wt_shall), origtile(wt_shall,d)
    !!

    ! Local variables
    real(real64) :: d, hru_mm, por_air, qvol, sumqtile, sw_del, swst_del, wat, wt_del, wtst_del, xx
    real(real64) :: yy

    integer(int64) :: j, j1, sb, isp
    real(real64) :: lid_cuminf_total

    lid_cuminf_total = 0.

    j = indices_data%ihru
    sb = topology_data%inum1
    isp = septic_data%isep_typ(j)  ! J.Jeong 6/25/14

    ! Initialize water entering first soil layer

    if (control_data%icrk == 1) then
      septic_data%sepday = max(0., water_flux_data%inflpcp - watershed_data%voltot)
    else
      septic_data%sepday = water_flux_data%inflpcp
    end if

    ! Add irrigation water
    if (weather_data%aird(j)>0) then
      j=j
    end if
    septic_data%sepday = water_flux_data%inflpcp + weather_data%aird(j) + water_flux_data%pot_seep(j)
    water_flux_data%pot_seep(j) = 0.

    ! If unlimted, or groundwater source reset aird here (otherwise in virtual)
    ! Change per JGA 10/12/11 irrigation problem with reach
    ! Weather_data%aird(j) = 0.

    ! Calculate crack flow
    if (control_data%icrk == 1) then
      call percmacro()
      septic_data%sepday = septic_data%sepday - septic_data%sepcrktot
    end if

    do j1 = 1, soil_data%sol_nly(j)
      ! Add water moving into soil layer from overlying layer
      water_state_data%sol_st(j1, j) = water_state_data%sol_st(j1, j) + septic_data%sepday

      ! Add percolated soil water from amended soil layers of the LIDs (rain garden and porous pavement) to the first soil layer of the corresponding HRU
      ! Lid_cuminf_total = 0.
      ! Lid_cuminf_total = lid_cuminf_total +
      ! Lid_cuminf_total = lid_cuminf_total +
      ! Lid_cuminf_total = lid_cuminf_total +
      ! Water_state_data%sol_st(j1,j) = sol_st(j1,j) + lid_cuminf_total

      ! Septic tank inflow to biozone layer  J.Jeong
      ! STE added to the biozone layer if soil temp is above zero.
      if (j1==septic_data%i_sep(j).and.soil_data%sol_tmp(j1, j) > 0. .and. septic_data%isep_opt(j) /= 0) then
        hru_mm = septic_data%qstemm(j) * septic_data%bz_area(j) / topology_data%hru_ha(j) / 10000.  ! In mm
        water_state_data%sol_st(j1, j) = water_state_data%sol_st(j1, j) + hru_mm  ! In mm
        qvol = septic_data%qstemm(j) * topology_data%hru_ha(j) * 10.
        xx = qvol / topology_data%hru_ha(j) / 1000.
        nitrogen_data%sol_no3(j1, j) = nitrogen_data%sol_no3(j1, j) + xx *(septic_data%sptno3concs(isp) &
          + septic_data%sptno2concs(isp))
        nitrogen_data%sol_nh3(j1, j) = nitrogen_data%sol_nh3(j1, j) + xx * septic_data%sptnh4concs(isp)
        nitrogen_data%sol_orgn(j1, j) = nitrogen_data%sol_orgn(j1, j) + xx * septic_data%sptorgnconcs(isp)*0.5
        nitrogen_data%sol_fon(j1, j) = nitrogen_data%sol_fon(j1, j) + xx * septic_data%sptorgnconcs(isp) * 0.5
        phosphorus_data%sol_orgp(j1, j) = phosphorus_data%sol_orgp(j1, j) + xx * septic_data%sptorgps(isp) * 0.5
        phosphorus_data%sol_fop(j1, j) = phosphorus_data%sol_fop(j1, j) + xx * septic_data%sptorgps(isp) * 0.5
        phosphorus_data%sol_solp(j1, j) = phosphorus_data%sol_solp(j1, j) + xx * septic_data%sptminps(isp)
        septic_data%bio_bod(j)=septic_data%bio_bod(j)+xx*septic_data%sptbodconcs(isp)  ! J.Jeong 4/03/09
      end if

      ! Determine gravity drained water in layer
      water_state_data%sw_excess = 0.
      water_state_data%sw_excess = water_state_data%sol_st(j1, j) - soil_data%sol_fc(j1, j)

      ! Initialize variables for current layer
      septic_data%sepday = 0.
      water_flux_data%latlyr = 0.
      hydrology_data%lyrtile = 0.
      hydrology_data%lyrtilex = 0.

      if (water_state_data%sw_excess > 1.e-5) then
        ! Calculate tile flow (lyrtile), lateral flow (latlyr) and
        ! Percolation (sepday)
        call percmicro(j1)

        water_state_data%sol_st(j1, j) = water_state_data%sol_st(j1, j) - septic_data%sepday - water_flux_data%latlyr - hydrology_data%lyrtile
        water_state_data%sol_st(j1, j) = max(1.e-6, water_state_data%sol_st(j1, j))

        ! Redistribute soil water if above field capacity (high water table)
        call sat_excess(j1)
        ! Water_state_data%sol_st(j1,j) = sol_st(j1,j) - lyrtilex
        ! Water_state_data%sol_st(j1,j) = Max(1.e-6,sol_st(j1,j))
      end if

      ! Summary calculations
      if (j1 == soil_data%sol_nly(j)) then
        septic_data%sepbtm(j) = septic_data%sepbtm(j) + septic_data%sepday
      end if
      water_flux_data%latq(j) = water_flux_data%latq(j) + water_flux_data%latlyr
      water_flux_data%qtile = water_flux_data%qtile + hydrology_data%lyrtile
      soil_data%flat(j1, j) = water_flux_data%latlyr + hydrology_data%lyrtile
      soil_data%sol_prk(j1, j) = soil_data%sol_prk(j1, j) + septic_data%sepday
      if (water_flux_data%latq(j) < 1.e-6) water_flux_data%latq(j) = 0.
      if (water_flux_data%qtile < 1.e-6) water_flux_data%qtile = 0.
      if (soil_data%flat(j1, j) < 1.e-6) soil_data%flat(j1, j) = 0.
    end do

    ! Bmp adjustment
    water_flux_data%latq(j) = water_flux_data%latq(j) * conservation_data%bmp_flos(j)
    water_flux_data%qtile = water_flux_data%qtile * conservation_data%bmp_flot(j)

    ! Seepage contribution by urban distributed bmps
    if (control_data%ievent > 0) then
      septic_data%sepbtm(j) = septic_data%sepbtm(j) + conservation_data%bmp_recharge(sb)
    end if

    ! Update soil profile water
    water_state_data%sol_sw(j) = 0.
    do j1 = 1, soil_data%sol_nly(j)
      water_state_data%sol_sw(j) = water_state_data%sol_sw(j) + water_state_data%sol_st(j1, j)

    end do

    ! Compute shallow water table depth and tile flow
    water_flux_data%qtile = 0.
    water_state_data%wt_shall = 0.  ! CB 8/24/09
    water_state_data%wt_shall = hydrology_data%dep_imp(j)
    ! Drainmod tile equations   08/11/2006
    if (soil_data%sol_tmp(2, j) > 0.) then  ! Daniel 1/29/09
      por_air = 0.5
      d = hydrology_data%dep_imp(j) - hydrology_data%ddrain(j)
      ! Drainmod wt_shall equations   10/23/2006
      if (hydrology_data%iwtdn == 0) then  ! Compute wt_shall using original eq-Daniel 10/23/06
        if (water_state_data%sol_sw(j) > soil_data%sol_sumfc(j)) then
          yy = soil_data%sol_sumul(j) * por_air
          if (yy < 1.1 * soil_data%sol_sumfc(j)) then
            yy = 1.1 * soil_data%sol_sumfc(j)
          end if
          xx = (water_state_data%sol_sw(j) - soil_data%sol_sumfc(j)) / (yy - soil_data%sol_sumfc(j))
          if (xx > 1.) xx = 1.
          water_state_data%wt_shall = xx * hydrology_data%dep_imp(j)
          wat = hydrology_data%dep_imp(j) - water_state_data%wt_shall
          if (wat > hydrology_data%dep_imp(j)) wat = hydrology_data%dep_imp(j)
        end if
      else
        ! Compute water table depth using Daniel's modifications
        ! Updated water table depth D.Moriasi 4/8/2014
        swst_del = 0.
        sw_del = 0.
        wt_del = 0.
        wtst_del = 0.
        do j1 = 1, soil_data%sol_nly(j)
          swst_del = water_state_data%sol_stpwt(j1, j) - water_state_data%sol_st(j1, j)
          sw_del = water_state_data%sol_swpwt(j) - water_state_data%sol_sw(j)
          wt_del = sw_del * water_state_data%vwt(j1, j)
          wtst_del = swst_del * water_state_data%vwt(j1, j)
          ! Water_state_data%wat_tbl(j) = wat_tbl(j) + wt_del
          water_state_data%wat_tbl(j) = water_state_data%wat_tbl(j) + wtst_del
          if (water_state_data%wat_tbl(j) < 0.0) water_state_data%wat_tbl(j) = 0.0
          if (water_state_data%wat_tbl(j) > hydrology_data%dep_imp(j)) water_state_data%wat_tbl(j) = hydrology_data%dep_imp(j)
          water_state_data%wt_shall = hydrology_data%dep_imp(j) - water_state_data%wat_tbl(j)
          water_state_data%sol_swpwt(j) = water_state_data%sol_sw(j)
          water_state_data%sol_stpwt(j1, j) = water_state_data%sol_st(j1, j)
          ! Exit
          ! Updated water table depth D.Moriasi 4/8/2014
        end do
      end if
      ! Drainmod wt_shall equations   10/23/2006

      if (hydrology_data%ddrain(j) > 0.) then
        if (water_state_data%wt_shall <= d) then
          water_flux_data%qtile = 0.
        else
          ! Start Daniel's tile equations modifications  01/2006
          if (hydrology_data%itdrn == 1) then
            call drains()  ! Compute tile flow using drainmod tile equations
            ! Drainmod tile equations   01/2006
          else  ! Compute tile flow using existing tile equations
            call origtile(d)  ! Existing tile equations
            if (water_flux_data%qtile < 0.) water_flux_data%qtile=0.
          end if
        end if
      end if
    end if
    ! End Daniel's tile equations modifications  01/2006

    if (water_flux_data%qtile > 0.) then
      ! Update soil profile water after tile drainage
      sumqtile = water_flux_data%qtile
      do j1 = 1, soil_data%sol_nly(j)
        xx = water_state_data%sol_st(j1, j) - soil_data%sol_fc(j1, j)
        if (xx > 0.) then
          if (xx > sumqtile) then
            water_state_data%sol_st(j1, j) = water_state_data%sol_st(j1, j) - sumqtile
            sumqtile = 0.
          else
            sumqtile = sumqtile - xx
            water_state_data%sol_st(j1, j) = soil_data%sol_fc(j1, j)
          end if
        end if
      end do
      if (sumqtile > 0.) then
        water_flux_data%qtile = water_flux_data%qtile - sumqtile
        water_flux_data%qtile = dmax1(0., water_flux_data%qtile)
      end if
    end if

    ! Update soil profile water
    water_state_data%sol_sw(j) = 0.
    do j1 = 1, soil_data%sol_nly(j)
      water_state_data%sol_sw(j) = water_state_data%sol_sw(j) + water_state_data%sol_st(j1, j)
    end do

    return
  end subroutine percmain
end module swat_percmain_kernel
