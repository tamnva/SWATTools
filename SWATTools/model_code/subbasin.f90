module swat_land
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_addh_kernel, only: addh
  use swat_albedo_kernel, only: albedo
  use swat_autoirr_kernel, only: autoirr
  use swat_bacteria_kernel, only: bacteria
  use swat_biozone_kernel, only: biozone
  use swat_buffer_kernel, only: buffer
  use swat_carbon_new_kernel, only: carbon
  use swat_carbon_zhang2_kernel, only: carbon_zhang2
  use swat_conapply_kernel, only: conapply
  use swat_confert_kernel, only: confert
  use swat_decay_kernel, only: decay
  use swat_dormant_kernel, only: dormant
  use swat_enrsb_kernel, only: enrsb
  use swat_etact_kernel, only: etact
  use swat_etpot_kernel, only: etpot
  use swat_filter_kernel, only: filter
  use swat_filtw_kernel, only: filtw
  use swat_grass_wway_kernel, only: grass_wway
  use swat_graze_kernel, only: graze
  use swat_gw_no3_kernel, only: gw_no3
  use swat_gwmod_deep_kernel, only: gwmod_deep
  use swat_gwmod_kernel, only: gwmod
  use swat_gwnutr_kernel, only: gwnutr
  use swat_hrupond_kernel, only: hrupond
  use swat_hrupondhr_kernel, only: hrupondhr
  use swat_latsed_kernel, only: latsed
  use swat_ncsed_leach_kernel, only: orgncswat2
  use swat_nitvol_kernel, only: nitvol
  use swat_nlch_kernel, only: nlch
  use swat_nminrl_kernel, only: nminrl
  use swat_nrain_kernel, only: nrain
  use swat_operatn_kernel, only: operatn
  use swat_orgn_kernel, only: orgn
  use swat_orgncswat_kernel, only: orgncswat
  use swat_percmain_kernel, only: percmain
  use swat_pestlch_kernel, only: pestlch
  use swat_pesty_kernel, only: pesty
  use swat_plantmod_kernel, only: plantmod
  use swat_plantop_kernel, only: plantop
  use swat_pminrl_kernel, only: pminrl
  use swat_pminrl2_kernel, only: pminrl2
  use swat_pothole_kernel, only: pothole
  use swat_psed_kernel, only: psed
  use swat_routels_kernel, only: routels
  use swat_routeunit_kernel, only: routeunit
  use swat_schedule_ops_kernel, only: schedule_ops
  use swat_solp_kernel, only: solp
  use swat_solt_kernel, only: solt
  use swat_sub_subbasin_kernel, only: sub_subbasin
  use swat_substor_kernel, only: substor
  use swat_subwq_kernel, only: subwq
  use swat_sumhyd_kernel, only: sumhyd
  use swat_sumv_kernel, only: sumv
  use swat_surface_kernel, only: surface
  use swat_surfstor_kernel, only: surfstor
  use swat_urb_bmp_kernel, only: urb_bmp
  use swat_urban_kernel, only: urban
  use swat_urbanhr_kernel, only: urbanhr
  use swat_varinit_kernel, only: varinit
  use swat_virtual_kernel, only: virtual
  use swat_washp_kernel, only: washp
  use swat_watbal_kernel, only: watbal
  use swat_water_hru_kernel, only: water_hru
  use swat_wattable_kernel, only: wattable
  use swat_watuse_kernel, only: watuse
  use swat_wetlan_kernel, only: wetlan
  use parm, only: carbon_data, conservation_data, control_data, hydrology_data, indices_data, &
    & management_data, nitrogen_data, pesticide_data, phosphorus_data, plant_data, sediment_data, &
    & septic_data, soil_data, topology_data, water_flux_data, water_state_data, weather_data
  implicit none
  private
  public :: subbasin
contains

  subroutine subbasin

    !> @brief This subroutine controls the simulation of the land phase of the Hydrologic cycle
    !!
    !! @details
    !! d |
    !! @param[in] management_data%auto_wstr(:)
    !!     water stress factor which triggers auto irrigation
    !! @param[in] plant_data%bio_e(:)
    !!     biomass-energy ratio (MJ/m**2)|The potential (unstressed) growth rate per unit of
    !!     intercepted photosynthetically active radiation. (units: (kg/ha)/)
    !! @param[in] water_flux_data%canev
    !!     amount of water evaporated from canopy storage (units: mm H2O)
    !! @param[in] water_flux_data%ep_day
    !!     actual amount of transpiration that occurs on day in HRU (units: mm H2O)
    !! @param[in] water_flux_data%es_day
    !!     actual amount of evaporation (soil et) that occurs on day in HRU (units: mm H2O)
    !! @param[in] water_flux_data%gw_q(:)
    !!     groundwater contribution to streamflow from HRU on current day (units: mm H2O)
    !! @param[in] weather_data%hru_ra(:)
    !!     solar radiation for the day in HRU (units: MJ/m^2)
    !! @param[in] control_data%iida
    !!     day being simulated (current julian date) (units: julian date)
    !! @param[in] plant_data%idplt(:)
    !!     land cover code from crop.dat
    !! @param[in] plant_data%igro(:)
    !!     land cover status code 0 no land cover currently growing 1 land cover growing
    !! @param[in] topology_data%inum1
    !!     subbasin number
    !! @param[in] management_data%imp_trig(:)
    !!     release/impound action code: 0 begin impounding water 1 release impounded water
    !! @param[in] management_data%irrsc(:)
    !!     irrigation source code: 1 divert water from reach 2 divert water from reservoir 3 divert
    !!     water from shallow aquifer 4 divert water from deep aquifer 5 divert water from source
    !!     outside watershed
    !! @param[in] conservation_data%iurban(:)
    !!     urban simulation code: 0 no urban sections in HRU 1 urban sections in HRU, simulate using
    !!     USGS regression equations 2 urban sections in HRU, simulate using build up/wash off
    !!     algorithm
    !! @param[in] water_flux_data%latq(:)
    !!     total lateral flow in soil profile for the day in HRU (units: mm H2O)
    !! @param[in,out] management_data%nafert(:)
    !!     sequence number of auto-fert application within the year
    !! @param[in,out] topology_data%nair(:)
    !!     sequence number of auto-irrigation application within the year
    !! @param[in] management_data%nfert(:)
    !!     sequence number of fertilizer application within the year
    !! @param[in] management_data%nirr(:)
    !!     sequence number of irrigation application within the year
    !! @param[in] management_data%nrelease(:)
    !!     sequence number of impound/release operation within the year
    !! @param[in] management_data%nro(:)
    !!     sequence number of year in rotation
    !! @param[in] hydrology_data%peakr
    !!     peak runoff rate (units: m^3/s)
    !! @param[in] water_flux_data%pet_day
    !!     potential evapotranspiration on current day in HRU (units: mm H2O)
    !! @param[in] plant_data%phuacc(:)
    !!     fraction of plant heat units accumulated
    !! @param[in] plant_data%phubase(:)
    !!     base zero total heat units (used when no land cover is growing) pesticide application
    !!     occurs (units: heat units)
    !! @param[in] hydrology_data%pot_fr(:)
    !!     fraction of HRU area that drains into pothole (units: km2/km2)
    !! @param[in] water_state_data%pot_vol(:)
    !!     current volume of water stored in the depression/impounded area (units: m**3 H2O)
    !! @param[in] weather_data%precipday
    !!     precipitation for the day in HRU (units: mm H2O)
    !! @param[in] water_flux_data%qday
    !!     surface runoff loading to main channel from HRU for day (units: mm H2O)
    !! @param[in] water_flux_data%qtile
    !!     drainage tile flow in soil layer for the day (units: mm H2O)
    !! @param[in,out] water_state_data%sci(:)
    !!     retention coefficient for CN method based on plant ET
    !! @param[in] sediment_data%sedyld(:)
    !!     soil loss for day in HRU (units: metric tons)
    !! @param[in] water_state_data%smx(:)
    !!     retention coefficient for CN method based on soil moisture
    !! @param[in] water_flux_data%surfq(:)
    !!     surface runoff generated on day in HRU (units: mm H2O)
    !! @param[in] weather_data%tmn(:)
    !!     minimum temperature for the day in HRU (units: deg C)
    !! @param[in] weather_data%tmpav(:)
    !!     average temperature for the day in HRU (units: deg C)
    !! @param[in] weather_data%tmx(:)
    !!     maximum temperature for the day in HRU (units: deg C)
    !! @param[out] weather_data%albday
    !!     albedo, the fraction of the solar radiation reflected at the soil surface back into space
    !! @param[out] water_flux_data%etday
    !!     actual evapotranspiration occuring on day in HRU (units: mm H2O)
    !! @param[out] indices_data%ihru
    !!     HRU number
    !! @param[out] water_flux_data%inflpcp
    !!     amount of precipitation that infiltrates into soil (enters soil) (units: mm H2O)
    !! @param[out] water_flux_data%qdfr
    !!     fraction of water yield that is surface runoff
    !! @param[out] water_flux_data%qdr(:)
    !!     total amount of water entering main channel for day from HRU (units: mm H2O)
    !! @par Local definitions
    !! - gma: psychrometric constant (units: kPa/deg C)
    !! - ho: net radiation
    !! - j: HRU number
    !! - pet_alpha: alpha factor in Priestley-Taylor ET equation
    !! - tmpk: average temperature for the day in the HRU (units: deg K)
    !! @par Called routines
    !! - Intrinsic: Exp, Max
    !! - SWAT: varinit, albedo, solt, surface, percmain, etpot, etact, fert
    !! - SWAT: confert, graze, plantmod, nminrl, nitvol, pminrl, gwmod, apply, gwmod_deep
    !! - SWAT: washp, decay, pestlch, enrsb, pesty, orgn, psed, nrain, nlch
    !! - SWAT: solp, subwq, bacteria, urban, pothole, latsed, surfstor
    !! - SWAT: substor, wetland, hrupond, irrsub, autoirr, watuse, watbal
    !! - SWAT: sumv, virtual
    !!


    ! Local variables
    integer(int64) :: loop_index_iihru
    integer(int64) :: j, sb, i_wtrhru, ihout1, iru_sub
    real(real64) :: ovs, ovsl, sumdaru, sumk, xx
    real(real64) :: lid_sto
    integer(int64) :: ppet_mce

    indices_data%ihru = 0
    indices_data%ihru = topology_data%hru1(topology_data%inum1)

    call sub_subbasin()

    do loop_index_iihru = 1, topology_data%hrutot(topology_data%inum1)
      indices_data%iihru = loop_index_iihru

      j = indices_data%ihru
      sb = topology_data%hru_sub(j)

      ! By zhang DSSAT tillage
      ! ======================
      ! Management_data%deptil(:)   |mm  |depth of mixing caused by tillage operation
      ! Jj is hru number
      if (carbon_data%cswat == 2) then
        if (carbon_data%tillage_switch(indices_data%ihru) .eq. 1) then
          if (carbon_data%tillage_days(indices_data%ihru) .ge. 30) then
            carbon_data%tillage_switch(indices_data%ihru) = 0
            carbon_data%tillage_days(indices_data%ihru) = 0
          else
            carbon_data%tillage_days(indices_data%ihru) = carbon_data%tillage_days(indices_data%ihru) + 1
          end if
        end if
      end if
      ! By zhang DSSAT tillage
      ! ======================

      call varinit()
      if (management_data%icr(j) <= 0) management_data%icr(j) = 1

      i_wtrhru = 0
      management_data%idplrot(management_data%icr(j), indices_data%ihru) = plant_data%idplt(j)
      if (plant_data%idplt(j) /= 0) then
        if (plant_data%cpnm(plant_data%idplt(j)) == "WATR") then
          i_wtrhru = 1
        end if
      end if

      if (i_wtrhru == 1) then
        call water_hru()
      else

        ! Simulate land covers other than water

        ! Update base zero total heat units
        if (weather_data%tmpav(j) > 0. .and. plant_data%phutot(topology_data%hru_sub(j)) > 0.01) then
          plant_data%phubase(j) = plant_data%phubase(j) + weather_data%tmpav(j) / plant_data%phutot(topology_data%hru_sub(j))
        end if

        call schedule_ops()

        ! Calculate albedo for day
        call albedo()

        ! Calculate soil temperature for soil layers
        call solt()

        ! Compute evapotranspiration
        call etpot()
        call etact()

        ! Update CMI and Precip minus PET 30 day moving sum
        plant_data%ppet(j)%mce = plant_data%ppet(j)%mce + 1
        if (plant_data%ppet(j)%mce > plant_data%ppet(j)%ndays) plant_data%ppet(j)%mce = 1
        ppet_mce = plant_data%ppet(j)%mce
        ! Calculate climatic moisture index - cumulative p/pet
        ! Subtract the 30 day previous and add the current day precip/pet
        plant_data%ppet(j)%precip_sum = plant_data%ppet(j)%precip_sum + weather_data%precipday - plant_data%ppet(j)%precip(ppet_mce)
        plant_data%ppet(j)%pet_sum = plant_data%ppet(j)%pet_sum + water_flux_data%pet_day - plant_data%ppet(j)%pet(ppet_mce)
        plant_data%ppet(j)%rto = plant_data%ppet(j)%precip_sum / (plant_data%ppet(j)%pet_sum + 0.5)
        plant_data%ppet(j)%precip(ppet_mce) = weather_data%precipday
        plant_data%ppet(j)%pet(ppet_mce) = water_flux_data%pet_day
        if (plant_data%ppet(j)%trop > 0) then
          if (plant_data%ppet(j)%mon_seas > 0) then
            plant_data%ppet(j)%curday_mon = plant_data%ppet(j)%curday_mon + 1
            ! Plant if last day of monsoon and not planted
            if (plant_data%ppet(j)%curday_mon == plant_data%ppet(j)%ndays_mon) then
              plant_data%ppet(j)%mon_seas = 0
              if (plant_data%ppet(j)%peren == 0) then
                ! Annual planting
                call plantop()
                write (144, 1001) topology_data%subnum(j), topology_data%hruno(j), control_data%iyr, indices_data%i_mo, control_data%iida, &
                  topology_data%hru_km(j), plant_data%cpnm(plant_data%idplt(j))," PLANT", weather_data%precipday, water_flux_data%pet_day, &
                  plant_data%ppet(j)%rto, plant_data%ppet(j)%precip_sum, plant_data%ppet(j)%pet_sum, water_state_data%sol_sw(j)
              else
                ! Perennial phenology reset
                plant_data%igro(j) = 1
                plant_data%idorm(j) = 0
                plant_data%phuacc(j) = 0.
                write (144, 1001) topology_data%subnum(j), topology_data%hruno(j), control_data%iyr, indices_data%i_mo, control_data%iida, &
                  topology_data%hru_km(j), plant_data%cpnm(plant_data%idplt(j))," PHENO-RESET", weather_data%precipday, water_flux_data%pet_day, &
                  plant_data%ppet(j)%rto, plant_data%ppet(j)%precip_sum, plant_data%ppet(j)%pet_sum, water_state_data%sol_sw(j)
                1001 format (a5, 1x, a4, 3i6, 1x, e10.5, 1x, 2a15, 6f10.2)
              end if
            end if
            ! Check if ppet ratio is exceeded
            if (plant_data%ppet(j)%rto > plant_data%ppet(j)%trig) then
              plant_data%ppet(j)%mon_seas = 0
              if (plant_data%ppet(j)%peren == 0) then
                ! Annual planting
                call plantop()
                write (144, 1001) topology_data%subnum(j), topology_data%hruno(j), control_data%iyr, indices_data%i_mo, control_data%iida, &
                  topology_data%hru_km(j), plant_data%cpnm(plant_data%idplt(j))," PLANT", weather_data%precipday, water_flux_data%pet_day, &
                  plant_data%ppet(j)%rto, plant_data%ppet(j)%precip_sum, plant_data%ppet(j)%pet_sum, water_state_data%sol_sw(j)
              else
                ! Perennial phenology reset
                plant_data%igro(j) = 1
                plant_data%idorm(j) = 0
                plant_data%phuacc(j) = 0.
                write (144, 1001) topology_data%subnum(j), topology_data%hruno(j), control_data%iyr, indices_data%i_mo, control_data%iida, &
                  topology_data%hru_km(j), plant_data%cpnm(plant_data%idplt(j))," PHENO-RESET", weather_data%precipday, water_flux_data%pet_day, &
                  plant_data%ppet(j)%rto, plant_data%ppet(j)%precip_sum, plant_data%ppet(j)%pet_sum, water_state_data%sol_sw(j)
              end if
            end if
          end if
        end if

        call surface()

        ! Compute effective rainfall (amount that percs into soil)
        conservation_data%lid_str_curday(j, :) = conservation_data%lid_str_curday(j, :) / (topology_data%hru_ha(j) * 10.)  ! M3 to mm
        lid_sto = sum(conservation_data%lid_str_curday(j, :))
        water_flux_data%inflpcp = max(0., weather_data%precipday - water_flux_data%surfq(j) - lid_sto)

        ! Perform management operations
        if (management_data%yr_skip(j) == 0) call operatn()

        if (management_data%irrsc(j) > 2) call autoirr()

        ! Perform soil water routing
        call percmain()

        ! Compute water table depth using climate drivers
        call wattable()

        ! New CN method
        if (control_data%icn == 1) then
          water_state_data%sci(j) = water_state_data%sci(j) + water_flux_data%pet_day*exp(-hydrology_data%cncoef_sub(topology_data%hru_sub(j))*water_state_data%sci(j)/ &
            water_state_data%smx(j)) - weather_data%precipday + water_flux_data%qday + water_flux_data%qtile + water_flux_data%latq(j) + septic_data%sepbtm(j)
        else if (control_data%icn == 2) then
          water_state_data%sci(j) = water_state_data%sci(j) + water_flux_data%pet_day*exp(-hydrology_data%cncoef_sub(topology_data%hru_sub(j))*water_state_data%sci(j)/ &
            water_state_data%smx(j)) - weather_data%precipday + water_flux_data%qday + water_flux_data%latq(j) + septic_data%sepbtm(j) + water_flux_data%qtile
          water_state_data%sci(j) = dmin1(water_state_data%sci(j), soil_data%smxco * water_state_data%smx(j))
        end if

        ! Apply fertilizer/manure in continuous fert operation
        if (management_data%icfrt(j) == 1) then
          management_data%ndcfrt(j) = management_data%ndcfrt(j) + 1
          if (control_data%inutr /= 0) call confert()
        end if

        ! Apply pesticide in continuous pest operation
        if (pesticide_data%icpst(j) == 1) then
          pesticide_data%ndcpst(j) = pesticide_data%ndcpst(j) + 1
          if (control_data%inutr /= 0) call conapply()
        end if

        ! Remove biomass from grazing and apply manure
        if (management_data%igrz(j) == 1) then
          management_data%ndeat(j) = management_data%ndeat(j) + 1
          call graze()
          if (control_data%inutr == 0) then
            plant_data%plantn(j) = 0.
            plant_data%plantp(j) = 0.
            nitrogen_data%sol_aorgn(:, j) = 0.
            nitrogen_data%sol_fon(:, j) = 0.
            nitrogen_data%sol_nh3(:, j) = 0.
            nitrogen_data%sol_orgn(:, j) = 0.
            nitrogen_data%sol_no3(:, j) = 0.
            phosphorus_data%sol_actp(:, j) = 0.
            phosphorus_data%sol_stap(:, j) = 0.
            phosphorus_data%sol_solp(:, j) = 0.
            phosphorus_data%sol_orgp(:, j) = 0.
            phosphorus_data%sol_fop(:, j) = 0.
          end if
        end if

        ! Compute crop growth
        call plantmod()

        ! Check for dormancy - not for tropical plants
        if (plant_data%igro(j) == 1 .and. plant_data%ppet(j)%trop == 0) call dormant()

        ! Compute actual ET for day in HRU
        water_flux_data%etday = water_flux_data%ep_day + water_flux_data%es_day + water_flux_data%canev

        ! Write daily air and soil temperature file
        ! Can be uncommmented if needed by user and also in readfile.f


        ! Compute nitrogen and phosphorus mineralization

        if (control_data%inutr /= 0 .and. carbon_data%cswat == 0) then
          call nminrl()
        end if
        if (control_data%inutr /= 0 .and. carbon_data%cswat == 1) then
          call carbon()
        end if

        ! Add by zhang
        ! =================
        if (control_data%inutr /= 0 .and. carbon_data%cswat == 2) then
          call carbon_zhang2()
        end if
        ! Add by zhang
        ! =================

        if (control_data%inutr /= 0) call nitvol()
        if (control_data%inutr /= 0 .and. phosphorus_data%sol_p_model == 1) then
          call pminrl()
        else if (control_data%inutr /= 0) then
          call pminrl2()
        end if

        ! Compute biozone processes in septic HRUs
        ! If 1)current is septic hru and 2)  soil temperature is above zero
        if (septic_data%isep_opt(j)/=0.and.control_data%iyr>=septic_data%isep_iyr(j)) then
          if (soil_data%sol_tmp(septic_data%i_sep(j), j) > 0.) call biozone()
        end if

        ! Compute ground water contribution
        call gwmod()
        call gwmod_deep()

        ! Compute pesticide washoff
        if (control_data%inutr /= 0 .and. weather_data%precipday >= 2.54) call washp()

        ! Compute pesticide degradation
        if (control_data%inutr /= 0) call decay()

        ! Compute pesticide movement in soil
        if (control_data%inutr /= 0) call pestlch()

        if (control_data%inutr /= 0 .and. water_flux_data%surfq(j) > 0. .and. hydrology_data%peakr > 1.e-6) then
          if (weather_data%precipday > 0.) then
            call enrsb(0_int64)
            if (sediment_data%sedyld(j) > 0.) call pesty(0_int64)

            if (carbon_data%cswat == 0) then
              call orgn(0_int64)
            end if
            if (carbon_data%cswat == 1) then

              call orgncswat(0_int64)
            end if

            ! Add by zhang
            ! ====================
            if (carbon_data%cswat == 2) then
              call orgncswat2(0_int64)
            end if
            ! Add by zhang
            ! ====================

            call psed(0_int64)
          end if
        end if

        ! Add nitrate in rainfall to soil profile
        if (control_data%inutr /= 0) call nrain()

        ! Compute nitrate movement leaching
        if (control_data%inutr /= 0) call nlch()

        ! Compute phosphorus movement
        if (control_data%inutr /= 0) call solp()

        ! Compute bacteria transport
        if (control_data%inutr /= 0) call bacteria()

        ! Compute loadings from urban areas
        if (conservation_data%urblu(j) > 0) then
          if (control_data%ievent == 0) then
            call urban()  ! Daily simulation
          else
            call urbanhr()  ! Subdaily simulation J.Jeong 4/20/2009
          end if
        end if

        ! Srini Pothole
        ! Compute undrained depression/impounded area (eg rice) processes

        ! Compute sediment loading in lateral flow and add to sedyld
        if (control_data%inutr /= 0) call latsed()

        ! Compute nutrient loading in groundwater flow
        if (control_data%inutr /= 0) then
          call gwnutr()
          call gw_no3()
        end if

        ! Lag nutrients and sediment in surface runoff
        if (control_data%inutr /= 0) call surfstor()

        ! Lag subsurface flow and nitrate in subsurface flow

        call substor()

        ! Add lateral flow that was routed across the landscape on the previous day
        ! Water_flux_data%latq(j) = latq(j) + latq_ru(j)
        ! Latq_ru(j) = 0.

        ! Compute reduction in pollutants due to edge-of-field filter strip
        if (conservation_data%vfsi(j) >0.) then
          call filter()
          if (conservation_data%filterw(j) > 0.) call buffer()
        end if
        if (conservation_data%vfsi(j) == 0. .and. conservation_data%filterw(j) > 0.) then
          call filtw()
          call buffer()
        end if

        ! Compute reduction in pollutants due to in field grass waterway
        if (conservation_data%grwat_i(j) == 1) then
          call grass_wway()
        end if

        ! Compute reduction in pollutants due to in fixed BMP eff

        ! Compute water yield for HRU
        water_flux_data%qdr(j) = water_flux_data%qday + water_flux_data%latq(j) + water_flux_data%gw_q(j) + water_flux_data%qtile + water_flux_data%gw_qdeep(j)
        if (water_flux_data%qdr(j) < 0.) water_flux_data%qdr(j) = 0.
        if (water_flux_data%qdr(j) > 0.) then
          water_flux_data%qdfr = water_flux_data%qday / water_flux_data%qdr(j)
        else
          water_flux_data%qdfr = 0.
        end if

        ! Compute wetland processes
        call wetlan()

        ! Compute pond processes
        if (control_data%ievent == 0) then
          call hrupond()
        else
          call hrupondhr()
        end if

        ! Srini pothole
        if (hydrology_data%pot_fr(j) > 0.) call pothole()

        xx = sediment_data%sed_con(j)+nitrogen_data%soln_con(j)+phosphorus_data%solp_con(j)+nitrogen_data%orgn_con(j)+phosphorus_data%orgp_con(j)
        if (xx > 1.e-6) then
          call urb_bmp()
        end if

        ! Consumptive water use (ponds, shallow aquifer, deep aquifer)
        call watuse()

        ! Perform water balance
        call watbal()

        ! Compute chl-a, CBOD and dissolved oxygen loadings
        call subwq()

        ! Qdayout is surface runoff leaving the hru - after wetlands, ponds, and potholes
        water_flux_data%qdayout(j) = water_flux_data%qday

      end if

      ! Perform output summarization
      call sumv()

      ! Summarize output for multiple HRUs per subbasin
      ! Store reach loadings for new fig method
      call virtual()
      weather_data%aird(j) = 0.

      indices_data%ihru = indices_data%ihru + 1
    end do
    indices_data%iihru = loop_index_iihru

    ! Route 2 landscape units
    if (hydrology_data%ils2flag(topology_data%inum1) > 0) then
      indices_data%isub = topology_data%inum1  ! Save the subbasin number

      ! Calculate outputs from hillslope
      ihout1 = hydrology_data%mhyd_bsn + (topology_data%inum1 - 1) * 4  ! First outflow hyd number
      topology_data%ihout = ihout1  ! Outflow hyd number
      topology_data%inum1 = 1  ! Landscape unit number
      topology_data%inum2 = indices_data%isub  ! Subbasin number
      call routeunit()  ! Hillslope unit
      call sumhyd()
      topology_data%inum1s(topology_data%ihout) = topology_data%inum1
      topology_data%inum2s(topology_data%ihout) = topology_data%inum2
      topology_data%ihouts(topology_data%ihout) = topology_data%ihout

      ! Calculate outputs from valley bottom
      topology_data%inum1 = 2  ! Landscape unit number
      topology_data%ihout = topology_data%ihout + 1  ! Outflow hyd number
      sumdaru = 0.
      do j = 1, topology_data%hrutot(indices_data%isub)
        sumdaru = sumdaru + topology_data%hru_km(j)
      end do
      hydrology_data%daru_km(topology_data%inum2, topology_data%inum1) = sumdaru
      call routeunit()  ! Valley bottom unit
      call sumhyd()
      topology_data%inum1s(topology_data%ihout) = topology_data%inum1
      topology_data%inum2s(topology_data%ihout) = topology_data%inum2
      topology_data%ihouts(topology_data%ihout) = topology_data%ihout

      ! Route output from hillslope across valley bottom
      topology_data%ihout = topology_data%ihout + 1  ! Outflow hyd number
      topology_data%inum1 = 2  ! Valley bottom landscape unit
      topology_data%inum2 = ihout1  ! Inflow hyd=outlfow from hillslope
      topology_data%inum3 = indices_data%isub  ! Subbasin number
      hydrology_data%rnum1 = 1.  ! Fraction overland flow
      iru_sub = 1  ! Route across landscape unit
      ! Compute weighted K factor for sediment transport capacity
      sumk = 0.
      ovsl = 0.
      ovs = 0.
      do j = 1, topology_data%hrutot(indices_data%isub)
        sumk = sumk + sediment_data%usle_k(j) * hydrology_data%hru_rufr(topology_data%inum1, j)
        ovsl = ovsl + hydrology_data%slsubbsn(j)
        ovs = ovs + hydrology_data%hru_slp(j)
      end do
      ovsl = ovsl / topology_data%hrutot(indices_data%isub)
      ovs = ovs / topology_data%hrutot(indices_data%isub)
      hydrology_data%ru_k(indices_data%isub, topology_data%inum1) = sumk
      hydrology_data%ru_ovsl(indices_data%isub, topology_data%inum1) = ovsl
      hydrology_data%ru_ovs(indices_data%isub, topology_data%inum1) = ovs
      hydrology_data%ru_ktc(indices_data%isub, topology_data%inum1) = 50.
      hydrology_data%ru_a(indices_data%isub, topology_data%inum1) = hydrology_data%daru_km(indices_data%isub, 1) / hydrology_data%ru_ovsl(indices_data%isub, topology_data%inum1)
      call routels(iru_sub)  ! Route across valley bottom
      call sumhyd()
      topology_data%inum1s(topology_data%ihout) = topology_data%inum1
      topology_data%inum2s(topology_data%ihout) = topology_data%inum2
      topology_data%inum3s(topology_data%ihout) = topology_data%inum3
      topology_data%ihouts(topology_data%ihout) = topology_data%ihout

      ! Add routed with valley bottom loading
      topology_data%inum1 = topology_data%ihout  ! Hyd from routed
      topology_data%inum2 = topology_data%ihout - 1  ! Hyd from loading
      topology_data%ihout = topology_data%ihout + 1  ! Outflow hyd number
      call addh()  ! Add hyd's
      call sumhyd()
      topology_data%inum1s(topology_data%ihout) = topology_data%inum1
      topology_data%inum2s(topology_data%ihout) = topology_data%inum2
      topology_data%ihouts(topology_data%ihout) = topology_data%ihout

      ! Save landscape routed output in place of subbasin output for routing
      hydrology_data%varoute(indices_data%isub, :) = hydrology_data%varoute(topology_data%ihout, :)
    end if

    return
  end subroutine subbasin
end module swat_land
