module swat_grass_wway_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_qman_kernel, only: qman
  use parm, only: bacteria_data, conservation_data, hydrology_data, indices_data, nitrogen_data, &
    & pesticide_data, phosphorus_data, sediment_data, topology_data, water_flux_data
  implicit none
  private
  public :: grass_wway
contains

  subroutine grass_wway

    !> @brief This subroutine controls the grass waterways
    !!
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] water_flux_data%surfq(:)
    !!     amount of water in surface runoff generated (units: mm H2O)
    !! @param[in] conservation_data%grwat_n(:)
    !!     Mannings's n for grassed waterway
    !! @param[in] conservation_data%grwat_i(:)
    !!     On/off Flag for waterway simulation
    !! @param[in] conservation_data%grwat_l(:)
    !!     Length of Grass Waterway (units: km)
    !! @param[in] conservation_data%grwat_w(:)
    !!     Width of grass waterway
    !! @param[in] conservation_data%grwat_d(:)
    !!     Depth of Grassed waterway (units: m)
    !! @param[in] conservation_data%grwat_s(:)
    !!     Slope of grass waterway (units: m/m)
    !! @param[in] conservation_data%grwat_spcon(:)
    !!     sediment transport coefficant defined by user
    !! @param[in] conservation_data%tc_gwat(:)
    !!     Time of concentration for Grassed waterway and its drainage area mhru
    !! @param[in,out] sediment_data%sedyld(:)
    !!     daily soil loss caused by water erosion (units: metric tons)
    !! @param[in] hydrology_data%wat_phi(1,:)
    !!     cross-sectional area of flow at bankfull depth (units: m^2)
    !! @param[in] hydrology_data%wat_phi(2,:)
    !! @param[in] hydrology_data%wat_phi(3,:)
    !! @param[in] hydrology_data%wat_phi(4,:)
    !! @param[in] hydrology_data%wat_phi(5,:)
    !!     flow rate when reach is at bankfull depth (units: m^3/s)
    !! @param[in] hydrology_data%wat_phi(6,:)
    !!     bottom width of main channel (units: m)
    !! @param[in] hydrology_data%wat_phi(7,:)
    !!     depth of water when reach is at bankfull depth (units: m)
    !! @param[in] hydrology_data%wat_phi(8,:)
    !!     average velocity when reach is at bankfull depth (units: m/s)
    !! @param[in] hydrology_data%wat_phi(9,:)
    !!     wave celerity when reach is at bankfull depth (units: m/s)
    !! @param[in] hydrology_data%wat_phi(10,:)
    !!     storage time constant for reach at bankfull depth (ratio of storage to discharge) (units:
    !!     hr)
    !! @param[in] hydrology_data%wat_phi(11,:)
    !!     average velocity when reach is at 0.1 bankfull depth (low flow) (units: m/s)
    !! @param[in] hydrology_data%wat_phi(12,:)
    !!     wave celerity when reach is at 0.1 bankfull depth (low flow) (units: m/s)
    !! @param[in] hydrology_data%wat_phi(13,:)
    !!     storage time constant for reach at 0.1 bankfull depth (low flow) (ratio of storage to
    !!     discharge) (units: hr)
    !! @param[in,out] sediment_data%sedyld(:)
    !!     daily soil loss caused by water erosion (units: metric tons)
    !! @param[in] water_flux_data%surfq(:)
    !!     surface runoff generated on day in HRU (units: mm H2O)
    !! @par Local definitions
    !! - hydrology_data%peakr: peak runoff rate for the day (units: m^3/s)
    !! - chflow_m3: Runoff in CMS (units: m^3/s)
    !! - chflow_day: Runoff (units: m^3/day)
    !! - K: Total number of HRUs plus this HRU number (units: m^3/s)
    !! - hydrology_data%rcharea: cross-sectional area of flow (units: m^2)
    !! - hydrology_data%rchdep: depth of flow on day (units: m)
    !! - sf_area: area of waterway sides in sheetflow (units: m^2)
    !! - sf_sed: sediment loads on sides of waterway (units: kg/m^2)
    !! - surq_remove: percent of surface runoff capture in VFS (units: %)
    !! - sed_remove: percent of sediment capture in VFS (units: %)
    !! - vc: flow velocity in reach (units: m/s)
    !! - Sedin: Sediment in waterway (units: mg)
    !! - Sedint: Sediment into waterway channel (units: mg)
    !! - Sedout: Sediment out of waterway channel (units: mg)
    !!
    ! Local variables
    integer(int64) :: j, k
    real(real64) :: cych, cyin, deg, dep, depnet, p, sed_frac, sedin, sedint, sedout, sedtrap
    real(real64) :: sf_depth, surq_frac, xrem
    real(real64) :: chflow_m3, sf_area, surq_remove, sf_sed , sed_remove, vc, &
      chflow_day, rh
    ! Set variables
    j = indices_data%ihru

    if (water_flux_data%surfq(j) > 0.001) then

      ! Compute channel peak rate using SCS triangular unit hydrograph
      ! Calculate average flow based on 3 hours of runoff
      chflow_day = 1000. * water_flux_data%surfq(j) * topology_data%hru_km(indices_data%ihru)
      chflow_m3 = chflow_day/10800
      hydrology_data%peakr = 2. * chflow_m3 / (1.5 * conservation_data%tc_gwat(j))

      ! If peak rate is greater than bankfull discharge
      if (hydrology_data%peakr > hydrology_data%wat_phi(5, j)) then
        hydrology_data%rcharea = hydrology_data%wat_phi(1, j)
        hydrology_data%rchdep = conservation_data%grwat_d(j)
      else
        ! Find the crossectional area and depth for todays flow
        ! By iteration method at 1cm interval depth
        ! Find the depth until the discharge rate is equal to volrt
        water_flux_data%sdti = 0.
        hydrology_data%rchdep = 0.

        do while (water_flux_data%sdti < hydrology_data%peakr)
          hydrology_data%rchdep = hydrology_data%rchdep + 0.01
          hydrology_data%rcharea = (hydrology_data%wat_phi(6, j) + 8 * hydrology_data%rchdep) * hydrology_data%rchdep
          p = hydrology_data%wat_phi(6, j) + 2. * hydrology_data%rchdep * sqrt(1. + 8 * &
            8)
          rh = hydrology_data%rcharea / p
          water_flux_data%sdti = qman(hydrology_data%rcharea, rh, conservation_data%grwat_n(j), conservation_data%grwat_s(j))
        end do
      end if

      ! Sediment yield (kg) from fraction of area drained by waterway

      sedin = sediment_data%sedyld(indices_data%ihru)
      ! Calculate sediment losses in sheetflow at waterway sides

      ! Calculate area of sheeflow in m^2 assumne *:1 side slope 8.06 = (8^2+1^2)^.5
      sf_area = (conservation_data%grwat_d(j) - hydrology_data%rchdep) * 8.06 * conservation_data%grwat_l(j) * 1000
      ! Adjust Area to account for flow nonuniformities White and Arnold 2009 found half of flow in VFS
      ! Handled by 10% of VFS area. Waterways likely even more concentrated Assume only 20% of sideslope acts as filters
      if (sf_area > 1.e-6) then
        sf_area = sf_area * 0.20
        ! Calculate runoff depth over sheetflow area in mm
        sf_depth=water_flux_data%surfq(j)  * topology_data%hru_km(indices_data%ihru) * 1000000/sf_area
        ! Calculate sediment load on sheetflow area kg/ha
        sf_sed = sedin * 1000 / sf_area
        ! Calculate runoff and sediment losses taken from mostly from filter.f
      end if

      if (sf_area > 0.) then
        ! Surq_remove = 75.8 - 10.8 * Log(sf_depth) + 25.9
        ! Simpler form derived from vfsmod simulations. r2 = 0.57 Publication pending white and arnold 2008

        surq_remove = 95.6 - 10.79 * log(sf_depth)
        if (surq_remove > 100.) surq_remove = 100.
        if (surq_remove < 0.) surq_remove = 0.

        sed_remove = 79.0 - 1.04 * sf_sed + 0.213 * surq_remove
        if (sed_remove > 100.) sed_remove = 100.
        if (sed_remove < 0.) sed_remove = 0.

      else
        sed_remove = 0
        surq_remove = 0
      end if
      sedint = sedin * (1. - sed_remove / 100.)

      ! Calculate flow velocity
      vc = 0.001
      if (hydrology_data%rcharea > 1.e-4) then
        vc = hydrology_data%peakr / hydrology_data%rcharea
        if (vc > hydrology_data%wat_phi(9, j)) vc = hydrology_data%wat_phi(9, j)
      end if

      ! Compute deposition in the waterway
      cyin = 0.
      cych = 0.
      depnet = 0.
      deg = 0.
      dep = 0.
      ! If there is significant flow calculate
      if (chflow_m3 > 1.e-4) then
        ! Calculate sediment concentration in inflow mg/m^3
        cyin = sedint / chflow_day
        ! Calculate sediment transport capacity mg/m^3
        cych = conservation_data%grwat_spcon(j) * vc ** 1.5
        ! Calculate deposition in mg
        depnet = chflow_day * (cyin - cych)
        if (depnet < 0.) depnet = 0
        if (depnet > sedint) depnet = sedint
      end if
      ! Calculate sediment out of waterway channel
      sedout = sedint - depnet

      ! Calculate total fraction of sediment and surface runoff transported
      if (sediment_data%sedyld(j) < .0001) sediment_data%sedyld(j) = .0001
      sed_frac =  sedout/sediment_data%sedyld(j)

      surq_frac = 1 - surq_remove/100

      ! Subtract reductions from sediment, nutrients, bacteria, and pesticides NOT SURFACE RUNOFF to protect water balance
      sedtrap = sediment_data%sedyld(j) * (1. - sed_frac)
      sediment_data%sedyld(j) = sediment_data%sedyld(j) * sed_frac
      phosphorus_data%sedminpa(j) = phosphorus_data%sedminpa(j) * sed_frac
      phosphorus_data%sedminps(j) = phosphorus_data%sedminps(j) * sed_frac
      phosphorus_data%sedorgp(j) = phosphorus_data%sedorgp(j) * sed_frac
      phosphorus_data%surqsolp(j) = phosphorus_data%surqsolp(j) * surq_frac
      nitrogen_data%sedorgn(j) = nitrogen_data%sedorgn(j) * sed_frac
      nitrogen_data%surqno3(j) = nitrogen_data%surqno3(j) * surq_frac

      xrem = 0.
      if (sedtrap <= sediment_data%lagyld(j)) then
        sediment_data%lagyld(j) = sediment_data%lagyld(j) - sedtrap
      else
        xrem = sedtrap - sediment_data%lagyld(j)
        sediment_data%lagyld(j) = 0.
        if (xrem <= sediment_data%sanyld(j)) then
          sediment_data%sanyld(j) = sediment_data%sanyld(j) - xrem
        else
          xrem = xrem - sediment_data%sanyld(j)
          sediment_data%sanyld(j) = 0.
          if (xrem <= sediment_data%sagyld(j)) then
            sediment_data%sagyld(j) = sediment_data%sagyld(j) - xrem
          else
            xrem = xrem - sediment_data%sagyld(j)
            sediment_data%sagyld(j) = 0.
            if (xrem <= sediment_data%silyld(j)) then
              sediment_data%silyld(j) = sediment_data%silyld(j) - xrem
            else
              xrem = xrem - sediment_data%silyld(j)
              sediment_data%silyld(j) = 0.
              if (xrem <= sediment_data%clayld(j)) then
                sediment_data%clayld(j) = sediment_data%clayld(j) - xrem
              else
                xrem = xrem - sediment_data%clayld(j)
                sediment_data%clayld(j) = 0.
              end if
            end if
          end if
        end if
      end if
      sediment_data%sanyld(j) = max(0., sediment_data%sanyld(j))
      sediment_data%silyld(j) = max(0., sediment_data%silyld(j))
      sediment_data%clayld(j) = max(0., sediment_data%clayld(j))
      sediment_data%sagyld(j) = max(0., sediment_data%sagyld(j))
      sediment_data%lagyld(j) = max(0., sediment_data%lagyld(j))

      ! Calculate pesticide removal
      ! Based on the sediment and runoff removal only
      if (pesticide_data%hrupest(j) == 1) then
        do k = 1, topology_data%npmx
          pesticide_data%pst_surq(k, j) = pesticide_data%pst_surq(k, j) * surq_frac
          pesticide_data%pst_sed(k, j) = pesticide_data%pst_sed(k, j) * (1. - sed_remove / 100.)
        end do
      end if
      ! Compute bacteria reductions
      bacteria_data%bactrop = bacteria_data%bactrop * surq_frac
      bacteria_data%bactrolp = bacteria_data%bactrolp * surq_frac
      bacteria_data%bactsedp = bacteria_data%bactsedp * sed_frac
      bacteria_data%bactsedlp = bacteria_data%bactsedlp * sed_frac

    end if
    return
  end subroutine grass_wway
end module swat_grass_wway_kernel
