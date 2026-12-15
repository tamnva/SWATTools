module swat_sub_subbasin_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: conservation_data, control_data, indices_data, topology_data, weather_data
  implicit none
  private
  public :: sub_subbasin
contains

  subroutine sub_subbasin
    ! This was split out from subbasin.f 01-13-2012 nubz
    ! Comments should be updated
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
    !! - SWAT: confert, graze, plantmod, nminrl, nitvol, pminrl, gwmod, apply
    !! - SWAT: washp, decay, pestlch, enrsb, pesty, orgn, psed, nrain, nlch
    !! - SWAT: solp, subwq, bacteria, urban, pothole, latsed, surfstor
    !! - SWAT: substor, wetland, hrupond, irrsub, autoirr, watuse, watbal
    !! - SWAT: sumv, virtual
    !!
    ! Local variables
    integer(int64) :: ii, kk

    real(real64) :: hvol(10)
    integer(int64) :: sb

    sb = topology_data%hru_sub(indices_data%ihru)
    conservation_data%ri_pmpvol = 0; conservation_data%ri_totpvol = 0

    weather_data%hrnopcp(sb, 0) = weather_data%hrnopcp(sb, control_data%nstep)

    ! Count hours with no rainfall
    do ii = 1, control_data%nstep
      if (weather_data%rainsub(indices_data%ihru, ii)/control_data%idt > 0.017) then
        ! Effective pcp is > 0.017 mm/min (or 4/100 inches/hr)
        weather_data%hrnopcp(sb, ii) = 0
      else
        weather_data%hrnopcp(sb, ii) = weather_data%hrnopcp(sb, ii-1) + control_data%idt / 60.
      end if
    end do

    if (sum(conservation_data%ri_fr(sb, :))>0) then
      hvol(1:conservation_data%num_ri(sb)) = conservation_data%ri_qi(sb, 1:conservation_data%num_ri(sb))

      do ii = 1, control_data%nstep
        ! Estimate the amount irrigation
        ! Irrigation starts after 12 hours of no-rainfall period
        if (weather_data%hrnopcp(sb, ii)<=12) then
          do kk=1, conservation_data%num_ri(sb)
            hvol(kk) = hvol(kk) - conservation_data%ri_qloss(kk, 1) - conservation_data%ri_qloss(kk, 2)  ! Evaporation and transmission loss
            if (hvol(kk)<0) hvol(kk) = 0
          end do
        else
          do kk=1, conservation_data%num_ri(sb)
            ! Irrigate after the first 12hrs and before 72hrs
            conservation_data%ri_pmpvol(kk, ii) = min(hvol(kk), conservation_data%ri_pumpv(sb, kk))

            ! Total amount of water that irrigate the subbasin
            conservation_data%ri_totpvol(ii) = conservation_data%ri_totpvol(ii) + conservation_data%ri_pmpvol(kk, ii)

            ! Update water volume in the pond
            hvol(kk) = hvol(kk) - conservation_data%ri_pmpvol(kk, ii) &
              - conservation_data%ri_qloss(kk, 1) - conservation_data%ri_qloss(kk, 2)

            if (hvol(kk)<0) hvol(kk) = 0
          end do
        end if

      end do
    end if

    return
  end subroutine sub_subbasin
end module swat_sub_subbasin_kernel
