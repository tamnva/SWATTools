module swat_rchinit_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use parm, only: control_data, hydrology_data, nitrogen_data, output_data, pesticide_data, &
    & phosphorus_data, sediment_data, topology_data, water_flux_data, water_quality_data, &
    & water_state_data, weather_data
  implicit none
  private
  public :: rchinit
contains

  subroutine rchinit

    !> @brief This subroutine initializes variables for the daily simulation of the Channel routing command loop
    !!
    !! @param[in] topology_data%hru_sub(:)
    !!     subbasin in whic HRU/reach is located
    !! @param[in] control_data%ievent
    !!     rainfall/runoff code 0 daily rainfall/curve number technique 1 sub-daily
    !!     rainfall/Green&Ampt/hourly routing 3 sub-daily rainfall/Green&Ampt/hourly routing
    !! @param[in] topology_data%ihout
    !!     outflow hydrograph storage location number
    !! @param[in] topology_data%inum1
    !!     reach number
    !! @param[in] topology_data%inum2
    !!     inflow hydrograph storage location number
    !! @param[in] topology_data%mvaro
    !!     max number of variables routed through the reach
    !! @param[in] water_state_data%rchstor(:)
    !!     water stored in reach (units: m^3 H2O)
    !! @param[in] weather_data%sub_pet(:)
    !!     potential evapotranspiration for day in subbasin (units: mm H2O)
    !! @param[out] pesticide_data%bury
    !!     loss of pesticide from active sediment layer by burial (units: mg pst)
    !! @param[out] pesticide_data%difus
    !!     diffusion of pesticide from sediment to reach (units: mg pst)
    !! @param[out] hydrology_data%hdepth(:)
    !!     depth of flow during hour (units: m)
    !! @param[out] water_state_data%hhstor(:)
    !!     water stored in reach at end of hour (units: m^3 H2O)
    !! @param[out] output_data%hhtime(:)
    !!     travel time of flow in reach for hour (units: hr)
    !! @param[out] hydrology_data%hhvaroute(:,:,:)
    !!     hourly routing storage array (units: varies)
    !! @param[out] hydrology_data%hrchwtr(:)
    !!     water stored in reach at beginning of hour (units: m^3 H2O)
    !! @param[out] hydrology_data%hrtwtr(:)
    !!     water leaving reach in hour (units: m^3)
    !! @param[out] water_flux_data%hsdti(:)
    !!     flow rate in reach for hour (units: m^3/s)
    !! @param[out] hydrology_data%peakr
    !!     peak rate of flow in channel (units: m^3/s)
    !! @param[out] water_flux_data%pet_day
    !!     potential evapotranspiration on day (units: mm H2O)
    !! @param[out] water_flux_data%qdbank
    !!     streamflow contribution from bank storage (units: m^3 H2O)
    !! @param[out] hydrology_data%rcharea
    !!     cross-sectional area of flow (units: m^2)
    !! @param[out] hydrology_data%rchdep
    !!     depth of flow on day (units: m)
    !! @param[out] hydrology_data%rchwtr
    !!     water stored in reach at beginning of day (units: m^3 H2O)
    !! @param[out] pesticide_data%reactw
    !!     amount of pesticide in reach that is lost through reactions (units: mg pst)
    !! @param[out] pesticide_data%reactb
    !!     amount of pesticide in sediment that is lost through reactions (units: mg pst)
    !! @param[out] water_flux_data%revapday
    !!     amount of water moving from bank storage into the soil profile or being taken up by plant
    !!     roots in the bank storage zone (units: m^3 H2O)
    !! @param[out] pesticide_data%resuspst
    !!     amount of pesticide moving from sediment to reach due to resuspension (units: mg pst)
    !! @param[out] water_flux_data%rtevp
    !!     evaporation from reach on day (units: m^3 H2O)
    !! @param[out] hydrology_data%rttime
    !!     reach travel time (units: hr)
    !! @param[out] water_flux_data%rttlc
    !!     transmission losses from reach on day (units: m^3 H2O)
    !! @param[out] hydrology_data%rtwtr
    !!     water leaving reach on day (units: m^3 H2O)
    !! @param[out] water_flux_data%sdti
    !!     flow rate in reach for day (units: m^3/s)
    !! @param[out] sediment_data%sedrch
    !!     sediment transported out of reach on day (units: metric tons)
    !! @param[out] pesticide_data%setlpst
    !!     amount of pesticide moving from water to sediment due to settling (units: mg pst)
    !! @param[out] pesticide_data%solpesto
    !!     soluble pesticide concentration in outflow on day (units: mg pst/m^3)
    !! @param[out] pesticide_data%sorpesto
    !!     sorbed pesticide concentration in outflow on day (units: mg pst/m^3)
    !! @param[out] water_quality_data%soxy
    !!     saturation oxygen concentration in water (units: mg O2/L)
    !! @param[out] hydrology_data%varoute(:,:)
    !!     daily routing storage array (units: varies)
    !! @param[out] pesticide_data%volatpst
    !!     amount of pesticide lost from reach by volatilization (units: mg pst)
    !! @par Local definitions
    !! - ii: counter
    !! - kk: counter
    !! - jrch: reach number
    !!


    ! Local variables
    integer(int64) :: ii, jrch, kk

    jrch = topology_data%inum1

    ! Add transfer amounts
    do ii = 2, topology_data%mvaro
      hydrology_data%varoute(ii, topology_data%inum2) = hydrology_data%varoute(ii, topology_data%inum2) + hydrology_data%vartran(ii, jrch)
      hydrology_data%vartran(ii, jrch) = 0.
    end do

    ! Zero flow out variables
    hydrology_data%varoute(1:topology_data%mvaro, topology_data%ihout) = 0.
    if (control_data%ievent > 0) then
      do kk = 1, control_data%nstep  ! Changed from 24 to nstep for urban modeling by J.Jeong 4/16/2008
        hydrology_data%hhvaroute(1:topology_data%mvaro, topology_data%ihout, kk) = 0.
      end do
    end if

    ! Initialize daily variables
    pesticide_data%bury = 0.
    pesticide_data%difus = 0.
    water_quality_data%halgae = 0.
    water_quality_data%hbod = 0.
    water_quality_data%hchla = 0.
    hydrology_data%hdepth = 0.
    water_quality_data%hdisox = 0.
    hydrology_data%hharea = 0.
    water_state_data%hhstor = 0.
    output_data%hhtime = 0.
    nitrogen_data%hnh4 = 0.
    nitrogen_data%hno2 = 0.
    nitrogen_data%hno3 = 0.
    nitrogen_data%horgn = 0.
    phosphorus_data%horgp = 0.
    hydrology_data%hrchwtr = 0.
    hydrology_data%hrtwtr = 0.
    water_flux_data%hsdti = 0.
    sediment_data%hsedst = 0.
    sediment_data%hsedyld = 0.
    phosphorus_data%hsolp = 0.
    pesticide_data%hsolpst = 0.
    pesticide_data%hsorpst = 0.
    hydrology_data%peakr = 0.
    water_flux_data%pet_day = weather_data%sub_pet(jrch)
    water_flux_data%qdbank = 0.
    hydrology_data%rcharea = 0.
    hydrology_data%rchdep = 0.
    hydrology_data%rchwtr = water_state_data%rchstor(jrch)
    pesticide_data%reactb = 0.
    pesticide_data%reactw = 0.
    water_flux_data%revapday = 0.
    pesticide_data%resuspst = 0.
    water_flux_data%rtevp = 0.
    hydrology_data%rttime = 0.
    water_flux_data%rttlc = 0.
    hydrology_data%rtwtr = 0.
    water_flux_data%sdti = 0.
    sediment_data%sedrch = 0.
    pesticide_data%setlpst = 0.
    pesticide_data%solpesto = 0.
    pesticide_data%sorpesto = 0.
    water_quality_data%soxy = 0.
    pesticide_data%volatpst = 0.

    hydrology_data%vel_chan(jrch) = 0.
    sediment_data%rch_san = 0.
    sediment_data%rch_sil = 0.
    sediment_data%rch_cla = 0.
    sediment_data%rch_sag = 0.
    sediment_data%rch_lag = 0.
    sediment_data%rch_gra = 0.
    ! Bank erosion, channel degradation/deposition, floodplain deposition,
    ! and total suspended sediments.
    output_data%rchdy(55:59, jrch) = 0.

    return
  end subroutine rchinit
end module swat_rchinit_kernel
