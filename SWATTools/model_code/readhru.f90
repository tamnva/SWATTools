module swat_readhru_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: carbon_data, conservation_data, hydrology_data, indices_data, nitrogen_data, &
    & phosphorus_data, plant_data, sediment_data, soil_data, topology_data, water_flux_data, &
    & water_state_data
  implicit none
  private
  public :: readhru
contains

  subroutine readhru

    !> @brief This subroutine reads data from the HRU general input file (.hru).
    !!
    !! @details
    !! This file contains data related to general processes modeled
    !! At the HRU level.
    !! @param[in] conservation_data%ifld(:)
    !!     number of HRU (in subbasin) that is a floodplain
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] ipot(:)
    !!     number of HRU (in subbasin) that is ponding water--the HRU that the surface runoff from
    !!     current HRU drains into. This variable is used only for rice paddys or closed
    !!     depressional areas
    !! @param[in] conservation_data%irip(:)
    !!     number of HRU (in subbasin) that is a riparian zone
    !! @param[in] topology_data%da_km
    !!     area of the watershed in square kilometers (units: km2)
    !! @param[out] plant_data%canmx(:)
    !!     maximum canopy storage (units: mm H2O)
    !! @param[out] carbon_data%cf
    !!     this parameter controls the response of decomposition to the combined effect of soil
    !!     temperature and moisture.
    !! @param[out] carbon_data%cfh
    !!     Maximum humification rate``
    !! @param[out] carbon_data%cfdec
    !!     the undisturbed soil turnover rate under optimum soil water and temperature. Increasing
    !!     it will increase carbon and organic N decomp.
    !! @param[out] hydrology_data%dis_stream(:)
    !!     average distance to stream (units: m)
    !! @param[out] plant_data%epco(:)
    !!     plant water uptake compensation factor (0-1)
    !! @param[out] nitrogen_data%erorgn(:)
    !!     organic N enrichment ratio, if left blank the model will calculate for every event
    !! @param[out] phosphorus_data%erorgp(:)
    !!     organic P enrichment ratio, if left blank the model will calculate for every event
    !! @param[out] hydrology_data%esco(:)
    !!     soil evaporation compensation factor (0-1)
    !! @param[out] water_flux_data%evpot(:)
    !!     pothole evaporation coefficient
    !! @param[out] conservation_data%fld_fr(:)
    !!     fraction of HRU area that drains into floodplain (units: km2/km2)
    !! @param[out] topology_data%hru_fr(:)
    !!     fraction of subbasin area contained in HRU (units: km2/km2)
    !! @param[out] topology_data%hru_ha(:)
    !!     area of HRU in hectares (units: ha)
    !! @param[out] topology_data%hru_km(:)
    !!     area of HRU in square kilometers (units: km**2)
    !! @param[out] hydrology_data%hru_slp(:)
    !!     average slope steepness (units: m/m)
    !! @param[out] sediment_data%lat_sed(:)
    !!     sediment concentration in lateral flow (units: g/L)
    !! @param[out] hydrology_data%lat_ttime(:)
    !!     lateral flow travel time (units: days)
    !! @param[out] hydrology_data%ov_n(:)
    !!     Manning's "n" value for overland flow
    !! @param[out] nitrogen_data%n_reduc
    !!     nitrogen uptake reduction factor (not currently used; defaulted 300.)
    !! @param[out] nitrogen_data%n_lag
    !!     lag coefficient for calculating nitrate concentration in subsurface drains (0.001 - 1.0)
    !!     (units: dimensionless)
    !! @param[out] nitrogen_data%n_ln
    !!     power function exponent for calculating nitrate concentration in subsurface drains (1.0 -
    !!     3.0) (units: dimensionless)
    !! @param[out] nitrogen_data%n_lnco
    !!     coefficient for power function for calculating nitrate concentration in subsurface drains
    !!     (0.5 - 4.0) (units: dimensionless)
    !! @param[out] hydrology_data%pot_fr(:)
    !!     fraction of HRU area that drains into pothole (units: km2/km2)
    !! @param[out] hydrology_data%pot_k
    !!     hydraulic conductivity of soil surface of pothole [defaults to condcutivity of upper soil
    !!     (0.01--10.) layer] (units: (mm/hr))
    !! @param[out] nitrogen_data%pot_no3l(:)
    !!     nitrate decay rate in impounded area (units: 1/day)
    !! @param[out] sediment_data%pot_nsed(:)
    !!     normal sediment concentration in impounded water (needed only if current HRU is IPOT)
    !!     (units: mg/L)
    !! @param[out] phosphorus_data%pot_solp(:)
    !!     soluble P loss rate in the pothole (.01 - 0.5) (units: 1/d)
    !! @param[out] water_flux_data%pot_tile(:)
    !!     average daily outflow to main channel from tile flow if drainage tiles are installed in
    !!     pothole (needed only if current HRU is IPOT) (units: m3/s)
    !! @param[out] water_state_data%pot_vol(:)
    !!     initial volume of water stored in the depression/impounded area (read in as mm and
    !!     converted to m^3) (needed only if current HRU is IPOT) (units: mm)
    !! @param[out] water_state_data%pot_volx(:)
    !!     maximum volume of water stored in the depression/impounded area (read in as mm and
    !!     converted to m^3) (needed only if current HRU is IPOT) (units: mm)
    !! @param[out] sediment_data%r2adj
    !!     curve number retention parameter adjustment factor to adjust surface runoff for flat
    !!     slopes (0.5 - 3.0) (units: dimensionless)
    !! @param[out] conservation_data%rip_fr(:)
    !!     fraction of HRU area that drains into riparian zone (units: km2/km2)
    !! @param[out] plant_data%rsdin(:)
    !!     initial residue cover (units: kg/ha)
    !! @param[out] soil_data%slsoil(:)
    !!     slope length for lateral subsurface flow (units: m)
    !! @param[out] hydrology_data%slsubbsn(:)
    !!     average slope length for subbasin (units: m)
    !! @param[out] hydrology_data%surlag
    !!     Surface runoff lag time. This parameter is needed in subbasins where the time of
    !!     concentration is greater than 1 day. SURLAG is used to create a "storage" for surface
    !!     runoff to allow the runoff to take longer than 1 day to reach the subbasin outlet (units:
    !!     days)
    !! @param[out] sediment_data%usle_ls(:)
    !!     USLE equation length slope (LS) factor Modified parameter variable! D. Moriasi 4/8/2014
    !! @param[out] sediment_data%r2adj
    !!     retention parameter adjustment factor (greater than 1)
    !!     !----------------------------------------------------------------------------------------------
    !! @par Local definitions
    !! - eof: end of file flag (=-1 if eof, else =0)
    !! - epcohru: plant water uptake compensation factor (0-1)
    !! - escohru: soil evaporation compensation factor (0-1)
    !! - sin_sl: Sin(slope angle)
    !! - titldum: title line of .sub file (not used) (units: NA)
    !! - xm: exponential in equation to calculate USLE LS
    !! @par Called routines
    !! - Intrinsic: Exp, Sin, Atan
    !!

    ! Local variables
    real(real64) :: xx

    character (len=80) :: titldum
    integer(int64) :: eof
    real(real64) :: xm, sin_sl, epcohru, escohru

    eof = 0
    escohru = 0.
    epcohru = 0.

    do
      read (108, 5100) titldum
      read (108, *) topology_data%hru_fr(indices_data%ihru)
      read (108, *) hydrology_data%slsubbsn(indices_data%ihru)
      read (108, *) hydrology_data%hru_slp(indices_data%ihru)
      read (108, *) hydrology_data%ov_n(indices_data%ihru)
      read (108, *) hydrology_data%lat_ttime(indices_data%ihru)
      read (108, *) sediment_data%lat_sed(indices_data%ihru)  ! Read in in mg/L
      read (108, *) soil_data%slsoil(indices_data%ihru)
      read (108, *, iostat=eof) plant_data%canmx(indices_data%ihru)
      if (eof < 0) exit
      read (108, *, iostat=eof) escohru
      if (eof < 0) exit
      read (108, *, iostat=eof) epcohru
      if (eof < 0) exit
      read (108, *, iostat=eof) plant_data%rsdin(indices_data%ihru)
      if (eof < 0) exit
      read (108, *, iostat=eof) nitrogen_data%erorgn(indices_data%ihru)
      if (eof < 0) exit
      read (108, *, iostat=eof) phosphorus_data%erorgp(indices_data%ihru)
      if (eof < 0) exit
      read (108, *, iostat=eof) hydrology_data%pot_fr(indices_data%ihru)
      if (hydrology_data%pot_fr(indices_data%ihru) > 1.0) hydrology_data%pot_fr(indices_data%ihru) = 1.0  ! Srin Ohio
      if (eof < 0) exit
      read (108, *, iostat=eof) conservation_data%fld_fr(indices_data%ihru)
      if (conservation_data%fld_fr(indices_data%ihru) > 1.0) conservation_data%fld_fr(indices_data%ihru) = 1.0  ! Srin Ohio
      if (eof < 0) exit
      read (108, *, iostat=eof) conservation_data%rip_fr(indices_data%ihru)
      if (conservation_data%rip_fr(indices_data%ihru) > 1.0) conservation_data%rip_fr(indices_data%ihru) = 1.0  ! Srin Ohio
      if (eof < 0) exit
      read (108, 5100, iostat=eof) titldum
      if (eof < 0) exit
      read (108, *, iostat=eof) water_flux_data%pot_tilemm(indices_data%ihru)  ! NUBZ
      if (eof < 0) exit
      read (108, *, iostat=eof) water_state_data%pot_volxmm(indices_data%ihru)
      if (eof < 0) exit
      read (108, *, iostat=eof) water_state_data%pot_volmm(indices_data%ihru)
      if (eof < 0) exit
      read (108, *, iostat=eof) sediment_data%pot_nsed(indices_data%ihru)
      if (eof < 0) exit
      read (108, *, iostat=eof) nitrogen_data%pot_no3l(indices_data%ihru)
      if (eof < 0) exit
      read (108, *, iostat=eof) hydrology_data%dep_imp(indices_data%ihru)
      if (eof < 0) exit
      read (108, 5100, iostat=eof) titldum
      if (eof < 0) exit
      read (108, 5100, iostat=eof) titldum
      if (eof < 0) exit
      read (108, 5100, iostat=eof) titldum
      if (eof < 0) exit
      read (108, *, iostat=eof) water_flux_data%evpot(indices_data%ihru)
      if (eof < 0) exit
      read (108, *, iostat=eof) hydrology_data%dis_stream(indices_data%ihru)
      if (eof < 0) exit
      ! Armen & stefan changes for SWAT-C
      read (108, *, iostat=eof) carbon_data%cf(indices_data%ihru)
      if (eof < 0) exit
      read (108, *, iostat=eof) carbon_data%cfh(indices_data%ihru)
      if (eof < 0) exit
      read (108, *, iostat=eof) carbon_data%cfdec(indices_data%ihru)
      if (eof < 0) exit
      read (108, *, iostat=eof) sediment_data%sed_con(indices_data%ihru)
      if (eof < 0) exit
      read (108, *, iostat=eof) nitrogen_data%orgn_con(indices_data%ihru)
      if (eof < 0) exit
      read (108, *, iostat=eof) phosphorus_data%orgp_con(indices_data%ihru)
      if (eof < 0) exit
      read (108, *, iostat=eof) nitrogen_data%soln_con(indices_data%ihru)
      if (eof < 0) exit
      read (108, *, iostat=eof) phosphorus_data%solp_con(indices_data%ihru)
      if (eof < 0) exit
      read (108, *, iostat=eof) phosphorus_data%pot_solpl(indices_data%ihru)
      if (eof < 0) exit
      read (108, *, iostat=eof) hydrology_data%pot_k(indices_data%ihru)
      if (eof < 0) exit
      read (108, *, iostat=eof) nitrogen_data%n_reduc(indices_data%ihru)
      if (eof < 0) exit
      read (108, *, iostat=eof) nitrogen_data%n_lag(indices_data%ihru)
      if (eof < 0) exit
      read (108, *, iostat=eof) nitrogen_data%n_ln(indices_data%ihru)
      if (eof < 0) exit
      read (108, *, iostat=eof) nitrogen_data%n_lnco(indices_data%ihru)
      ! -------------------------------------------------------Moriasi 4/8/2014
      if (eof < 0) exit
      read (108, *, iostat=eof) hydrology_data%surlag(indices_data%ihru)
      if (eof < 0) exit
      ! -------------------------------------------------------Moriasi 4/8/2014
      read (108, *, iostat=eof) sediment_data%r2adj(indices_data%ihru)  ! Soil retention parameter D. Moriasi 4/8/2014
      if (eof < 0) exit
      read (108, *, iostat=eof) nitrogen_data%cmn(indices_data%ihru)
      if (eof < 0) exit
      read (108, *, iostat=eof) nitrogen_data%cdn(indices_data%ihru)
      if (eof < 0) exit
      read (108, *, iostat=eof) nitrogen_data%nperco(indices_data%ihru)
      if (eof < 0) exit
      read (108, *, iostat=eof) phosphorus_data%phoskd(indices_data%ihru)
      if (eof < 0) exit
      read (108, *, iostat=eof) phosphorus_data%psp(indices_data%ihru)
      if (eof < 0) exit
      read (108, *, iostat=eof) nitrogen_data%sdnco(indices_data%ihru)
      if (eof < 0) exit
      read (108, *, iostat=eof) hydrology_data%iwetile(indices_data%ihru)
      if (eof < 0) exit
      read (108, *, iostat=eof) hydrology_data%iwetgw(indices_data%ihru)
      exit
    end do

    if (hydrology_data%iwetile(indices_data%ihru) <= 0) hydrology_data%iwetile(indices_data%ihru) = 0
    if (hydrology_data%iwetgw(indices_data%ihru) <= 0) hydrology_data%iwetgw(indices_data%ihru) = 0

    if (nitrogen_data%n_reduc(indices_data%ihru) <= 0.) nitrogen_data%n_reduc(indices_data%ihru) = 300.
    if (nitrogen_data%n_lag(indices_data%ihru) <= 0.) nitrogen_data%n_lag(indices_data%ihru) = 0.25
    if (nitrogen_data%n_ln(indices_data%ihru) <= 0.) nitrogen_data%n_ln(indices_data%ihru) = 2.0
    if (nitrogen_data%n_lnco(indices_data%ihru) <= 0.) nitrogen_data%n_lnco(indices_data%ihru) = 2.0

    ! Compare .hru input values to .bsn input values
    if (escohru > 1.e-4) hydrology_data%esco(indices_data%ihru) = escohru
    if (epcohru > 1.e-4) plant_data%epco(indices_data%ihru) = epcohru

    ! Set default values
    if (hydrology_data%dep_imp(indices_data%ihru) <= 0.) hydrology_data%dep_imp(indices_data%ihru) = hydrology_data%depimp_bsn
    if (hydrology_data%surlag(indices_data%ihru) <= 0.) hydrology_data%surlag(indices_data%ihru) = hydrology_data%surlag_bsn
    if (nitrogen_data%cdn(indices_data%ihru) <= 0.) nitrogen_data%cdn(indices_data%ihru) = nitrogen_data%cdn_bsn
    if (nitrogen_data%nperco(indices_data%ihru) <= 0.) nitrogen_data%nperco(indices_data%ihru) = nitrogen_data%nperco_bsn
    if (nitrogen_data%cmn(indices_data%ihru) <= 0.) nitrogen_data%cmn(indices_data%ihru) = nitrogen_data%cmn_bsn
    if (phosphorus_data%phoskd(indices_data%ihru) <= 0.) phosphorus_data%phoskd(indices_data%ihru) = phosphorus_data%phoskd_bsn
    if (phosphorus_data%psp(indices_data%ihru) <= 0.) phosphorus_data%psp(indices_data%ihru) = phosphorus_data%psp_bsn
    if (nitrogen_data%sdnco(indices_data%ihru) <= 0.) nitrogen_data%sdnco(indices_data%ihru) = nitrogen_data%sdnco_bsn
    ! New and modified parameters D. Moriasi 4/8/2014
    if (sediment_data%r2adj(indices_data%ihru) <= 0.) sediment_data%r2adj(indices_data%ihru) = sediment_data%r2adj_bsn
    if (sediment_data%r2adj(indices_data%ihru) > 0.95) sediment_data%r2adj(indices_data%ihru) = 0.95
    ! Comment the following line for the hru_fraction data !!
    if (topology_data%hru_fr(indices_data%ihru) <= 0.) topology_data%hru_fr(indices_data%ihru) = .0000001
    if (hydrology_data%slsubbsn(indices_data%ihru) <= 0.) hydrology_data%slsubbsn(indices_data%ihru) = 50.0
    if (hydrology_data%hru_slp(indices_data%ihru) <= 0.0001) hydrology_data%hru_slp(indices_data%ihru) = .0001
    if (hydrology_data%hru_slp(indices_data%ihru) >= 1.0) hydrology_data%hru_slp(indices_data%ihru) = 1.0
    if (soil_data%slsoil(indices_data%ihru) <= 0.)  soil_data%slsoil(indices_data%ihru) = hydrology_data%slsubbsn(indices_data%ihru)
    if (hydrology_data%esco(indices_data%ihru) <= 0.) hydrology_data%esco(indices_data%ihru) = .95
    if (plant_data%epco(indices_data%ihru) <= 0. .or. plant_data%epco(indices_data%ihru) > 1.) plant_data%epco(indices_data%ihru) = 1.0
    if (water_flux_data%evpot(indices_data%ihru) <= 0.) water_flux_data%evpot(indices_data%ihru) = 0.5
    if (hydrology_data%dis_stream(indices_data%ihru) <= 0.) hydrology_data%dis_stream(indices_data%ihru) = 35.0

    ! Armen & stefan changes for SWAT-C
    if (carbon_data%cf(indices_data%ihru) <= 0.) carbon_data%cf(indices_data%ihru)= 1.0
    if (carbon_data%cfh(indices_data%ihru) <= 0.) carbon_data%cfh(indices_data%ihru)= 1.0
    if (carbon_data%cfdec(indices_data%ihru) <= 0.) carbon_data%cfdec(indices_data%ihru)= 0.055
    ! Armen & stefan end

    ! Calculate USLE slope length factor
    xm = 0.
    sin_sl = 0.
    xm = .6 * (1. - exp(-35.835 * hydrology_data%hru_slp(indices_data%ihru)))
    sin_sl = sin(atan(hydrology_data%hru_slp(indices_data%ihru)))
    sediment_data%usle_ls(indices_data%ihru) = (hydrology_data%slsubbsn(indices_data%ihru)/22.128)**xm * (65.41 * sin_sl * &
      sin_sl + 4.56 * sin_sl + .065)

    ! Other calculations
    topology_data%hru_km(indices_data%ihru) = topology_data%sub_km(indices_data%i) * topology_data%hru_fr(indices_data%ihru)
    topology_data%hru_ha(indices_data%ihru) = topology_data%hru_km(indices_data%ihru) * 100.
    sediment_data%lat_sed(indices_data%ihru) = sediment_data%lat_sed(indices_data%ihru) * 1.e-3  ! Mg/L => g/L
    water_state_data%pot_vol(indices_data%ihru) = water_state_data%pot_volmm(indices_data%ihru)
    water_state_data%pot_volx(indices_data%ihru) = water_state_data%pot_volxmm(indices_data%ihru)
    water_flux_data%pot_tile(indices_data%ihru) = water_flux_data%pot_tilemm(indices_data%ihru)

    xx = 10. * water_state_data%pot_volmm(indices_data%ihru) * topology_data%hru_ha(indices_data%ihru) / 1000000.  ! Mg/L * m3 * 1000L/m3 * t/1,000,000,000   Srini pothole
    sediment_data%pot_sed(indices_data%ihru) = sediment_data%pot_nsed(indices_data%ihru) * xx
    sediment_data%pot_san(indices_data%ihru) = 0.
    sediment_data%pot_sil(indices_data%ihru) = 0.
    sediment_data%pot_cla(indices_data%ihru) = sediment_data%pot_nsed(indices_data%ihru) * xx
    sediment_data%pot_sag(indices_data%ihru) = 0.
    sediment_data%pot_lag(indices_data%ihru) = 0.

    close (108)
    return
    5100 format (a)
  end subroutine readhru
end module swat_readhru_kernel
