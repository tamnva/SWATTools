module swat_readpnd_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_bmpinit_kernel, only: bmpinit
  use parm, only: conservation_data, control_data, hydrology_data, indices_data, management_data, &
    & nitrogen_data, phosphorus_data, sediment_data, topology_data, water_flux_data, &
    & water_quality_data, water_state_data
  implicit none
  private
  public :: is_numeric
  public :: readpnd
contains

  subroutine readpnd

    !> @brief This subroutine reads data from the HRU/subbasin pond input file (.pnd).
    !!
    !! @details
    !! This file contains data related to ponds and wetlands in the
    !! HRUs/subbasins.
    !! @param[in] topology_data%hrutot(:)
    !!     number of HRUs in subbasin
    !! @param[in] indices_data%i
    !!     subbasin number
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] topology_data%nhru
    !!     number of last HRU in previous subbasin
    !! @param[out] water_quality_data%chlap(:)
    !!     chlorophyll-a production coefficient for pond
    !! @param[out] water_quality_data%chlaw(:)
    !!     chlorophyll-a production coefficient for wetland
    !! @param[out] management_data%iflod1(:)
    !!     beginning month of non-flood season
    !! @param[out] management_data%iflod2(:)
    !!     ending month of non-flood season
    !! @param[out] topology_data%ipnd1(:)
    !!     beginning month of nutrient settling season
    !! @param[out] topology_data%ipnd2(:)
    !!     ending month of nutrient settling season
    !! @param[out] management_data%ndtarg(:)
    !!     number of days required to reach target storage from current pond storage
    !! @param[out] nitrogen_data%nsetlp(1,:)
    !!     nitrogen settling rate for 1st season (units: m/day)
    !! @param[out] nitrogen_data%nsetlp(2,:)
    !!     nitrogen settling rate for 2nd season (units: m/day)
    !! @param[out] nitrogen_data%nsetlw(1,:)
    !!     nitrogen settling rate for 1st season (units: m/day)
    !! @param[out] nitrogen_data%nsetlw(2,:)
    !!     nitrogen settling rate for 2nd season (units: m/day)
    !! @param[out] hydrology_data%pnd_esa(:)
    !!     surface area of ponds when filled to emergency spillway (units: ha)
    !! @param[out] water_state_data%pnd_evol(:)
    !!     runoff volume from catchment area needed to fill the ponds to the emergency spillway
    !!     (units: 10**4 m**3 H2O)
    !! @param[out] hydrology_data%pnd_fr(:)
    !!     fraction of HRU/subbasin area that drains into ponds
    !! @param[out] hydrology_data%pnd_k(:)
    !!     hydraulic conductivity through bottom of ponds (units: mm/hr)
    !! @param[out] nitrogen_data%pnd_no3(:)
    !!     amount of nitrate in pond (units: kg N)
    !! @param[out] sediment_data%pnd_nsed(:)
    !!     normal sediment concentration in pond water (units: mg/L)
    !! @param[out] nitrogen_data%pnd_orgn(:)
    !!     amount of organic N in pond (units: kg N)
    !! @param[out] phosphorus_data%pnd_orgp(:)
    !!     amount of organic P in pond (units: kg P)
    !! @param[out] hydrology_data%pnd_psa(:)
    !!     surface area of ponds when filled to principal spillway (units: ha)
    !! @param[out] water_state_data%pnd_pvol(:)
    !!     runoff volume from catchment area needed to fill the ponds to the principal spillway
    !!     (units: 10**4 m**3 H2O)
    !! @param[out] sediment_data%pnd_sed(:)
    !!     sediment concentration in pond water (units: mg/L)
    !! @param[out] phosphorus_data%pnd_solp(:)
    !!     amount of soluble P in pond (units: kg P)
    !! @param[out] water_state_data%pnd_vol(:)
    !!     volume of water in ponds (units: 10**4 m**3 H2O)
    !! @param[out] phosphorus_data%psetlp(1,:)
    !!     phosphorus settling rate for 1st season (units: m/day)
    !! @param[out] phosphorus_data%psetlp(2,:)
    !!     phosphorus settling rate for 2nd season (units: m/day)
    !! @param[out] phosphorus_data%psetlw(1,:)
    !!     phosphorus settling rate for 1st season (units: m/day)
    !! @param[out] phosphorus_data%psetlw(2,:)
    !!     phosphorus settling rate for 2nd season (units: m/day)
    !! @param[out] water_quality_data%seccip(:)
    !!     water clarity coefficient for pond
    !! @param[out] water_quality_data%secciw(:)
    !!     water clarity coefficient for wetland
    !! @param[out] hydrology_data%wet_fr(:)
    !!     fraction of HRU/subbasin area that drains into wetlands
    !! @param[out] hydrology_data%wet_k(:)
    !!     hydraulic conductivity of bottom of wetlands (units: mm/hr)
    !! @param[out] hydrology_data%wet_mxsa(:)
    !!     surface area of wetlands at maximum water level (units: ha)
    !! @param[out] water_state_data%wet_mxvol(:)
    !!     runoff volume from catchment area needed to fill wetlands to maximum water level (units:
    !!     10**4 m**3 H2O)
    !! @param[out] nitrogen_data%wet_no3(:)
    !!     amount of nitrate in wetland (units: kg N)
    !! @param[out] hydrology_data%wet_nsa(:)
    !!     surface area of wetlands in subbasin at normal water level (units: ha)
    !! @param[out] sediment_data%wet_nsed(:)
    !!     normal sediment concentration in wetland water (units: mg/L)
    !! @param[out] water_state_data%wet_nvol(:)
    !!     runoff volume from catchment area needed to fill wetlands to normal water level (units:
    !!     10**4 m**3 H2O)
    !! @param[out] nitrogen_data%wet_orgn(:)
    !!     amount of organic N in wetland (units: kg N)
    !! @param[out] phosphorus_data%wet_orgp(:)
    !!     amount of organic P in wetland (units: kg P)
    !! @param[out] sediment_data%wet_sed(:)
    !!     sediment concentration in wetland water (units: mg/L)
    !! @param[out] phosphorus_data%wet_solp(:)
    !!     amount of soluble P in wetland (units: kg P)
    !! @param[out] water_state_data%wet_vol(:)
    !!     volume of water in wetlands (units: 10**4 m**3 H2O)
    !! @param[out] conservation_data%dtp_onoff(:)
    !!     sub-basin detention pond is associated with
    !! @param[out] dtp_iy(:)
    !!     year of the simulation that the reservoir becomes operational
    !! @param[out] conservation_data%dtp_imo(:)
    !!     month the reservoir becomes operational
    !! @param[out] conservation_data%dtp_evrsv
    !!     detention pond evaporation coefficient
    !! @param[out] conservation_data%dtp_numweir(:)
    !!     Total number of weirs in the BMP
    !! @param[out] conservation_data%dtp_numstage(:)
    !!     Total number of stages in the weir
    !! @param[out] conservation_data%dtp_lwratio(:)
    !!     Ratio of length to width of water back up
    !! @param[out] conservation_data%dtp_totwrwid(:)
    !!     Total constructed width of the detention wall across the creek (units: m)
    !! @param[out] conservation_data%dtp_stagdis(:)
    !!     0=use weir/orifice discharge equation to calculate outflow, 1=use stage-dicharge
    !!     relationship
    !! @param[out] conservation_data%dtp_reltype(:)
    !!     Equations for Stage-Discharge relationship,1=exponential function, 2=linear,
    !!     3=logarithmic, 4=cubic, 5=power
    !! @param[out] conservation_data%dtp_intcept(:)
    !!     Intercept used in regression equations
    !! @param[out] conservation_data%dtp_expont(:)
    !!     Exponent used in the exponential equation
    !! @param[out] conservation_data%dtp_coef1(:)
    !!     Coefficient of 3rd degree in the polynomial equation
    !! @param[out] conservation_data%dtp_coef2(:)
    !!     Coefficient of 2nd degree in the polynomial equation
    !! @param[out] conservation_data%dtp_coef3(:)
    !!     Coefficient of 1st degree in the polynomial equation
    !! @param[out] conservation_data%dtp_dummy1(:)
    !!     Dummy variable, backs up space
    !! @param[out] conservation_data%dtp_dummy2(:)
    !!     Dummy variable, backs up space
    !! @param[out] conservation_data%dtp_dummy3(:)
    !!     Dummy variable, backs up space
    !! @param[out] conservation_data%dtp_weirtype(:,:)
    !!     Type of weir: 1=rectangular and 2=circular
    !! @param[out] conservation_data%dtp_weirdim(:,:)
    !!     Weir dimensions, 1=read user input, 0=use model calculation
    !! @param[out] conservation_data%dtp_wdratio(:,:)
    !!     Width depth ratio of rectangular weirs
    !! @param[out] conservation_data%dtp_depweir(:,:)
    !!     Depth of rectangular wier at different stages (units: m)
    !! @param[out] conservation_data%dtp_diaweir(:,:)
    !!     Diameter of orifice hole at different stages (units: m)
    !! @param[out] conservation_data%dtp_addon(:,:)
    !!     The distance between spillway levels (units: m)
    !! @param[out] conservation_data%dtp_flowrate(:,:)
    !!     Maximum discharge from each stage of the weir/hole (units: m3/sec)
    !! @param[out] conservation_data%dtp_cdis(:,:)
    !!     Discharge coeffieicne for weir/orifice flow
    !! @param[out] conservation_data%dtp_retperd(:,:)
    !!     Return period at different stages (units: years)
    !! @param[out] conservation_data%dtp_pcpret(:,:)
    !!     precipitation for different return periods (not used) (units: mm)
    !! @par Local definitions
    !! - eof: end of file flag
    !! - water_flux_data%evpnd: pond evaporation coefficient
    !! - j: counter
    !! - schla: value for CHLA used in subbasin
    !! - schlaw: value for CHLAW used in subbasin
    !! - sifld1: value for IFLOD1 used in subbasin
    !! - sifld2: value for IFLOD2 used in subbasin
    !! - sn1: value for NSETL1 used in subbasin (units: m/year)
    !! - sn2: value for NSETL2 used in subbasin (units: m/year)
    !! - sndt: value for NDTARG used in subbasin
    !! - snw1: value for NSETLW1 used in subbasin (units: m/year)
    !! - snw2: value for NSETLW2 used in subbasin (units: m/year)
    !! - sp1: value for PSETL1 used in subbasin (units: m/year)
    !! - sp2: value for PSETL2 used in subbasin (units: m/year)
    !! - spnd1: value for IPND1 used in subbasin
    !! - spnd2: value for IPND2 used in subbasin
    !! - spndesa: value for PND_ESA used in subbasin (units: ha)
    !! - spndev: value for PND_EVOL used in subbasin (units: 10^4 m^3 H2O)
    !! - spndfr: value for PND_FR used in subbasin
    !! - spndk: value for PND_K used in subbasin (units: mm/hr)
    !! - spndns: value for PND_NSED used in subbasin (units: mg/L)
    !! - spndpsa: value for PND_PSA used in subbasin (units: ha)
    !! - spndpv: value for PND_PVOL used in subbasin (units: 10^4 m^3 H2O)
    !! - spnds: value for PND_SED used in subbasin (units: mg/L)
    !! - spndv: value for PND_VOL used in subbasin (units: 10^4 m^3 H2O)
    !! - spno3: concentration of NO3 in pond (units: mg N/L)
    !! - sporgn: concentration of organic N in pond (units: mg N/L)
    !! - sporgp: concentration of organic P in pond (units: mg P/L)
    !! - spsolp: concentration of soluble P in pond (units: mg P/L)
    !! - sseci: value for SECCI used in subbasin
    !! - sseciw: value for SECCIW used in subbasin
    !! - sw1: value for PSETLW1 used in subbasin (units: m/year)
    !! - sw2: value for PSETLW2 used in subbasin (units: m/year)
    !! - swetfr: value for WET_FR used in subbasin
    !! - swetk: value for WET_K used in subbasin (units: mm/hr)
    !! - swetmsa: value for WET_MSA used in subbasin (units: ha)
    !! - swetmv: value for WET_MVOL used in subbasin (units: 10^4 m^3 H2O)
    !! - swetns: value for WET_NSED used in subbasin (units: mg/L)
    !! - swetnsa: value for WET_NSA used in subbasin (units: ha)
    !! - swetnv: value for WET_NVOL used in subbasin (units: 10^4 m^3 H2O)
    !! - swets: value fro WET_SED used in subbasin (units: mg/L)
    !! - swetv: value for WET_VOL used in subbasin (units: 10^4 m^3 H2O)
    !! - swno3: concentration of NO3 in water (units: mg N/L)
    !! - sworgn: concentration of organic N in water (units: mg N/L)
    !! - sworgp: concentration of organic P in water (units: mg P/L)
    !! - swsolp: concentration of soluble P in water (units: mg P/L)
    !! - titldum: title line of .pnd file (units: NA)
    !!

    ! Local variables
    integer(int64) :: ii, k
    real(real64) :: pnd_d50, pnd_d50mm, pndevcoeff, wetevcoeff

    character (len=80) :: titldum
    character (len=200) :: lus
    integer(int64) :: eof, j, sifld1, sifld2, sndt, spnd1, spnd2
    real(real64) :: spndfr, spndpsa, spndpv, spndesa, spndev, spndv, spnds
    real(real64) :: spndns, spndk, swetfr, swetnsa, swetnv, swetmsa, sp1
    real(real64) :: swetmv, swetv, swets, swetns, swetk, sp2, sw1, sw2
    real(real64) :: sn1, sn2, snw1, snw2, schla, schlaw, sseci, sseciw
    real(real64) :: spno3, spsolp, sporgn, sporgp, swno3, swsolp, sworgn
    real(real64) :: sworgp, sub_ha, velsetlpnd
    character (len=10), dimension(100) :: lid_lus

    eof = 0
    spndfr = 0.
    spndpsa = 0.
    spndpv = 0.
    spndesa = 0.
    spndev = 0.
    spndv = 0.
    spnds = 0.
    spndns = 0.
    spndk = 0.
    sifld1 = 0
    sifld2 = 0
    sndt = 0
    sp1 = 0.
    sp2 = 0.
    sn1 = 0.
    sn2 = 0.
    schla = 0.
    sseci = 0.
    spno3 = 0.
    spsolp = 0.
    sporgn = 0.
    sporgp = 0.
    spnd1 = 0
    spnd2 = 0
    swetfr = 0.
    swetnsa = 0.
    swetnv = 0.
    swetmsa = 0.
    swetmv = 0.
    swetv = 0.
    swets = 0.
    swetns = 0.
    swetk = 0.
    sw1 = 0.
    sw2 = 0.
    snw1 = 0.
    snw2 = 0.
    schlaw = 0.
    sseciw = 0.
    swno3 = 0.
    swsolp = 0.
    sworgn = 0.
    sworgp = 0.
    pndevcoeff = 0.
    wetevcoeff = 0.
    sub_ha = topology_data%sub_km(indices_data%i) * 100.
    velsetlpnd = 0.

    do
      read (104, 5100, iostat=eof) titldum
      if (eof < 0) exit
      read (104, 5100, iostat=eof) titldum
      if (eof < 0) exit
      read (104, *, iostat=eof) spndfr
      if (spndfr > 1.0) spndfr = 1.0  ! Srin Ohio
      if (eof < 0) exit
      read (104, *, iostat=eof) spndpsa
      if (eof < 0) exit
      read (104, *, iostat=eof) spndpv
      if (eof < 0) exit
      read (104, *, iostat=eof) spndesa
      if (eof < 0) exit
      read (104, *, iostat=eof) spndev
      if (eof < 0) exit
      read (104, *, iostat=eof) spndv
      if (eof < 0) exit
      read (104, *, iostat=eof) spnds
      if (eof < 0) exit
      read (104, *, iostat=eof) spndns
      if (eof < 0) exit
      read (104, *, iostat=eof) spndk
      if (eof < 0) exit
      read (104, *, iostat=eof) sifld1
      if (eof < 0) exit
      read (104, *, iostat=eof) sifld2
      if (eof < 0) exit
      read (104, *, iostat=eof) sndt
      if (eof < 0) exit
      read (104, *, iostat=eof) sp1
      if (eof < 0) exit
      read (104, *, iostat=eof) sp2
      if (eof < 0) exit
      read (104, *, iostat=eof) sn1
      if (eof < 0) exit
      read (104, *, iostat=eof) sn2
      if (eof < 0) exit
      read (104, *, iostat=eof) schla
      if (eof < 0) exit
      read (104, *, iostat=eof) sseci
      if (eof < 0) exit
      read (104, *, iostat=eof) spno3
      if (eof < 0) exit
      read (104, *, iostat=eof) spsolp
      if (eof < 0) exit
      read (104, *, iostat=eof) sporgn
      if (eof < 0) exit
      read (104, *, iostat=eof) sporgp
      if (eof < 0) exit
      read (104, 5100, iostat=eof) titldum
      if (eof < 0) exit
      if (titldum == '             '.or.titldum == 'Inputs used in') then
        velsetlpnd = 10.0
      else
        backspace 104
        read (104, *, iostat=eof) pnd_d50
        pnd_d50mm = pnd_d50 / 1000.  ! Micrometers to millimeters
        velsetlpnd = 24. * 411. * pnd_d50mm ** 2.
      end if
      read (104, *, iostat=eof) spnd1
      if (eof < 0) exit
      read (104, *, iostat=eof) spnd2
      if (eof < 0) exit
      read (104, 5100, iostat=eof) titldum
      if (eof < 0) exit
      read (104, *, iostat=eof) swetfr
      if (swetfr > 1.0) swetfr = 1.0  ! Srin Ohio
      if (eof < 0) exit
      read (104, *, iostat=eof) swetnsa
      if (eof < 0) exit
      read (104, *, iostat=eof) swetnv
      if (eof < 0) exit
      read (104, *, iostat=eof) swetmsa
      if (eof < 0) exit
      read (104, *, iostat=eof) swetmv
      if (eof < 0) exit
      read (104, *, iostat=eof) swetv
      if (eof < 0) exit
      read (104, *, iostat=eof) swets
      if (eof < 0) exit
      read (104, *, iostat=eof) swetns
      if (eof < 0) exit
      read (104, *, iostat=eof) swetk
      if (eof < 0) exit
      read (104, *, iostat=eof) sw1
      if (eof < 0) exit
      read (104, *, iostat=eof) sw2
      if (eof < 0) exit
      read (104, *, iostat=eof) snw1
      if (eof < 0) exit
      read (104, *, iostat=eof) snw2
      if (eof < 0) exit
      read (104, *, iostat=eof) schlaw
      if (eof < 0) exit
      read (104, *, iostat=eof) sseciw
      if (eof < 0) exit
      read (104, *, iostat=eof) swno3
      if (eof < 0) exit
      read (104, *, iostat=eof) swsolp
      if (eof < 0) exit
      read (104, *, iostat=eof) sworgn
      if (eof < 0) exit
      read (104, *, iostat=eof) sworgp
      if (eof < 0) exit
      read (104, *, iostat=eof) pndevcoeff
      if (eof < 0) exit
      read (104, *, iostat=eof) wetevcoeff
      if (eof < 0) exit
      read (104, *, iostat=eof) titldum
      if (eof < 0) exit
      read (104, 5101, iostat=eof) conservation_data%dpd_file
      if (eof < 0) exit
      read (104, *, iostat=eof) titldum
      if (eof < 0) exit
      read (104, 5101, iostat=eof) conservation_data%wpd_file
      if (eof < 0) exit
      read (104, *, iostat=eof) titldum
      if (eof < 0) exit
      read (104, 5101, iostat=eof) conservation_data%rib_file
      if (eof < 0) exit
      read (104, *, iostat=eof) titldum
      if (eof < 0) exit
      read (104, 5101, iostat=eof) conservation_data%sfb_file
      if (eof < 0) exit
      read (104, *, iostat=eof) titldum
      if (eof < 0) exit
      read (104, 5101, iostat=eof) conservation_data%lid_file
      close (104)
      exit
    end do

    ! Detention pond  -- read from a separate file (.dpd)
    if (conservation_data%dpd_file /= '             ' .and. control_data%ievent > 0) then
      open (104, file=conservation_data%dpd_file)
      do
        read (104, 5100, iostat=eof) titldum
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%dtp_onoff(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%dtp_imo(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%dtp_iyr(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%dtp_evrsv(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%dtp_numweir(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%dtp_numstage(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%dtp_lwratio(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%dtp_totwrwid(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%dtp_stagdis(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%dtp_reltype(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%dtp_intcept(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%dtp_expont(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%dtp_coef1(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%dtp_coef2(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%dtp_coef3(indices_data%i)
        if (eof < 0) exit

        read (104, *, iostat=eof) (conservation_data%dtp_weirtype(indices_data%i, k), k=1, conservation_data%dtp_numstage(indices_data%i))
        if (eof < 0) exit
        read (104, *, iostat=eof) (conservation_data%dtp_weirdim(indices_data%i, k), k=1, conservation_data%dtp_numstage(indices_data%i))
        if (eof < 0) exit
        read (104, *, iostat=eof) (conservation_data%dtp_wdratio(indices_data%i, k), k=1, conservation_data%dtp_numstage(indices_data%i))
        if (eof < 0) exit
        read (104, *, iostat=eof) (conservation_data%dtp_depweir(indices_data%i, k), k=1, conservation_data%dtp_numstage(indices_data%i))
        if (eof < 0) exit
        read (104, *, iostat=eof) (conservation_data%dtp_diaweir(indices_data%i, k), k=1, conservation_data%dtp_numstage(indices_data%i))
        if (eof < 0) exit
        read (104, *, iostat=eof) (conservation_data%dtp_addon(indices_data%i, k), k=1, conservation_data%dtp_numstage(indices_data%i))
        if (eof < 0) exit
        read (104, *, iostat=eof) (conservation_data%dtp_flowrate(indices_data%i, k), k=1, conservation_data%dtp_numstage(indices_data%i))
        if (eof < 0) exit
        read (104, *, iostat=eof) (conservation_data%dtp_cdis(indices_data%i, k), k=1, conservation_data%dtp_numstage(indices_data%i))
        if (eof < 0) exit
        read (104, *, iostat=eof) (conservation_data%dtp_retperd(indices_data%i, k), k=1, conservation_data%dtp_numstage(indices_data%i))
        if (eof < 0) exit
        read (104, *, iostat=eof) (conservation_data%dtp_pcpret(indices_data%i, k), k=1, conservation_data%dtp_numstage(indices_data%i))
        if (eof < 0) exit
        exit
      end do
      close (104)
    end if

    ! END DETENTION POND FILE

    ! Wet pond (.wpd file)
    if (conservation_data%wpd_file /= '             ' .and. control_data%ievent > 0) then
      open (104, file=conservation_data%wpd_file)
      do
        read (104, 5100, iostat=eof) titldum
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%wtp_onoff(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%wtp_imo(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%wtp_iyr(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%wtp_k(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%wtp_evrsv(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%wtp_hydeff(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%wtp_dp(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%wtp_qi(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%wtp_sedi(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%wtp_sede(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%wtp_dim(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%wtp_pvol(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%wtp_pdepth(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%wtp_sdslope(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%wtp_lenwdth(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%wtp_stagdis(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%wtp_sdtype(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%wtp_sdintc(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%wtp_sdexp(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%wtp_sdc1(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%wtp_sdc2(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%wtp_sdc3(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%wtp_extdepth(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%wtp_pdia(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%wtp_plen(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%wtp_pmann(indices_data%i)
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%wtp_ploss(indices_data%i)
        if (eof < 0) exit
        exit
      end do
      close (104)
    end if

    ! End wet pond (.wpd file)

    ! Retention-Irrigation
    if (conservation_data%rib_file /= '             '.and. control_data%ievent > 0) then
      open (104, file=conservation_data%rib_file)
      do
        read (104, 5100, iostat=eof) titldum
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%num_ri(indices_data%i)
        if (eof < 0) exit
        read (104,'(a200)', iostat=eof) lus
        if (eof < 0) exit

        do ii=2, len_trim(lus)
          conservation_data%num_noirr(indices_data%i) = 1
          if (lus(ii:ii).eq.',' .or. lus(ii:ii).eq.' ') then
            if (lus(ii-1:ii-1).ne.' '.and.lus(ii-1:ii-1).ne.',') then
              conservation_data%num_noirr(indices_data%i) = conservation_data%num_noirr(indices_data%i) + 1
            end if
          end if
        end do
        if (conservation_data%num_noirr(indices_data%i)>0) then
          backspace(104)
          read (104, *) (conservation_data%ri_nirr(indices_data%i, k), k=1, conservation_data%num_noirr(indices_data%i))
          if (eof < 0) exit
        end if

        read (104, 5100, iostat=eof) titldum
        read (104, *, iostat=eof) (conservation_data%ri_fr(indices_data%i, k), k=1, conservation_data%num_ri(indices_data%i))
        if (eof < 0) exit
        read (104, *, iostat=eof) (conservation_data%ri_dim(indices_data%i, k), k=1, conservation_data%num_ri(indices_data%i))
        if (eof < 0) exit
        read (104, *, iostat=eof) (conservation_data%ri_im(indices_data%i, k), k=1, conservation_data%num_ri(indices_data%i))
        if (eof < 0) exit
        read (104, *, iostat=eof) (conservation_data%ri_iy(indices_data%i, k), k=1, conservation_data%num_ri(indices_data%i))
        if (eof < 0) exit
        read (104, *, iostat=eof) (conservation_data%ri_sa(indices_data%i, k), k=1, conservation_data%num_ri(indices_data%i))
        if (eof < 0) exit
        read (104, *, iostat=eof) (conservation_data%ri_vol(indices_data%i, k), k=1, conservation_data%num_ri(indices_data%i))
        if (eof < 0) exit
        read (104, *, iostat=eof) (conservation_data%ri_qi(indices_data%i, k), k=1, conservation_data%num_ri(indices_data%i))
        if (eof < 0) exit
        read (104, *, iostat=eof) (conservation_data%ri_k(indices_data%i, k), k=1, conservation_data%num_ri(indices_data%i))
        if (eof < 0) exit
        read (104, *, iostat=eof) (conservation_data%ri_dd(indices_data%i, k), k=1, conservation_data%num_ri(indices_data%i))
        if (eof < 0) exit
        read (104, *, iostat=eof) (conservation_data%ri_evrsv(indices_data%i, k), k=1, conservation_data%num_ri(indices_data%i))
        if (eof < 0) exit
        close (104)
        exit
      end do
    end if
    ! End .rib file

    ! Sedimentaton-Filtration (.sfb file)
    if (conservation_data%sfb_file /= '             '.and. control_data%ievent > 0) then
      open (104, file=conservation_data%sfb_file)
      do
        read (104,'(a20)', iostat=eof) titldum
        if (eof < 0) exit
        read (104, *, iostat=eof) conservation_data%num_sf(indices_data%i)
        if (eof < 0) exit
        read (104, 5100, iostat=eof) titldum

        read (104, *, iostat=eof) (conservation_data%sf_fr(indices_data%i, k), k=1, conservation_data%num_sf(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%sf_typ(indices_data%i, k), k=1, conservation_data%num_sf(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%sf_dim(indices_data%i, k), k=1, conservation_data%num_sf(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%sf_ptp(indices_data%i, k), k=1, conservation_data%num_sf(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%sf_im(indices_data%i, k), k=1, conservation_data%num_sf(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%sf_iy(indices_data%i, k), k=1, conservation_data%num_sf(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%sp_sa(indices_data%i, k), k=1, conservation_data%num_sf(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%sp_pvol(indices_data%i, k), k=1, conservation_data%num_sf(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%sp_qfg(indices_data%i, k), k=1, conservation_data%num_sf(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%sp_pd(indices_data%i, k), k=1, conservation_data%num_sf(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%sp_qi(indices_data%i, k), k=1, conservation_data%num_sf(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%sp_bpw(indices_data%i, k), k=1, conservation_data%num_sf(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%sp_k(indices_data%i, k), k=1, conservation_data%num_sf(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%sp_dp(indices_data%i, k), k=1, conservation_data%num_sf(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%sp_sedi(indices_data%i, k), k=1, conservation_data%num_sf(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%sp_sede(indices_data%i, k), k=1, conservation_data%num_sf(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%ft_sa(indices_data%i, k), k=1, conservation_data%num_sf(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%ft_fsa(indices_data%i, k), k=1, conservation_data%num_sf(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%ft_qfg(indices_data%i, k), k=1, conservation_data%num_sf(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%ft_pd(indices_data%i, k), k=1, conservation_data%num_sf(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%ft_dep(indices_data%i, k), k=1, conservation_data%num_sf(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%ft_bpw(indices_data%i, k), k=1, conservation_data%num_sf(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%ft_k(indices_data%i, k), k=1, conservation_data%num_sf(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%ft_dp(indices_data%i, k), k=1, conservation_data%num_sf(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%ft_dc(indices_data%i, k), k=1, conservation_data%num_sf(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%ft_h(indices_data%i, k), k=1, conservation_data%num_sf(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%ft_por(indices_data%i, k), k=1, conservation_data%num_sf(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%tss_den(indices_data%i, k), k=1, conservation_data%num_sf(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%ft_alp(indices_data%i, k), k=1, conservation_data%num_sf(indices_data%i))
        close (104)
        exit
      end do
    end if

    ! End .sfb file

    ! LIDs (.lid file)
    ! LIDs (green roof, rain garden, cistern, and porous pavement)
    if (conservation_data%lid_file /= '             '.and. control_data%ievent > 0) then
      open (104, file=conservation_data%lid_file)
      do
        read (104, 5100, iostat=eof) titldum
        read (104, 5100, iostat=eof) titldum
        read (104, *, iostat=eof) (lid_lus(k), k=1, topology_data%mudb)
        if (eof < 0) exit
        conservation_data%nlid(indices_data%i)=1
        conservation_data%nlid(indices_data%i)=conservation_data%nlid(indices_data%i) + 1
        conservation_data%nlid(indices_data%i) = conservation_data%nlid(indices_data%i) - 1
        backspace(104)
        backspace(104)
        read (104, *, iostat=eof) (conservation_data%lid_lunam(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))  ! Urban landuse name listed in the *.lid file

        ! Green Roof (gr)
        read (104, *, iostat=eof) (conservation_data%gr_onoff(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%gr_imo(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%gr_iyr(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%gr_farea(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%gr_solop(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%gr_etcoef(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%gr_fc(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%gr_wp(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%gr_ksat(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%gr_por(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%gr_hydeff(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%gr_soldpt(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%gr_dummy1(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%gr_dummy2(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%gr_dummy3(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%gr_dummy4(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%gr_dummy5(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        if (eof < 0) exit
        ! Rain Garden (rg)
        read (104, *, iostat=eof) (conservation_data%rg_onoff(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%rg_imo(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%rg_iyr(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%rg_farea(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%rg_solop(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%rg_etcoef(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%rg_fc(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%rg_wp(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%rg_ksat(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%rg_por(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%rg_hydeff(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%rg_soldpt(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%rg_dimop(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%rg_sarea(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%rg_vol(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%rg_sth(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%rg_sdia(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%rg_bdia(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%rg_sts(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%rg_orifice(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%rg_oheight(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%rg_odia(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%rg_dummy1(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%rg_dummy2(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%rg_dummy3(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%rg_dummy4(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%rg_dummy5(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        ! CiStern (CS)
        read (104, *, iostat=eof) (conservation_data%cs_onoff(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%cs_imo(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%cs_iyr(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%cs_grcon(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%cs_farea(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%cs_vol(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%cs_rdepth(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%cs_dummy1(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%cs_dummy2(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%cs_dummy3(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%cs_dummy4(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%cs_dummy5(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        ! Porous paVement (PV)
        read (104, *, iostat=eof) (conservation_data%pv_onoff(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%pv_imo(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%pv_iyr(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%pv_farea(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%pv_grvdep(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%pv_grvpor(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%pv_solop(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%pv_drcoef(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%pv_fc(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%pv_wp(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%pv_ksat(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%pv_por(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%pv_hydeff(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%pv_dummy1(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%pv_dummy2(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%pv_dummy3(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%pv_dummy4(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        read (104, *, iostat=eof) (conservation_data%pv_dummy5(indices_data%i, k), k=1, conservation_data%nlid(indices_data%i))
        close (104)
        exit
      end do
    end if
    ! End .lid file

    if (control_data%isproj == 2) swetfr = 0.0

    ! Set default values
    if (sndt <= 0) sndt = 15
    if (spndv > spndpv) spndv = spndpv
    if (swetv > swetnv) swetv = .95 * swetnv
    if (schla <= 0.) schla = 1.
    if (schlaw <= 0.) schlaw = 1.
    if (sseci <= 0.) sseci = 1.
    if (sseciw <= 0.) sseciw = 1.
    if (pndevcoeff <= 0.) pndevcoeff = 0.6
    if (wetevcoeff <= 0.) wetevcoeff = 0.6

    ! Perform conversions
    sp1 = sp1 / 365.  ! M/yr to m/day
    sp2 = sp2 / 365.
    sw1 = sw1 / 365.
    sw2 = sw2 / 365.
    sn1 = sn1 / 365.
    sn2 = sn2 / 365.
    snw1 = snw1 / 365.
    snw2 = snw2 / 365.
    spno3 = spno3 * spndv * 10.  ! Mg/L to kg
    spsolp = spsolp * spndv * 10.
    sporgn = sporgn * spndv * 10.
    sporgp = sporgp * spndv * 10.
    swno3 = swno3 * spndv * 10.
    swsolp = swsolp * spndv * 10.
    sworgn = sworgn * spndv * 10.
    sworgp = sworgp * spndv * 10.

    ! Assign values to HRUs
    do j = 1, topology_data%hrutot(indices_data%i)
      indices_data%ihru = 0
      indices_data%ihru = topology_data%nhru + j
      hydrology_data%pnd_fr(indices_data%ihru) = spndfr
      hydrology_data%pnd_psa(indices_data%ihru) = spndpsa
      water_state_data%pnd_pvol(indices_data%ihru) = spndpv
      hydrology_data%pnd_esa(indices_data%ihru) = spndesa
      water_state_data%pnd_evol(indices_data%ihru) = spndev
      water_state_data%pnd_vol(indices_data%ihru) = spndv
      sediment_data%pnd_sed(indices_data%ihru) = spnds
      sediment_data%pnd_nsed(indices_data%ihru) = spndns
      hydrology_data%pnd_k(indices_data%ihru) = spndk
      management_data%iflod1(indices_data%ihru) = sifld1
      management_data%iflod2(indices_data%ihru) = sifld2
      management_data%ndtarg(indices_data%ihru) = sndt
      phosphorus_data%psetlp(1, indices_data%ihru) = sp1
      phosphorus_data%psetlp(2, indices_data%ihru) = sp2
      nitrogen_data%nsetlp(1, indices_data%ihru) = sn1
      nitrogen_data%nsetlp(2, indices_data%ihru) = sn2
      water_quality_data%chlap(indices_data%ihru) = schla
      water_quality_data%seccip(indices_data%ihru) = sseci
      nitrogen_data%pnd_no3(indices_data%ihru) = spno3
      phosphorus_data%pnd_solp(indices_data%ihru) = spsolp
      nitrogen_data%pnd_orgn(indices_data%ihru) = sporgn
      phosphorus_data%pnd_orgp(indices_data%ihru) = sporgp
      topology_data%ipnd1(indices_data%ihru) = spnd1
      topology_data%ipnd2(indices_data%ihru) = spnd2
      sediment_data%velsetlp(indices_data%ihru) = velsetlpnd
      hydrology_data%wet_fr(indices_data%ihru) = swetfr
      hydrology_data%wet_nsa(indices_data%ihru) = swetnsa
      water_state_data%wet_nvol(indices_data%ihru) = swetnv
      hydrology_data%wet_mxsa(indices_data%ihru) = swetmsa
      water_state_data%wet_mxvol(indices_data%ihru) = swetmv
      water_state_data%wet_vol(indices_data%ihru) = swetv
      sediment_data%wet_sed(indices_data%ihru) = swets
      sediment_data%wet_nsed(indices_data%ihru) = swetns
      hydrology_data%wet_k(indices_data%ihru) = swetk
      phosphorus_data%psetlw(1, indices_data%ihru) = sw1
      phosphorus_data%psetlw(2, indices_data%ihru) = sw2
      nitrogen_data%nsetlw(1, indices_data%ihru) = snw1
      nitrogen_data%nsetlw(2, indices_data%ihru) = snw2
      water_quality_data%chlaw(indices_data%ihru) = schlaw
      water_quality_data%secciw(indices_data%ihru) = sseciw
      nitrogen_data%wet_no3(indices_data%ihru) = swno3
      phosphorus_data%wet_solp(indices_data%ihru) = swsolp
      nitrogen_data%wet_orgn(indices_data%ihru) = sworgn
      phosphorus_data%wet_orgp(indices_data%ihru) = sworgp
      water_flux_data%evpnd(indices_data%ihru) = pndevcoeff
      water_flux_data%evwet(indices_data%ihru) = wetevcoeff
    end do

    ! Close (104)

    ! Set default values for urban BMP parameters
    if (control_data%ievent > 0) then
      call bmpinit()
    end if

    return
    5100 format (a)
    5101 format(a13)
  end subroutine readpnd

  function is_numeric(string)
    implicit none
    ! Input variables
    character(len=*), intent(in) :: string

    ! Local variables
    logical :: is_numeric
    real(real64) :: x
    integer(int64) :: e
    read(string, *, iostat=e) x
    is_numeric = e == 0
  end function is_numeric
end module swat_readpnd_kernel
