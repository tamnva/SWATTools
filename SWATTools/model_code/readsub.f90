module swat_readsub_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_caps_kernel, only: caps
  use swat_readchm_kernel, only: readchm
  use swat_readgw_kernel, only: readgw
  use swat_readhru_kernel, only: readhru
  use swat_readmgt_kernel, only: readmgt
  use swat_readops_kernel, only: readops
  use swat_readpnd_kernel, only: readpnd
  use swat_readsdr_kernel, only: readsdr
  use swat_readsepticbz_kernel, only: readsepticbz
  use swat_readsno_kernel, only: readsno
  use swat_readsol_kernel, only: readsol
  use swat_readwgn_kernel, only: readwgn
  use swat_readwus_kernel, only: readwus
  use parm, only: carbon_data, conservation_data, control_data, hydrology_data, indices_data, &
    & input_data, pesticide_data, plant_data, septic_data, soil_data, topology_data, water_flux_data, &
    & water_state_data, weather_data
  implicit none
  private
  public :: readsub
contains

  subroutine readsub

    !> @brief This subroutine reads data from the HRU/subbasin general input file
    !!
    !! @details
    !! (.sub). This file contains data related to general processes modeled
    !! At the HRU/subbasin level.
    !! @param[in] indices_data%i
    !!     subbasin number
    !! @param[in] topology_data%da_km
    !!     area of the watershed in square kilometers (units: km2)
    !! @param[out] hydrology_data%ch_k(1,:)
    !!     effective hydraulic conductivity of tributary channel alluvium (units: mm/hr)
    !! @param[out] ch_l(1,:)
    !!     longest tributary channel length in subbasin (units: km)
    !! @param[out] hydrology_data%ch_n(1,:)
    !!     Manning's "n" value for the tributary channels
    !! @param[out] hydrology_data%ch_s(1,:)
    !!     average slope of tributary channels (units: m/m)
    !! @param[out] hydrology_data%ch_w(1,:)
    !!     average width of tributary channels (units: m)
    !! @param[out] hydrology_data%cncoef_sub
    !!     soil water depletion coefficient used in the new (modified curve number method) same as
    !!     soil index coeff used in APEX range: 0.5 - 2.0
    !! @param[out] carbon_data%co2(:)
    !!     CO2 concentration (units: ppmv)
    !! @param[out] pesticide_data%driftco(:)
    !!     coefficient for pesticide drift directly onto stream
    !! @param[out] weather_data%elevb(:,:)
    !!     elevation at the center of the band (units: m)
    !! @param[out] weather_data%elevb_fr(:,:)
    !!     fraction of subbasin area within elevation band (the same fractions should be listed for
    !!     all HRUs within the subbasin)
    !! @param[out] plant_data%epco(:)
    !!     plant water uptake compensation factor (0-1)
    !! @param[out] hydrology_data%esco(:)
    !!     soil evaporation compensation factor (0-1) weather_data%harg_petco(:) |coefficient
    !!     related to radiation used in hargreaves eq (range: 0.0019 - 0.0032)
    !! @param[out] topology_data%hru_km(:)
    !!     area of HRU in square kilometers (units: km**2)
    !! @param[out] weather_data%huminc(:,:)
    !!     monthly humidity adjustment. Daily values for relative humidity within the month are
    !!     rasied or lowered by the specified amount. (used in climate change studies)
    !! @param[out] conservation_data%ifld(:)
    !!     number of HRU (in subbasin) that is a floodplain
    !! @param[out] weather_data%ihgage(:)
    !!     subbasin relative humidity data code
    !! @param[out] ipot(:)
    !!     number of HRU (in subbasin) that is ponding water--the HRU that the surface runoff from
    !!     current HRU drains into. This variable is used only for rice paddys or closed
    !!     depressional areas
    !! @param[out] weather_data%irgage(:)
    !!     subbasin rain gage data code
    !! @param[out] conservation_data%irip(:)
    !!     number of HRU (in subbasin) that is a riparian zone
    !! @param[out] weather_data%isgage(:)
    !!     subbasin radiation gage data code
    !! @param[out] weather_data%itgage(:)
    !!     subbasin temp gage data code
    !! @param[out] weather_data%iwgage(:)
    !!     subbasin wind speed gage data code
    !! @param[out] weather_data%plaps(:)
    !!     precipitation lapse rate: precipitation change due to change in elevation (units: mm
    !!     H2O/km)
    !! @param[out] weather_data%radinc(:,:)
    !!     monthly solar radiation adjustment. Daily radiation within the month is raised or lowered
    !!     by the specified amount. (used in climate change studies) (units: MJ/m^2)
    !! @param[out] weather_data%rfinc(:,:)
    !!     monthly rainfall adjustment. Daily rainfall within the month is adjusted to the specified
    !!     percentage of the original value (used in climate change studies) (units: %)
    !! @param[out] weather_data%sub_smfmx(:)
    !!     max melt rate for snow during year (June 21) for subbasin(:) where deg C refers to the
    !!     air temperature SUB_SMFMX and SMFMN allow the rate of snow melt to vary through the year.
    !!     These parameters are accounting for the impact of soil temperature on snow melt. (range:
    !!     -5.0/5.0) (units: mm/deg C/day)
    !! @param[out] weather_data%sub_smfmn(:)
    !!     min melt rate for snow during year (Dec 21) for subbasin(:) (range: -5.0/5.0) where deg C
    !!     refers to the air temperature (units: mm/deg C/day)
    !! @param[out] weather_data%sub_sftmp(:)
    !!     Snowfall temperature for subbasin(:) Mean air temperature at which precip is equally
    !!     likely to be rain as snow/freezing rain (range: -5.0/5.0) (units: deg C)
    !! @param[out] weather_data%sub_smtmp(:)
    !!     Snow melt base temperature for subbasin(:) mean air temperature at which snow melt will
    !!     occur (range: -5.0/5.0) (units: deg C)
    !! @param[out] water_state_data%sno_hru(:)
    !!     amount of water stored as snow (units: mm H2O)
    !! @param[out] water_state_data%snoeb(:,:)
    !!     initial snow water content in elevation band (units: mm H2O)
    !! @param[out] hydrology_data%sub_elev(:)
    !!     average elevation of subbasin (units: m)
    !! @param[out] topology_data%sub_km(:)
    !!     area of subbasin in square kilometers (units: km**2)
    !! @param[out] water_flux_data%sub_lat(:)
    !!     latitude of subbasin (units: degrees)
    !! @param[out] weather_data%tlaps(:)
    !!     temperature lapse rate: temperature change due to change in elevation (units: deg C/km)
    !! @param[out] weather_data%tmpinc(:,:)
    !!     monthly temperature adjustment. Daily maximum and minimum temperatures within the month
    !!     are raised or lowered by the specified amount (used in climate change studies) (units:
    !!     deg C)
    !! @par Local definitions
    !! - chmfile: HRU soil chemical data (units: NA)
    !! - eof: end of file flag (=-1 if eof, else =0)
    !! - gwfile: HRU groundwater data (units: NA)
    !! - hrufile: name of HRU general data file (units: NA)
    !! - ltcfile: name of land transport capacity input file (units: NA)
    !! - opsfile: name of operation schedule file for Phil G. Gsm 7/24/08 for tile drainage (units:
    !! - opsfile: NA)
    !! - sdrfile: name of subbasin drainage file (units: NA)
    !! - if: number of HRU in subbasin that is floodplain
    !! - ip: number of HRU in subbasin that is pothole
    !! - ir: number of HRU in subbasin that is riparian zone
    !! - j: counter
    !! - jj: variable to take special HRUs into account
    !! - mgtfile: HRU management data (units: NA)
    !! - mon: monthly counter
    !! - pndfile: subbasin impoundment file (.pnd) (units: NA)
    !! - septfile: septic input data file (.sep) (units: NA)
    !! - solfile: HRU soil data (units: NA)
    !! - sumebfr: total area of subbasin modeled in elevation bands
    !! - titldum: title line of .sub file (not used) (units: NA)
    !! - wgnfile: name of weather generator data file (units: NA)
    !! - wusfile: subbasin water use file (.wus) (units: NA)
    !! @par Called routines
    !! - SWAT: caps, readhru, readmgt, readchm, readsol, readgw
    !!

    ! Local variables
    integer(int64) :: ib, ils, inext, k, kk, mo_ppet
    real(real64) :: sdrift

    character (len=80) :: titldum, snofile
    character (len=13) :: hrufile, chmfile, mgtfile, solfile, gwfile
    character (len=13) :: opsfile, wgnfile, pndfile, wusfile, septfile
    character (len=13) :: sdrfile, ltcfile
    integer(int64) :: eof, mon, j, jj, ip, if, ir
    real(real64) :: ssnoeb(10), sno_sub, ch_ls, sumebfr

    wgnfile = ""
    pndfile = ""
    wusfile = ""
    eof = 0
    ssnoeb = 0.
    sno_sub = 0.
    ch_ls = 0.
    jj = 1
    ip = 0
    if = 0
    ir = 0

    read (101, 5100) titldum
    read (101, *) topology_data%sub_km(indices_data%i)
    if (control_data%isproj == 3) then
      read (101, 5101) weather_data%harg_petco(indices_data%i), hydrology_data%cncoef_sub(indices_data%i), weather_data%sub_smfmx(1, indices_data%i), &
        weather_data%sub_smfmn(1, indices_data%i), weather_data%sub_sftmp(1, indices_data%i), weather_data%sub_smtmp(1, indices_data%i), weather_data%sub_timp(1, indices_data%i)
      do ib = 2, 10
        weather_data%sub_smfmx(ib, indices_data%i) = weather_data%sub_smfmx(1, indices_data%i)
        weather_data%sub_smfmn(ib, indices_data%i) = weather_data%sub_smfmn(1, indices_data%i)
        weather_data%sub_sftmp(ib, indices_data%i) = weather_data%sub_sftmp(1, indices_data%i)
        weather_data%sub_smtmp(ib, indices_data%i) = weather_data%sub_smtmp(1, indices_data%i)
        weather_data%sub_timp(ib, indices_data%i) = weather_data%sub_timp(1, indices_data%i)
      end do
    else
      read (101, 5100) titldum
    end if
    read (101, 5100) titldum
    read (101, *) water_flux_data%sub_lat(indices_data%i)
    read (101, *) hydrology_data%sub_elev(indices_data%i)
    read (101, *) weather_data%irgage(indices_data%i)
    read (101, *) weather_data%itgage(indices_data%i)
    read (101, *) weather_data%isgage(indices_data%i)
    read (101, *) weather_data%ihgage(indices_data%i)
    read (101, *) weather_data%iwgage(indices_data%i)
    read (101, 5300) wgnfile
    call caps(wgnfile)
    open (114, file=wgnfile)
    read (101, *) weather_data%fcst_reg(indices_data%i)
    read (101, 5100) titldum
    read (101, 5100) titldum
    read (101, 5200) (weather_data%elevb(j, indices_data%i), j = 1, 10)
    read (101, 5100) titldum
    read (101, 5200) (weather_data%elevb_fr(j, indices_data%i), j = 1, 10)
    read (101, 5100) titldum
    read (101, 5200) (ssnoeb(j), j = 1, 10)
    read (101, *) weather_data%plaps(indices_data%i)
    read (101, *) weather_data%tlaps(indices_data%i)
    read (101, *) sno_sub
    read (101, 5100) titldum
    read (101, *) ch_ls
    read (101, *) hydrology_data%ch_s(1, indices_data%i)
    read (101, *) hydrology_data%ch_w(1, indices_data%i)
    read (101, *) hydrology_data%ch_k(1, indices_data%i)
    read (101, *) hydrology_data%ch_n(1, indices_data%i)
    read (101, 5100) titldum
    read (101, 5300) pndfile
    call caps(pndfile)
    open (104, file=pndfile)
    read (101, 5100) titldum
    read (101, 5300) wusfile
    call caps(wusfile)
    open (105, file=wusfile)
    read (101, 5100) snofile
    if (snofile /='             ' .or. snofile /= 'Climate Change') then
      if (snofile /='             ') then
        if (snofile /= 'Climate Change') then
          open (113, file=snofile)
          call caps (snofile)
          call readsno()
        end if
      end if
    end if
    read (101, *) carbon_data%co2(indices_data%i)
    read (101, 5100) titldum
    read (101, 5200) (weather_data%rfinc(indices_data%i, mon), mon = 1, 6)
    read (101, 5100) titldum
    read (101, 5200) (weather_data%rfinc(indices_data%i, mon), mon = 7, 12)
    read (101, 5100) titldum
    read (101, 5200) (weather_data%tmpinc(indices_data%i, mon), mon = 1, 6)
    read (101, 5100) titldum
    read (101, 5200) (weather_data%tmpinc(indices_data%i, mon), mon = 7, 12)
    read (101, 5100) titldum
    read (101, 5200) (weather_data%radinc(indices_data%i, mon), mon = 1, 6)
    read (101, 5100) titldum
    read (101, 5200) (weather_data%radinc(indices_data%i, mon), mon = 7, 12)
    read (101, 5100) titldum
    read (101, 5200) (weather_data%huminc(indices_data%i, mon), mon = 1, 6)
    read (101, 5100) titldum
    read (101, 5200) (weather_data%huminc(indices_data%i, mon), mon = 7, 12)
    read (101, 5100) titldum
    ! Read HRU input data
    read (101, *) topology_data%hrutot(indices_data%i)
    read (101, 5100) titldum
    read (101, 5100) titldum
    read (101, 5100) titldum
    read (101, 5100) titldum
    read (101, 5100) titldum
    read (101, 5100) titldum
    read (101, 5100) titldum
    ! General HRUs
    read (101, 5100) titldum
    do j = jj, topology_data%hrutot(indices_data%i)
      indices_data%ihru = 0
      indices_data%ihru = topology_data%nhru + j
      if (j == 1) topology_data%hru1(indices_data%i) = indices_data%ihru
      chmfile = ""
      hrufile = ""
      mgtfile = ""
      solfile = ""
      gwfile = ""
      opsfile = ""
      septfile = ""
      sdrfile = ""
      read (101, 5300) hrufile, mgtfile, solfile, chmfile, gwfile, &
        opsfile, septfile, sdrfile, hydrology_data%ils2(indices_data%ihru)
      call caps(hrufile)
      call caps(mgtfile)
      call caps(solfile)
      call caps(chmfile)
      call caps(gwfile)
      if (septfile /='             ') then
        call caps (septfile)
        open (172, file=septfile, status='old')
        septic_data%isep_hru(indices_data%ihru) = 1
        call readsepticbz()
      end if
      if (sdrfile /= '             ') then
        call caps(sdrfile)
        open (112, file=sdrfile)
        call readsdr()
        if (hydrology_data%sdrain(indices_data%ihru) <= 0.) hydrology_data%sdrain(indices_data%ihru) = hydrology_data%sdrain_bsn  ! Todd campbell 06/07/18
      else
        if (hydrology_data%re(indices_data%ihru) <= 0.) hydrology_data%re(indices_data%ihru) = hydrology_data%re_bsn
        if (hydrology_data%sdrain(indices_data%ihru) <= 0.) hydrology_data%sdrain(indices_data%ihru) = hydrology_data%sdrain_bsn
        if (hydrology_data%drain_co(indices_data%ihru) <= 0.) hydrology_data%drain_co(indices_data%ihru) = hydrology_data%drain_co_bsn
        if (hydrology_data%pc(indices_data%ihru) <= 0.) hydrology_data%pc(indices_data%ihru) = hydrology_data%pc_bsn
        if (hydrology_data%latksatf(indices_data%ihru) <= 0.) hydrology_data%latksatf(indices_data%ihru) = hydrology_data%latksatf_bsn
        if (hydrology_data%sstmaxd(indices_data%ihru) <= 0.) hydrology_data%sstmaxd(indices_data%ihru) = hydrology_data%sstmaxd_bsn
      end if

      open (106, file=chmfile)
      open (107, file=solfile)
      open (108, file=hrufile)
      open (109, file=mgtfile)
      open (110, file=gwfile)
      call readhru()
      call readchm()
      call readmgt()
      call readsol()
      call readgw()
      if (opsfile /= '             ') then
        call caps(opsfile)
        open (111, file=opsfile)
        call readops()
      end if

      ! Set up variables for landscape routing
      if (hydrology_data%ils2(indices_data%ihru) == 0) then
        ils = 1
      else
        ils = 2
        hydrology_data%ils2flag(indices_data%i) = 1
      end if
      hydrology_data%daru_km(indices_data%i, ils) = hydrology_data%daru_km(indices_data%i, ils) + topology_data%hru_fr(j) * topology_data%sub_km(indices_data%i)

      ! Estimate drainage area for urban distributed bmps in hectares - jaehak
      if (conservation_data%urblu(indices_data%ihru)>0) then
        kk=1
        conservation_data%bmpdrain(indices_data%ihru) = 1
        do while (conservation_data%lu_nodrain(kk).ne."    ")
          if (input_data%urbname(conservation_data%urblu(indices_data%ihru)).eq.conservation_data%lu_nodrain(kk)) then
            conservation_data%bmpdrain(indices_data%ihru) = 0
            exit
          end if
          kk = kk + 1
          if (kk>30) exit
        end do
        if (conservation_data%bmpdrain(indices_data%ihru)==1) then
          conservation_data%sub_ha_imp(indices_data%i) = conservation_data%sub_ha_imp(indices_data%i) + topology_data%hru_ha(indices_data%ihru) &
            * conservation_data%fimp(conservation_data%urblu(indices_data%ihru))
          conservation_data%sub_ha_urb(indices_data%i) = conservation_data%sub_ha_urb(indices_data%i) + topology_data%hru_ha(indices_data%ihru)
        end if
      end if

      ! HRU selection criteria for Irrigation by retention-irrigation basins
      if (conservation_data%num_ri(indices_data%i)>0) then
        if (soil_data%sol_z(soil_data%sol_nly(indices_data%ihru), indices_data%ihru)>300 &  ! - soil thickness > 12 inches
          .and.soil_data%sol_k(1, indices_data%ihru)>0.76 &  ! - permeability > 0.03 inches/hr (=0.76mm/hr)
          .and.hydrology_data%hru_slp(indices_data%ihru)<0.1 &  ! - hru slope < 10%
          .and.conservation_data%urblu(indices_data%ihru)>0) then  ! Urban LU

          conservation_data%ri_luflg(indices_data%ihru) = 1  ! Irrigate HRU
        end if

        do kk=1, conservation_data%num_noirr(indices_data%i)
          if (input_data%urbname(conservation_data%urblu(indices_data%ihru)).eq.conservation_data%ri_nirr(indices_data%i, kk)) then
            conservation_data%ri_luflg(indices_data%ihru) = 0  ! Exclude these land uses from irrigation
          end if
        end do

        if (conservation_data%ri_luflg(indices_data%ihru) == 1) then
          conservation_data%ri_subkm(indices_data%i) = conservation_data%ri_subkm(indices_data%i) + topology_data%hru_km(indices_data%ihru)* &
            (1.-conservation_data%fimp(conservation_data%urblu(indices_data%ihru)))  ! Km2
        end if
      end if

      ! Estimate impervious cover in the upstream drainage area for on-line bmps
      if (conservation_data%iurban(indices_data%ihru) > 0) then
        conservation_data%subdr_ickm(indices_data%i) = conservation_data%subdr_ickm(indices_data%i) + topology_data%hru_km(indices_data%ihru) &
          *  conservation_data%fimp(conservation_data%urblu(indices_data%ihru))
      end if
      ! Estimate average Curve Number for the subbasin
      conservation_data%sub_cn2(indices_data%i) = conservation_data%sub_cn2(indices_data%i) + hydrology_data%cn2(indices_data%ihru) * topology_data%hru_fr(indices_data%ihru)
    end do  ! Hru loop

    ! Set up routing unit fractions for landscape routing
    do j = jj, topology_data%hrutot(indices_data%i)
      indices_data%ihru = topology_data%nhru + j
      if (hydrology_data%ils2(indices_data%ihru) == 0) then
        ils = 1
      else
        ils = 2
      end if

    end do
    if (ils == 2) then
      do j = jj, topology_data%hrutot(indices_data%i)
        hydrology_data%hru_rufr(ils, indices_data%ihru) = topology_data%hru_fr(indices_data%ihru) * topology_data%sub_km(indices_data%i) / hydrology_data%daru_km(indices_data%i, ils)
      end do
    end if

    ! Commented the following statements and moved above in the 'else'
    ! Where it reads the sdrfile.  Jeff should check.
    ! Set default values

    ! Estimate drainage area for urban on-line bmps in square km

    ! Set default values
    if (topology_data%sub_km(indices_data%i) <= 0.) topology_data%sub_km(indices_data%i) = 1.
    if (weather_data%harg_petco(indices_data%i) < 1.e-6) weather_data%harg_petco(indices_data%i) = .0023
    if (hydrology_data%cncoef_sub(indices_data%i) <= 1.e-6) then
      if (hydrology_data%cncoef > 1.e-6) then
        hydrology_data%cncoef_sub(indices_data%i) = hydrology_data%cncoef
      else
        hydrology_data%cncoef_sub(indices_data%i) = 1.
      end if
    end if

    if (weather_data%fcst_reg(indices_data%i) <= 0.) weather_data%fcst_reg(indices_data%i) = 1
    if (carbon_data%co2(indices_data%i) <= 0.) carbon_data%co2(indices_data%i) = 330.
    if (hydrology_data%ch_s(1, indices_data%i) <= 0.) hydrology_data%ch_s(1, indices_data%i) = .0001
    if (hydrology_data%ch_n(1, indices_data%i) <= 0.005) hydrology_data%ch_n(1, indices_data%i) = 0.005
    if (hydrology_data%ch_n(1, indices_data%i) >= 0.70) hydrology_data%ch_n(1, indices_data%i) = 0.70
    do ib = 1, 10
      if (weather_data%sub_smtmp(ib, indices_data%i) < 1.e-6) weather_data%sub_smtmp(ib, indices_data%i) = weather_data%smtmp
      if (weather_data%sub_sftmp(ib, indices_data%i) < 1.e-6) weather_data%sub_sftmp(ib, indices_data%i) = weather_data%sftmp
      if (weather_data%sub_smfmx(ib, indices_data%i) < 1.e-6) weather_data%sub_smfmx(ib, indices_data%i) = weather_data%smfmx
      if (weather_data%sub_smfmn(ib, indices_data%i) < 1.e-6) weather_data%sub_smfmn(ib, indices_data%i) = weather_data%smfmn
      if (weather_data%sub_timp(ib, indices_data%i) < 1.e-6) weather_data%sub_timp(ib, indices_data%i) = weather_data%timp
    end do

    ! Check elevation band fractions
    sumebfr = 0.
    do j = 1, 10
      sumebfr = sumebfr + weather_data%elevb_fr(j, indices_data%i)
    end do
    if (sumebfr > 1.e-5) then
      if (sumebfr < .99) write (24, 1000) indices_data%i
    end if

    ! This equation given to us by EPA, in the process of getting reference
    sdrift = 0.
    sdrift = .01 * (10.**(-.00738 * (7.62 * hydrology_data%ch_w(1, indices_data%i)) - 2.5889) + &
      .2267) / 2.

    ! Assign subbasin values to HRUs where needed
    do j = 1, topology_data%hrutot(indices_data%i)
      indices_data%ihru = 0
      indices_data%ihru = topology_data%nhru + j
      topology_data%hru_sub(indices_data%ihru) = indices_data%i
      ! Topology_data%hru_seq = sequential hru number within the subbasin
      topology_data%hru_seq(indices_data%ihru) = j
      topology_data%hrugis(indices_data%ihru) = topology_data%subgis(indices_data%i)
      do k = 1, 10
        water_state_data%snoeb(k, indices_data%ihru) = ssnoeb(k)
      end do
      water_state_data%sno_hru(indices_data%ihru) = sno_sub
      hydrology_data%ch_l1(indices_data%ihru) = ch_ls
      pesticide_data%driftco(indices_data%ihru) = sdrift
    end do

    ! Calculate watershed land area
    topology_data%da_km = topology_data%da_km + topology_data%sub_km(indices_data%i)

    ! Read in weather generator parameter values
    call readwgn()
    weather_data%plaps(indices_data%i) = weather_data%plaps(indices_data%i) / weather_data%pcpdays(indices_data%i)

    ! Initialize ppet for tropical growth
    ! Use average monthly December precip and pet from wgn - assume Jan 1 start
    mo_ppet = 12
    plant_data%ppet(indices_data%ihru)%precip_sum = 0.
    plant_data%ppet(indices_data%ihru)%pet_sum = 0.
    do inext = 1, plant_data%ppet(indices_data%ihru)%ndays
      ! Set previous precip and pet to December ave daily precip
      plant_data%ppet(indices_data%ihru)%precip(inext) = weather_data%pcpmm(12) / 30.
      plant_data%ppet(indices_data%ihru)%pet(inext) = weather_data%pcpmm(12) / 30.
      plant_data%ppet(indices_data%ihru)%precip_sum = plant_data%ppet(indices_data%ihru)%precip_sum + plant_data%ppet(indices_data%ihru)%precip(inext)
      plant_data%ppet(indices_data%ihru)%pet_sum = plant_data%ppet(indices_data%ihru)%pet_sum + plant_data%ppet(indices_data%ihru)%pet(inext)
    end do

    ! Read in subbasin impoundment parameter values
    call readpnd()
    ! Read in subbasin water use parameter values
    call readwus()

    ! Sediment delivery ration for the subbasin..... urban modeling by J.Jeong
    hydrology_data%dratio(indices_data%i) = 0.42 * topology_data%sub_km(indices_data%i) ** (-0.125)
    if (hydrology_data%dratio(indices_data%i)>0.9) hydrology_data%dratio(indices_data%i) = 0.9

    close (101)
    return
    1000 format ('ERROR: Elevation Band Fractions in Subbasin ', i4, &
      ' do not add up to 100% of subbasin area!')
    5100 format (a)
    5101 format (f8.4, f4.2, 5f8.3)
    5200 format (10f8.1)
    5300 format (8a13, i6)
    5400 format (i4, 6f8.3)
    5500 format (2i4)
  end subroutine readsub
end module swat_readsub_kernel
