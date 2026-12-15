module swat_std2_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: conservation_data, hydrology_data, input_data, management_data, nitrogen_data, &
    & pesticide_data, phosphorus_data, plant_data, sediment_data, septic_data, soil_data, &
    & topology_data, water_flux_data, water_state_data, watershed_data, weather_data
  implicit none
  private
  public :: std2
contains

  subroutine std2

    !> @brief This subroutine writes general information to the standard output file
    !!
    !! @details
    !! And to miscellaneous output files
    !! @param[in] hydrology_data%ch_d(:)
    !!     average depth of main channel (units: m)
    !! @param[in] hydrology_data%ch_s(2,:)
    !!     average slope of main channel (units: m/m)
    !! @param[in] hydrology_data%ch_w(2,:)
    !!     average width of main channel (units: m)
    !! @param[in] topology_data%hru_fr(:)
    !!     fraction of subbasin area in HRU
    !! @param[in] topology_data%hru_ha(:)
    !!     area of HRU (units: ha)
    !! @param[in] pesticide_data%hrupest(:)
    !!     pesticide use flag: 0: no pesticides used in HRU 1: pesticides used in HRU
    !! @param[in] topology_data%irte
    !!     water routing method: 0 variable storage method 1 Muskingum method
    !! @param[in] management_data%kirr(:)
    !!     irrigation in HRU (units: NA)
    !! @param[in] pesticide_data%lkpst_conc(:)
    !!     pesticide concentration in lake water (units: mg/m**3)
    !! @param[in] pesticide_data%lkpst_koc(:)
    !!     pesticide partition coefficient between water and sediment in lake water (units: m**3/g)
    !! @param[in] pesticide_data%lkpst_mix(:)
    !!     mixing velocity (diffusion/dispersion) in lake water for pesticide (units: m/day)
    !! @param[in] pesticide_data%lkpst_rea(:)
    !!     pesticide reaction coefficient in lake water (units: 1/day)
    !! @param[in] pesticide_data%lkpst_rsp(:)
    !!     resuspension velocity in lake water for pesticide sorbed to sediment (units: m/day)
    !! @param[in] pesticide_data%lkpst_stl(:)
    !!     settling velocity in lake water for pesticide sorbed to sediment (units: m/day)
    !! @param[in] pesticide_data%lkpst_vol(:)
    !!     pesticide volatilization coefficient in lake water (units: m/day)
    !! @param[in] pesticide_data%lkspst_act(:)
    !!     depth of active sediment layer in lake for for pesticide (units: m)
    !! @param[in] pesticide_data%lkspst_bry(:)
    !!     pesticide burial velocity in lake bed sediment (units: m/day)
    !! @param[in] pesticide_data%lkspst_conc(:)
    !!     pesticide concentration in lake bed sediment (units: mm/m**3)
    !! @param[in] pesticide_data%lkspst_rea(:)
    !!     pesticide reaction coefficient in lake bed sediment (units: 1/day)
    !! @param[in] watershed_data%msk_co1
    !!     calibration coefficient to control impact of the storage time constant for the reach at
    !!     bankfull depth (phi(10,:) upon the storage time constant for the reach used in the
    !!     Muskingum flow method
    !! @param[in] watershed_data%msk_co2
    !!     calibration coefficient to control impact of the storage time constant for the reach at
    !!     0.1 bankfull depth (phi(13,:) upon the storage time constant for the reach used in the
    !!     Muskingum flow method
    !! @param[in] watershed_data%msk_x
    !!     weighting factor controlling relative importance of inflow rate and outflow rate in
    !!     determining storage on reach
    !! @param[in] topology_data%nhru
    !!     number of HRUs in watershed
    !! @param[in] topology_data%nres
    !!     number of reservoirs in watershed
    !! @param[in] hydrology_data%phi(10,:)
    !!     storage time constant for reach at bankfull depth (ratio of storage to discharge) (units:
    !!     hr)
    !! @param[in] hydrology_data%phi(13,:)
    !!     storage time constant for reach at 0.1 bankfull depth (low flow) (ratio of storage to
    !!     discharge) (units: hr)
    !! @param[in] output_data%prog
    !!     program name and version (units: NA)
    !! @param[in] hydrology_data%res_esa(:)
    !!     reservoir surface area when reservoir is filled to emergency spillway (units: ha)
    !! @param[in] water_state_data%res_evol(:)
    !!     volume of water needed to fill the reservoir to the emergency spillway (units: m**3)
    !! @param[in] hydrology_data%res_k(:)
    !!     hydraulic conductivity of the reservoir bottom (units: mm/hr)
    !! @param[in] sediment_data%res_nsed(:)
    !!     normal amount of sediment in reservoir (units: kg/kg)
    !! @param[in] hydrology_data%res_psa(:)
    !!     reservoir surface area when reservoir is filled to principal spillway (units: ha)
    !! @param[in] water_state_data%res_pvol(:)
    !!     volume of water needed to fill the reservoir to the principal spillway (units: m**3)
    !! @param[in] hydrology_data%res_rr(:)
    !!     average daily principal spillway release volume (units: m**3/day)
    !! @param[in] sediment_data%res_sed(:)
    !!     amount of sediment in reservoir (units: kg/kg)
    !! @param[in] water_state_data%res_vol(:)
    !!     reservoir volume (units: m**3)
    !! @param[in] resvo(:)
    !!     reservoir file names (.res) (units: NA)
    !! @param[in] topology_data%subtot
    !!     number of subbasins in watershed
    !! @param[in] output_data%title
    !!     description lines in file.cio(1st 3 lines) (units: NA)
    !! @param[in] j
    !!     counter
    !! @param[in] kbnd
    !!     elevation bands in subbasin (units: NA)
    !! @param[in] kdrn
    !!     drainage tiles in HRU (units: NA)
    !! @param[in] kpnd
    !!     pond in subbasin (units: NA)
    !! @param[in] kpot
    !!     pothole in HRU (units: NA)
    !! @param[in] kpst
    !!     pesticide in HRU (units: NA)
    !! @param[in] kubn
    !!     urban area simulated in HRU (units: NA)
    !! @param[in] kwet
    !!     wetlands in subbasin (units: NA)
    !! @param[in] sumarea
    !!     sum of all hru_fr
    !! @param[in] xch_l1
    !!     length of tributary channel (units: km)
    !! @param[in] xkm
    !!     storage time constant for the reach on current day (units: hr)
    !!

    ! Local variables
    real(real64) :: xmk

    integer(int64) :: j
    real(real64) :: sumarea, xkm, xch_l1
    character (len=1) :: kpnd, kbnd, kwet, kubn, kpot, kdrn, kpst, ksep

    ! Input summary file
    ! Write subbasin info
    write (24, 1000)
    do j = 1, topology_data%subtot
      kpnd = ""
      kbnd = ""
      kwet = ""
      if (hydrology_data%pnd_fr(topology_data%hru1(j)) > 0.) then
        kpnd = "x"
      else
        kpnd = " "
      end if
      if (weather_data%elevb_fr(1, j) > 0.) then
        kbnd = "x"
      else
        kbnd = " "
      end if
      if (hydrology_data%wet_fr(topology_data%hru1(j)) > 0.) then
        kwet = "x"
      else
        kwet = " "
      end if
      write (24, 1001)j, water_flux_data%sub_lat(topology_data%hru_sub(j)), hydrology_data%sub_elev(j), topology_data%hrutot(j), &
        kpnd, kbnd, kwet

    end do

    ! Write HRU info
    write (24, 1020)
    do j = 1, topology_data%nhru
      kubn = " "
      kdrn = " "
      kpot = " "
      if (conservation_data%iurban(j) > 0) kubn = "x"
      if (hydrology_data%pot_fr(j) > 0.) kpot = "x"
      if (hydrology_data%ddrain(j) > 0.) kdrn = "x"
      write (24, 1021)topology_data%hru_sub(j), j, topology_data%hru_ha(j), hydrology_data%hru_slp(j), hydrology_data%slsubbsn(j), &
        hydrology_data%ov_n(j), hydrology_data%cn2(j), hydrology_data%tconc(j), hydrology_data%esco(j), plant_data%epco(j)
    end do

    write (24, 1028)
    do j = 1, topology_data%nhru
      if (plant_data%idplt(j) > 0) then
        write (24, 1029) topology_data%hru_sub(j), j, topology_data%hru_ha(j), plant_data%cpnm(plant_data%idplt(j)), input_data%snam(j), &
          hydrology_data%cn1(j), hydrology_data%cn2(j), hydrology_data%cn3(j), soil_data%sol_sumwp(j), soil_data%sol_sumfc(j), soil_data%sol_sumul(j)
      else
        write (24, 1030)topology_data%hru_sub(j), j, topology_data%hru_ha(j), input_data%snam(j), hydrology_data%cn1(j), hydrology_data%cn2(j), &
          hydrology_data%cn3(j), soil_data%sol_sumwp(j), soil_data%sol_sumfc(j), soil_data%sol_sumul(j)
      end if
    end do

    write (24, 1022)
    do j = 1, topology_data%nhru
      write (24, 1023) topology_data%hru_sub(j), j, topology_data%hru_ha(j), input_data%snam(j), soil_data%hydgrp(j), &
        soil_data%sol_zmx(j), soil_data%sol_alb(j), sediment_data%usle_k(j), sediment_data%usle_p(j), sediment_data%usle_ls(j), &
        soil_data%sol_sumfc(j), water_state_data%sol_sw(j)
    end do
    write (24, 1024)
    do j = 1, topology_data%nhru
      kubn = " "
      kdrn = " "
      kpot = " "
      kpst = " "
      ksep = "   "
      if (conservation_data%iurban(j) > 0) kubn = "x"
      if (hydrology_data%pot_fr(j) > 0.) kpot = "x"
      if (hydrology_data%ddrain(j) > 0.) kdrn = "x"
      if (pesticide_data%hrupest(j) > 0.) kpst = "x"
      if (septic_data%isep_hru(j) == 1) ksep = "x"

      write (24, 1025) topology_data%hru_sub(j), j, topology_data%hru_ha(j), kubn, management_data%kirr(j), kdrn, kpot, &
        kpst, soil_data%biomix(j), ksep
    end do
    write (24, 1026)
    do j = 1, topology_data%nhru
      write (24, 1027) topology_data%hru_sub(j), j, topology_data%hru_ha(j), hydrology_data%delay(j), hydrology_data%alpha_bf(j), &
        hydrology_data%gwqmn(j), hydrology_data%gw_revap(j), hydrology_data%revapmn(j), water_flux_data%rchrg_dp(j), nitrogen_data%gwno3(j), &
        phosphorus_data%gwminp(j)
    end do

    ! Write reach characteristics
    write (24, 1010)
    if (topology_data%irte == 1) then
      write (24, 1013)
      do j = 1, topology_data%subtot
        xmk = 0.
        xkm = hydrology_data%phi(10, j) * watershed_data%msk_co1 + hydrology_data%phi(13, j) * watershed_data%msk_co2
        xch_l1 = 0.
        xch_l1 = hydrology_data%ch_l1(topology_data%hru1(j)) / topology_data%hru_fr(topology_data%hru1(j))
        write (24, 1014) j, xch_l1, hydrology_data%ch_s(1, j), hydrology_data%ch_w(1, j), hydrology_data%ch_k(1, j) &
          , hydrology_data%ch_n(1, j), sediment_data%ch_l2(j), hydrology_data%ch_s(2, j), hydrology_data%ch_w(2, j), hydrology_data%ch_d(j), &
          hydrology_data%ch_k(2, j), hydrology_data%ch_n(2, j), xkm
      end do
    else
      write (24, 1011)
      do j = 1, topology_data%subtot
        xch_l1 = 0.
        xch_l1 = hydrology_data%ch_l1(topology_data%hru1(j)) / topology_data%hru_fr(topology_data%hru1(j))
        write (24, 1012) j, xch_l1, hydrology_data%ch_s(1, j), hydrology_data%ch_w(1, j), hydrology_data%ch_k(1, j), &
          hydrology_data%ch_n(1, j), sediment_data%ch_l2(j), hydrology_data%ch_s(2, j), hydrology_data%ch_w(2, j), hydrology_data%ch_d(j), &
          hydrology_data%ch_k(2, j), hydrology_data%ch_n(2, j)
      end do
    end if

    ! Standard output file
    sumarea = 0.
    sumarea = sum(topology_data%hru_fr)

    ! Chan.deg file
    do j = 1, topology_data%nrch
      write (16, 3000) j, hydrology_data%ch_d(j), hydrology_data%ch_w(2, j), hydrology_data%ch_s(2, j)
    end do

    return
    1000 format (/t10,'Subbasin Input Summary:', /t10, &
      ' Sub Latitude  Elev(m) #HRUs Ponds Elevbnds Wetlnd')
    1001 format (t10, i6, 2f9.2, i6, 3x, a1, 6x, a1, 7x, a1, 2x)  ! Chged for mikolaj
    1010 format (/t10,'Tributary/Main Channel Characteristics')
    1011 format (t10,'     |--------------Tributary--------------------|', &
      '---------------------Main---------------------------|', &
      /t10,' Sub  Length(km) Slope Width(m) Cond(mm/hr)     N', &
      1x,'Length(km) Slope Width(m) Depth(m) Cond(mm/hr)     N')
    1012 format (t10, i6, 2x, f10.2, f6.3, f9.2, f12.4, 1x, f5.3, 1x, f10.2, f6.3, &
      2f9.2, f12.4, 1x, f5.3)
    1013 format (t10,'     |--------------Tributary--------------------|', &
      '---------------------Main---------------------------', &
      '----------|', &
      /t10,' Sub  Length(km) Slope Width(m) Cond(mm/hr)     N', &
      1x,'Length(km) Slope Width(m) Depth(m) Cond(mm/hr)     N', &
      '      MSK_K')
    1014 format (t10, i6, 2x, f10.2, f6.3, f9.2, f12.4, 1x, f5.3, 1x, f10.2, f6.3, &
      2f9.2, f12.4, 1x, f5.3, 1x, f8.2)
    1020 format (/t10,'HRU Input Summary Table 1:', /t10, &
      ' Sub   HRU   Area(ha) Slope SlpLgth(m) Ovrlnd_N CondII_CN' &
      ,' TimeConc(hr) ESCO EPCO')
    1021 format (t10, i6, 1x, i6, f11.2, f6.3, f11.2, f9.3, f10.2, f13.3, 2f5.2)  ! Mikola
    1022 format (/t10,'HRU Input Summary Table 2:', /t10, &
      ' Sub   HRU   Area(ha)         SoilName Hydgrp MaxRtDpth', &
      '(mm) Albedo USLE_K USLE_P USLE_LS ProfileAWC(mm) IniSoil', &
      'H2O(mm)')
    1023 format (t10, i6, 1x, i6, f11.2, 1x, a16, 3x, a1, 3x, f14.2, 3f7.2, f8.2, f11.3, &
      f15.3)
    1024 format (/t10,'HRU Input Summary Table 3:', /t10, &
      ' Sub   HRU   Area(ha) Urban Irrig DrainTiles Pothole', &
      ' Pstcide Biomix Septic')
    1025 format (t10, i6, 1x, i6, f11.2, 3x, a1, 5x, a1, 8x, a1, 8x, a1, 6x, a1, 5x, f6.2, &
      1x, a1)
    1026 format (/t10,'HRU Input Summary Table 4 (Groundwater):', /t10, &
      ' Sub   HRU   Area(ha) GWdelay(days), GWalpha(days)', &
      ' GWQmin(mm) GWrevap Revapmin(mm) Deepfr NO3(ppm)', &
      ' SolP(ppm)')
    1027 format (t10, i6, 1x, i6, f11.2, 2f14.3, f11.3, f8.3, f13.3, f7.3, f9.3, &
      f10.3)
    1028 format (/t10,'HRU CN Input Summary Table:', /t10, &
      ' Sub   HRU   Area(ha)  LULC      Soil    CN1    CN2    ', &
      'CN3  Wilting Point (mm H2O)  Field Capacity (mm H2O)', &
      '  Saturation (mm H2O)')
    1029 format (t10, i6, 1x, i6, f11.2, 2x, a4, 2x, a8, 3f7.1, 18x, f6.1, 19x, f6.1, &
      15x, f6.1)
    1030 format (t10, i6, 1x, i6, f11.2, 2x,'BARR', 2x, a8, 3f7.1, 18x, f6.1, 19x, f6.1 &
      , 15x, f6.1)
    2000 format (//,' AREA DOES NOT SUM TO ONE   ', f8.6, //)
    3000 format (i6, 3f12.4)
    5000 format (/t5, a80, t105, 2(a2,'/'), a2, 5x, 2(i2,':'), i2)
  end subroutine std2
end module swat_std2_kernel
