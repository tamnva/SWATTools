module swat_readrte_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: hydrology_data, indices_data, nitrogen_data, phosphorus_data, salinity_data, &
    & sediment_data, topology_data, weather_data
  implicit none
  private
  public :: readrte
contains

  subroutine readrte

    !> @brief This subroutine reads data from the reach (main channel) input file
    !!
    !! @details
    !! (.rte). This file contains data related to channel attributes. Only
    !! One reach file should be made for each subbasin. If multiple HRUs are
    !! Modeled within a subbasin, the same .rte file should be listed for all
    !! HRUs in file.cio
    !! @param[in] indices_data%i
    !!     reach number
    !! @param[out] hydrology_data%alpha_bnk(:)
    !!     alpha factor for bank storage recession curve (units: days)
    !! @param[out] hydrology_data%alpha_bnke(:)
    !!     Exp(-alpha_bnk(:))
    !! @param[out] hydrology_data%chside(:)
    !!     change in horizontal distance per unit vertical distance (0.0 - 5) 0 = for vertical
    !!     channel bank 5 = for channel bank with gentl side slope
    !! @param[out] sediment_data%ch_bnk_bd(:)
    !!     bulk density of channel bank sediment (1.1-1.9) (units: (g/cc))
    !! @param[out] sediment_data%ch_bed_bd(:)
    !!     bulk density of channel bed sediment (1.1-1.9) (units: (g/cc))
    !! @param[out] sediment_data%ch_bnk_kd(:)
    !!     erodibility of channel bank sediment by jet test (Peter Allen needs to give more info on
    !!     this)
    !! @param[out] sediment_data%ch_bed_kd(:)
    !!     erodibility of channel bed sediment by jet test (Peter Allen needs to give more info on
    !!     this)
    !! @param[out] sediment_data%ch_bnk_d50(:)
    !!     D50(median) particle size diameter of channel bank sediment (0.001 - 20)
    !! @param[out] sediment_data%ch_bed_d50(:)
    !!     D50(median) particle size diameter of channel bed sediment (micrometers) (0.001 - 20)
    !! @param[out] sediment_data%ch_cov1(:)
    !!     channel erodibility factor (0.0-1.0) 0 non-erosive channel 1 no resistance to erosion
    !! @param[out] sediment_data%ch_cov2(:)
    !!     channel cover factor (0.0-1.0) 0 channel is completely protected from erosion by cover 1
    !!     no vegetative cover on channel
    !! @param[out] hydrology_data%ch_d(:)
    !!     average depth of main channel (units: m)
    !! @param[out] sediment_data%ch_di(:)
    !!     initial depth of main channel (units: m)
    !! @param[out] sediment_data%ch_eqn
    !!     sediment routine methods (DAILY): 0 = original SWAT method 1 = Bagnold's 2 = Kodatie 3 =
    !!     Molinas WU 4 = Yang
    !! @param[out] sediment_data%ch_erod(:)
    !!     channel erodibility factor (0.0-1.0) 0 non-erosive channel 1 no resistance to erosion
    !! @param[out] hydrology_data%ch_k(2,:)
    !!     effective hydraulic conductivity of main channel alluvium (units: mm/hr)
    !! @param[out] sediment_data%ch_l2(:)
    !!     length of main channel (units: km)
    !! @param[out] hydrology_data%ch_li(:)
    !!     initial length of main channel (units: km)
    !! @param[out] hydrology_data%ch_n(2,:)
    !!     Manning's "n" value for the main channel
    !! @param[out] nitrogen_data%ch_onco(:)
    !!     channel organic n concentration (units: ppm)
    !! @param[out] phosphorus_data%ch_opco(:)
    !!     channel organic p concentration (units: ppm)
    !! @param[out] hydrology_data%ch_s(2,:)
    !!     average slope of main channel (units: m/m)
    !! @param[out] hydrology_data%ch_si(:)
    !!     initial slope of main channel (units: m/m)
    !! @param[out] hydrology_data%ch_w(2,:)
    !!     average width of main channel (units: m)
    !! @param[out] hydrology_data%ch_wdr(:)
    !!     channel width to depth ratio (units: m/m)
    !! @param[out] sediment_data%prf(:)
    !!     Reach peak rate adjustment factor for sediment routing in the channel. Allows impact of
    !!     peak flow rate on sediment routing and channel reshaping to be taken into account.
    !! @param[out] sediment_data%tc_bed
    !!     critical shear stress of channel bed (units: N/m2)
    !! @param[out] sediment_data%tc_bnk
    !!     critical shear stress of channel bank (units: N/m2)
    !! @par Local definitions
    !! - eof: end of file flag
    !! - titldum: title line of .rte file (not used elsewhere) Intrinsic: Exp (units: NA)
    !!

    ! Local variables
    integer(int64) :: loop_index_mo
    real(real64) :: sc, sumerod

    character (len=80) :: titldum
    integer(int64) :: eof
    real(real64) :: bnksize, bedsize

    ! Initialize optional stream-temperature coefficients before reading.
    weather_data%tmp_win1(topology_data%irch) = 5.0
    weather_data%tmp_win2(topology_data%irch) = 0.75
    weather_data%tmp_spr1(topology_data%irch) = 5.0
    weather_data%tmp_spr2(topology_data%irch) = 0.75
    weather_data%tmp_sum1(topology_data%irch) = 5.0
    weather_data%tmp_sum2(topology_data%irch) = 0.75
    weather_data%tmp_fal1(topology_data%irch) = 5.0
    weather_data%tmp_fal2(topology_data%irch) = 0.75

    eof = 0
    do
      read (103, 5000) titldum
      read (103, *) hydrology_data%ch_w(2, topology_data%irch)
      read (103, *) hydrology_data%ch_d(topology_data%irch)
      read (103, *) hydrology_data%ch_s(2, topology_data%irch)
      read (103, *) sediment_data%ch_l2(topology_data%irch)
      read (103, *) hydrology_data%ch_n(2, topology_data%irch)
      read (103, *) hydrology_data%ch_k(2, topology_data%irch)
      read (103, *) sediment_data%ch_cov1(topology_data%irch)
      read (103, *, iostat=eof) sediment_data%ch_cov2(topology_data%irch)
      if (eof < 0) exit
      read (103, *, iostat=eof) hydrology_data%ch_wdr(topology_data%irch)
      if (eof < 0) exit
      read (103, *, iostat=eof) hydrology_data%alpha_bnk(topology_data%irch)
      if (eof < 0) exit
      read (103, *, iostat=eof) topology_data%icanal(topology_data%irch)
      if (eof < 0) exit
      read (103, *, iostat=eof) nitrogen_data%ch_onco(topology_data%irch)
      if (eof < 0) exit
      read (103, *, iostat=eof) phosphorus_data%ch_opco(topology_data%irch)
      if (eof < 0) exit
      read (103, *, iostat=eof) hydrology_data%chside(topology_data%irch)
      if (eof < 0) exit
      read (103, *, iostat=eof) sediment_data%ch_bnk_bd(topology_data%irch)
      if (eof < 0) exit
      read (103, *, iostat=eof) sediment_data%ch_bed_bd(topology_data%irch)
      if (eof < 0) exit
      read (103, *, iostat=eof) sediment_data%ch_bnk_kd(topology_data%irch)
      if (eof < 0) exit
      read (103, *, iostat=eof) sediment_data%ch_bed_kd(topology_data%irch)
      if (eof < 0) exit
      read (103, *, iostat=eof) sediment_data%ch_bnk_d50(topology_data%irch)
      if (eof < 0) exit
      read (103, *, iostat=eof) sediment_data%ch_bed_d50(topology_data%irch)
      if (eof < 0) exit
      read (103, 5000, iostat=eof) sediment_data%tc_bnk(topology_data%irch)
      if (eof < 0) exit
      read (103, 5000, iostat=eof) sediment_data%tc_bed(topology_data%irch)
      if (eof < 0) exit
      read (103, 5100, iostat=eof) (sediment_data%ch_erodmo(topology_data%irch, loop_index_mo), loop_index_mo = 1, 12)
      indices_data%mo = loop_index_mo
      if (eof < 0) exit
      read (103, *, iostat=eof) sediment_data%ch_eqn(topology_data%irch)
      if (eof < 0) exit
      read (103, *, iostat=eof) sediment_data%prf(topology_data%irch)
      if (eof < 0) exit
      read (103, *, iostat=eof) sediment_data%spcon(topology_data%irch)
      if (eof < 0) exit
      read (103, *, iostat=eof) sediment_data%spexp(topology_data%irch)
      if (eof < 0) exit
      read (103, 5100, iostat=eof) (salinity_data%sub_saltmo(topology_data%irch, loop_index_mo), loop_index_mo = 1, 12)  ! Salt conc vary by month Srini
      indices_data%mo = loop_index_mo
      if (eof < 0) exit
      read (103, *, iostat=eof) salinity_data%saltdr(topology_data%irch)  ! Salt delivery ratio Srini
      if (eof < 0) exit

      ! Added for Srini 11_1_22
      ! Tmp_win1/tmpwin2 == temp constant/coef for winter months (Dec-Feb)
      ! Tmp_spr1/tmpspr2 == temp constant/coef for spring months (Jun-Aug)
      ! Tmp_sum1/tmpsum2 == temp constant/coef for summer months (Mar-May)
      ! Tmp_fal1/tmpfal2 == temp constant/coef for fall months (Sep-Nov)
      read (103, *, iostat=eof) weather_data%tmp_win1(topology_data%irch), weather_data%tmp_win2(topology_data%irch), weather_data%tmp_spr1(topology_data%irch), weather_data%tmp_spr2(topology_data%irch), &
        weather_data%tmp_sum1(topology_data%irch), weather_data%tmp_sum2(topology_data%irch), weather_data%tmp_fal1(topology_data%irch), weather_data%tmp_fal2(topology_data%irch)
      if (eof < 0) exit
      exit
    end do

    ! Set default values for parameters
    if (weather_data%tmp_win1(topology_data%irch) <= 0.) weather_data%tmp_win1(topology_data%irch)=5.0
    if (weather_data%tmp_win2(topology_data%irch) <= 0.) weather_data%tmp_win2(topology_data%irch)=0.75
    if (weather_data%tmp_spr1(topology_data%irch) <= 0.) weather_data%tmp_spr1(topology_data%irch)=5.0
    if (weather_data%tmp_spr2(topology_data%irch) <= 0.) weather_data%tmp_spr2(topology_data%irch)=0.75
    if (weather_data%tmp_sum1(topology_data%irch) <= 0.) weather_data%tmp_sum1(topology_data%irch)=5.0
    if (weather_data%tmp_sum2(topology_data%irch) <= 0.) weather_data%tmp_sum2(topology_data%irch)=0.75
    if (weather_data%tmp_fal1(topology_data%irch) <= 0.) weather_data%tmp_fal1(topology_data%irch)=5.0
    if (weather_data%tmp_fal2(topology_data%irch) <= 0.) weather_data%tmp_fal2(topology_data%irch)=0.75

    if (hydrology_data%ch_s(2, topology_data%irch) <= 0.) hydrology_data%ch_s(2, topology_data%irch) = .0001
    if (hydrology_data%ch_n(2, topology_data%irch) <= 0.01) hydrology_data%ch_n(2, topology_data%irch) = .01
    if (hydrology_data%ch_n(2, topology_data%irch) >= 0.70) hydrology_data%ch_n(2, topology_data%irch) = 0.70
    if (sediment_data%ch_l2(topology_data%irch) <= 0.) sediment_data%ch_l2(topology_data%irch) = .0010
    if (hydrology_data%ch_wdr(topology_data%irch) <= 0.) hydrology_data%ch_wdr(topology_data%irch) = 3.5
    if (hydrology_data%chside(topology_data%irch) <= 1.e-6) hydrology_data%chside(topology_data%irch) = 2.0
    if (sediment_data%tc_bnk(topology_data%irch) <= 0.) sediment_data%tc_bnk(topology_data%irch)=0.  ! Critical shear stress (N.m^2)
    if (sediment_data%tc_bed(topology_data%irch) <= 0.) sediment_data%tc_bed(topology_data%irch)=0.  ! Critical shear stress (N.m^2)
    if (sediment_data%prf(topology_data%irch) <= 0.) sediment_data%prf(topology_data%irch) = hydrology_data%prf_bsn
    if (sediment_data%spcon(topology_data%irch) <= 0.) sediment_data%spcon(topology_data%irch) = sediment_data%spcon_bsn
    if (sediment_data%spexp(topology_data%irch) <= 0.) sediment_data%spexp(topology_data%irch) = sediment_data%spexp_bsn
    if (salinity_data%saltdr(topology_data%irch) <= 0.) salinity_data%saltdr(topology_data%irch) = 0.0  ! Salt srini

    if (sediment_data%ch_eqn(topology_data%irch) <= 0) then
      sediment_data%ch_eqn(topology_data%irch)=0  ! SWAT Default sediment routing routine
      if (sediment_data%ch_cov1(topology_data%irch) <= 0.0) sediment_data%ch_cov1(topology_data%irch) = 0.0
      if (sediment_data%ch_cov2(topology_data%irch) <= 0.0) sediment_data%ch_cov2(topology_data%irch) = 0.0
      if (sediment_data%ch_cov1(topology_data%irch) >= 1.0) sediment_data%ch_cov1(topology_data%irch) = 1.0
      if (sediment_data%ch_cov2(topology_data%irch) >= 1.0) sediment_data%ch_cov2(topology_data%irch) = 1.0
    else
      if (sediment_data%ch_cov1(topology_data%irch) <= 0.0) sediment_data%ch_cov1(topology_data%irch) = 1.0
      if (sediment_data%ch_cov2(topology_data%irch) <= 0.0) sediment_data%ch_cov2(topology_data%irch) = 1.0
      if (sediment_data%ch_cov1(topology_data%irch) >= 25.) sediment_data%ch_cov1(topology_data%irch) = 25.
      if (sediment_data%ch_cov2(topology_data%irch) >= 25.) sediment_data%ch_cov2(topology_data%irch) = 25.
    end if

    ! Bank material is assumed to be silt type partcile if not given.
    if (sediment_data%ch_bnk_d50(topology_data%irch) <= 1.e-6) sediment_data%ch_bnk_d50(topology_data%irch) = 50.  ! Units are in Micrometer
    if (sediment_data%ch_bnk_d50(topology_data%irch) > 10000) sediment_data%ch_bnk_d50(topology_data%irch) = 10000.

    bnksize = sediment_data%ch_bnk_d50(topology_data%irch)/1000.  ! Units conversion Micrometer to Millimeters
    ! Channel sediment particle size distribution
    ! Clayey bank
    if (bnksize <= 0.005) then
      sediment_data%ch_bnk_cla(topology_data%irch) = 0.65
      sediment_data%ch_bnk_sil(topology_data%irch) = 0.15
      sediment_data%ch_bnk_san(topology_data%irch) = 0.15
      sediment_data%ch_bnk_gra(topology_data%irch) = 0.05
    end if

    ! Silty bank
    if (bnksize > 0.005 .and. bnksize <= 0.05) then
      sediment_data%ch_bnk_sil(topology_data%irch) = 0.65
      sediment_data%ch_bnk_cla(topology_data%irch) = 0.15
      sediment_data%ch_bnk_san(topology_data%irch) = 0.15
      sediment_data%ch_bnk_gra(topology_data%irch) = 0.05
    end if

    ! Sandy bank
    if (bnksize > 0.05 .and. bnksize <= 2.) then
      sediment_data%ch_bnk_san(topology_data%irch) = 0.65
      sediment_data%ch_bnk_sil(topology_data%irch) = 0.15
      sediment_data%ch_bnk_cla(topology_data%irch) = 0.15
      sediment_data%ch_bnk_gra(topology_data%irch) = 0.05
    end if

    ! Gravel bank
    if (bnksize > 2.) then
      sediment_data%ch_bnk_gra(topology_data%irch) = 0.65
      sediment_data%ch_bnk_san(topology_data%irch) = 0.15
      sediment_data%ch_bnk_sil(topology_data%irch) = 0.15
      sediment_data%ch_bnk_cla(topology_data%irch) = 0.05
    end if

    ! Bed material is assumed to be sand type partcile if not given.
    if (sediment_data%ch_bed_d50(topology_data%irch) <= 1.e-6) sediment_data%ch_bed_d50(topology_data%irch) = 500  ! Units are in Micrometer
    if (sediment_data%ch_bed_d50(topology_data%irch) > 10000) sediment_data%ch_bed_d50(topology_data%irch) = 10000.

    ! Channel sediment particle size distribution
    ! Clayey bed
    bedsize = sediment_data%ch_bed_d50(topology_data%irch)/1000.  ! Units conversion Micrometer to Millimeters
    if (bedsize <= 0.005) then
      sediment_data%ch_bed_cla(topology_data%irch) = 0.65
      sediment_data%ch_bed_sil(topology_data%irch) = 0.15
      sediment_data%ch_bed_san(topology_data%irch) = 0.15
      sediment_data%ch_bed_gra(topology_data%irch) = 0.05
    end if

    ! Silty bed
    if (bedsize > 0.005 .and. bedsize <= 0.05) then
      sediment_data%ch_bed_sil(topology_data%irch) = 0.65
      sediment_data%ch_bed_cla(topology_data%irch) = 0.15
      sediment_data%ch_bed_san(topology_data%irch) = 0.15
      sediment_data%ch_bed_gra(topology_data%irch) = 0.05
    end if

    ! Sandy bed
    if (bedsize > 0.05 .and. bedsize <= 2.) then
      sediment_data%ch_bed_san(topology_data%irch) = 0.65
      sediment_data%ch_bed_sil(topology_data%irch) = 0.15
      sediment_data%ch_bed_cla(topology_data%irch) = 0.15
      sediment_data%ch_bed_gra(topology_data%irch) = 0.05
    end if

    ! Gravel bed
    if (bedsize > 2.) then
      sediment_data%ch_bed_gra(topology_data%irch) = 0.65
      sediment_data%ch_bed_san(topology_data%irch) = 0.15
      sediment_data%ch_bed_sil(topology_data%irch) = 0.15
      sediment_data%ch_bed_cla(topology_data%irch) = 0.05
    end if

    ! Bulk density of channel bank sediment
    if (sediment_data%ch_bnk_bd(topology_data%irch) <= 1.e-6) sediment_data%ch_bnk_bd(topology_data%irch) = 1.40  ! Silty loam bank

    ! Bulk density of channel bed sediment
    if (sediment_data%ch_bed_bd(topology_data%irch) <= 1.e-6) sediment_data%ch_bed_bd(topology_data%irch) = 1.50  ! Sandy loam bed

    ! An estimate of Critical shear stress if it is not given (N/m^2)
    ! Critical shear stress based on silt and clay %
    ! Critical Shear Stress based on Julian and Torres (2005)
    ! Units of critical shear stress (N/m^2)
    sc = 0.
    if (sediment_data%tc_bnk(topology_data%irch) <= 1.e-6) then
      sc = (sediment_data%ch_bnk_sil(topology_data%irch) + sediment_data%ch_bnk_cla(topology_data%irch)) * 100.
      sediment_data%tc_bnk(topology_data%irch) = (0.1 + (0.1779*sc) + (0.0028*(sc)**2) &
        - ((2.34e-05)*(sc)**3)) * sediment_data%ch_cov1(topology_data%irch)
    end if

    if (sediment_data%tc_bed(topology_data%irch) <= 1.e-6) then
      sc = (sediment_data%ch_bed_sil(topology_data%irch) + sediment_data%ch_bed_cla(topology_data%irch)) * 100.
      sediment_data%tc_bed(topology_data%irch) = (0.1 + (0.1779*sc) + (0.0028*(sc)**2) &
        - ((2.34e-05)*(sc)**3)) * sediment_data%ch_cov2(topology_data%irch)
    end if

    ! An estimate of channel bank erodibility coefficient from jet test if it is not available
    ! Units of kd is (cm^3/N/s)
    ! Base on Hanson and Simon, 2001
    if (sediment_data%ch_bnk_kd(topology_data%irch) <= 1.e-6) then
      if (sediment_data%tc_bnk(topology_data%irch) <= 1.e-6) then
        sediment_data%ch_bnk_kd(topology_data%irch) = 0.2
      else
        sediment_data%ch_bnk_kd(topology_data%irch) = 0.2 / sqrt(sediment_data%tc_bnk(topology_data%irch))
      end if
    end if

    ! An estimate of channel bed erodibility coefficient from jet test if it is not available
    ! Units of kd is (cm^3/N/s)
    ! Base on Hanson and Simon, 2001
    if (sediment_data%ch_bed_kd(topology_data%irch) <= 1.e-6) then
      if (sediment_data%tc_bed(topology_data%irch) <= 1.e-6) then
        sediment_data%ch_bed_kd(topology_data%irch) = 0.2
      else
        sediment_data%ch_bed_kd(topology_data%irch) = 0.2 / sqrt(sediment_data%tc_bed(topology_data%irch))
      end if
    end if

    sumerod = 0.
    do loop_index_mo = 1, 12
      indices_data%mo = loop_index_mo
      sumerod = sumerod + sediment_data%ch_erodmo(topology_data%irch, loop_index_mo)
    end do
    indices_data%mo = loop_index_mo

    if (sumerod < 1.e-6) then
      do loop_index_mo = 1, 12
        indices_data%mo = loop_index_mo
        sediment_data%ch_erodmo(topology_data%irch, loop_index_mo) = sediment_data%ch_cov1(topology_data%irch)
      end do
      indices_data%mo = loop_index_mo
    end if

    ! Set default values for mike van liew
    if (nitrogen_data%ch_onco(topology_data%irch) <= 0.) nitrogen_data%ch_onco(topology_data%irch) = nitrogen_data%ch_onco_bsn
    if (phosphorus_data%ch_opco(topology_data%irch) <= 0.) phosphorus_data%ch_opco(topology_data%irch) = phosphorus_data%ch_opco_bsn
    ! Set default values for mike van liew

    ! Initialize variables for channel degradation
    sediment_data%ch_di(topology_data%irch) = hydrology_data%ch_d(topology_data%irch)
    hydrology_data%ch_li(topology_data%irch) = sediment_data%ch_l2(topology_data%irch)
    hydrology_data%ch_si(topology_data%irch) = hydrology_data%ch_s(2, topology_data%irch)
    hydrology_data%ch_wi(topology_data%irch) = hydrology_data%ch_w(2, topology_data%irch)

    close (103)
    return
    5000 format (a)
    5100 format (12f6.2)
  end subroutine readrte
end module swat_readrte_kernel
