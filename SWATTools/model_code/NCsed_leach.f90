module swat_ncsed_leach_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: carbon_data, indices_data, nitrogen_data, sediment_data, soil_data, topology_data, &
    & water_flux_data
  implicit none
  private
  public :: orgncswat2
contains

  subroutine orgncswat2(iwave)

    !> @brief This subroutine calculates the amount of organic nitrogen removed in Surface runoff - when using CSWAT==2 it
    !!
    !! @param[in] topology_data%da_ha
    !!     area of watershed in hectares (units: ha)
    !! @param[in] sediment_data%enratio
    !!     enrichment ratio calculated for day in HRU
    !! @param[in] nitrogen_data%erorgn(:)
    !!     organic N enrichment ratio, if left blank the model will calculate for every event
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] iwave
    !!     flag to differentiate calculation of HRU and subbasin sediment calculation iwave = 0 for
    !!     HRU iwave = subbasin # for subbasin
    !! @param[in] sediment_data%sedyld(:)
    !!     daily soil loss caused by water erosion in HRU (units: metric tons)
    !! @param[in] soil_data%sol_bd(:,:)
    !!     bulk density of the soil (units: Mg/m**3)
    !! @param[in] soil_data%sol_z(:,:)
    !!     depth to bottom of soil layer (units: mm)
    !! @param[in] soil_data%sub_bd(:)
    !!     bulk density in subbasin first soil layer (units: Mg/m^3)
    !! @param[in] topology_data%sub_fr(:)
    !!     fraction of watershed area in subbasin
    !! @param[in] nitrogen_data%sub_orgn(:)
    !!     amount of nitrogen stored in all organic (units: kg N/ha)
    !! @param[in] carbon_data%sedc_d(:)
    !!     amount of C lost with sediment pools (units: kg C/ha)
    !! @param[out] nitrogen_data%sedorgn(:)
    !!     amount of organic nitrogen in surface runoff in HRU for the day (units: kg N/ha)
    !! @par Local definitions
    !! - conc: concentration of organic N in soil
    !! - er: enrichment ratio
    !! - j: HRU number
    !! - wt1: conversion factor (mg/kg => kg/ha)
    !! - xx: amount of organic N in first soil layer (units: kg N/ha)
    !!

    ! Input variables
    integer(int64), intent (in) :: iwave

    ! Local variables
    real(real64) :: sol_thick, xx1, y1

    integer(int64) :: j
    real(real64) :: xx, wt1, er, conc
    real(real64) :: sol_mass, qbc, vbc, ybc, yoc, yw, tot, yew, x1, prmt_21, prmt_44
    real(real64) :: dk,  v, x3, co, cs, perc_clyr, latc_clyr
    integer(int64) :: k
    latc_clyr = 0.

    j = indices_data%ihru

    !> @brief Routine purpose.
    !!
    !!
    xx = 0.
    wt1 = 0.  ! Conversion factor
    er = 0.  ! Enrichment ratio
    if (iwave <= 0) then
      ! HRU calculations
      xx = carbon_data%sol_lsn(1, j)+carbon_data%sol_lmn(1, j)+carbon_data%sol_hpn(1, j)+carbon_data%sol_hsn(1, j)  ! +sol_BMN(1,j)
      wt1 = soil_data%sol_bd(1, j) * soil_data%sol_z(1, j) / 100.

      if (nitrogen_data%erorgn(j) > .001) then
        er = nitrogen_data%erorgn(j)
      else
        er = sediment_data%enratio
      end if

    else
      ! Subbasin calculations
      xx = nitrogen_data%sub_orgn(iwave)
      wt1 = soil_data%sub_bd(iwave) * soil_data%sol_z(1, j) / 100.

      er = sediment_data%enratio
    end if

    conc = xx * er / wt1

    if (iwave <= 0) then
      ! HRU calculations
      nitrogen_data%sedorgn(j) = .001 * conc * sediment_data%sedyld(j) / topology_data%hru_ha(j)
    else
      ! Subbasin calculations
      nitrogen_data%sedorgn(j) = .001 * conc * sediment_data%sedyld(j) / (topology_data%da_ha * topology_data%sub_fr(iwave))
    end if

    ! Update soil nitrogen pools only for HRU calculations
    if (iwave <= 0 .and. xx > 1.e-6) then
      xx1 = (1. - nitrogen_data%sedorgn(j) / xx)

      ! Add by zhang to update soil nitrogen pools

      carbon_data%sol_lsn(1, j) = carbon_data%sol_lsn(1, j) * xx1
      carbon_data%sol_lmn(1, j) = carbon_data%sol_lmn(1, j) * xx1
      carbon_data%sol_hpn(1, j) = carbon_data%sol_hpn(1, j) * xx1
      carbon_data%sol_hsn(1, j) = carbon_data%sol_hsn(1, j) * xx1
    end if


    ! Calculate runoff and leached C&N from micro-biomass
    latc_clyr = 0.
    sol_mass = 0.
    ! Kg/ha
    sol_mass = (soil_data%sol_z(1, j) / 1000.) * 10000. * soil_data%sol_bd(1, j)* 1000. * (1- soil_data%sol_rock(1, j) / 100.)

    qbc=0.  ! C loss with runoff or lateral flow
    vbc=0.  ! C los with vertical flow
    ybc=0.  ! BMC LOSS WITH SEDIMENT
    yoc=0.  ! Organic C loss with sediment
    yw=0.  ! YW = WIND EROSION (T/HA)
    tot=carbon_data%sol_hpc(1, j)+carbon_data%sol_hsc(1, j)+carbon_data%sol_lmc(1, j)+carbon_data%sol_lsc(1, j)  ! Total organic carbon in layer 1
    ! Not sure whether should consider enrichment ratio or not!
    yew = min((sediment_data%sedyld(j)/topology_data%hru_ha(j)+yw/topology_data%hru_ha(j))/(sol_mass/1000.), .9)  ! Fraction of soil erosion of total soil mass
    x1=1.-yew
    ! ER enrichment ratio
    ! YSD water erosion
    ! YW wind erosion
    yoc=yew*tot
    carbon_data%sol_hsc(1, j)=carbon_data%sol_hsc(1, j)*x1
    carbon_data%sol_hpc(1, j)=carbon_data%sol_hpc(1, j)*x1
    carbon_data%sol_ls(1, j)=carbon_data%sol_ls(1, j)*x1
    carbon_data%sol_lm(1, j)=carbon_data%sol_lm(1, j)*x1
    carbon_data%sol_lsl(1, j)=carbon_data%sol_lsl(1, j)*x1
    carbon_data%sol_lsc(1, j)=carbon_data%sol_lsc(1, j)*x1
    carbon_data%sol_lmc(1, j)=carbon_data%sol_lmc(1, j)*x1
    carbon_data%sol_lslc(1, j)=carbon_data%sol_lslc(1, j)*x1
    carbon_data%sol_lslnc(1, j)=carbon_data%sol_lsc(1, j)-carbon_data%sol_lslc(1, j)
    if (water_flux_data%surfq(j) > 0) then
    end if
    if (carbon_data%sol_bmc(1, j)>.01) then
      prmt_21 = 0.  ! KOC FOR CARBON LOSS IN WATER AND SEDIMENT(500._1500.) KD = KOC * C
      prmt_21 = 1000.
      carbon_data%sol_woc(1, j) = carbon_data%sol_lsc(1, j)+carbon_data%sol_lmc(1, j)+carbon_data%sol_hpc(1, j)+carbon_data%sol_hsc(1, j)+carbon_data%sol_bmc(1, j)
      dk=.0001*prmt_21*carbon_data%sol_woc(1, j)
      ! X1=PO(LD1)-S15(LD1)
      x1 = soil_data%sol_por(1, j)*soil_data%sol_z(1, j)-soil_data%sol_wpmm(1, j)  ! Mm
      if (x1 <= 0.) then
        x1 = 0.01
      end if
      xx=x1+dk
      v = water_flux_data%surfq(j) + soil_data%sol_prk(1, j) + soil_data%flat(1, j)
      ! QD surface runoff
      x3=0.
      if (v>1.e-10) then
        x3=carbon_data%sol_bmc(1, j)*(1.-exp(-v/xx))  ! Loss of biomass C
        prmt_44 = 0.  ! RATIO OF SOLUBLE C CONCENTRATION IN RUNOFF TO PERCOLATE(0.1_1.)
        prmt_44 = .5
        co=x3/(soil_data%sol_prk(1, j) + prmt_44*(water_flux_data%surfq(j)+soil_data%flat(1, j)))  ! CS is the horizontal concentration
        cs=prmt_44*co  ! CO is the vertical concentration
        vbc=co*(soil_data%sol_prk(1, j))  ! Sol_prk(:,:) |mm H2O        |percolation from soil layer on current day
        carbon_data%sol_bmc(1, j)=carbon_data%sol_bmc(1, j)-x3
        qbc=cs*(water_flux_data%surfq(j)+soil_data%flat(1, j))
        ! COMPUTE WBMC LOSS WITH SEDIMENT
        if (yew>0.) then
          cs=dk*carbon_data%sol_bmc(1, j)/xx
          ybc=yew*cs
        end if
      end if
    end if

    carbon_data%sol_bmc(1, j)=carbon_data%sol_bmc(1, j)-ybc
    carbon_data%surfqc_d(j) = qbc*(water_flux_data%surfq(j)/(water_flux_data%surfq(j)+soil_data%flat(1, j)+1.e-6))

    carbon_data%sol_latc(1, j) = qbc*(soil_data%flat(1, j)/(water_flux_data%surfq(j)+soil_data%flat(1, j)+1.e-6))
    carbon_data%sol_percc(1, j) = vbc
    carbon_data%sedc_d(j) = yoc + ybc

    latc_clyr = latc_clyr + carbon_data%sol_latc(1, j)
    do k=2, soil_data%sol_nly(j)
      if (soil_data%sol_prk(k, j) > 0 .and. k == soil_data%sol_nly(j)) then
      end if
      sol_thick = 0.
      sol_thick = soil_data%sol_z(k, j)-soil_data%sol_z(k-1, j)
      carbon_data%sol_woc(k, j) = carbon_data%sol_lsc(k, j)+carbon_data%sol_lmc(k, j)+carbon_data%sol_hpc(k, j)+carbon_data%sol_hsc(k, j)
      y1=carbon_data%sol_bmc(k, j)+vbc
      vbc=0.
      if (y1>=.01) then
        v=soil_data%sol_prk(k, j) + soil_data%flat(k, j)
        if (v>0.)vbc=y1*(1.-exp(-v/(soil_data%sol_por(k, j)*sol_thick-soil_data%sol_wpmm(k, j)+.0001*prmt_21*carbon_data%sol_woc(k, j))))
      end if
      carbon_data%sol_latc(k, j) = vbc*(soil_data%flat(k, j)/(soil_data%sol_prk(k, j) + soil_data%flat(k, j)+1.e-6))
      carbon_data%sol_percc(k, j) = vbc-carbon_data%sol_latc(k, j)
      carbon_data%sol_bmc(k, j)=y1-vbc

      ! Calculate nitrate in percolate
      perc_clyr = perc_clyr + carbon_data%sol_percc(k, j)

      latc_clyr = latc_clyr + carbon_data%sol_latc(k, j)
    end do

    carbon_data%latc_d(j) = latc_clyr
    carbon_data%percc_d(j) = perc_clyr

    return
  end subroutine orgncswat2
end module swat_ncsed_leach_kernel
