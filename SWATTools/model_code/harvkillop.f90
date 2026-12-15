module swat_harvkillop_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_curno_kernel, only: curno
  use swat_rootfr_kernel, only: rootfr
  use parm, only: carbon_data, control_data, indices_data, management_data, nitrogen_data, &
    & pesticide_data, phosphorus_data, plant_data, soil_data, topology_data
  implicit none
  private
  public :: harvkillop
contains

  subroutine harvkillop

    !> @brief This subroutine performs the harvest and kill operation
    !!
    !! @details
    !! hiad1 |
    !! @param[in] management_data%auto_eff(:)
    !!     fertilizer application efficiency calculated as the amount of N applied divided by the
    !!     amount of N removed at harvest
    !! @param[in,out] plant_data%bio_hv(:,:,:)
    !!     harvested biomass (dry weight) (units: kg/ha)
    !! @param[in,out] plant_data%bio_ms(:)
    !!     land cover/crop biomass (dry weight) (units: kg/ha)
    !! @param[in,out] plant_data%bio_yrms(:)
    !!     annual biomass (dry weight) in the HRU (units: metric tons/ha)
    !! @param[in] plant_data%cnop
    !!     SCS runoff curve number for moisture condition II
    !! @param[in] plant_data%cnyld(:)
    !!     fraction of nitrogen in yield (units: kg N/kg yield)
    !! @param[in] plant_data%cpyld(:)
    !!     fraction of phosphorus in yield (units: kg P/kg yield)
    !! @param[in] indices_data%curyr
    !!     current year in simulation
    !! @param[in] plant_data%hi_targ(:,:,:)
    !!     harvest index target of cover defined at planting (units: (kg/ha)/(kg/ha))
    !! @param[in] topology_data%hru_dafr(:)
    !!     fraction of watershed in HRU (units: km2/km2)
    !! @param[in] pesticide_data%hrupest(:)
    !!     pesticide use flag: 0: no pesticides used in HRU 1: pesticides used in HRU
    !! @param[in] plant_data%hvsti(:)
    !!     harvest index: crop yield/aboveground biomass (units: (kg/ha)/(kg/ha))
    !! @param[in,out] plant_data%hvstiadj(:)
    !!     optimal harvest index for current time during growing season (units: (kg/ha)/(kg/ha))
    !! @param[in] management_data%icr(:)
    !!     sequence number of crop grown within the current year
    !! @param[in] plant_data%idplt(:)
    !!     land cover code from crop.dat
    !! @param[in] indices_data%ihru
    !!     HRU number management_data%ncrops(:,:,:)|
    !! @param[in] topology_data%npmx
    !!     number of different pesticides used in the simulation
    !! @param[in] management_data%nro(:)
    !!     sequence number for year in rotation
    !! @param[in] control_data%nyskip
    !!     number of years to not summarize/print output
    !! @param[in,out] plant_data%plantp(:)
    !!     amount of phosphorus in plant biomass (units: kg P/ha)
    !! @param[in] plant_data%plt_et(:)
    !!     actual ET simulated during life of plant (units: mm H2O)
    !! @param[in] plant_data%plt_pet(:)
    !!     potential ET simulated during life of plant (units: mm H2O)
    !! @param[in,out] pesticide_data%plt_pst(:,:)
    !!     pesticide on plant foliage (units: kg/ha)
    !! @param[in] plant_data%pltfr_n(:)
    !!     fraction of plant biomass that is nitrogen
    !! @param[in] plant_data%rwt(:)
    !!     fraction of total plant biomass that is in roots
    !! @param[in,out] plant_data%plantn(:)
    !!     amount of nitrogen in plant biomass (units: kg N/ha)
    !! @param[in,out] nitrogen_data%sol_fon(:,:)
    !!     amount of nitrogen stored in the fresh organic (residue) pool (units: kg N/ha)
    !! @param[in,out] phosphorus_data%sol_fop(:,:)
    !!     amount of phosphorus stored in the fresh (units: kg P/ha)
    !! @param[in,out] pesticide_data%sol_pst(:,:,1)
    !!     pesticide in first layer of soil organic (residue) pool0 (units: kg/ha)
    !! @param[in,out] plant_data%sol_rsd(:,:)
    !!     amount of organic matter in the soil classified as residue (units: kg/ha)
    !! @param[in,out] plant_data%wshd_yldn
    !!     amount of nitrogen removed from soil in watershed in the yield (units: kg N/ha)
    !! @param[in,out] plant_data%wshd_yldp
    !!     amount of phosphorus removed from soil in watershed in the yield (units: kg P/ha)
    !! @param[in] plant_data%wsyf(:)
    !!     Value of harvest index between 0 and HVSTI which represents the lowest value expected due
    !!     to water stress (units: (kg/ha)/(kg/ha))
    !! @param[in,out] plant_data%yldanu(:)
    !!     annual yield (dry weight) in the HRU (units: metric tons/ha)
    !! @param[in,out] plant_data%yldkg(:,:,:)
    !!     yield (dry weight) by crop type in the HRU (units: kg/ha)
    !! @param[out] plant_data%idorm(:)
    !!     dormancy status code: 0 land cover growing (not dormant) 1 land cover dormant
    !! @param[out] plant_data%igro(:)
    !!     land cover status code: 0 no land cover currently growing 1 land cover growing
    !! @param[out] plant_data%laiday(:)
    !!     leaf area index management_data%ncrops(:,:,:)| (units: m**2/m**2)
    !! @param[out] plant_data%phuacc(:)
    !!     fraction of plant heat units accumulated
    !! @param[out] plant_data%strsw(:)
    !!     fraction of potential plant growth achieved on the day where the reduction is caused by
    !!     water stress
    !! @param[out] plant_data%tnyld(:)
    !!     modifier for autofertilization target nitrogen content for plant (units: kg N/kg yield)
    !! @par Local definitions
    !! - j: HRU number
    !! - k: counter resnew | wur |
    !! - plant_data%yield: yield (dry weight) plant_data%yieldn | plant_data%yieldp | (units: kg)
    !! - yldpst: pesticide removed in yield (units: kg pst/ha)
    !! @par Called routines
    !! - Intrinsic: Exp, Max, Min
    !! - SWAT: curno
    !!

    ! Local variables
    integer(int64) :: l
    real(real64) :: ff1, ff2, orgc_f, rln, rlr, xx

    integer(int64) :: j, k

    ! Change per JGA 8/31/2011 gsm PUT YIELD IN modparm.f
    ! Real*8 :: wur, hiad1, yield, yieldn, yieldp, yldpst
    real(real64) :: wur, hiad1, yldpst
    real(real64) :: resnew, rtresnew

    ! By Zhang
    ! =============
    real(real64) :: blg1, blg2, blg3,  clg, sf
    real(real64) :: sol_min_n, resnew_n, resnew_ne
    real(real64) :: lmf, lsf, lslf, lsnf, lmnf
    orgc_f = 0.
    blg1 = 0.
    blg2 = 0.
    blg3 = 0.
    clg = 0.
    sf = 0.
    sol_min_n = 0.
    resnew = 0.
    resnew_n = 0.
    resnew_ne = 0.
    lmf = 0.
    lsf = 0.
    lslf = 0.
    lsnf = 0.
    lmnf = 0.
    ! By Zhang
    ! ==================

    j = indices_data%ihru

    ! Calculate modifier for autofertilization target nitrogen content
    plant_data%tnyld(j) = 0.
    plant_data%tnyld(j) = (1. - plant_data%rwt(j)) * plant_data%bio_ms(j) * plant_data%pltfr_n(j) * management_data%auto_eff(j)
    ! Tnyld(nro(j),icr(j)-1,j) = tnyld(nro(j),icr(j),j)
    ! Tnyld(nro(j),icr(j)+1,j) = tnyld(nro(j),icr(j),j)

    hiad1 = 0.
    if (plant_data%hi_targ(j) > 0.) then
      hiad1 = plant_data%hi_targ(j)
    else
      if (plant_data%plt_pet(j) < 10.) then
        wur = 100.
      else
        wur = 0.
        wur = 100. * plant_data%plt_et(j) / plant_data%plt_pet(j)
      end if
      hiad1 = (plant_data%hvstiadj(j) - plant_data%wsyf(plant_data%idplt(j))) * &
        (wur / (wur + exp(6.13 - .0883 * wur))) + &
        plant_data%wsyf(plant_data%idplt(j))

      if (hiad1 > plant_data%hvsti(plant_data%idplt(j))) then
        hiad1 = plant_data%hvsti(plant_data%idplt(j))
      end if
    end if

    ! Check if yield is from above or below ground
    plant_data%yield = 0.
    resnew = 0.
    rtresnew = 0.

    ! Stover fraction during harvkillop
    xx = plant_data%frac_harvk
    if (xx .lt. 1.e-6) then
      xx = plant_data%hi_ovr
    end if
    ! Stover fraction during harvkillop
    if (plant_data%hi_ovr > 1.e-6) then
      plant_data%yield = plant_data%bio_ms(j) * plant_data%hi_ovr
      resnew = plant_data%bio_ms(j) - plant_data%yield
    else
      if (plant_data%idc(plant_data%idplt(j)) == 7) then
        plant_data%yield = plant_data%bio_ms(j) * (1. - plant_data%bio_leaf(plant_data%idplt(j)))
        resnew = plant_data%bio_ms(j) - plant_data%yield
      else
        if (plant_data%hvsti(plant_data%idplt(j)) > 1.001) then
          plant_data%yield = plant_data%bio_ms(j) * (1. - 1. / (1. + hiad1))
          resnew = plant_data%bio_ms(j) / (1. + hiad1)
          resnew = resnew * (1. - xx)
        else
          plant_data%yield = (1. - plant_data%rwt(j)) * plant_data%bio_ms(j) * hiad1
          resnew = (1. - plant_data%rwt(j)) * (1. - hiad1) * plant_data%bio_ms(j)
          ! Remove stover during harvkillop
          resnew = resnew * (1. - xx)
          rtresnew = plant_data%rwt(j) * plant_data%bio_ms(j)
        end if
      end if
    end if

    if (plant_data%yield < 0.) plant_data%yield = 0.
    if (resnew < 0.) resnew = 0.
    if (rtresnew < 0.) rtresnew = 0.  ! Armen 19 May 2008
    ! I would avoid this check, it is
    ! Safer to know if variable is negative

    ! Add by zhang
    ! =================
    ! Use idplt(:,:,:) to calculate the crop type, then
    ! Decide which type of crop yield should be used.
    if (carbon_data%cswat == 2) then
      carbon_data%grainc_d(j) = carbon_data%grainc_d(j) + plant_data%yield * 0.42
      carbon_data%stoverc_d(j) = carbon_data%stoverc_d(j)+(plant_data%bio_ms(j)-plant_data%yield-rtresnew)*0.42*xx
      carbon_data%rsdc_d(j) = carbon_data%rsdc_d(j) + resnew * 0.42
      carbon_data%rsdc_d(j) = carbon_data%rsdc_d(j) + rtresnew * 0.42
    end if
    ! Add by zhang
    ! =================

    ! Calculate nutrients removed with yield
    plant_data%yieldn = 0.
    plant_data%yieldp = 0.
    plant_data%yieldn = plant_data%yield * plant_data%cnyld(plant_data%idplt(j))
    plant_data%yieldp = plant_data%yield * plant_data%cpyld(plant_data%idplt(j))
    plant_data%yieldn = min(plant_data%yieldn, 0.80 * plant_data%plantn(j))
    plant_data%yieldp = min(plant_data%yieldp, 0.80 * plant_data%plantp(j))

    ! Armen 19 May 2008 / 21 January 2008
    ! Fraction of roots in each layer
    call rootfr()

    ! Fraction of N, P in residue (ff1) or roots (ff2)
    ff1 = (1 - hiad1) / (1 - hiad1 + plant_data%rwt(j))
    ff2 = 1 - ff1

    ! Update residue, N, P on soil surface
    plant_data%sol_rsd(1, j) = resnew + plant_data%sol_rsd(1, j)
    nitrogen_data%sol_fon(1, j) = nitrogen_data%sol_fon(1, j) + ff1 * (plant_data%plantn(j) - plant_data%yieldn)
    phosphorus_data%sol_fop(1, j) = phosphorus_data%sol_fop(1, j) + ff1 * (plant_data%plantp(j) - plant_data%yieldp)
    plant_data%sol_rsd(1, j) = max(plant_data%sol_rsd(1, j), 0.)
    nitrogen_data%sol_fon(1, j) = max(nitrogen_data%sol_fon(1, j), 0.)
    phosphorus_data%sol_fop(1, j) = max(phosphorus_data%sol_fop(1, j), 0.)

    ! Insert new biomss by zhang
    ! =================================
    if (carbon_data%cswat == 2) then
      ! All the lignin from STD is assigned to LSL,
      ! Add STDL calculation
      !
      ! 52  BLG1 = LIGNIN FRACTION IN PLANT AT .5 MATURITY
      ! 53  BLG2 = LIGNIN FRACTION IN PLANT AT MATURITY
      ! CROPCOM.dat BLG1 = 0.01 BLG2 = 0.10
      ! SUBROUTINE ASCRV(X1,X2,X3,X4)
      ! EPIC0810
      ! THIS SUBPROGRAM COMPUTES S CURVE PARMS GIVEN 2 (X,Y) POINTS.
      ! USE PARM
      ! END

      blg1 = 0.01/0.10
      blg2 = 0.99
      blg3 = 0.10
      xx = log(0.5/blg1-0.5)
      blg2 = (xx -log(1./blg2-1.))/(1.-0.5)
      blg1 = xx + 0.5*blg2
      clg=blg3*plant_data%phuacc(j)/(plant_data%phuacc(j)+exp(blg1-blg2*plant_data%phuacc(j)))

      sf = 0.05

      ! Kg/ha
      sol_min_n = 0.
      sol_min_n = (nitrogen_data%sol_no3(1, j)+nitrogen_data%sol_nh3(1, j))

      resnew = resnew
      resnew_n = ff1 * (plant_data%plantn(j) - plant_data%yieldn)
      resnew_ne = resnew_n + sf * sol_min_n

      ! Not sure 1000 should be here or not!
      ! RLN is the ratio of lignin to nitrogen in the newly added residue
      rln = (resnew * clg/(resnew_n+1.e-5))
      rlr = min(.8, resnew * clg/(resnew+1.e-5))

      lmf = 0.85 - 0.018 * rln
      if (lmf <0.01) then
        lmf = 0.01
      else
        if (lmf >0.7) then
          lmf = 0.7
        end if
      end if

      lsf =  1 - lmf

      carbon_data%sol_lm(1, j) = carbon_data%sol_lm(1, j) + lmf * resnew
      carbon_data%sol_ls(1, j) = carbon_data%sol_ls(1, j) + lsf * resnew

      ! Here a simplified assumption of 0.5 LSL

      carbon_data%sol_lsl(1, j) = carbon_data%sol_lsl(1, j) + rlr*resnew
      carbon_data%sol_lsc(1, j) = carbon_data%sol_lsc(1, j) + 0.42*lsf * resnew

      carbon_data%sol_lslc(1, j) = carbon_data%sol_lslc(1, j) + rlr*0.42*resnew
      carbon_data%sol_lslnc(1, j) = carbon_data%sol_lsc(1, j) - carbon_data%sol_lslc(1, j)


      if (resnew_n >= (0.42 * lsf * resnew /150)) then
        carbon_data%sol_lsn(1, j) = carbon_data%sol_lsn(1, j) + 0.42 * lsf * resnew / 150
        carbon_data%sol_lmn(1, j) = carbon_data%sol_lmn(1, j) + resnew_n - &
          (0.42 * lsf * resnew / 150) + 1.e-25
      else
        carbon_data%sol_lsn(1, j) = carbon_data%sol_lsn(1, j) + resnew_n
        carbon_data%sol_lmn(1, j) = carbon_data%sol_lmn(1, j) + 1.e-25
      end if


      carbon_data%sol_lmc(1, j) = carbon_data%sol_lmc(1, j) + 0.42 * lmf * resnew

      ! Update no3 and nh3 in soil
      nitrogen_data%sol_no3(1, j) = nitrogen_data%sol_no3(1, j) * (1-sf)
      nitrogen_data%sol_nh3(1, j) = nitrogen_data%sol_nh3(1, j) * (1-sf)
    end if
    ! Insert new biomss by zhang
    ! ===============================

    ! Allocate dead roots, N, P to soil layers
    do l=1, soil_data%sol_nly(j)
      plant_data%sol_rsd(l, j) = plant_data%sol_rsd(l, j) + plant_data%rtfr(l) *rtresnew
      nitrogen_data%sol_fon(l, j) = nitrogen_data%sol_fon(l, j) + plant_data%rtfr(l) *ff2 * (plant_data%plantn(j) - plant_data%yieldn)
      phosphorus_data%sol_fop(l, j) = phosphorus_data%sol_fop(l, j) + plant_data%rtfr(l) *ff2 * (plant_data%plantp(j) - plant_data%yieldp)

      ! Insert new biomss by zhang
      ! ==============================
      if (carbon_data%cswat == 2) then
        ! All the lignin from STD is assigned to LSL,
        ! Add STDL calculation
        !
        ! 52  BLG1 = LIGNIN FRACTION IN PLANT AT .5 MATURITY
        ! 53  BLG2 = LIGNIN FRACTION IN PLANT AT MATURITY
        ! CROPCOM.dat BLG1 = 0.01 BLG2 = 0.10
        ! SUBROUTINE ASCRV(X1,X2,X3,X4)
        ! EPIC0810
        ! THIS SUBPROGRAM COMPUTES S CURVE PARMS GIVEN 2 (X,Y) POINTS.
        ! USE PARM
        ! END

        blg1 = 0.01/0.10
        blg2 = 0.99
        blg3 = 0.10
        xx = log(0.5/blg1-0.5)
        blg2 = (xx -log(1./blg2-1.))/(1.-0.5)
        blg1 = xx + 0.5*blg2
        clg=blg3*plant_data%phuacc(j)/(plant_data%phuacc(j)+exp(blg1-blg2*plant_data%phuacc(j)))

        if (l == 1) then
          sf = 0.05
        else
          sf = 0.1
        end if

        ! Kg/ha
        sol_min_n = 0.
        sol_min_n = (nitrogen_data%sol_no3(l, j)+nitrogen_data%sol_nh3(l, j))

        resnew = plant_data%rtfr(l) *rtresnew
        resnew_n = plant_data%rtfr(l) *ff2 * (plant_data%plantn(j) - plant_data%yieldn)
        resnew_ne = resnew_n + sf * sol_min_n
        ! Not sure 1000 should be here or not!
        rln = (resnew * clg/(resnew_n+1.e-5))
        rlr = min(.8, resnew * clg/1000/(resnew/1000+1.e-5))

        lmf = 0.85 - 0.018 * rln
        if (lmf <0.01) then
          lmf = 0.01
        else
          if (lmf >0.7) then
            lmf = 0.7
          end if
        end if

        lsf =  1 - lmf

        carbon_data%sol_lm(l, j) = carbon_data%sol_lm(l, j) + lmf * resnew
        carbon_data%sol_ls(l, j) = carbon_data%sol_ls(l, j) + lsf * resnew

        ! Here a simplified assumption of 0.5 LSL
        lslf = 0.0
        lslf = clg

        carbon_data%sol_lsl(l, j) = carbon_data%sol_lsl(l, j) + rlr* lsf * resnew
        carbon_data%sol_lsc(l, j) = carbon_data%sol_lsc(l, j) + 0.42*lsf * resnew

        carbon_data%sol_lslc(l, j) = carbon_data%sol_lslc(l, j) + rlr*0.42*lsf * resnew
        carbon_data%sol_lslnc(l, j) = carbon_data%sol_lsc(l, j) - carbon_data%sol_lslc(l, j)


        if (resnew_ne >= (0.42 * lsf * resnew /150)) then
          carbon_data%sol_lsn(l, j) = carbon_data%sol_lsn(l, j) + 0.42 * lsf * resnew / 150
          carbon_data%sol_lmn(l, j) = carbon_data%sol_lmn(l, j) + resnew_ne - &
            (0.42 * lsf * resnew / 150) + 1.e-25
        else
          carbon_data%sol_lsn(l, j) = carbon_data%sol_lsn(l, j) + resnew_ne
          carbon_data%sol_lmn(l, j) = carbon_data%sol_lmn(l, j) + 1.e-25
        end if


        carbon_data%sol_lmc(l, j) = carbon_data%sol_lmc(l, j) + 0.42 * lmf * resnew

        ! Update no3 and nh3 in soil
        nitrogen_data%sol_no3(l, j) = nitrogen_data%sol_no3(l, j) * (1-sf)
        nitrogen_data%sol_nh3(l, j) = nitrogen_data%sol_nh3(l, j) * (1-sf)
      end if
      ! Insert new biomss by zhang
      ! ===============================

    end do

    ! Adjust foliar pesticide for plant removal
    if (pesticide_data%hrupest(j) == 1) then
      do k = 1, topology_data%npmx
        ! Calculate amount of pesticide removed with yield
        yldpst = 0.
        if (plant_data%hvsti(plant_data%idplt(j)) > 1.001) then
          yldpst = pesticide_data%plt_pst(k, j)
          pesticide_data%plt_pst(k, j) = 0.
        else
          yldpst = hiad1 * pesticide_data%plt_pst(k, j)
          pesticide_data%plt_pst(k, j) = pesticide_data%plt_pst(k, j) - yldpst
          if (pesticide_data%plt_pst(k, j) < 0.) pesticide_data%plt_pst(k, j) = 0.
        end if
        ! Add pesticide in residue to soil surface
        pesticide_data%sol_pst(k, j, 1) = pesticide_data%sol_pst(k, j, 1) + pesticide_data%plt_pst(k, j)
        pesticide_data%plt_pst(k, j) = 0.
      end do
    end if

    ! Summary calculations
    if (indices_data%curyr > control_data%nyskip) then
      plant_data%wshd_yldn = plant_data%wshd_yldn + plant_data%yieldn * topology_data%hru_dafr(j)
      plant_data%wshd_yldp = plant_data%wshd_yldp + plant_data%yieldp * topology_data%hru_dafr(j)
      plant_data%yldkg(management_data%icr(j), j) = plant_data%yldkg(management_data%icr(j), j) + plant_data%yield
      plant_data%bio_hv(management_data%icr(j), j) = plant_data%bio_ms(j) + plant_data%bio_hv(management_data%icr(j), j)
      plant_data%yldanu(j) = plant_data%yldanu(j) + plant_data%yield / 1000.
      plant_data%bio_yrms(j) = plant_data%bio_yrms(j) + plant_data%bio_ms(j) / 1000.
      management_data%ncrops(management_data%icr(j), j) = management_data%ncrops(management_data%icr(j), j) + 1
    end if

    ! Update curve number
    if (plant_data%cnop > 0.) &
      call curno(plant_data%cnop, j)

    ! Reset variables
    plant_data%igro(j) = 0
    plant_data%idorm(j) = 0
    plant_data%bio_ms(j) = 0.
    plant_data%rwt(j) = 0.
    plant_data%plantn(j) = 0.
    plant_data%plantp(j) = 0.
    plant_data%strsw(j) = 1.
    plant_data%laiday(j) = 0.
    plant_data%hvstiadj(j) = 0.
    plant_data%rtfr = 0.  ! Resetting root fraction per layer array to 0

    return
  end subroutine harvkillop
end module swat_harvkillop_kernel
