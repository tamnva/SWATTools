module swat_harvestop_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: carbon_data, control_data, indices_data, management_data, nitrogen_data, &
    & pesticide_data, phosphorus_data, plant_data, soil_data, topology_data
  implicit none
  private
  public :: harvestop
contains

  subroutine harvestop

    !> @brief This subroutine performs the harvest operation (no kill)
    !!
    !! @param[in] management_data%auto_eff(:)
    !!     fertilizer application efficiency calculated as the amount of N applied divided by the
    !!     amount of N removed at harvest
    !! @param[in,out] plant_data%bio_hv(:,:,:)
    !!     harvested biomass (dry weight) (units: kg/ha)
    !! @param[in,out] plant_data%bio_ms(:)
    !!     land cover/crop biomass (dry weight) (units: kg/ha)
    !! @param[in,out] plant_data%bio_yrms(:)
    !!     annual biomass (dry weight) in the HRU (units: metric tons/ha)
    !! @param[in] plant_data%cnyld(:)
    !!     fraction of nitrogen in yield (units: kg N/kg yield)
    !! @param[in] plant_data%cpyld(:)
    !!     fraction of phosphorus in yield (units: kg P/kg yield)
    !! @param[in] indices_data%curyr
    !!     current year in simulation
    !! @param[in] plant_data%harveff
    !!     harvest efficiency: fraction of harvested yield that is removed from HRU; the remainder
    !!     becomes residue on the soil surface
    !! @param[in] plant_data%hi_ovr
    !!     harvest index target specified at harvest (units: (kg/ha)/(kg/ha))
    !! @param[in] topology_data%hru_dafr(:)
    !!     fraction of watershed area in HRU (units: km2/km2)
    !! @param[in] pesticide_data%hrupest(:)
    !!     pesticide use flag: 0: no pesticides used in HRU 1: pesticides used in HRU
    !! @param[in] plant_data%hvsti(:)
    !!     harvest index: crop yield/aboveground biomass (units: (kg/ha)/(kg/ha))
    !! @param[in] plant_data%hvstiadj(:)
    !!     optimal harvest index for specific time during growing season (units: (kg/ha)/(kg/ha))
    !! @param[in] management_data%icr(:)
    !!     sequence number of crop grown within the current year
    !! @param[in] plant_data%idc(:)
    !!     crop/landcover category: 1 warm season annual legume 2 cold season annual legume 3
    !!     perennial legume 4 warm season annual 5 cold season annual 6 perennial 7 trees
    !! @param[in] plant_data%idplt(:)
    !!     land cover code from crop.dat
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in,out] plant_data%laiday(:)
    !!     leaf area index
    !! @param[in] management_data%ncut(:)
    !!     sequence number of harvest operation within a year
    !! @param[in] topology_data%npmx
    !!     number of different pesticides used in the simulation
    !! @param[in] management_data%nro(:)
    !!     sequence number of year in rotation
    !! @param[in] control_data%nyskip
    !!     number of years output is not printed/ summarized
    !! @param[in,out] plant_data%phuacc(:)
    !!     fraction of plant heat units accumulated
    !! @param[in,out] plant_data%plantn(:)
    !!     amount of nitrogen in plant biomass (units: kg N/ha)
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
    !! @param[in] plant_data%pltfr_p(:)
    !!     fraction of plant biomass that is phosphorus
    !! @param[in] plant_data%rwt(:)
    !!     fraction of total plant biomass that is in roots
    !! @param[in,out] nitrogen_data%sol_fon(:,:)
    !!     amount of nitrogen stored in the fresh organic (residue) pool (units: kg N/ha)
    !! @param[in,out] phosphorus_data%sol_fop(:,:)
    !!     amount of phosphorus stored in the fresh organic (residue) pool (units: kg P/ha)
    !! @param[in,out] pesticide_data%sol_pst(:,:,1)
    !!     pesticide in first layer of soil (units: kg/ha)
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
    !! @param[out] rsr1c(:)
    !!     initial root to shoot ratio at beg of growing season
    !! @param[out] rsr2c(:)
    !!     root to shoot ratio at end of growing season
    !! @param[out] plant_data%tnyld(:)
    !!     modifier for autofertilization target nitrogen content for plant (units: kg N/kg yield)
    !! @par Local definitions
    !! - clip: yield lost during harvesting (units: kg/ha)
    !! - clipn: nitrogen in clippings (units: kg N/ha)
    !! - clipp: phosphorus in clippings (units: kg P/ha)
    !! - clippst: pesticide in clippings (units: kg pst/ha)
    !! - hiad1: actual harvest index (adj for water/growth)
    !! - j: HRU number
    !! - k: counter
    !! - wur: water deficiency factor
    !! - plant_data%yield: yield (dry weight) (units: kg)
    !! - plant_data%yieldn: nitrogen removed in yield (units: kg N/ha)
    !! - plant_data%yieldp: phosphorus removed in yield (units: kg P/ha)
    !! - yldpst: pesticide removed in yield xx | (units: kg pst/ha)
    !! @par Called routines
    !! - Intrinsic: Exp, Min
    !!
    ! Local variables
    integer(int64) :: l
    real(real64) :: clipbms, clipnbms, clippbms, ff3, orgc_f, rtresn, ssabg, ssb, ssn, ssp, ssr, xx
    real(real64) :: yieldnbms, yieldpbms

    integer(int64) :: j, k

    ! Change per JGA 8/31/2011 gsm PUT YIELD IN modparm.f
    ! Real*8 :: hiad1, wur, yield, clip, yieldn, yieldp, clipn, clipp
    real(real64) :: hiad1, wur, clip, clipn, clipp
    real(real64) :: yldpst, clippst, rtresnew
    real(real64) :: clipgrn, cliptbr, clipngrn, clippgrn, yieldngrn
    real(real64) :: yieldntbr, yieldnrsd, yieldpgrn, yieldptbr, yieldprsd
    real(real64) :: clipntbr, clipptbr, rtresp

    ! Add by zhang
    ! ===================
    real(real64) :: blg1, blg2, blg3,  clg, sf
    real(real64) :: sol_min_n, resnew, resnew_n, resnew_ne
    real(real64) :: lmf, lsf, lslf, lsnf, lmnf
    real(real64) :: rln, rlr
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
    clipbms = 0.
    clipnbms = 0.
    clippbms = 0.
    yieldnbms = 0.
    yieldpbms = 0.

    rln = 0.
    rlr = 0.
    clipgrn = 0.; cliptbr = 0.; clipngrn = 0.; clippgrn = 0.
    yieldngrn = 0.; yieldntbr = 0.; yieldnrsd = 0.; yieldpgrn = 0.
    yieldptbr = 0.; yieldprsd = 0.; clipntbr = 0.; clipptbr = 0.
    rtresnew = 0.; rtresn = 0.; rtresp = 0.

    ! Add by zhang
    ! ===================

    j = indices_data%ihru

    plant_data%yieldgrn = 0.
    plant_data%yieldbms = 0.
    plant_data%yieldtbr = 0.
    plant_data%yieldrsd = 0.

    ssb = plant_data%bio_ms(j)  ! Armen 16 Jan 2009 storing info
    ssabg = plant_data%bio_ms(j) * (1.- plant_data%rwt(j))  ! Armen 16 Jan 2009 storing info
    ssr = ssb * plant_data%rwt(j)  ! Armen 16 Jan 2009 storing info
    ssn = plant_data%plantn(j)  ! Armen 20 May 2006 storing info
    ssp = plant_data%plantp(j)  ! Armen 20 May 2006 storing info

    ! Calculate modifier for autofertilization target nitrogen content
    plant_data%tnyld(j) = (1. - plant_data%rwt(j)) * plant_data%bio_ms(j) * plant_data%pltfr_n(j) * management_data%auto_eff(j)

    ! Compute grain yield
    hiad1 = 0.
    if (plant_data%plt_pet(j) < 10.) then
      wur = 100.
    else
      wur = 100. * plant_data%plt_et(j) / plant_data%plt_pet(j)
    end if
    hiad1 = (plant_data%hvstiadj(j) - plant_data%wsyf(plant_data%idplt(j))) * &
      (wur / (wur + exp(6.13 - .0883 * wur))) + plant_data%wsyf(plant_data%idplt(j))
    if (hiad1 > plant_data%hvsti(plant_data%idplt(j))) then
      hiad1 = plant_data%hvsti(plant_data%idplt(j))
    end if

    ! Check if yield is from above or below ground
    if (plant_data%hvsti(plant_data%idplt(j)) > 1.001) then
      ! Compute tuber yields
      ! Plant_data%yieldtbr = bio_ms(j) * (1. - 1. / (1. + hiad1))
      ! Determine clippings (biomass left behind) and update yield
      plant_data%yieldtbr = plant_data%bio_ms(j) * (1. - 1. / (1. + hiad1)) * plant_data%harveff  ! Corrected by cibin Nov/2013
      cliptbr = plant_data%bio_ms(j) * (1. - 1. / (1. + hiad1)) * (1. - plant_data%harveff)  ! Corrected by cibin Nov/2013
      plant_data%bio_ms(j) = plant_data%bio_ms(j) - plant_data%yieldtbr - cliptbr
      ! Calculate nutrients removed with yield
      yieldntbr = plant_data%yieldtbr * plant_data%cnyld(plant_data%idplt(j))
      yieldptbr = plant_data%yieldtbr * plant_data%cpyld(plant_data%idplt(j))
      yieldntbr = min(yieldntbr, 0.80 * plant_data%plantn(j))
      yieldptbr = min(yieldptbr, 0.80 * plant_data%plantp(j))
      clipntbr = cliptbr * plant_data%pltfr_n(j)
      clipptbr = cliptbr * plant_data%pltfr_p(j)
      clipntbr = min(clipntbr, plant_data%plantn(j) - yieldntbr)
      clipptbr = min(clipptbr, plant_data%plantp(j) - yieldptbr)
      plant_data%plantn(j) = plant_data%plantn(j) - yieldntbr - clipntbr
      plant_data%plantp(j) = plant_data%plantp(j) - yieldptbr - clipptbr
    end if

    if (plant_data%hi_bms > 0.) then  ! Compute biomass yield !! corrected by cibin Nov/2013
      plant_data%yieldbms = plant_data%hi_bms * (1.-plant_data%rwt(j)) * plant_data%bio_ms(j)*plant_data%harveff
      clipbms = plant_data%hi_bms * (1.-plant_data%rwt(j)) * plant_data%bio_ms(j) * (1. - plant_data%harveff)
      plant_data%bio_ms(j) = plant_data%bio_ms(j) - plant_data%yieldbms - clipbms  ! Corrected by Jaehak Jeong sep. 2013
      ! Calculate nutrients removed with yield
      yieldnbms = plant_data%yieldbms * plant_data%cnyld(plant_data%idplt(j))  ! Corrected by cibin Nov/2013
      yieldpbms = plant_data%yieldbms * plant_data%cpyld(plant_data%idplt(j))
      yieldnbms = min(yieldnbms, 0.80 * plant_data%plantn(j))
      yieldpbms = min(yieldpbms, 0.80 * plant_data%plantp(j))
      ! Calculate nutrients removed with clippings
      clipnbms = clipbms * plant_data%cnyld(plant_data%idplt(j))  ! Corrected by cibin Nov/2013
      clippbms = clipbms * plant_data%cpyld(plant_data%idplt(j))
      clipnbms = min(clipnbms, plant_data%plantn(j) - yieldnbms)
      clippbms = min(clippbms, plant_data%plantp(j) - yieldpbms)
      plant_data%plantn(j) = plant_data%plantn(j) - yieldnbms - clipnbms
      plant_data%plantp(j) = plant_data%plantp(j) - yieldpbms - clippbms
    else
      ! Compute grain yields
      plant_data%yieldgrn = (1.-plant_data%rwt(j)) * plant_data%bio_ms(j) * hiad1* plant_data%harveff
      ! Determine clippings (biomass left behind) and update yield

      clipgrn = (1.-plant_data%rwt(j)) * plant_data%bio_ms(j) * hiad1 * (1. - plant_data%harveff)
      plant_data%bio_ms(j) = plant_data%bio_ms(j) - plant_data%yieldgrn - clipgrn
      ! Calculate nutrients removed with yield
      yieldngrn = plant_data%yieldgrn * plant_data%cnyld(plant_data%idplt(j))
      yieldpgrn = plant_data%yieldgrn * plant_data%cpyld(plant_data%idplt(j))
      yieldngrn = min(yieldngrn, 0.80 * plant_data%plantn(j))
      yieldpgrn = min(yieldpgrn, 0.80 * plant_data%plantp(j))
      ! Calculate nutrients removed with clippings
      clipngrn = clipgrn * plant_data%cnyld(plant_data%idplt(j))
      clippgrn = clipgrn * plant_data%cpyld(plant_data%idplt(j))
      clipngrn = min(clipngrn, plant_data%plantn(j) - yieldngrn)
      clippgrn = min(clippgrn, plant_data%plantp(j) - yieldpgrn)
      plant_data%plantn(j) = plant_data%plantn(j) - yieldngrn - clipngrn
      plant_data%plantp(j) = plant_data%plantp(j) - yieldpgrn - clippgrn
    end if

    ! Add clippings to residue and organic n and p
    plant_data%sol_rsd(1, j) = plant_data%sol_rsd(1, j) + clipgrn + clipbms + cliptbr
    nitrogen_data%sol_fon(1, j) = nitrogen_data%sol_fon(1, j) + clipngrn + clipnbms + cliptbr
    phosphorus_data%sol_fop(1, j) = phosphorus_data%sol_fop(1, j) + clippgrn + clippbms + cliptbr

    ! Compute residue yield
    if (plant_data%hi_rsd > 0.) then
      plant_data%yieldrsd = plant_data%hi_rsd * plant_data%sol_rsd(1, j)
      yieldnrsd = plant_data%hi_rsd * nitrogen_data%sol_fon(1, j)
      yieldprsd = plant_data%hi_rsd * phosphorus_data%sol_fop(1, j)
      plant_data%sol_rsd(1, j) = plant_data%sol_rsd(1, j) - plant_data%yieldrsd
      nitrogen_data%sol_fon(1, j) = nitrogen_data%sol_fon(1, j) - yieldnrsd
      phosphorus_data%sol_fop(1, j) = phosphorus_data%sol_fop(1, j) - yieldprsd
    end if

    plant_data%yield = plant_data%yieldgrn + plant_data%yieldbms + plant_data%yieldtbr + plant_data%yieldrsd
    plant_data%yieldn = yieldngrn + yieldnbms + yieldntbr + yieldnrsd
    plant_data%yieldp = yieldpgrn + yieldpbms + yieldptbr + yieldprsd
    clip= clipgrn + clipbms + cliptbr  ! Cibin nov 2013
    clipn = clipngrn + clipnbms + clipntbr  ! Cibin nov 2013
    clipp = clippgrn + clippbms + clipptbr  ! Cibin nov 2013

    ! Add by zhang
    ! =====================
    ! Use idplt(:,:,:) to calculate the crop type, then
    ! Decide which type of crop yield should be used.
    if (carbon_data%cswat == 2) then
      carbon_data%grainc_d(j) = carbon_data%grainc_d(j)+ plant_data%yield * 0.42
      carbon_data%rsdc_d(j) = carbon_data%rsdc_d(j)+(clip+plant_data%yield) * 0.42
    end if
    ! Add by zhang
    ! =====================

    ! Insert new biomss by zhang
    ! ===============================
    if (carbon_data%cswat == 2) then
      blg1 = 0.01/0.10  ! BLG1/BLG2
      blg2 = 0.99
      blg3 = 0.10  ! BLG2
      xx = log(0.5/blg1-0.5)
      blg2 = (xx -log(1./blg2-1.))/(1.-0.5)
      blg1 = xx + 0.5*blg2
      clg=blg3*plant_data%phuacc(j)/(plant_data%phuacc(j)+ exp(blg1-blg2*plant_data%phuacc(j)))
      sf = 0.05
      ! Kg/ha
      sol_min_n = 0.
      sol_min_n = (nitrogen_data%sol_no3(1, j)+nitrogen_data%sol_nh3(1, j))
      resnew = clip
      resnew_n = clipn
      resnew_ne = resnew_n + sf * sol_min_n
      ! Not sure 1000 should be here or not!
      rln = (resnew * clg/(resnew_n+1.e-5))
      ! RLR is the fraction of lignin in the added residue
      rlr = min(.8, resnew * clg/1000/(resnew/1000+1.e-5))
      ! In most cases, lignin content in residue should be less than 30%
      ! Therefore, RLR is expected to be less than 0.3
      ! In the future, we may want to add a check make sure LMF is less than 1.0 - RLR.
      ! This would help to avoid sol_LS becoming less than sol_LSL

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

      ! In Jimmy's code, lignin added to sol_LSL is calculated as RLR*LSF*resnew
      ! However, I think we should use RLR*resnew; Confirmed with Jimmy
      carbon_data%sol_lsl(1, j) = carbon_data%sol_lsl(1, j) + rlr*resnew
      carbon_data%sol_lsc(1, j) = carbon_data%sol_lsc(1, j) + 0.42*lsf * resnew
      ! In allignment with the sol_LSL calculation, sol_LSLC is also changed
      carbon_data%sol_lslc(1, j) = carbon_data%sol_lslc(1, j) + rlr*0.42+resnew
      carbon_data%sol_lslnc(1, j) = carbon_data%sol_lsc(1, j) - carbon_data%sol_lslc(1, j)

      if (resnew_ne >= (0.42 * lsf * resnew /150)) then
        carbon_data%sol_lsn(1, j) = carbon_data%sol_lsn(1, j) + 0.42 * lsf * resnew / 150
        carbon_data%sol_lmn(1, j) = carbon_data%sol_lmn(1, j) + resnew_ne - &
          (0.42 * lsf * resnew / 150) + 1.e-25
      else
        carbon_data%sol_lsn(1, j) = carbon_data%sol_lsn(1, j) + resnew_ne
        carbon_data%sol_lmn(1, j) = carbon_data%sol_lmn(1, j) + 1.e-25
      end if
      carbon_data%sol_lmc(1, j) = carbon_data%sol_lmc(1, j) + 0.42 * lmf * resnew
      ! Update no3 and nh3 in soil
      nitrogen_data%sol_no3(1, j) = nitrogen_data%sol_no3(1, j) * (1-sf)
      nitrogen_data%sol_nh3(1, j) = nitrogen_data%sol_nh3(1, j) * (1-sf)
    end if
    ! Insert new biomss by zhang
    ! =============================

    ! Calculation for dead roots allocations, resetting phenology, updating other pools
    if (ssabg > 1.e-6) then
      ff3 = (plant_data%yield + clip) / ssabg  ! Armen 20 May 2008 and 16 Jan 2009
    else
      ff3 = 1.
    end if
    if (ff3 > 1.0) ff3 = 1.0

    ! Reset leaf area index and fraction of growing season
    if (ssb > 0.001) then
      plant_data%laiday(j) = plant_data%laiday(j) * (1. - ff3)
      if (plant_data%laiday(j) < plant_data%alai_min(plant_data%idplt(j))) then  ! Sue
        plant_data%laiday(j) = plant_data%alai_min(plant_data%idplt(j))
      end if
      plant_data%phuacc(j) = plant_data%phuacc(j) * (1. - ff3)
      plant_data%rwt(j) = .4 - .2 * plant_data%phuacc(j)
    else
      plant_data%bio_ms(j) = 0.
      plant_data%laiday(j) = 0.
      plant_data%phuacc(j) = 0.
    end if

    ! Allocate roots, N, and P to soil pools	! Armen 20 May 2008
    do l=1, soil_data%sol_nly(j)
      plant_data%sol_rsd(l, j) = plant_data%sol_rsd(l, j) + plant_data%rtfr(l) * rtresnew
      nitrogen_data%sol_fon(l, j) = nitrogen_data%sol_fon(l, j) + plant_data%rtfr(l) * rtresn
      phosphorus_data%sol_fop(l, j) = phosphorus_data%sol_fop(l, j) + plant_data%rtfr(l) * rtresp

      ! Insert new biomss by zhang
      ! =============================
      if (carbon_data%cswat == 2) then
        carbon_data%rsdc_d(j) = carbon_data%rsdc_d(j)+plant_data%rtfr(l) * rtresnew * 0.42
        blg3 = 0.10
        blg1 = 0.01/0.10
        blg2 = 0.99

        xx = log(0.5/blg1-0.5)
        blg2 = (xx -log(1./blg2-1.))/(1.-0.5)
        blg1 = xx + 0.5*blg2
        clg=blg3*plant_data%phuacc(j)/(plant_data%phuacc(j)+ exp(blg1-blg2*plant_data%phuacc(j)))
        ! Kg/ha
        sol_min_n = 0.
        sol_min_n = (nitrogen_data%sol_no3(l, j)+nitrogen_data%sol_nh3(l, j))

        resnew = plant_data%rtfr(l) * rtresnew
        resnew_n = plant_data%rtfr(l) * rtresn
        resnew_ne = resnew_n + sf * sol_min_n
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
        lslf = clg
        carbon_data%sol_lsl(l, j) = carbon_data%sol_lsl(l, j) + rlr* lsf * resnew
        carbon_data%sol_lsc(l, j) = carbon_data%sol_lsc(l, j) + 0.42*lsf * resnew
        carbon_data%sol_lslc(l, j) = carbon_data%sol_lslc(l, j) + rlr*0.42*lsf * resnew
        carbon_data%sol_lslnc(l, j) = carbon_data%sol_lsc(l, j) - carbon_data%sol_lslc(1, j)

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
        nitrogen_data%sol_no3(1, j) = nitrogen_data%sol_no3(1, j) * (1-sf)
        nitrogen_data%sol_nh3(1, j) = nitrogen_data%sol_nh3(1, j) * (1-sf)
      end if
      ! Insert new biomss by zhang
      ! =============================
    end do

    plant_data%rtfr = 0.

    ! Adjust foliar pesticide for plant removal
    if (pesticide_data%hrupest(j) == 1) then
      do k = 1, topology_data%npmx
        ! Calculate amount of pesticide removed with yield and clippings
        yldpst = 0.
        clippst = 0.
        if (plant_data%hvsti(plant_data%idplt(j)) > 1.001) then
          yldpst = pesticide_data%plt_pst(k, j)
          pesticide_data%plt_pst(k, j) = 0.
        else
          yldpst = hiad1 * pesticide_data%plt_pst(k, j)
          pesticide_data%plt_pst(k, j) = pesticide_data%plt_pst(k, j) - yldpst
          if (pesticide_data%plt_pst(k, j) < 0.) pesticide_data%plt_pst(k, j) = 0.
        end if
        clippst = yldpst * (1. - plant_data%harveff)
        if (clippst < 0.) clippst = 0.
        ! Add pesticide in clippings to soil surface
        pesticide_data%sol_pst(k, j, 1) = pesticide_data%sol_pst(k, j, 1) + clippst
      end do
    end if

    ! Summary calculations
    if (indices_data%curyr > control_data%nyskip) then
      plant_data%wshd_yldn = plant_data%wshd_yldn + plant_data%yieldn * topology_data%hru_dafr(j)
      plant_data%wshd_yldp = plant_data%wshd_yldp + plant_data%yieldp * topology_data%hru_dafr(j)
      plant_data%yldkg(management_data%icr(j), j) = plant_data%yldkg(management_data%icr(j), j) + plant_data%yield
      plant_data%yldanu(j) = plant_data%yldanu(j) + plant_data%yield  / 1000.
      management_data%ncrops(management_data%icr(j), j) = management_data%ncrops(management_data%icr(j), j) + 1  ! Nubz

      plant_data%bio_hv(management_data%icr(j), j) = (plant_data%yield + clip + rtresnew) + &
        plant_data%bio_hv(management_data%icr(j), j)  ! Jeff, is this the intention
      plant_data%bio_yrms(j) = plant_data%bio_yrms(j) + (plant_data%yield + clip + rtresnew) / 1000.  ! Jeff, is this the intention
    end if

    management_data%ncut(j) = management_data%ncut(j) + 1

    return
  end subroutine harvestop
end module swat_harvestop_kernel
