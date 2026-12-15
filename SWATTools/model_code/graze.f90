module swat_graze_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: bacteria_data, carbon_data, control_data, indices_data, management_data, &
    & nitrogen_data, phosphorus_data, plant_data, topology_data
  implicit none
  private
  public :: graze
contains

  subroutine graze

    !> @brief This subroutine simulates biomass lost to grazing
    !!
    !! @param[in] bacteria_data%bactkddb(:)
    !!     bacteria partition coefficient: 1: all bacteria in solution 0: all bacteria sorbed to
    !!     soil particles
    !! @param[in,out] bacteria_data%bactlp_plt(:)
    !!     less persistent bacteria on foliage (units: # cfu/m^2)
    !! @param[in] bacteria_data%bactlpdb(:)
    !!     concentration of less persistent bacteria in manure(fertilizer) (units: # cfu/g)
    !! @param[in,out] bacteria_data%bactlpq(:)
    !!     less persistent bacteria in soil solution (units: # cfu/m^2)
    !! @param[in,out] bacteria_data%bactlps(:)
    !!     less persistent bacteria attached to soil particles (units: # cfu/m^2)
    !! @param[in,out] bacteria_data%bactp_plt(:)
    !!     persistent bacteria on foliage (units: # cfu/m^2)
    !! @param[in] bacteria_data%bactpdb(:)
    !!     concentration of persistent bacteria in manure(fertilizer) (units: # cfu/g)
    !! @param[in,out] bacteria_data%bactpq(:)
    !!     persistent bacteria in soil solution (units: # cfu/m^2)
    !! @param[in,out] bacteria_data%bactps(:)
    !!     persistent bacteria attached to soil particles (units: # cfu/m^2)
    !! @param[in] plant_data%bio_min(:)
    !!     minimum plant biomass for grazing (units: kg/ha)
    !! @param[in,out] plant_data%bio_ms(:)
    !!     land cover/crop biomass (dry weight) (units: kg/ha)
    !! @param[in] plant_data%bio_eat(:)
    !!     dry weight of biomass removed by grazing daily (units: (kg/ha)/day)
    !! @param[in] plant_data%bio_trmp(:)
    !!     dry weight of biomass removed by trampling daily (units: (kg/ha)/day)
    !! @param[in] indices_data%curyr
    !!     current year of simulation
    !! @param[in] nitrogen_data%fminn(:)
    !!     fraction of mineral N (NO3 + NH3) in fertilizer/manure (units: kg minN/kg frt)
    !! @param[in] phosphorus_data%fminp(:)
    !!     fraction of mineral P in fertilizer/manure (units: kg minP/kg frt)
    !! @param[in] nitrogen_data%fnh3n(:)
    !!     fraction of NH3-N in mineral N in fertilizer/manure (units: kg NH3-N/kg minN)
    !! @param[in] nitrogen_data%forgn(:)
    !!     fraction of organic N in fertilizer/manure (units: kg orgN/kg frt)
    !! @param[in] phosphorus_data%forgp(:)
    !!     fraction of organic P in fertilizer/manure (units: kg orgP/kg frt)
    !! @param[in,out] nitrogen_data%grazn
    !!     total amount of nitrogen applied to soil during grazing in HRU on day (units: kg N/ha)
    !! @param[in,out] phosphorus_data%grazp
    !!     total amount of phosphorus applied to soil during grazing in HRU on day (units: kg P/ha)
    !! @param[in] topology_data%hru_dafr(:)
    !!     fraction of watershed area in HRU (units: km**2/km**2)
    !! @param[in] management_data%icr(:)
    !!     sequence number of crop grown within the current year
    !! @param[in] control_data%iida
    !!     day being simulated (current julian day (units: julian date)
    !! @param[in] management_data%manure_id(:)
    !!     manure (fertilizer) identification number from fert.dat
    !! @param[in,out] management_data%igrz(:)
    !!     grazing flag for HRU: 0 HRU currently not grazed 1 HRU currently grazed
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in,out] plant_data%laiday(:)
    !!     leaf area index (units: m**2/m**2)
    !! @param[in] management_data%grz_days(:)
    !!     number of days grazing will be simulated
    !! @param[in,out] management_data%ngr(:)
    !!     sequence number of grazing operation within the year
    !! @param[in] management_data%nro(:)
    !!     sequence number of year in rotation
    !! @param[in] control_data%nyskip
    !!     number of years to skip output summarization and printing
    !! @param[in,out] plant_data%phuacc(:)
    !!     fraction of plant heat units accumulated
    !! @param[in] plant_data%phug(:,:,:)
    !!     fraction of plant heat units at which grazing begins
    !! @param[in,out] plant_data%plantn(:)
    !!     amount of nitrogen in plant (units: kg N/ha)
    !! @param[in,out] plant_data%plantp(:)
    !!     amount of phosphorus in plant (units: kg P/ha)
    !! @param[in] plant_data%pltfr_n(:)
    !!     fraction of plant biomass that is nitrogen
    !! @param[in] plant_data%pltfr_p(:)
    !!     fraction of plant biomass that is phosphorus
    !! @param[in] soil_data%sol_bd(:,:)
    !!     bulk density of the soil (units: Mg/m**3)
    !! @param[in,out] nitrogen_data%sol_fon(:,:)
    !!     amount of nitrogen stored in the fresh organic (residue) pool (units: kg N/ha)
    !! @param[in,out] phosphorus_data%sol_fop(:,:)
    !!     amount of phosphorus stored in the fresh organic (residue) pool (units: kg P/ha)
    !! @param[in,out] nitrogen_data%sol_nh3(:,:)
    !!     amount of nitrogen stored in the ammonium pool in soil layer (units: kg N/ha)
    !! @param[in,out] nitrogen_data%sol_no3(:,:)
    !!     amount of nitrogen stored in the nitrate pool in soil layer (units: kg N/ha)
    !! @param[in,out] plant_data%sol_rsd(:,:)
    !!     amount of organic matter in the soil classified as residue (units: kg/ha)
    !! @param[in,out] phosphorus_data%sol_solp(:,:)
    !!     amount of phosohorus stored in solution (units: kg P/ha)
    !! @param[in] soil_data%sol_z(:,:)
    !!     depth to bottom of soil layer (units: mm)
    !! @param[in] management_data%manure_kg(:)
    !!     dry weight of manure deposited on HRU daily (units: (kg/ha)/day)
    !! @param[in,out] phosphorus_data%wshd_fminp
    !!     average annual amount of mineral P applied in watershed (units: kg P/ha)
    !! @param[in,out] nitrogen_data%wshd_fnh3
    !!     average annual amount of NH3-N applied in watershed (units: kg N/ha)
    !! @param[in,out] nitrogen_data%wshd_fno3
    !!     average annual amount of NO3-N applied in watershed (units: kg N/ha)
    !! @param[in,out] wshd_orgn
    !!     average annual amount of organic N applied in watershed (units: kg N/ha)
    !! @param[in,out] wshd_orgp
    !!     average annual amount of organic P applied in watershed (units: kg P/ha)
    !! @param[in,out] nitrogen_data%wshd_ftotn
    !!     average annual amount of N (mineral & organic) applied in watershed (units: kg N/ha)
    !! @param[in,out] phosphorus_data%wshd_ftotp
    !!     average annual amount of P (mineral & organic) applied in watershed (units: kg P/ha)
    !! @param[in,out] plant_data%yldkg(:,:,:)
    !!     yield (dry weight) by crop type in the HRU (units: kg/ha)
    !! @param[out] management_data%ndeat(:)
    !!     number of days HRU has been grazed (units: days)
    !! @par Local definitions
    !! - dmi: biomass in HRU prior to grazing (units: kg/ha)
    !! - dmii: biomass prior to trampling frt_t | gc | gc1 | (units: kg/ha)
    !! - it: manure/fertilizer id number from fert.dat
    !! - j: HRU number
    !! - l: number of soil layer that manure is applied swf | xx |
    !! @par Called routines
    !! - Intrinsic: Max
    !! - SWAT: Erfc
    !!

    ! Local variables
    real(real64) :: blg1, blg2, blg3, clg, orgc_f, resnew, resnew_n, resnew_ne, rln, rlr, sf
    real(real64) :: sol_min_n, x1, x10, x8, xxx, xz, yy, yz, zz

    integer(int64) :: j, l, it
    real(real64) :: dmi, dmii, gc, gc1, swf, frt_t, xx
    real(real64) :: lmf, lsf

    j = indices_data%ihru

    ! Graze only if adequate biomass in HRU
    if (plant_data%bio_ms(j) > plant_data%bio_min(j)) then

      ! Determine new biomass in HRU
      dmi = 0.
      dmi = plant_data%bio_ms(j)
      plant_data%bio_ms(j) = plant_data%bio_ms(j) - plant_data%bio_eat(j)
      if (plant_data%bio_ms(j) < plant_data%bio_min(j)) plant_data%bio_ms(j) = plant_data%bio_min(j)

      ! Add by zhang
      ! =================
      if (carbon_data%cswat == 2) then
        carbon_data%emitc_d(j) = carbon_data%emitc_d(j) + dmi - plant_data%bio_ms(j)
      end if
      ! Add by zhang
      ! =================

      ! Adjust nutrient content of biomass
      plant_data%plantn(j) = plant_data%plantn(j) - (dmi - plant_data%bio_ms(j)) * plant_data%pltfr_n(j)
      plant_data%plantp(j) = plant_data%plantp(j) - (dmi - plant_data%bio_ms(j)) * plant_data%pltfr_p(j)
      if (plant_data%plantn(j) < 0.) plant_data%plantn(j) = 0.
      if (plant_data%plantp(j) < 0.) plant_data%plantp(j) = 0.

      ! Remove trampled biomass and add to residue
      dmii = 0.
      dmii = plant_data%bio_ms(j)
      plant_data%bio_ms(j) = plant_data%bio_ms(j) - plant_data%bio_trmp(j)
      if (plant_data%bio_ms(j) < plant_data%bio_min(j)) then
        plant_data%sol_rsd(1, j) = plant_data%sol_rsd(1, j) + dmii - plant_data%bio_min(j)
        plant_data%bio_ms(j) = plant_data%bio_min(j)
        ! Add by zhang
        ! =================
        if (carbon_data%cswat == 2) then
          carbon_data%rsdc_d(j) = carbon_data%rsdc_d(j) + dmii - plant_data%bio_ms(j)
        end if
        ! Add by zhang
        ! =================
      else
        plant_data%sol_rsd(1, j) = plant_data%sol_rsd(1, j) + plant_data%bio_trmp(j)
        ! Add by zhang
        ! =================
        if (carbon_data%cswat == 2) then
          carbon_data%rsdc_d(j) = carbon_data%rsdc_d(j) + plant_data%bio_trmp(j)
        end if
        ! Add by zhang
        ! =================
      end if
      plant_data%sol_rsd(1, j) = max(plant_data%sol_rsd(1, j), 0.)
      plant_data%bio_ms(j) = max(plant_data%bio_ms(j), 0.)

      ! Adjust nutrient content of residue and biomass for
      ! Trampling
      plant_data%plantn(j) = plant_data%plantn(j) - (dmii - plant_data%bio_ms(j)) * plant_data%pltfr_n(j)
      plant_data%plantp(j) = plant_data%plantp(j) - (dmii - plant_data%bio_ms(j)) * plant_data%pltfr_p(j)
      if (plant_data%plantn(j) < 0.) plant_data%plantn(j) = 0.
      if (plant_data%plantp(j) < 0.) plant_data%plantp(j) = 0.
      if (dmii - plant_data%bio_ms(j) > 0.) then
        nitrogen_data%sol_fon(1, j) = (dmii - plant_data%bio_ms(j)) * plant_data%pltfr_n(j) + nitrogen_data%sol_fon(1, j)

        ! Insert new biomss by zhang
        ! ===========================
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
          xxx = log(0.5/blg1-0.5)
          blg2 = (xxx -log(1./blg2-1.))/(1.-0.5)
          blg1 = xxx + 0.5*blg2
          clg=blg3*plant_data%phuacc(j)/(plant_data%phuacc(j)+ &
            exp(blg1-blg2*plant_data%phuacc(j)))

          sf = 0.05

          ! Kg/ha
          sol_min_n = 0.
          sol_min_n = (nitrogen_data%sol_no3(1, j)+nitrogen_data%sol_nh3(1, j))

          resnew = (dmii - plant_data%bio_ms(j))
          resnew_n = (dmii - plant_data%bio_ms(j)) * plant_data%pltfr_n(j)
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

          carbon_data%sol_lm(1, j) = carbon_data%sol_lm(1, j) + lmf * resnew
          carbon_data%sol_ls(1, j) = carbon_data%sol_ls(1, j) + lsf * resnew

          ! Here a simplified assumption of 0.5 LSL

          carbon_data%sol_lsl(1, j) = carbon_data%sol_lsl(1, j) + rlr*resnew
          carbon_data%sol_lsc(1, j) = carbon_data%sol_lsc(1, j) + 0.42*lsf * resnew

          carbon_data%sol_lslc(1, j) = carbon_data%sol_lslc(1, j) + rlr*0.42* resnew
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
        ! ===========================

        phosphorus_data%sol_fop(1, j) = (dmii - plant_data%bio_ms(j)) * plant_data%pltfr_p(j) + phosphorus_data%sol_fop(1, j)
      end if

      ! Apply manure
      it = 0
      it = management_data%manure_id(j)
      if (management_data%manure_kg(j) > 0.) then
        l = 1

        if (carbon_data%cswat == 0) then

          nitrogen_data%sol_no3(l, j) = nitrogen_data%sol_no3(l, j) + management_data%manure_kg(j)               * &
            (1. - nitrogen_data%fnh3n(it)) * nitrogen_data%fminn(it)
          nitrogen_data%sol_fon(l, j) = nitrogen_data%sol_fon(l, j) + management_data%manure_kg(j)               * &
            nitrogen_data%forgn(it)
          nitrogen_data%sol_nh3(l, j) = nitrogen_data%sol_nh3(l, j) + management_data%manure_kg(j)               * &
            nitrogen_data%fnh3n(it) * nitrogen_data%fminn(it)
          phosphorus_data%sol_solp(l, j) = phosphorus_data%sol_solp(l, j) + management_data%manure_kg(j)             * &
            phosphorus_data%fminp(it)
          phosphorus_data%sol_fop(l, j) = phosphorus_data%sol_fop(l, j) + management_data%manure_kg(j)               * &
            phosphorus_data%forgp(it)
        end if
        if (carbon_data%cswat == 1) then
          nitrogen_data%sol_no3(l, j) = nitrogen_data%sol_no3(l, j) + management_data%manure_kg(j)               * &
            (1. - nitrogen_data%fnh3n(it)) * nitrogen_data%fminn(it)
          carbon_data%sol_mn(l, j) = carbon_data%sol_mn(l, j) + management_data%manure_kg(j)                 * &
            nitrogen_data%forgn(it)
          nitrogen_data%sol_nh3(l, j) = nitrogen_data%sol_nh3(l, j) + management_data%manure_kg(j)               * &
            nitrogen_data%fnh3n(it) * nitrogen_data%fminn(it)
          phosphorus_data%sol_solp(l, j) = phosphorus_data%sol_solp(l, j) + management_data%manure_kg(j)             * &
            phosphorus_data%fminp(it)
          carbon_data%sol_mp(l, j) = carbon_data%sol_mp(l, j) + management_data%manure_kg(j)               * &
            phosphorus_data%forgp(it)
          carbon_data%sol_mc(l, j) = carbon_data%sol_mc(l, j) + management_data%manure_kg(j)               * &
            nitrogen_data%forgn(it) * 10.
        end if

        ! By Zhang for C/N cycling
        ! ===============================
        if (carbon_data%cswat == 2) then
          nitrogen_data%sol_no3(l, j) = nitrogen_data%sol_no3(l, j) + management_data%manure_kg(j) * &
            (1. - nitrogen_data%fnh3n(it)) * nitrogen_data%fminn(it)
          ! Forgn(it)
          orgc_f = 0.35
          x1 = management_data%manure_kg(j)
          x8 = x1 * orgc_f
          rln = .175 *(orgc_f)/(nitrogen_data%fminn(it) + nitrogen_data%forgn(it) + 1.e-5)
          x10 = .85-.018*rln
          if (x10<0.01) then
            x10 = 0.01
          else
            if (x10 > .7) then
              x10 = .7
            end if
          end if
          xx = x8 * x10
          carbon_data%sol_lmc(l, j) = carbon_data%sol_lmc(l, j) + xx
          yy = management_data%manure_kg(j) * x10
          carbon_data%sol_lm(l, j) = carbon_data%sol_lm(l, j) + yy
          zz = management_data%manure_kg(j) *nitrogen_data%forgn(it) * x10
          carbon_data%sol_lmn(l, j) = carbon_data%sol_lmn(l, j) + zz
          carbon_data%sol_lsn(l, j) = carbon_data%sol_lsn(l, j) + management_data%manure_kg(j) &
            *nitrogen_data%forgn(it) -zz
          xz = management_data%manure_kg(j) *orgc_f-xx
          carbon_data%sol_lsc(l, j) = carbon_data%sol_lsc(l, j) + xz
          carbon_data%sol_lslc(l, j) = carbon_data%sol_lslc(l, j) + xz * .175
          carbon_data%sol_lslnc(l, j) = carbon_data%sol_lslnc(l, j) + xz * (1.-.175)
          yz = management_data%manure_kg(j) - yy
          carbon_data%sol_ls(l, j) = carbon_data%sol_ls(l, j) + yz
          carbon_data%sol_lsl(l, j) = carbon_data%sol_lsl(l, j) + yz*.175

          nitrogen_data%sol_fon(l, j) = carbon_data%sol_lmn(l, j) + carbon_data%sol_lsn(l, j)

          nitrogen_data%sol_nh3(l, j) = nitrogen_data%sol_nh3(l, j) + management_data%manure_kg(j) * &
            nitrogen_data%fnh3n(it) * nitrogen_data%fminn(it)
          phosphorus_data%sol_solp(l, j) = phosphorus_data%sol_solp(l, j) + management_data%manure_kg(j) * &
            phosphorus_data%fminp(it)
          phosphorus_data%sol_fop(l, j) = phosphorus_data%sol_fop(l, j) + management_data%manure_kg(j) * &
            phosphorus_data%forgp(it)

        end if
        ! By Zhang for C/N cycling
        ! ===============================
        ! Add bacteria - #cfu/g * t(manure)/ha * 1.e6 g/t * ha/10,000 m^2 = 100.
        ! Calculate ground cover
        gc = 0.
        gc = (1.99532 - erfc(1.333 * plant_data%laiday(j) - 2.)) / 2.1
        if (gc < 0.) gc = 0.

        gc1 = 1. - gc

        swf = .15

        frt_t = 0.
        frt_t = bacteria_data%bact_swf * management_data%manure_kg(j) / 1000.

        bacteria_data%bactp_plt(j) = gc * bacteria_data%bactpdb(it) * frt_t * 100. + bacteria_data%bactp_plt(j)
        bacteria_data%bactlp_plt(j) = gc * bacteria_data%bactlpdb(it) * frt_t * 100.+bacteria_data%bactlp_plt(j)

        bacteria_data%bactpq(j) = gc1 * bacteria_data%bactpdb(it)  * frt_t * 100. + bacteria_data%bactpq(j)
        bacteria_data%bactpq(j) = bacteria_data%bactkddb(it) * bacteria_data%bactpq(j)

        bacteria_data%bactps(j) = gc1 * bacteria_data%bactpdb(it) * frt_t * 100. + bacteria_data%bactps(j)
        bacteria_data%bactps(j) = (1. - bacteria_data%bactkddb(it)) * bacteria_data%bactps(j)

        bacteria_data%bactlpq(j) = gc1 * bacteria_data%bactlpdb(it) * frt_t * 100. + bacteria_data%bactlpq(j)
        bacteria_data%bactlpq(j) = bacteria_data%bactkddb(it) * bacteria_data%bactlpq(j)

        bacteria_data%bactlps(j) = gc1 * bacteria_data%bactlpdb(it) * frt_t * 100. + bacteria_data%bactlps(j)
        bacteria_data%bactlps(j) = (1. - bacteria_data%bactkddb(it)) * bacteria_data%bactlps(j)

      end if

      ! Reset leaf area index and fraction of growing season
      if (dmi > 1.) then
        plant_data%laiday(j) = plant_data%laiday(j) * plant_data%bio_ms(j) / dmi
        plant_data%phuacc(j) = plant_data%phuacc(j) * plant_data%bio_ms(j) / dmi
      else
        plant_data%laiday(j) = 0.05
        plant_data%phuacc(j) = 0.
      end if

      ! Summary calculations
      ! I do not understand these summary calculations Armen March 2009
      nitrogen_data%grazn = nitrogen_data%grazn + management_data%manure_kg(j)               * &
        (nitrogen_data%fminn(it) + nitrogen_data%forgn(it))
      phosphorus_data%grazp = phosphorus_data%grazp + management_data%manure_kg(j)               * &
        (phosphorus_data%fminp(it) + phosphorus_data%forgp(it))
      nitrogen_data%tgrazn(j) = nitrogen_data%tgrazn(j) + nitrogen_data%grazn
      phosphorus_data%tgrazp(j) = phosphorus_data%tgrazp(j) + phosphorus_data%grazp

      if (indices_data%curyr > control_data%nyskip) then
        nitrogen_data%wshd_ftotn = nitrogen_data%wshd_ftotn + management_data%manure_kg(j)               * &
          topology_data%hru_dafr(j) * (nitrogen_data%fminn(it) + nitrogen_data%forgn(it))
        nitrogen_data%wshd_forgn = nitrogen_data%wshd_forgn + management_data%manure_kg(j)               * &
          topology_data%hru_dafr(j) * nitrogen_data%forgn(it)
        nitrogen_data%wshd_fno3 = nitrogen_data%wshd_fno3 + management_data%manure_kg(j)               * &
          topology_data%hru_dafr(j) * nitrogen_data%fminn(it) * (1. - nitrogen_data%fnh3n(it))
        nitrogen_data%wshd_fnh3 = nitrogen_data%wshd_fnh3 + management_data%manure_kg(j)               * &
          topology_data%hru_dafr(j) * nitrogen_data%fminn(it) * nitrogen_data%fnh3n(it)
        phosphorus_data%wshd_ftotp = phosphorus_data%wshd_ftotp + management_data%manure_kg(j)               * &
          topology_data%hru_dafr(j) * (phosphorus_data%fminp(it) + phosphorus_data%forgp(it))
        phosphorus_data%wshd_fminp = phosphorus_data%wshd_fminp + management_data%manure_kg(j)               * &
          topology_data%hru_dafr(j) * phosphorus_data%fminp(it)
        phosphorus_data%wshd_forgp = phosphorus_data%wshd_forgp + management_data%manure_kg(j)               * &
          topology_data%hru_dafr(j) * phosphorus_data%forgp(it)
        ! Yldkg(nro(j),1,j) = yldkg(nro(j),1,j) + (dmi - bio_ms(j))
        plant_data%yldkg(management_data%icr(j), j)=plant_data%yldkg(management_data%icr(j), j) + (dmi - plant_data%bio_ms(j))
      end if
    end if

    ! Check to set if grazing period is over
    if (management_data%ndeat(j) == management_data%grz_days(j)) then
      management_data%igrz(j) = 0
      management_data%ndeat(j) = 0
      management_data%ngr(j) = management_data%ngr(j) + 1
    end if

    return
  end subroutine graze
end module swat_graze_kernel
