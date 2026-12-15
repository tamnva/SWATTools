module swat_dormant_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_operatn_kernel, only: operatn
  use parm, only: carbon_data, control_data, indices_data, management_data, nitrogen_data, &
    & phosphorus_data, plant_data, topology_data, water_state_data, weather_data
  implicit none
  private
  public :: dormant
contains

  subroutine dormant

    !> @brief This subroutine checks the dormant status of the different plant types
    !!
    !! @param[in] plant_data%alai_min(:)
    !!     minimum LAI during winter dormant period (units: m**2/m**2)
    !! @param[in] plant_data%bio_leaf(:)
    !!     fraction of biomass that drops during dormancy (for trees only)
    !! @param[in,out] plant_data%bio_ms(:)
    !!     land cover/crop biomass (dry weight) (units: kg/ha)
    !! @param[in,out] plant_data%bio_yrms(:)
    !!     annual biomass (dry weight) in the HRU (units: metric tons/ha)
    !! @param[in] weather_data%dayl(:)
    !!     day length for current day (units: hours)
    !! @param[in] weather_data%daylmn(:)
    !!     shortest daylength occurring during the year (units: hours)
    !! @param[in] plant_data%dormhr(:)
    !!     time threshold used to define dormant period for plant (when daylength is within the time
    !!     specified by dormhr from the minimum daylength for the area, the plant will go dormant)
    !!     (units: hour)
    !! @param[in] management_data%icr(:)
    !!     sequence number of crop grown within the current year
    !! @param[in] plant_data%idc(:)
    !!     crop/landcover category: 1 warm season annual legume 2 cold season annual legume 3
    !!     perennial legume 4 warm season annual 5 cold season annual 6 perennial 7 trees
    !! @param[in,out] plant_data%idorm(:)
    !!     dormancy status code: 0 land cover growing 1 land cover dormant
    !! @param[in] plant_data%idplt(:)
    !!     land cover code from crop.dat
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] management_data%nro(:)
    !!     sequence number for year in rotation
    !! @param[in,out] plant_data%phuacc(:)
    !!     fraction of plant heat units accumulated
    !! @param[in,out] plant_data%plantn(:)
    !!     amount of nitrogen in plant biomass (units: kg N/ha)
    !! @param[in,out] plant_data%plantp(:)
    !!     amount of phosphorus in plant biomass (units: kg P/ha)
    !! @param[in] plant_data%pltfr_n(:)
    !!     fraction of plant biomass that is nitrogen
    !! @param[in] plant_data%pltfr_p(:)
    !!     fraction of plant biomass that is phosphorus
    !! @param[in,out] nitrogen_data%sol_fon(:,:)
    !!     amount of nitrogen stored in the fresh organic (residue) pool (units: kg N/ha)
    !! @param[in,out] phosphorus_data%sol_fop(:,:)
    !!     amount of phosphorus stored in the fresh organic (residue) pool (units: kg P/ha)
    !! @param[in,out] plant_data%sol_rsd(:,:)
    !!     amount of organic matter in the soil classified as residue (units: kg/ha)
    !! @param[out] plant_data%laiday(:)
    !!     leaf area index (units: m**2/m**2)
    !! @param[out] plant_data%strsw(:)
    !!     fraction of potential plant growth achieved on the day where the reduction is caused by
    !!     water stress
    !! @par Local definitions
    !! - j: HRU number resnew |
    !! @par Called routines
    !! - Intrinsic: Max
    !!

    ! Local variables
    real(real64) :: orgc_f, rln, rlr, xx

    real(real64) :: resnew
    integer(int64) :: j

    ! By zhang
    ! ====================

    real(real64) :: blg1, blg2, blg3,  clg, sf
    real(real64) :: sol_min_n,  resnew_n, resnew_ne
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

    ! By zhang
    ! ====================

    j = indices_data%ihru

    ! Check for beginning of dormant season
    if (plant_data%idc(plant_data%idplt(j)) == 1 .or. plant_data%idc(plant_data%idplt(j)) == 4) return
    if (plant_data%idorm(j) == 0 .and. weather_data%dayl(j)-plant_data%dormhr(j) < weather_data%daylmn(topology_data%hru_sub(j))) &
      then

      select case (plant_data%idc(plant_data%idplt(j)))

        ! Make sure all operations are scheduled during growing season of warm season annual
      case (1, 4)
        plant_data%dorm_flag = 1
        call operatn()
        plant_data%dorm_flag = 0

        ! Beginning of forest dormant period
      case (7)
        plant_data%idorm(j) = 1
        resnew = 0.
        resnew = plant_data%bio_ms(j) * plant_data%bio_leaf(plant_data%idplt(j))

        ! Add by zhang
        ! ===================
        if (carbon_data%cswat == 2) then
          carbon_data%rsdc_d(j) = carbon_data%rsdc_d(j) + resnew*0.42
        end if
        ! Add by zhang
        ! ===================

        ! Insert new biomss by zhang
        ! =============================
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
          clg=blg3*plant_data%phuacc(j)/(plant_data%phuacc(j)+ &
            exp(blg1-blg2*plant_data%phuacc(j)))

          sf = 0.05

          ! Kg/ha
          sol_min_n = 0.
          sol_min_n = (nitrogen_data%sol_no3(1, j)+nitrogen_data%sol_nh3(1, j))

          resnew = plant_data%bio_ms(j) * plant_data%bio_leaf(plant_data%idplt(j))
          resnew_n = resnew * plant_data%pltfr_n(j)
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
          lslf = 0.0
          lslf = clg

          carbon_data%sol_lsl(1, j) = carbon_data%sol_lsl(1, j) + rlr* lsf * resnew
          carbon_data%sol_lsc(1, j) = carbon_data%sol_lsc(1, j) + 0.42*lsf * resnew

          carbon_data%sol_lslc(1, j) = carbon_data%sol_lslc(1, j) + rlr*0.42*lsf * resnew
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

        plant_data%sol_rsd(1, j) = plant_data%sol_rsd(1, j) + resnew
        plant_data%sol_rsd(1, j) = max(plant_data%sol_rsd(1, j), 0.)
        nitrogen_data%sol_fon(1, j) = resnew * plant_data%pltfr_n(j) + nitrogen_data%sol_fon(1, j)
        phosphorus_data%sol_fop(1, j) = resnew * plant_data%pltfr_p(j) + phosphorus_data%sol_fop(1, j)
        plant_data%bio_hv(management_data%icr(j), j) = plant_data%bio_ms(j) + plant_data%bio_hv(management_data%icr(j), j)
        plant_data%bio_yrms(j) = plant_data%bio_yrms(j) + plant_data%bio_ms(j) / 1000.
        plant_data%bio_ms(j) = plant_data%bio_ms(j) * (1. - plant_data%bio_leaf(plant_data%idplt(j)))
        plant_data%plantn(j) = plant_data%plantn(j) - resnew * plant_data%pltfr_n(j)
        plant_data%plantp(j) = plant_data%plantp(j) - resnew * plant_data%pltfr_p(j)
        plant_data%strsw(j) = 1.
        plant_data%laiday(j) = plant_data%alai_min(plant_data%idplt(j))
        plant_data%phuacc(j) = 0.
        plant_data%laimxfr(j) = 0.  ! Sue White - dormancy
        management_data%ncrops(management_data%icr(j), j) = management_data%ncrops(management_data%icr(j), j) + 1

        ! Beginning of perennial (pasture/alfalfa) dormant period
      case (3, 6)
        plant_data%idorm(j) = 1
        resnew = 0.
        resnew = plant_data%bm_dieoff(plant_data%idplt(j)) * plant_data%bio_ms(j)

        ! Add by zhang
        ! ===================
        if (carbon_data%cswat == 2) then
          carbon_data%rsdc_d(j) = carbon_data%rsdc_d(j) + resnew*0.42
        end if
        ! Add by zhang
        ! ===================

        ! Insert new biomss by zhang
        ! =============================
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
          clg=blg3*plant_data%phuacc(j)/(plant_data%phuacc(j)+ &
            exp(blg1-blg2*plant_data%phuacc(j)))

          sf = 0.05

          ! Kg/ha
          sol_min_n = 0.
          sol_min_n = (nitrogen_data%sol_no3(1, j)+nitrogen_data%sol_nh3(1, j))

          resnew = plant_data%bm_dieoff(plant_data%idplt(j)) * plant_data%bio_ms(j)
          resnew_n = plant_data%bm_dieoff(plant_data%idplt(j)) * plant_data%plantn(j)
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

          carbon_data%sol_lslc(1, j) = carbon_data%sol_lslc(1, j) + rlr*0.42*resnew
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

        plant_data%sol_rsd(1, j) = plant_data%sol_rsd(1, j) + resnew
        plant_data%sol_rsd(1, j) = max(plant_data%sol_rsd(1, j), 0.)
        nitrogen_data%sol_fon(1, j) = nitrogen_data%sol_fon(1, j) + &
          plant_data%bm_dieoff(plant_data%idplt(j)) * plant_data%plantn(j)
        phosphorus_data%sol_fop(1, j) = phosphorus_data%sol_fop(1, j) + &
          plant_data%bm_dieoff(plant_data%idplt(j)) * plant_data%plantp(j)
        plant_data%bio_hv(management_data%icr(j), j) = plant_data%bio_ms(j) * &
          plant_data%bm_dieoff(plant_data%idplt(j)) + &
          plant_data%bio_hv(management_data%icr(j), j)
        plant_data%bio_yrms(j) = plant_data%bio_yrms(j) + plant_data%bio_ms(j) * &
          plant_data%bm_dieoff(plant_data%idplt(j)) / 1000.
        plant_data%bio_ms(j) = (1. - plant_data%bm_dieoff(plant_data%idplt(j))) * &
          plant_data%bio_ms(j)
        plant_data%plantn(j) = (1. - plant_data%bm_dieoff(plant_data%idplt(j))) * &
          plant_data%plantn(j)
        plant_data%plantp(j) = (1. - plant_data%bm_dieoff(plant_data%idplt(j))) * &
          plant_data%plantp(j)
        plant_data%strsw(j) = 1.
        plant_data%laiday(j) = plant_data%alai_min(plant_data%idplt(j))
        plant_data%phuacc(j) = 0.
        ! Ncrops(icr(j),j) = ncrops(icr(j),j) + 1

        ! Beginning of cool season annual dormant period
      case (2, 5)
        if (plant_data%phuacc(j) < 0.75) then
          plant_data%idorm(j) = 1
          plant_data%strsw(j) = 1.
        end if
      end select
      if (management_data%imgt == 1) then
        write (143, 1000) topology_data%subnum(j), topology_data%hruno(j), control_data%iyr, indices_data%i_mo, control_data%iida, &
          topology_data%hru_km(j), &
          plant_data%cpnm(plant_data%idplt(j)),"START-DORM", plant_data%phubase(j), plant_data%phuacc(j), &
          water_state_data%sol_sw(j), plant_data%bio_ms(j), plant_data%sol_rsd(1, j), nitrogen_data%sol_sumno3(j), &
          phosphorus_data%sol_sumsolp(j)
      end if

    end if

    ! Check if end of dormant period
    if (plant_data%idorm(j) == 1 .and. weather_data%dayl(j)-plant_data%dormhr(j) >= weather_data%daylmn(topology_data%hru_sub(j))) &
      then

      select case (plant_data%idc(plant_data%idplt(j)))

        ! End of perennial dormant period
      case (3, 6, 7)
        plant_data%idorm(j) = 0

        ! End of cool season annual dormant period
      case (2, 5)
        plant_data%idorm(j) = 0
        plant_data%phuacc(j) = 0.

      end select

      if (management_data%imgt == 1) then
        write (143, 1000) topology_data%subnum(j), topology_data%hruno(j), control_data%iyr, indices_data%i_mo, control_data%iida, &
          topology_data%hru_km(j), &
          plant_data%cpnm(plant_data%idplt(j)), "END-DORM", plant_data%phubase(j), plant_data%phuacc(j), &
          water_state_data%sol_sw(j), plant_data%bio_ms(j), plant_data%sol_rsd(1, j), nitrogen_data%sol_sumno3(j), &
          phosphorus_data%sol_sumsolp(j)
      end if

    end if

    1000 format (a5, 1x, a4, 3i6, 1x, e10.5, 1x, 2a15, 7f10.2)
    return
  end subroutine dormant
end module swat_dormant_kernel
