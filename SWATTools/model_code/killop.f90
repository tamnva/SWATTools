module swat_killop_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_rootfr_kernel, only: rootfr
  use parm, only: carbon_data, indices_data, management_data, nitrogen_data, pesticide_data, &
    & phosphorus_data, plant_data, soil_data, topology_data
  implicit none
  private
  public :: killop
contains

  subroutine killop

    !> @brief This subroutine performs the kill operation
    !!
    !! @param[in,out] plant_data%bio_ms(:)
    !!     land cover/crop biomass (dry weight) (units: kg/ha)
    !! @param[in] indices_data%curyr
    !!     current year of simulation
    !! @param[in] pesticide_data%hrupest(:)
    !!     pesticide use flag: 0: no pesticides used in HRU 1: pesticides used in HRU
    !! @param[in] management_data%icr(:)
    !!     sequence number of crop grown within the current year
    !! @param[in] indices_data%ihru
    !!     HRU number management_data%ncrops(:,:,:)|
    !! @param[in] topology_data%npmx
    !!     number of different pesticides used in the simulation
    !! @param[in] management_data%nro(:)
    !!     sequence number for year in rotation
    !! @param[in] control_data%nyskip
    !!     number of years to skip output printing/ summarization
    !! @param[in,out] pesticide_data%plt_pst(:,:)
    !!     pesticide on plant foliage (units: kg/ha)
    !! @param[in,out] nitrogen_data%sol_fon(:,:)
    !!     amount of nitrogen stored in the fresh organic (residue) pool (units: kg N/ha)
    !! @param[in,out] phosphorus_data%sol_fop(:,:)
    !!     amount of phosphorus stored in the fresh organic (residue) pool (units: kg P/ha)
    !! @param[in,out] pesticide_data%sol_pst(:,:,1)
    !!     pesticide in first layer of soil (units: kg/ha)
    !! @param[in,out] plant_data%sol_rsd(:,:)
    !!     amount of organic matter in the soil classified as residue (units: kg/ha)
    !! @param[out] plant_data%idorm(:)
    !!     dormancy status code: 0 land cover growing (not dormant) 1 land cover dormant
    !! @param[out] plant_data%igro(:)
    !!     land cover status code: 0 no land cover currently growing 1 land cover growing
    !! @param[out] plant_data%laiday(:)
    !!     leaf area index management_data%ncrops(:,:,:)| (units: m**2/m**2)
    !! @param[out] plant_data%phuacc(:)
    !!     fraction of plant heat units accumulated
    !! @param[out] plant_data%plantn(:)
    !!     amount of nitrogen in plant biomass (units: kg N/ha)
    !! @param[out] plant_data%plantp(:)
    !!     amount of phosphorus in plant biomass (units: kg P/ha)
    !! @param[out] plant_data%strsw(:)
    !!     fraction of potential plant growth achieved on the day where the reduction is caused by
    !!     water stress
    !! @par Local definitions
    !! - j: HRU number
    !! - k: counter resnew |
    !! @par Called routines
    !! - Intrinsic: Max
    !!

    ! Local variables
    integer(int64) :: l
    real(real64) :: ff1, ff2, orgc_f, rln, rlr, rtresnew, xx

    integer(int64) :: j, k
    real(real64) :: resnew

    ! By zhang
    ! ====================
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
    ! By zhang
    ! ====================

    j = indices_data%ihru

    ! Ncrops(icr(j),j) = ncrops(icr(j),j) + 1

    ! 22 January 2008
    resnew = 0.
    rtresnew = 0.
    resnew = plant_data%bio_ms(j) * (1. - plant_data%rwt(j))
    rtresnew = plant_data%bio_ms(j) * plant_data%rwt(j)
    call rootfr()

    ! Update residue, N, P on soil surface
    plant_data%sol_rsd(1, j) = resnew + plant_data%sol_rsd(1, j)
    nitrogen_data%sol_fon(1, j) = plant_data%plantn(j) * (1. - plant_data%rwt(j)) + nitrogen_data%sol_fon(1, j)
    phosphorus_data%sol_fop(1, j) = plant_data%plantp(j) * (1. - plant_data%rwt(j)) + phosphorus_data%sol_fop(1, j)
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
      lslf = 0.0
      lslf = clg

      carbon_data%sol_lsl(1, j) = carbon_data%sol_lsl(1, j) + rlr* lsf * resnew
      carbon_data%sol_lsc(1, j) = carbon_data%sol_lsc(1, j) + 0.42*lsf * resnew

      carbon_data%sol_lslc(1, j) = carbon_data%sol_lslc(1, j) + rlr*0.42*lsf * resnew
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
      plant_data%sol_rsd(l, j) = plant_data%sol_rsd(l, j) + plant_data%rtfr(l) * rtresnew
      nitrogen_data%sol_fon(l, j) = nitrogen_data%sol_fon(l, j) + plant_data%rtfr(l) * plant_data%plantn(j) * plant_data%rwt(j)
      phosphorus_data%sol_fop(l, j) = phosphorus_data%sol_fop(l, j) + plant_data%rtfr(l) * plant_data%plantp(j) * plant_data%rwt(j)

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

        resnew = plant_data%rtfr(l) * rtresnew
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

        carbon_data%sol_lsl(l, j) = carbon_data%sol_lsl(l, j) + rlr*resnew
        carbon_data%sol_lsc(l, j) = carbon_data%sol_lsc(l, j) + 0.42*lsf * resnew

        carbon_data%sol_lslc(l, j) = carbon_data%sol_lslc(l, j) + rlr*0.42*resnew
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

    if (pesticide_data%hrupest(j) == 1) then
      do k = 1, topology_data%npmx
        pesticide_data%sol_pst(k, j, 1) = pesticide_data%sol_pst(k, j, 1) + pesticide_data%plt_pst(k, j)
        pesticide_data%plt_pst(k, j) = 0.
      end do
    end if

    plant_data%bio_hv(management_data%icr(j), j) = plant_data%bio_ms(j) + plant_data%bio_hv(management_data%icr(j), j)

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
    plant_data%phuacc(j) = 0.
    plant_data%rtfr = 0.  ! Resetting roots fraction per layer array

    return
  end subroutine killop
end module swat_killop_kernel
