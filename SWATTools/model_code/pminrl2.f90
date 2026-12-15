module swat_pminrl2_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: carbon_data, control_data, indices_data, management_data, phosphorus_data, &
    & soil_data, topology_data, water_state_data
  implicit none
  private
  public :: pminrl2
contains

  subroutine pminrl2

    !> @brief This subroutine computes p flux between the labile, active mineral
    !!
    !! @details
    !! And stable mineral p pools.
    !! This is the alternate phosphorus model described in Vadas and White (2010)
    !! @param[in] indices_data%curyr
    !!     current year of simulation
    !! @param[in] topology_data%hru_dafr(:)
    !!     fraction of watershed area in HRU (units: km**2/km**2)
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] control_data%nyskip
    !!     number of years to skip output summarization and printing
    !! @param[in] phosphorus_data%psp
    !!     Phosphorus availability index. The fraction of fertilizer P remaining in labile pool
    !!     after initial rapid phase of P sorption
    !! @param[in,out] phosphorus_data%sol_actp(:,:)
    !!     amount of phosphorus stored in the active mineral phosphorus pool (units: kg P/ha)
    !! @param[in] soil_data%sol_nly(:)
    !!     number of layers in soil profile
    !! @param[in,out] phosphorus_data%sol_solp(:,:)
    !!     amount of phosohorus stored in solution (units: kg P/ha)
    !! @param[in,out] phosphorus_data%sol_stap(:,:)
    !!     amount of phosphorus in the soil layer stored in the stable mineral phosphorus pool
    !!     (units: kg P/ha)
    !! @param[in,out] phosphorus_data%wshd_pal
    !!     average annual amount of phosphorus moving from labile mineral to active mineral pool in
    !!     watershed (units: kg P/ha)
    !! @param[in,out] phosphorus_data%wshd_pas
    !!     average annual amount of phosphorus moving from active mineral to stable mineral pool in
    !!     watershed (units: kg P/ha)
    !! @param[in] soil_data%sol_clay(:,:)
    !!     percent clay content in soil material (units: %)
    !! @param[in] carbon_data%sol_cbn(:,:)
    !!     percent organic carbon in soil layer (units: %)
    !! @param[in] soil_data%sol_fc(:,:)
    !!     amount of water available to plants in soil layer at field capacity (fc - wp) (units: mm
    !!     H2O)
    !! @param[in] water_state_data%sol_st(:,:)
    !!     amount of water stored in the soil layer on any given day (less wp water) (units: mm H2O)
    !! @param[out] phosphorus_data%rmp1tl
    !!     amount of phosphorus moving from the labile mineral pool to the active mineral pool in
    !!     the soil profile on the current day in the HRU (units: kg P/ha)
    !! @param[out] phosphorus_data%roctl
    !!     amount of phosphorus moving from the active mineral pool to the stable mineral pool in
    !!     the soil profile on the current day in the HRU (units: kg P/ha)
    !! @par Local definitions
    !! - solp(:): Solution pool phosphorous content (units: mg/kg)
    !! - actp(:): Active pool phosphorous content (units: mg/kg)
    !! - stap(:): Stable pool phosphorous content vara |Intermediate Variable varb |Intermediate
    !! - stap(:): Variable varc |Intermediate Variable (units: mg/kg)
    !! - arate: (units: Intermediate Variable)
    !! - j: HRU number
    !! - l: counter (soil layer)
    !! - rmn1: amount of phosphorus moving from the solution mineral to the active mineral pool in
    !! - rmn1: the soil layer (units: kg P/ha)
    !! - roc: amount of phosphorus moving from the active mineral to the stable mineral pool in the
    !! - roc: soil layer rto | (units: kg P/ha)
    !! @par Called routines
    !! - Intrinsic: Min
    !!

    ! Local variables
    real(real64) :: arate, base, ssp, vara, xx
    integer(int64) :: j, l
    real(real64) :: rto, rmn1, roc, wetness, varb, varc, as_p_coeff
    real(real64) :: solp(topology_data%mlyr), actp(topology_data%mlyr), stap(topology_data%mlyr)  ! Locals for concentation based data

    j = indices_data%ihru

    do l = 1, soil_data%sol_nly(j)  ! Loop through soil layers in this HRU
      ! Make sure that no zero or negative pool values come in
      if (phosphorus_data%sol_solp(l, j) <= 1.e-6) phosphorus_data%sol_solp(l, j) = 1.e-6
      if (phosphorus_data%sol_actp(l, j) <= 1.e-6) phosphorus_data%sol_actp(l, j) = 1.e-6
      if (phosphorus_data%sol_stap(l, j) <= 1.e-6) phosphorus_data%sol_stap(l, j) = 1.e-6

      ! Convert kg/ha to ppm so that it is more meaningful to compare between soil layers
      solp(l) = phosphorus_data%sol_solp(l, j) / soil_data%conv_wt(l, j) * 1000000.
      actp(l) = phosphorus_data%sol_actp(l, j) / soil_data%conv_wt(l, j) * 1000000.
      stap(l) = phosphorus_data%sol_stap(l, j)/ soil_data%conv_wt(l, j) * 1000000.

      ! ***************Soluble - Active Transformations***************

      ! Dynamic PSP Ratio
      ! Phosphorus_data%PSP = -0.045*log (% clay) + 0.001*(Solution P, mg kg-1) - 0.035*(% Organic C) + 0.43
      if (soil_data%sol_clay(l, j) > 0.) then
        phosphorus_data%psp(j) = -0.045 * log(soil_data%sol_clay(l, j))+ (0.001 * solp(l))
        phosphorus_data%psp(j) = phosphorus_data%psp(j) - (0.035  * carbon_data%sol_cbn(l, j)) + 0.43
      else
        phosphorus_data%psp(j) = 0.4
      end if
      ! Limit PSP range
      if (phosphorus_data%psp(j) <.1)  phosphorus_data%psp(j) = 0.1  ! Limits on PSP
      if (phosphorus_data%psp(j) > 0.7)  phosphorus_data%psp(j) = 0.7

      ! Calculate smoothed PSP average
      if (phosphorus_data%psp_store(l, j) > 0.) then
        phosphorus_data%psp(j) = (phosphorus_data%psp_store(l, j) * 29. + phosphorus_data%psp(j) * 1.)/30
      end if
      ! Store PSP for tomarrows smoothing calculation
      phosphorus_data%psp_store(l, j) = phosphorus_data%psp(j)

      ! ***************Dynamic Active/Soluble Transformation Coeff******************

      ! On day 1 just set to a value of zero
      if ((control_data%iida == 1) .and. (indices_data%curyr == 1)) then
        management_data%a_days(l, j) = 0  ! Days since P Application
        management_data%b_days(l, j) = 0  ! Days since P deficit
      end if

      ! Calculate P balance
      rto = 0.
      rto = phosphorus_data%psp(j) / (1.-phosphorus_data%psp(j))
      rmn1 = 0.
      rmn1 = phosphorus_data%sol_solp(l, j) - phosphorus_data%sol_actp(l, j) * rto  ! P imbalance

      ! Move P between the soluble and active pools based on vadas et al., 2006
      if (rmn1 >= 0.) then  ! Net movement from soluble to active
        rmn1 = max(rmn1, (-1 * phosphorus_data%sol_solp(l, j)))
        ! Calculate Dynamic Coefficant
        vara = 0.918 * (exp(-4.603 * phosphorus_data%psp(j)))
        varb = (-0.238 * log(vara)) - 1.126
        if (management_data%a_days(l, j) >0) then
          arate = vara * (management_data%a_days(l, j) ** varb)
        else
          arate = vara * (1) ** varb
        end if
        ! Limit rate coeff from 0.05 to .5 helps on day 1 when a_days is zero
        if (arate > 0.5) arate  = 0.5
        if (arate < 0.1) arate  = 0.1
        rmn1 = (arate) * rmn1
        management_data%a_days(l, j) = management_data%a_days(l, j)  + 1  ! Add a day to the imbalance counter
        management_data%b_days(l, j) = 0
      end if

      if (rmn1 < 0.) then  ! Net movement from Active to Soluble
        rmn1 = min(rmn1, phosphorus_data%sol_actp(l, j))
        ! Calculate Dynamic Coefficant
        base = (-1.08 * phosphorus_data%psp(j)) + 0.79
        varc = base * (exp (-0.29))
        ! Limit varc from 0.1 to 1
        if (varc > 1.0) varc  = 1.0
        if (varc < 0.1) varc  = 0.1
        rmn1 = rmn1 * varc
        management_data%a_days(l, j) = 0
        management_data%b_days(l, j) = management_data%b_days(l, j)  + 1  ! Add a day to the imbalance counter
      end if

      ! *************** Active - Stable Transformations ******************
      ! Estimate active stable transformation rate coeff
      ! Original value was .0006
      ! Based on linear regression rate coeff = 0.005 @ 0% CaCo3 0.05 @ 20% CaCo3
      as_p_coeff = 0.0023 * phosphorus_data%sol_cal(l, j) + 0.005
      if (as_p_coeff > 0.05) as_p_coeff = 0.05
      if (as_p_coeff < 0.002) as_p_coeff = 0.002
      ! Estimate active/stable pool ratio
      ! Generated from sharpley 2003

      xx = actp(l) + (actp(l) * rto)
      ! The empirical ratio increases as the active P pool approaches zero;
      ! use its upper bound when the pool is too small to evaluate safely.
      ssp = 10.
      if (xx > 1.e-6) then
        ssp = 25.044 * xx ** (-0.3833)
      end if

      ! Limit ssp to range in measured data
      if (ssp > 10.) ssp = 10.
      if (ssp < 0.7) ssp = 0.7

      ! Smooth ssp, no rapid changes
      if (phosphorus_data%ssp_store(l, j) > 0.) then
        ssp = (ssp + phosphorus_data%ssp_store(l, j) * 99.)/100.
      end if

      roc = 0.
      roc = ssp * (phosphorus_data%sol_actp(l, j) + phosphorus_data%sol_actp(l, j) * rto)
      roc = roc - phosphorus_data%sol_stap(l, j)
      roc = as_p_coeff * roc
      ! Store todays ssp for tomarrows calculation
      phosphorus_data%ssp_store(l, j) = ssp

      ! **************** Account for Soil Water content, do not allow movement in dry soil************
      wetness = (water_state_data%sol_st(l, j)/soil_data%sol_fc(l, j))  ! Range from 0-1 1 = field cap
      if (wetness >1.)  wetness = 1.
      if (wetness <0.25)  wetness = 0.25
      rmn1 = rmn1 * wetness
      roc  = roc  * wetness

      ! If total P is greater than 10,000 mg/kg do not allow transformations at all
      if ((solp(l) + actp(l) + stap(l)) < 10000.) then
        ! Allow P Transformations
        phosphorus_data%sol_stap(l, j) = phosphorus_data%sol_stap(l, j) + roc
        if (phosphorus_data%sol_stap(l, j) < 0.) phosphorus_data%sol_stap(l, j) = 0.
        phosphorus_data%sol_actp(l, j) = phosphorus_data%sol_actp(l, j) - roc + rmn1
        if (phosphorus_data%sol_actp(l, j) < 0.) phosphorus_data%sol_actp(l, j) = 0.
        phosphorus_data%sol_solp(l, j) = phosphorus_data%sol_solp(l, j) - rmn1
        if (phosphorus_data%sol_solp(l, j) < 0.) phosphorus_data%sol_solp(l, j) = 0.
      end if

      ! Add water soluble P pool assume 1:5 ratio based on sharpley 2005 et al
      water_state_data%sol_watp(l, j) = phosphorus_data%sol_solp(l, j) / 5

      if (indices_data%curyr > control_data%nyskip) then
        phosphorus_data%wshd_pas = phosphorus_data%wshd_pas + roc * topology_data%hru_dafr(j)
        phosphorus_data%wshd_pal = phosphorus_data%wshd_pal + rmn1 * topology_data%hru_dafr(j)
        phosphorus_data%roctl = phosphorus_data%roctl + roc
        phosphorus_data%rmp1tl = phosphorus_data%rmp1tl + rmn1
      end if
    end do
    return
  end subroutine pminrl2
end module swat_pminrl2_kernel
