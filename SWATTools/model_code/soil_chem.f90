module swat_soil_chem_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: carbon_data, control_data, indices_data, nitrogen_data, pesticide_data, phosphorus_data, &
    & plant_data, soil_data, topology_data
  implicit none
  private
  public :: soil_chem
contains

  subroutine soil_chem

    !> @brief This subroutine initializes soil chemical properties
    !!
    !! @param[in] pesticide_data%hrupest(:)
    !!     pesticide use flag: 0: no pesticides used in HRU 1: pesticides used in HRU
    !! @param[in] indices_data%i
    !!     HRU number
    !! @param[in] nitrogen_data%nactfr
    !!     nitrogen active pool fraction. The fraction of organic nitrogen in the active pool.
    !! @param[in] topology_data%npmx
    !!     number of different pesticides used in the simulation
    !! @param[in] topology_data%npno(:)
    !!     array of unique pesticides used in watershed
    !! @param[in] phosphorus_data%psp
    !!     Phosphorus availability index. The fraction of fertilizer P remaining in labile pool
    !!     after initial rapid phase of P sorption.
    !! @param[in] pesticide_data%skoc(:)
    !!     soil adsorption coefficient normalized for soil organic carbon content (units:
    !!     (mg/kg)/(mg/L))
    !! @param[in] soil_data%sol_bd(:,:)
    !!     bulk density of the soil (units: Mg/m**3)
    !! @param[in] carbon_data%sol_cbn(:,:)
    !!     percent organic carbon in soil layer (units: %)
    !! @param[in] soil_data%sol_nly(:)
    !!     number of soil layers
    !! @param[in,out] nitrogen_data%sol_no3(:,:)
    !!     nitrate concentration in soil layer (units: mg N/kg soil)
    !! @param[in,out] nitrogen_data%sol_orgn(:,:)
    !!     organic N concentration in soil layer (units: mg/kg)
    !! @param[in,out] phosphorus_data%sol_orgp(:,:)
    !!     organic P concentration in soil layer (units: mg/kg)
    !! @param[in] pesticide_data%sol_pst(:,:,1)
    !!     initial amount of pesticide in first layer read in from .chm file (units: kg/ha)
    !! @param[in] plant_data%sol_rsd(:,:)
    !!     amount of organic matter in the soil layer classified as residue (units: kg/ha)
    !! @param[in,out] phosphorus_data%sol_solp(:,:)
    !!     solution P concentration in soil layer (units: mg/kg)
    !! @param[in] soil_data%sol_z(:,:)
    !!     depth to bottom of soil layer (units: mm)
    !! @param[out] phosphorus_data%basminpi
    !!     average amount of phosphorus initially in the mineral P pool in watershed soil (units: kg
    !!     P/ha)
    !! @param[out] nitrogen_data%basno3i
    !!     average amount of nitrogen initially in the nitrate pool in watershed soil (units: kg
    !!     N/ha)
    !! @param[out] nitrogen_data%basorgni
    !!     average amount of nitrogen initially in the organic N pool in watershed soil (units: kg
    !!     N/ha)
    !! @param[out] phosphorus_data%basorgpi
    !!     average amount of phosphorus initially in the organic P pool in watershed soil (units: kg
    !!     P/ha)
    !! @param[out] soil_data%conv_wt(:,:)
    !!     factor which converts kg/kg soil to kg/ha
    !! @param[out] phosphorus_data%sol_actp(:,:)
    !!     amount of phosphorus stored in the active mineral phosphorus pool (units: kg P/ha)
    !! @param[out] nitrogen_data%sol_aorgn(:,:)
    !!     amount of nitrogen stored in the active organic (humic) nitrogen pool (units: kg N/ha)
    !! @param[out] soil_data%sol_cov(:)
    !!     amount of residue on soil surface (units: kg/ha)
    !! @param[out] nitrogen_data%sol_fon(:,:)
    !!     amount of nitrogen stored in the fresh organic (residue) pool (units: kg N/ha)
    !! @param[out] phosphorus_data%sol_fop(:,:)
    !!     amount of phosphorus stored in the fresh organic (residue) pool (units: kg P/ha)
    !! @param[out] soil_data%sol_hum(:,:)
    !!     amount of organic matter in the soil layer classified as humic substances (units: kg
    !!     humus/ha)
    !! @param[out] pesticide_data%sol_kp(:,:,:)
    !!     pesticide sorption coefficient, Kp; the ratio of the concentration in the solid phase to
    !!     the concentration in solution (units: (mg/kg)/(mg/L))
    !! @param[out] pesticide_data%sol_pst(:,:,:)
    !!     amount of pesticide in layer NOTE UNIT CHANGE! (units: kg/ha)
    !! @param[out] phosphorus_data%sol_stap(:,:)
    !!     amount of phosphorus in the soil layer stored in the stable mineral phosphorus pool
    !!     (units: kg P/ha)
    !! @par Local definitions
    !! - dg: depth of layer (units: mm)
    !! - j: counter
    !! - jj: dummy variable to hold value
    !! - n: counter
    !! - nly: number of soil layers
    !! - soldepth: depth from bottom of 1st soil layer to the bottom of the layer of interest
    !! - soldepth: (units: mm)
    !! - solpst: concentration of pesticide in soil (units: mg/kg)
    !! - summinp: amount of phosphorus stored in the mineral P pool in the profile (units: kg P/ha)
    !! - sumno3: amount of nitrogen stored in the nitrate pool in the soil profile (units: kg N/ha)
    !! - sumorgn: amount of nitrogen stored in the organic N pools in the profile (units: kg N/ha)
    !! - sumorgp: amount of phosphorus stored in the organic P pools in the profile (units: kg P/ha)
    !! - wt1: converts mg/kg (ppm) to kg/ha
    !! - xx: variable to hold value
    !! - zdst: variable to hold value
    !! - labfrac: fraction of total soil mineral P which is labile
    !! - soil_TP: Total Soil Mineral P (units: kg/ha)
    !!

    ! Local variables
    real(real64) :: actp, rtn0, sol_cmass, sol_thick, ssp

    integer(int64) :: nly, j, jj, n
    real(real64) :: xx, dg, wt1, zdst, soldepth, sumno3, sumorgn, summinp
    real(real64) :: sumorgp, solpst, solp

    ! By zhang
    ! =============
    real(real64) :: sol_mass
    real(real64) :: fbm, fhp, rtno, fhs, x1, rto, sol_min_n
    sol_mass = 0.
    dg = 0.
    fbm = 0.
    fhp = 0.
    rtno = 0.
    fhs = 0.
    x1 = 0.
    rto = 0.
    ! By zhang
    ! =============

    nly = 0
    solpst = 0.
    sumno3 = 0.
    sumorgn = 0.
    summinp = 0.
    sumorgp = 0.
    nly = soil_data%sol_nly(indices_data%i)

    ! Calculate sol_cbn for lower layers if only have upper layer
    if (nly >= 3 .and. carbon_data%sol_cbn(3, indices_data%i) <= 0) then
      do j = 3, nly
        if (carbon_data%sol_cbn(j, indices_data%i) == 0.) then
          soldepth = 0
          soldepth = soil_data%sol_z(j, indices_data%i) - soil_data%sol_z(2, indices_data%i)
          carbon_data%sol_cbn(j, indices_data%i) = carbon_data%sol_cbn(j-1, indices_data%i) * exp(-.001 * soldepth)
        end if
      end do
    end if

    carbon_data%cmup_kgh = 0.
    carbon_data%cmtot_kgh = 0.
    do j = 1, nly
      if (j == 1) then
        sol_thick = soil_data%sol_z(j, indices_data%i)
      else
        sol_thick = soil_data%sol_z(j, indices_data%i) - soil_data%sol_z(j-1, indices_data%i)
      end if

      ! Soil carbon and nitrogen
      sol_mass = (sol_thick / 1000.) * 10000. * soil_data%sol_bd(j, indices_data%i) &
        * 1000. * (1 - soil_data%sol_rock(j, indices_data%i) / 100.)
      sol_cmass = sol_mass * (carbon_data%sol_cbn(j, indices_data%i) / 100.)

      if (j == 1) carbon_data%cmup_kgh(indices_data%i) = sol_cmass
      carbon_data%cmtot_kgh(indices_data%i) = carbon_data%cmtot_kgh(indices_data%i) + sol_cmass
    end do

    if (control_data%inutr == 0) then
      ! Keep residue/cover information for hydrology, but do not initialize any
      ! nutrient, sediment-associated pesticide or plant nutrient state.
      soil_data%sol_cov(indices_data%i) = plant_data%sol_rsd(1, indices_data%i)
      nitrogen_data%sol_aorgn(:, indices_data%i) = 0.
      nitrogen_data%sol_fon(:, indices_data%i) = 0.
      nitrogen_data%sol_nh3(:, indices_data%i) = 0.
      nitrogen_data%sol_orgn(:, indices_data%i) = 0.
      nitrogen_data%sol_no3(:, indices_data%i) = 0.
      phosphorus_data%sol_actp(:, indices_data%i) = 0.
      phosphorus_data%sol_stap(:, indices_data%i) = 0.
      phosphorus_data%sol_solp(:, indices_data%i) = 0.
      phosphorus_data%sol_orgp(:, indices_data%i) = 0.
      phosphorus_data%sol_fop(:, indices_data%i) = 0.
      pesticide_data%sol_pst(:, indices_data%i, :) = 0.
      pesticide_data%sol_kp(:, indices_data%i, :) = 0.
      nitrogen_data%basno3i = 0.
      nitrogen_data%basorgni = 0.
      phosphorus_data%basminpi = 0.
      phosphorus_data%basorgpi = 0.
      plant_data%plantn(indices_data%i) = 0.
      plant_data%plantp(indices_data%i) = 0.
      return
    end if

    ! Calculate sol_kp as function of koc and sol_cbn
    ! And set initial pesticide in all layers equal to value given for
    ! Upper layer
    if (pesticide_data%hrupest(indices_data%i) == 1) then
      do j = 1, topology_data%npmx
        jj = 0
        jj = topology_data%npno(j)
        if (jj > 0) then
          solpst = 0.
          solpst = pesticide_data%sol_pst(j, indices_data%i, 1)  ! Concentration of pesticide in soil
          xx = 0.
          do n = 1, nly
            dg = 0.
            wt1 = 0.
            dg = (soil_data%sol_z(n, indices_data%i) - xx)
            xx = soil_data%sol_z(n, indices_data%i)
            wt1 = soil_data%sol_bd(n, indices_data%i) * dg / 100.  ! Mg/kg => kg/ha
            pesticide_data%sol_kp(j, indices_data%i, n) = pesticide_data%skoc(jj) * carbon_data%sol_cbn(n, indices_data%i) / 100.
            pesticide_data%sol_pst(j, indices_data%i, n) = solpst * wt1
          end do
        end if
      end do
    end if

    ! Calculate initial nutrient contents of layers, profile and
    ! Average in soil for the entire watershed
    ! Convert mg/kg (ppm) to kg/ha
    xx = 0.
    phosphorus_data%sol_fop(1, indices_data%i) = plant_data%sol_rsd(1, indices_data%i) * .0010  ! Was 0.0003 Armen January 2009
    nitrogen_data%sol_fon(1, indices_data%i) = plant_data%sol_rsd(1, indices_data%i) * .0055  ! Was 0.0015 Armen January 2009
    soil_data%sol_cov(indices_data%i) = plant_data%sol_rsd(1, indices_data%i)
    do j = 1, nly
      dg = 0.
      wt1 = 0.
      dg = (soil_data%sol_z(j, indices_data%i) - xx)
      wt1 = soil_data%sol_bd(j, indices_data%i) * dg / 100.  ! Mg/kg => kg/ha
      soil_data%conv_wt(j, indices_data%i) = 1.e6 * wt1  ! Kg/kg => kg/ha

      if (nitrogen_data%sol_no3(j, indices_data%i) <= 0.) then
        zdst = 0.
        zdst = exp(-soil_data%sol_z(j, indices_data%i) / 1000.)
        nitrogen_data%sol_no3(j, indices_data%i) = 10. * zdst * .7
      end if
      nitrogen_data%sol_no3(j, indices_data%i) = nitrogen_data%sol_no3(j, indices_data%i) * wt1  ! Mg/kg => kg/ha
      sumno3 = sumno3 + nitrogen_data%sol_no3(j, indices_data%i)

      if (nitrogen_data%sol_orgn(j, indices_data%i) > 0.0001) then
        nitrogen_data%sol_orgn(j, indices_data%i) = nitrogen_data%sol_orgn(j, indices_data%i) * wt1  ! Mg/kg => kg/ha
      else
        ! Assume C:N ratio of 10:1
        nitrogen_data%sol_orgn(j, indices_data%i) = 10000. * (carbon_data%sol_cbn(j, indices_data%i) / 14.) * wt1  ! CN ratio changed back to 14 cibin 03022012
      end if
      nitrogen_data%sol_aorgn(j, indices_data%i) = nitrogen_data%sol_orgn(j, indices_data%i) * nitrogen_data%nactfr
      nitrogen_data%sol_orgn(j, indices_data%i) = nitrogen_data%sol_orgn(j, indices_data%i) * (1. - nitrogen_data%nactfr)
      sumorgn = sumorgn + nitrogen_data%sol_aorgn(j, indices_data%i) + nitrogen_data%sol_orgn(j, indices_data%i) + &
        nitrogen_data%sol_fon(j, indices_data%i)

      if (phosphorus_data%sol_orgp(j, indices_data%i) > 0.0001) then
        phosphorus_data%sol_orgp(j, indices_data%i) = phosphorus_data%sol_orgp(j, indices_data%i) * wt1  ! Mg/kg => kg/ha
      else
        ! Assume N:P ratio of 8:1
        phosphorus_data%sol_orgp(j, indices_data%i) = .125 * nitrogen_data%sol_orgn(j, indices_data%i)
      end if

      if (phosphorus_data%sol_solp(j, indices_data%i) > 0.0001) then
        phosphorus_data%sol_solp(j, indices_data%i) = phosphorus_data%sol_solp(j, indices_data%i) * wt1  ! Mg/kg => kg/ha
      else
        ! Assume initial concentration of 5 mg/kg
        phosphorus_data%sol_solp(j, indices_data%i) = 5. * wt1
      end if

      ! Set active pool based on dynamic PSP MJW

      if (phosphorus_data%sol_p_model == 0) then
        ! Allow Dynamic PSP Ratio
        ! Convert to concentration
        solp = phosphorus_data%sol_solp(j, indices_data%i) / soil_data%conv_wt(j, indices_data%i) * 1000000.
        ! Phosphorus_data%PSP = -0.045*log (% clay) + 0.001*(Solution P, mg kg-1) - 0.035*(% Organic C) + 0.43
        if (soil_data%sol_clay(j, indices_data%i) > 0.) then
          phosphorus_data%psp(indices_data%i) = -0.045 * log(soil_data%sol_clay(j, indices_data%i))+ (0.001 * solp)
          phosphorus_data%psp(indices_data%i) = phosphorus_data%psp(indices_data%i) - (0.035  * carbon_data%sol_cbn(j, indices_data%i)) + 0.43
        else
          phosphorus_data%psp(indices_data%i) = 0.4
        end if
        ! Limit PSP range
        if (phosphorus_data%psp(indices_data%i) <.05) then
          phosphorus_data%psp(indices_data%i) = 0.05
        else if (phosphorus_data%psp(indices_data%i) > 0.9) then
          phosphorus_data%psp(indices_data%i) = 0.9
        end if
      end if

      phosphorus_data%sol_actp(j, indices_data%i) = phosphorus_data%sol_solp(j, indices_data%i) * (1. - phosphorus_data%psp(indices_data%i)) / phosphorus_data%psp(indices_data%i)

      ! Set Stable pool based on dynamic coefficant
      if (phosphorus_data%sol_p_model == 0) then  ! From White et al 2009
        ! Convert to concentration for ssp calculation
        actp = phosphorus_data%sol_actp(j, indices_data%i) / soil_data%conv_wt(j, indices_data%i) * 1000000.
        solp = phosphorus_data%sol_solp(j, indices_data%i) / soil_data%conv_wt(j, indices_data%i) * 1000000.
        ! Estimate Total Mineral P in this soil based on data from sharpley 2004
        ssp = 25.044 * (actp + solp)** (-0.3833)
        ! Limit SSP Range
        if (ssp > 7.) ssp = 7.
        if (ssp < 1.) ssp = 1.
        phosphorus_data%sol_stap(j, indices_data%i) = ssp * (phosphorus_data%sol_actp(j, indices_data%i) + phosphorus_data%sol_solp(j, indices_data%i))  ! Define stableP
      else
        ! The original code
        phosphorus_data%sol_stap(j, indices_data%i) = 4. * phosphorus_data%sol_actp(j, indices_data%i)
      end if

      soil_data%sol_hum(j, indices_data%i) = carbon_data%sol_cbn(j, indices_data%i) * wt1 * 17200.
      xx = soil_data%sol_z(j, indices_data%i)
      summinp = summinp + phosphorus_data%sol_solp(j, indices_data%i) + phosphorus_data%sol_actp(j, indices_data%i) + &
        phosphorus_data%sol_stap(j, indices_data%i)
      sumorgp = sumorgp + phosphorus_data%sol_orgp(j, indices_data%i) + phosphorus_data%sol_fop(j, indices_data%i)
    end do

    nitrogen_data%basno3i = nitrogen_data%basno3i + sumno3 * topology_data%hru_km(indices_data%i) / topology_data%da_km
    nitrogen_data%basorgni = nitrogen_data%basorgni + sumorgn * topology_data%hru_km(indices_data%i) / topology_data%da_km
    phosphorus_data%basminpi = phosphorus_data%basminpi + summinp * topology_data%hru_km(indices_data%i) / topology_data%da_km
    phosphorus_data%basorgpi = phosphorus_data%basorgpi + sumorgp * topology_data%hru_km(indices_data%i) / topology_data%da_km

    ! By Zhang for C/N cycling
    ! ===============================
    if (carbon_data%cswat == 2) then
      if (plant_data%rsdin(indices_data%i) > 0.) plant_data%sol_rsd(1, indices_data%i) = plant_data%rsdin(indices_data%i)
      do j = 1, nly
        ! Kg/ha sol mass in each layer
        if (j == 1) then
          sol_mass = (soil_data%sol_z(j, indices_data%i)) / 1000.
          sol_mass = sol_mass * 10000. * soil_data%sol_bd(j, indices_data%i)* 1000.
          sol_mass = sol_mass * (1- soil_data%sol_rock(j, indices_data%i) / 100.)

        else
          sol_mass = (soil_data%sol_z(j, indices_data%i) - soil_data%sol_z(j-1, indices_data%i)) / 1000.
          sol_mass = sol_mass * 10000. * soil_data%sol_bd(j, indices_data%i)* 1000.
          sol_mass = sol_mass * (1- soil_data%sol_rock(j, indices_data%i) / 100.)
        end if
        ! Kg/ha mineral nitrogen
        sol_min_n = nitrogen_data%sol_no3(j, indices_data%i)+nitrogen_data%sol_nh3(j, indices_data%i)

        ! Mm
        if (j == 1) then
          dg = soil_data%sol_z(j, indices_data%i)
        else
          dg = (soil_data%sol_z(j, indices_data%i) - soil_data%sol_z(j-1, indices_data%i))
        end if



        ! Ton/ha

        ! Kg/ha
        carbon_data%sol_woc(j, indices_data%i) = sol_mass * carbon_data%sol_cbn(j, indices_data%i)/100
        carbon_data%sol_won(j, indices_data%i) = nitrogen_data%sol_aorgn(j, indices_data%i)+  nitrogen_data%sol_orgn(j, indices_data%i)  ! 0.1 * sol_WOC(j,i)

        ! Frction of Mirobial Biomass, Humus Passive C pools
        fbm = 0.0
        fhp = 0.0
        if (fbm<1.e-10)fbm=.04
        rtn0 = 100.
        if (fhp<1.e-10)fhp=.7-.4*exp(-.0277*100)
        fhs = 1 - fbm - fhp
        ! From DSSAT

        carbon_data%sol_bm(j, indices_data%i)=fbm*carbon_data%sol_woc(j, indices_data%i)
        carbon_data%sol_bmc(j, indices_data%i)=carbon_data%sol_bm(j, indices_data%i)
        rto=carbon_data%sol_won(j, indices_data%i)/carbon_data%sol_woc(j, indices_data%i)
        carbon_data%sol_bmn(j, indices_data%i)=rto*carbon_data%sol_bmc(j, indices_data%i)
        carbon_data%sol_hp(j, indices_data%i)=fhp*(carbon_data%sol_woc(j, indices_data%i)-carbon_data%sol_bm(j, indices_data%i))
        carbon_data%sol_hs(j, indices_data%i)=carbon_data%sol_woc(j, indices_data%i)-carbon_data%sol_bm(j, indices_data%i)-carbon_data%sol_hp(j, indices_data%i)
        ! Carbon_data%sol_HP(j,i)=sol_WOC(j,i)-sol_BM(j,i)-sol_HP(j,i)
        carbon_data%sol_hsc(j, indices_data%i)=carbon_data%sol_hs(j, indices_data%i)
        carbon_data%sol_hsn(j, indices_data%i)= rto*carbon_data%sol_hsc(j, indices_data%i)  ! Sol_aorgn(j,i)
        carbon_data%sol_hpc(j, indices_data%i)=carbon_data%sol_hp(j, indices_data%i)
        carbon_data%sol_hpn(j, indices_data%i)= rto*carbon_data%sol_hpc(j, indices_data%i)  ! Sol_orgn(j,i)

        x1=plant_data%sol_rsd(j, indices_data%i) /1000.
        ! Skip std in SWAT

        carbon_data%sol_lm(j, indices_data%i)=500.*x1
        carbon_data%sol_ls(j, indices_data%i)=carbon_data%sol_lm(j, indices_data%i)
        carbon_data%sol_lsl(j, indices_data%i)=.8*carbon_data%sol_ls(j, indices_data%i)
        carbon_data%sol_lmc(j, indices_data%i)=.42*carbon_data%sol_lm(j, indices_data%i)

        carbon_data%sol_lmn(j, indices_data%i)=.1*carbon_data%sol_lmc(j, indices_data%i)
        carbon_data%sol_lsc(j, indices_data%i)=.42*carbon_data%sol_ls(j, indices_data%i)
        carbon_data%sol_lslc(j, indices_data%i)=.8*carbon_data%sol_lsc(j, indices_data%i)
        carbon_data%sol_lslnc(j, indices_data%i)=.2*carbon_data%sol_lsc(j, indices_data%i)
        carbon_data%sol_lsn(j, indices_data%i)=carbon_data%sol_lsc(j, indices_data%i)/150.
        carbon_data%sol_woc(j, indices_data%i)=carbon_data%sol_woc(j, indices_data%i)+carbon_data%sol_lsc(j, indices_data%i)+carbon_data%sol_lmc(j, indices_data%i)
        carbon_data%sol_won(j, indices_data%i)=carbon_data%sol_won(j, indices_data%i)+carbon_data%sol_lsn(j, indices_data%i)+carbon_data%sol_lmn(j, indices_data%i)

        ! Nitrogen_data%sol_orgn(j,i) = sol_orgn(j,i) * wt1      !! mg/kg => kg/ha
        ! Assume C:N ratio of 10:1
        nitrogen_data%sol_orgn(j, indices_data%i) = carbon_data%sol_hpn(j, indices_data%i)
        nitrogen_data%sol_aorgn(j, indices_data%i) = carbon_data%sol_hsn(j, indices_data%i)
        nitrogen_data%sol_fon(1, indices_data%i) = carbon_data%sol_lmn(j, indices_data%i) + carbon_data%sol_lsn(j, indices_data%i)
        sumorgn = sumorgn + nitrogen_data%sol_aorgn(j, indices_data%i) + nitrogen_data%sol_orgn(j, indices_data%i) + &
          nitrogen_data%sol_fon(j, indices_data%i) + carbon_data%sol_bmn(j, indices_data%i)

      end do

    end if
    ! By Zhang for C/N cycling

    ! May need to think about moving the following lines which appear before in this module to the end of this module,
    ! Because orgn has been re-calculated.
    ! ============================

    return
  end subroutine soil_chem
end module swat_soil_chem_kernel
