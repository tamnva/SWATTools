module swat_newtillmix_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_curno_kernel, only: curno
  use swat_tillfactor_kernel, only: tillfactor
  use parm, only: bacteria_data, carbon_data, control_data, indices_data, management_data, &
    & nitrogen_data, pesticide_data, phosphorus_data, plant_data, sediment_data, soil_data, &
    & topology_data
  implicit none
  private
  public :: newtillmix
contains

  subroutine newtillmix(jj, bmix)

    !> @brief This subroutine mixes residue and nutrients during tillage and Biological mixing New version developed by Armen R. Kemanian in collaboration with Stefan Julich and Cole Rossi Mixing was extended to all layers A subroutine to simulate stimulation of organic matter decomposition was added March 2009: testing has been minimal and further adjustments are expected Use with caution
    !!
    !! @param[in,out] bacteria_data%bactlpq(:)
    !!     less persistent bacteria in soil solution (units: # colonies/ha)
    !! @param[in,out] bacteria_data%bactlps(:)
    !!     less persistent bacteria attached to soil particles (units: # colonies/ha)
    !! @param[in,out] bacteria_data%bactpq(:)
    !!     persistent bacteria in soil solution (units: # colonies/ha)
    !! @param[in,out] bacteria_data%bactps(:)
    !!     persistent bacteria attached to soil particles (units: # colonies/ha)
    !! @param[in] plant_data%cnop
    !!     SCS runoff curve number for moisture condition II
    !! @param[in] indices_data%curyr
    !!     current year of simulation
    !! @param[in] management_data%deptil(:)
    !!     depth of mixing caused by tillage operation (units: mm)
    !! @param[in] management_data%effmix(:)
    !!     mixing efficiency of tillage operation
    !! @param[in] soil_data%sol_nly(jj)
    !!     maximum number of soil layers
    !! @param[in] topology_data%npmx
    !!     number of different pesticides used in the simulation
    !! @param[in] management_data%nro(:)
    !!     sequence number of year in rotation
    !! @param[in,out] management_data%ntil(:)
    !!     sequence number of tillage operation within current year
    !! @param[in] control_data%nyskip
    !!     number of years to skip output printing/ summarization
    !! @param[in,out] phosphorus_data%sol_actp(:,:)
    !!     amount of phosphorus stored in the active mineral phosphorus pool (units: kg P/ha)
    !! @param[in,out] nitrogen_data%sol_aorgn(:,:)
    !!     amount of nitrogen stored in the active organic (humic) nitrogen pool (units: kg N/ha)
    !! @param[in,out] nitrogen_data%sol_fon(:,:)
    !!     amount of nitrogen stored in the fresh organic (residue) pool (units: kg N/ha)
    !! @param[in,out] phosphorus_data%sol_fop(:,:)
    !!     amount of phosphorus stored in the fresh organic (residue) pool (units: kg P/ha)
    !! @param[in,out] nitrogen_data%sol_nh3(:,:)
    !!     amount of nitrogen stored in the ammonium pool in soil layer (units: kg N/ha)
    !! @param[in] soil_data%sol_nly(:)
    !!     number of soil layers
    !! @param[in,out] nitrogen_data%sol_no3(:,:)
    !!     amount of nitrogen stored in the nitrate pool. (units: kg N/ha)
    !! @param[in,out] nitrogen_data%sol_orgn(:,:)
    !!     amount of nitrogen stored in the stable organic N pool (units: kg N/ha)
    !! @param[in,out] phosphorus_data%sol_orgp(:,:)
    !!     amount of phosphorus stored in the organic P pool (units: kg P/ha)
    !! @param[in] pesticide_data%sol_pst(:,:,:)
    !!     amount of pesticide in layer (units: kg/ha)
    !! @param[in,out] plant_data%sol_rsd(:,:)
    !!     amount of organic matter in the soil classified as residue (units: kg/ha)
    !! @param[in,out] phosphorus_data%sol_solp(:,:)
    !!     amount of phosohorus stored in solution (units: kg P/ha)
    !! @param[in,out] phosphorus_data%sol_stap(:,:)
    !!     amount of phosphorus in the soil layer stored in the stable mineral phosphorus pool
    !!     (units: kg P/ha)
    !! @param[in] soil_data%sol_z(:,:)
    !!     depth to bottom of soil layer (units: mm)
    !! @param[in,out] soil_data%sumix(:)
    !!     sum of mixing efficiencies in HRU
    !! @param[out] management_data%min_res(:)
    !!     Min residue allowed due to implementation of residue managment in the OPS file. (units:
    !!     kg/ha)
    !! @par Local definitions
    !! - bmix: biological mixing efficiency: this number is zero for tillage operations
    !! - dg: depth of soil layer (units: mm)
    !! - dtil: depth of mixing (units: mm)
    !! - emix: mixing efficiency
    !! - jj: HRU number
    !! - k: counter
    !! - l: counter
    !! - nl: number of layers being mixed
    !! - smix(:): amount of substance in soil profile that is being redistributed between mixed
    !! - smix(:): layers (units: varies)
    !! - thtill(:): fraction of soil layer that is mixed sol_msm | sol_mass mixed sol_msn | sol_mass
    !! - thtill(:): not mixed
    !! - maxmix: maximum mixing eff to preserve specified minimum residue cover
    !! @par Called routines
    !! - Intrinsic: Min, Max
    !! - SWAT: curno
    !!


    ! Input variables
    integer(int64), intent (in) :: jj
    real(real64), intent (in) :: bmix
    !$$$$$$       integer :: l, k, nl, a

    ! Local variables
    integer(int64) :: l, k  ! CB 12/2/09 nl and a are not used.
    real(real64) :: emix, dtil, xx, ww1, ww2, ww3, ww4, maxmix
    !$$$$$$       real*8 :: thtill(sol_nly(jj)), smix(20+npmx)
    ! By zhang
    ! =============
    real(real64) :: smix(22+topology_data%npmx+12)  ! CB 12/2/09 thtill is not used. mjw rev 490
    ! Changed the dimension from 22 + npmx to 22 + npmx + 12
    ! By zhang
    ! =============
    real(real64) :: sol_mass(soil_data%sol_nly(jj))
    real(real64) :: sol_thick(soil_data%sol_nly(jj)), sol_msm(soil_data%sol_nly(jj))
    real(real64) :: sol_msn(soil_data%sol_nly(jj))

    xx = 0.
    ww1 = 0.
    ww2 = 0.
    ww3 = 0.
    ww4 = 0.
    emix = 0.
    dtil = 0.
    if (bmix > 1.e-6) then
      ! Biological mixing
      emix = bmix  ! Bmix MJW (rev 412)
      dtil = min(soil_data%sol_z(soil_data%sol_nly(jj), jj), 50.)  ! It was 300.  MJW (rev 412)
    else
      ! Tillage operation
      emix = management_data%effmix(control_data%idtill)
      dtil = management_data%deptil(control_data%idtill)
    end if
    ! -------------------------------- Original D. Moriasi code replaced by code below
    ! Drainmod  07/2006
    ! Drainmod 7/2006
    ! --------------------------------------------------------------------
    if (control_data%idtill.ge. 1) then  ! Updated dynamic depressional storage D.Moriasi 4/8/2014
      sediment_data%cumei(jj)   = 0.
      sediment_data%cumeira(jj) = 0.
      management_data%cumrt(jj)   = 0.
      management_data%cumrai(jj)  = 0.
      management_data%ranrns_hru(jj) = management_data%ranrns(control_data%idtill)
    end if
    ! --------------------------------------------------------------------

    ! By zhang DSSAT tillage
    ! =======================
    ! Management_data%deptil(:)   |mm  |depth of mixing caused by tillage operation
    ! Jj is hru number
    if (carbon_data%cswat == 2) then
      carbon_data%tillage_days(jj) = 0
      carbon_data%tillage_depth(jj) = dtil
      carbon_data%tillage_switch(jj) = 1
    end if
    ! By zhang DSSAT tillage
    ! =======================

    smix = 0.
    sol_mass = 0.
    sol_thick = 0.
    sol_msm = 0.
    sol_msn = 0.

    ! Incorporate bacteria - no mixing - lost from transport
    if (dtil > 10.) then
      bacteria_data%bactpq(jj) = bacteria_data%bactpq(jj) * (1. - emix)
      bacteria_data%bactps(jj) = bacteria_data%bactps(jj) * (1. - emix)
      bacteria_data%bactlpq(jj) = bacteria_data%bactlpq(jj) * (1. - emix)
      bacteria_data%bactlps(jj) = bacteria_data%bactlps(jj) * (1. - emix)
    end if

    ! Calculate max mixing to preserve target surface residue MJW rev 490
    ! Assume residue in all other layers is negligible to simplify calculation and remove depth dependency
    if (management_data%min_res(jj) > 1. .and. bmix < 0.001) then
      maxmix = 1 - management_data%min_res(jj)/plant_data%sol_rsd(1, jj)
      if (maxmix <0.05)  maxmix = 0.05
      if (emix > maxmix)  emix = maxmix
    end if

    do l=1, soil_data%sol_nly(jj)
      if ( l == 1) then
        sol_thick(l) = soil_data%sol_z(l, jj)
      else
        sol_thick(l) = soil_data%sol_z(l, jj) - soil_data%sol_z(l-1, jj)
      end if

      sol_mass(l) = (sol_thick(l) / 1000.) * 10000. * &
        soil_data%sol_bd(l, jj) * 1000. * (1.- soil_data%sol_rock(l, jj) / 100.)

    end do

    smix = 0.

    if (dtil > 0.) then
      ! Added by Armen 09/10/2010 next line only
      if (dtil < 10.0) dtil = 11.0
      do l=1, soil_data%sol_nly(jj)

        if (soil_data%sol_z(l, jj) <= dtil) then
          ! Msm = mass of soil mixed for the layer
          ! Msn = mass of soil not mixed for the layer
          sol_msm(l) = emix * sol_mass(l)
          sol_msn(l) = sol_mass(l) - sol_msm(l)
        ! Codex change (2026-12-05): avoid referencing layer 0 for the top soil layer.
        else if (l > 1) then
          if (soil_data%sol_z(l, jj) > dtil .and. soil_data%sol_z(l-1, jj) < dtil) then
            sol_msm(l) = emix * sol_mass(l) * &
              (dtil - soil_data%sol_z(l-1, jj)) / sol_thick(l)
            sol_msn(l) =  sol_mass(l) -  sol_msm(l)
          else
            sol_msm(l) = 0.
            sol_msn(l) = sol_mass(l)
          end if
        else
          sol_msm(l) = 0.
          sol_msn(l) = sol_mass(l)
        end if

        ! Calculate the mass or concentration of each mixed element
        ! Mass based mixing
        ww1 = sol_msm(l)/(sol_msm(l) + sol_msn(l))
        smix(1) = smix(1) + nitrogen_data%sol_no3(l, jj) * ww1
        smix(2) = smix(2) + nitrogen_data%sol_orgn(l, jj) * ww1
        smix(3) = smix(3) + nitrogen_data%sol_nh3(l, jj) * ww1
        smix(4) = smix(4) + phosphorus_data%sol_solp(l, jj) * ww1
        smix(5) = smix(5) + phosphorus_data%sol_orgp(l, jj) * ww1
        smix(6) = smix(6) + nitrogen_data%sol_aorgn(l, jj) * ww1
        smix(7) = smix(7) + phosphorus_data%sol_actp(l, jj) * ww1
        smix(8) = smix(8) + nitrogen_data%sol_fon(l, jj) * ww1
        smix(9) = smix(9) + phosphorus_data%sol_fop(l, jj) * ww1
        smix(10) = smix(10) + phosphorus_data%sol_stap(l, jj) * ww1
        smix(11) = smix(11) + plant_data%sol_rsd(l, jj) * ww1
        smix(12) = smix(12) + carbon_data%sol_mc(l, jj) * ww1
        smix(13) = smix(13) + carbon_data%sol_mn(l, jj) * ww1
        smix(14) = smix(14) + carbon_data%sol_mp(l, jj) * ww1

        ! Concentration based mixing
        ww2 = xx + sol_msm(l)
        smix(15) = (xx * smix(15) + carbon_data%sol_cbn(l, jj) * sol_msm(l)) /ww2
        smix(16) = (xx * smix(16) + carbon_data%sol_n(l, jj) * sol_msm(l)) /ww2
        smix(17) = (xx * smix(17) + soil_data%sol_clay(l, jj) * sol_msm(l)) /ww2
        smix(18) = (xx * smix(18) + soil_data%sol_silt(l, jj) * sol_msm(l)) /ww2
        smix(19) = (xx * smix(19) + soil_data%sol_sand(l, jj) * sol_msm(l)) /ww2
        ! Mass based distribution
        do k = 1, topology_data%npmx
          smix(20+k) = smix(20+k) + pesticide_data%sol_pst(k, jj, l) * ww1
        end do

        ! By zhang
        ! ==============
        if (carbon_data%cswat == 2) then
          smix(20+topology_data%npmx+1) = smix(20+topology_data%npmx+1) +carbon_data%sol_lsc(l, jj)* ww1
          smix(20+topology_data%npmx+2) = smix(20+topology_data%npmx+2) +carbon_data%sol_lslc(l, jj)* ww1
          smix(20+topology_data%npmx+3) = smix(20+topology_data%npmx+3) +carbon_data%sol_lslnc(l, jj)* ww1
          smix(20+topology_data%npmx+4) = smix(20+topology_data%npmx+4) +carbon_data%sol_lmc(l, jj)* ww1
          smix(20+topology_data%npmx+5) = smix(20+topology_data%npmx+5) +carbon_data%sol_lm(l, jj)* ww1
          smix(20+topology_data%npmx+6) = smix(20+topology_data%npmx+6) +carbon_data%sol_lsl(l, jj)* ww1
          smix(20+topology_data%npmx+7) = smix(20+topology_data%npmx+7) +carbon_data%sol_ls(l, jj)* ww1

          smix(20+topology_data%npmx+8) = smix(20+topology_data%npmx+8) +carbon_data%sol_lsn(l, jj)* ww1
          smix(20+topology_data%npmx+9) = smix(20+topology_data%npmx+9) +carbon_data%sol_lmn(l, jj)* ww1
          smix(20+topology_data%npmx+10) = smix(20+topology_data%npmx+10) +carbon_data%sol_bmn(l, jj)* ww1
          smix(20+topology_data%npmx+11) = smix(20+topology_data%npmx+11) +carbon_data%sol_hsn(l, jj)* ww1
          smix(20+topology_data%npmx+12) = smix(20+topology_data%npmx+12) +carbon_data%sol_hpn(l, jj)* ww1
        end if
        ! By zhang
        ! =============

        xx = xx + sol_msm(l)
      end do

      do l=1, soil_data%sol_nly(jj)

        ! Reconstitute each soil layer
        ww3 = sol_msn(l) / sol_mass(l)
        ww4 = sol_msm(l) / xx

        nitrogen_data%sol_no3(l, jj) = nitrogen_data%sol_no3(l, jj) * ww3 + smix(1) * ww4
        nitrogen_data%sol_orgn(l, jj) = nitrogen_data%sol_orgn(l, jj) * ww3 + smix(2) * ww4
        nitrogen_data%sol_nh3(l, jj) = nitrogen_data%sol_nh3(l, jj) * ww3 + smix(3) * ww4
        phosphorus_data%sol_solp(l, jj) = phosphorus_data%sol_solp(l, jj) * ww3 + smix(4) * ww4
        phosphorus_data%sol_orgp(l, jj) = phosphorus_data%sol_orgp(l, jj) * ww3 + smix(5) * ww4
        nitrogen_data%sol_aorgn(l, jj) = nitrogen_data%sol_aorgn(l, jj) * ww3 + smix(6) * ww4
        phosphorus_data%sol_actp(l, jj) = phosphorus_data%sol_actp(l, jj) * ww3 + smix(7) * ww4
        nitrogen_data%sol_fon(l, jj) = nitrogen_data%sol_fon(l, jj) * ww3 + smix(8) * ww4
        phosphorus_data%sol_fop(l, jj) = phosphorus_data%sol_fop(l, jj) * ww3 + smix(9) * ww4
        phosphorus_data%sol_stap(l, jj) = phosphorus_data%sol_stap(l, jj) * ww3 + smix(10) * ww4
        plant_data%sol_rsd(l, jj) = plant_data%sol_rsd(l, jj) * ww3 + smix(11) * ww4
        if (plant_data%sol_rsd(l, jj) < 1.e-10) plant_data%sol_rsd(l, jj) = 1.e-10
        carbon_data%sol_mc(l, jj) = carbon_data%sol_mc(l, jj) * ww3 + smix(12) * ww4
        carbon_data%sol_mn(l, jj) = carbon_data%sol_mn(l, jj) * ww3 + smix(13) * ww4
        carbon_data%sol_mp(l, jj) = carbon_data%sol_mp(l, jj) * ww3 + smix(14) * ww4

        carbon_data%sol_cbn(l, jj) = (carbon_data%sol_cbn(l, jj) * sol_msn(l) + smix(15) &
          * sol_msm(l)) / sol_mass(l)
        carbon_data%sol_n(l, jj) = (carbon_data%sol_n(l, jj) * sol_msn(l) + smix(16) &
          * sol_msm(l)) / sol_mass(l)
        soil_data%sol_clay(l, jj) = (soil_data%sol_clay(l, jj) * sol_msn(l) + smix(17) &
          * sol_msm(l)) / sol_mass(l)
        soil_data%sol_silt(l, jj) = (soil_data%sol_silt(l, jj) * sol_msn(l) + smix(18) &
          * sol_msm(l)) / sol_mass(l)
        soil_data%sol_sand(l, jj) = (soil_data%sol_sand(l, jj) * sol_msn(l) + smix(19) &
          * sol_msm(l)) / sol_mass(l)

        do k = 1, topology_data%npmx
          pesticide_data%sol_pst(k, jj, l) = pesticide_data%sol_pst(k, jj, l) * ww3 + smix(20+k) * ww4
        end do

        ! By zhang
        ! =============
        if (carbon_data%cswat == 2) then
          carbon_data%sol_lsc(l, jj) = carbon_data%sol_lsc(l, jj)*ww3+smix(20+topology_data%npmx+1)* ww4
          carbon_data%sol_lslc(l, jj) = carbon_data%sol_lslc(l, jj)*ww3+smix(20+topology_data%npmx+2)* ww4
          carbon_data%sol_lslnc(l, jj) = carbon_data%sol_lslnc(l, jj)*ww3+smix(20+topology_data%npmx+3)* ww4
          carbon_data%sol_lmc(l, jj) = carbon_data%sol_lmc(l, jj)*ww3 + smix(20+topology_data%npmx+4)* ww4
          carbon_data%sol_lm(l, jj) = carbon_data%sol_lm(l, jj)*ww3 + smix(20+topology_data%npmx+5)* ww4
          carbon_data%sol_lsl(l, jj) = carbon_data%sol_lsl(l, jj)*ww3 + smix(20+topology_data%npmx+6)* ww4
          carbon_data%sol_ls(l, jj) = carbon_data%sol_ls(l, jj)*ww3 + smix(20+topology_data%npmx+7)* ww4
          carbon_data%sol_lsn(l, jj) = carbon_data%sol_lsn(l, jj)*ww3 + smix(20+topology_data%npmx+8)* ww4
          carbon_data%sol_lmn(l, jj) = carbon_data%sol_lmn(l, jj)*ww3 + smix(20+topology_data%npmx+9)* ww4
          carbon_data%sol_bmn(l, jj) = carbon_data%sol_bmn(l, jj)*ww3 + smix(20+topology_data%npmx+10)* ww4
          carbon_data%sol_hsn(l, jj) = carbon_data%sol_hsn(l, jj)*ww3 + smix(20+topology_data%npmx+11)* ww4
          carbon_data%sol_hpn(l, jj) = carbon_data%sol_hpn(l, jj)*ww3 + smix(20+topology_data%npmx+12)* ww4
        end if
        ! By zhang
        ! ==============

      end do

      if (carbon_data%cswat == 1) then
        call tillfactor(jj, bmix, emix, dtil, sol_thick)
      end if

      ! Summary calculations
      if (indices_data%curyr > control_data%nyskip) then
        soil_data%sumix(jj) = soil_data%sumix(jj) + emix
      end if

    end if

    ! Perform final calculations for tillage operation

    ! Count the tillage only if it is a scheduled operation biomix does not count MJW Rev 490
    if (bmix <= 1.e-6) then
      management_data%ntil(jj) = management_data%ntil(jj) + 1
    end if
    if (plant_data%cnop > 1.e-4) call curno(plant_data%cnop, jj)


    return
  end subroutine newtillmix
end module swat_newtillmix_kernel
