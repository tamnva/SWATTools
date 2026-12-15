module swat_tillmix_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_curno_kernel, only: curno
  use parm, only: bacteria_data, control_data, indices_data, management_data, nitrogen_data, &
    & pesticide_data, phosphorus_data, plant_data, sediment_data, soil_data, topology_data
  implicit none
  private
  public :: tillmix
contains

  subroutine tillmix(jj, bmix)

    !> @brief This subroutine mixes residue and nutrients during tillage and Biological mixing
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
    !! @param[in] topology_data%mlyr
    !!     maximum number of soil layers
    !! @param[in] topology_data%npmx
    !!     number of different pesticides used in the simulation
    !! @param[in] management_data%nro(:)
    !!     sequence number of year in rotation
    !! @param[in,out] management_data%ntil(:)
    !!     sequence number of tillage operation within current year
    !! @param[in] control_data%nyskip
    !!     number of years to skip output printing/ summarization ! Drainmod 07/2006
    !! @param[in] management_data%ranrns(:)
    !!     random roughness of a given tillage operation ! Drainmod 07/2006 (units: mm)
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
    !! @param[out] management_data%ranrns_hru(:)
    !!     random roughness for a given HRU ! Drainmod 08/2006 (units: mm)
    !! @par Local definitions
    !! - bmix: biological mixing efficiency: this number is zero for tillage operations
    !! - dg: depth of soil layer (units: mm)
    !! - dtil: depth of mixing (units: mm)
    !! - emix: mixing efficiency
    !! - rrns: random roughness (units: mm)
    !! - jj: HRU number
    !! - k: counter
    !! - l: counter
    !! - nl: number of layers being mixed ! Drainmod 07/2006
    !! - management_data%ranrns_hru(:): random roughness at time of a given tillage operation in HRU
    !! - management_data%ranrns_hru(:): ! Drainmod 07/2006 (units: mm)
    !! - smix(:): amount of substance in soil profile that is being redistributed between mixed
    !! - smix(:): layers (units: varies)
    !! - thtill(:): fraction of soil layer that is mixed
    !! @par Called routines
    !! - Intrinsic: Min, Max
    !! - SWAT: curno
    !!

    ! Input variables
    integer(int64), intent (in) :: jj
    real(real64), intent (in) :: bmix

    ! Local variables
    real(real64) :: dg

    integer(int64) :: l, k, nl
    real(real64) :: emix, dtil, rrns
    real(real64) :: thtill(topology_data%mlyr), smix(11+topology_data%npmx)

    emix = 0.
    dtil = 0.
    ! Drainmod  08/2006
    rrns = 0.
    if (bmix > 1.e-6) then
      ! Biological mixing
      emix = bmix
      dtil = min(soil_data%sol_z(soil_data%sol_nly(jj), jj), 300.)
    else
      ! Tillage operation
      emix = management_data%effmix(control_data%idtill)
      dtil = management_data%deptil(control_data%idtill)
      ! Drainmod  07/2006
      if (management_data%itill(jj) == 1) then
        sediment_data%cumei(jj) = 0.
        sediment_data%cumeira(jj) = 0.
        management_data%cumrt(jj) = 0.
        management_data%cumrai(jj) = 0.
        management_data%ranrns_hru(jj) = management_data%ranrns(control_data%idtill)
      end if
      ! Drainmod 7/2006
    end if

    if (dtil > 10.) then

      ! Incorporate bacteria - no mixing - lost from transport
      bacteria_data%bactpq(jj) = bacteria_data%bactpq(jj) * (1. - emix)
      bacteria_data%bactps(jj) = bacteria_data%bactps(jj) * (1. - emix)
      bacteria_data%bactlpq(jj) = bacteria_data%bactlpq(jj) * (1. - emix)
      bacteria_data%bactlps(jj) = bacteria_data%bactlps(jj) * (1. - emix)

      thtill = 0.
      smix = 0.
      nl = 0
      thtill(1) = 1.
      do l = 1, soil_data%sol_nly(jj)
        if (l /= 1) then
          if (soil_data%sol_z(l, jj) > dtil) then
            if (soil_data%sol_z(l-1, jj) < dtil) then
              thtill(l) = (dtil - soil_data%sol_z(l-1, jj)) / &
                (soil_data%sol_z(l, jj) - soil_data%sol_z(l-1, jj))
              nl = l
            end if
          else
            thtill(l) = 1.
            nl = l
          end if
        end if

        ! Calculate amount of each substance in the profile being
        ! Redistributed between layers
        if (thtill(l) > 0.) then
          smix(1) = smix(1) + thtill(l) * emix * nitrogen_data%sol_no3(l, jj)
          smix(2) = smix(2) + thtill(l) * emix * nitrogen_data%sol_orgn(l, jj)
          smix(3) = smix(3) + thtill(l) * emix * nitrogen_data%sol_nh3(l, jj)
          smix(4) = smix(4) + thtill(l) * emix * phosphorus_data%sol_solp(l, jj)
          smix(5) = smix(5) + thtill(l) * emix * phosphorus_data%sol_orgp(l, jj)
          smix(6) = smix(6) + thtill(l) * emix * nitrogen_data%sol_aorgn(l, jj)
          smix(7) = smix(7) + thtill(l) * emix * phosphorus_data%sol_actp(l, jj)
          smix(8) = smix(8) + thtill(l) * emix * nitrogen_data%sol_fon(l, jj)
          smix(9) = smix(9) + thtill(l) * emix * phosphorus_data%sol_fop(l, jj)
          smix(10) = smix(10) + thtill(l) * emix * phosphorus_data%sol_stap(l, jj)
          smix(11) = smix(11) + thtill(l) * emix * plant_data%sol_rsd(l, jj)
          do k = 1, topology_data%npmx
            smix(11+k) = smix(11+k) + thtill(l) * emix * pesticide_data%sol_pst(k, jj, l)
          end do
        end if
      end do

      do l = 1, nl

        dg = 0.
        if (l == 1) then
          dg = soil_data%sol_z(1, jj)
        else
          dg = soil_data%sol_z(l, jj) - soil_data%sol_z(l-1, jj)
        end if

        ! Calculate new amount of each substance in each layer
        ! Undergoing mixing
        nitrogen_data%sol_no3(l, jj) = nitrogen_data%sol_no3(l, jj) * (1. - thtill(l)) + &
          nitrogen_data%sol_no3(l, jj) * thtill(l) * (1. - emix) + &
          smix(1) * thtill(l) * dg / dtil

        nitrogen_data%sol_orgn(l, jj) = nitrogen_data%sol_orgn(l, jj) * (1. - thtill(l)) + &
          nitrogen_data%sol_orgn(l, jj) * thtill(l) * (1. - emix) + &
          smix(2) * thtill(l) * dg / dtil

        nitrogen_data%sol_nh3(l, jj) = nitrogen_data%sol_nh3(l, jj) * (1. - thtill(l)) + &
          nitrogen_data%sol_nh3(l, jj) * thtill(l) * (1. - emix) + &
          smix(3) * thtill(l) * dg / dtil

        phosphorus_data%sol_solp(l, jj) = phosphorus_data%sol_solp(l, jj) * (1. - thtill(l)) + &
          phosphorus_data%sol_solp(l, jj) * thtill(l) * (1. - emix) + &
          smix(4) * thtill(l) * dg / dtil

        phosphorus_data%sol_orgp(l, jj) = phosphorus_data%sol_orgp(l, jj) * (1. - thtill(l)) + &
          phosphorus_data%sol_orgp(l, jj) * thtill(l) * (1. - emix) + &
          smix(5) * thtill(l) * dg / dtil

        nitrogen_data%sol_aorgn(l, jj) = nitrogen_data%sol_aorgn(l, jj) * (1. - thtill(l)) + &
          nitrogen_data%sol_aorgn(l, jj) * thtill(l) * (1. - emix) + &
          smix(6) * thtill(l) * dg / dtil

        phosphorus_data%sol_actp(l, jj) = phosphorus_data%sol_actp(l, jj) * (1. - thtill(l)) + &
          phosphorus_data%sol_actp(l, jj) * thtill(l) * (1. - emix) + &
          smix(7) * thtill(l) * dg / dtil

        nitrogen_data%sol_fon(l, jj) = nitrogen_data%sol_fon(l, jj) * (1. - thtill(l)) + &
          nitrogen_data%sol_fon(l, jj) * thtill(l) * (1. - emix) + &
          smix(8) * thtill(l) * dg / dtil

        phosphorus_data%sol_fop(l, jj) = phosphorus_data%sol_fop(l, jj) * (1. - thtill(l)) + &
          phosphorus_data%sol_fop(l, jj) * thtill(l) * (1. - emix) + &
          smix(9) * thtill(l) * dg / dtil

        phosphorus_data%sol_stap(l, jj) = phosphorus_data%sol_stap(l, jj) * (1. - thtill(l)) + &
          phosphorus_data%sol_stap(l, jj) * thtill(l) * (1. - emix) + &
          smix(10) * thtill(l) * dg / dtil

        plant_data%sol_rsd(l, jj) = plant_data%sol_rsd(l, jj) * (1. - thtill(l)) + &
          plant_data%sol_rsd(l, jj) * thtill(l) * (1. - emix) + &
          smix(11) * thtill(l) * dg / dtil
        plant_data%sol_rsd(l, jj) = max(plant_data%sol_rsd(l, jj), 0.)

        if (pesticide_data%hrupest(jj) > 0) then
          do k = 1, topology_data%npmx
            pesticide_data%sol_pst(k, jj, l) = pesticide_data%sol_pst(k, jj, l) * (1. - thtill(l)) + &
              pesticide_data%sol_pst(k, jj, l) * thtill(l) * (1. - emix) + &
              smix(11+k) * thtill(l) * dg / dtil
          end do
        end if
      end do

      ! Remove all residue from soil surface if mixing with moldboard
      ! Plow (emix = 0.95 in default tillage database)
      if (emix > 0.9) then
        plant_data%sol_rsd(2, jj) = plant_data%sol_rsd(2, jj) + plant_data%sol_rsd(1, jj)
        plant_data%sol_rsd(1, jj) = 0.
      end if

      ! Summary calculations
      if (indices_data%curyr > control_data%nyskip) then
        soil_data%sumix(jj) = soil_data%sumix(jj) + emix
      end if

    end if

    ! Perform final calculations for tillage operation
    if (plant_data%cnop > 1.e-4) then
      call curno(plant_data%cnop, jj)
    end if
    management_data%ntil(jj) = management_data%ntil(jj) + 1

    return
  end subroutine tillmix
end module swat_tillmix_kernel
