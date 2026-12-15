module swat_rteinit_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: hydrology_data, indices_data, plant_data, topology_data
  implicit none
  private
  public :: rteinit
contains

  subroutine rteinit

    !> @brief This subroutine reads in the areas associated with files processed with The recday, recepic, recmon and recyear commands, calculates subbasin Areas, calculates reach and hydrograph node drainage areas.
    !!
    !! @param[in] topology_data%da_km
    !!     area of the watershed in square kilometers (units: km2)
    !! @param[in] topology_data%icodes(:)
    !!     routing command code: 0 = finish 9 = save 1 = subbasin 10 = recday 2 = route 11 = reccnst
    !!     3 = routres 12 = structure 4 = transfer 13 = 5 = add 14 = saveconc 6 = rechour 15 = 7 =
    !!     recmon 8 = recyear
    !! @param[in] topology_data%ihouts(:)
    !!     For ICODES equal to 0: not used 1,2,3,5,7,8,10,11: hydrograph storage location number 4:
    !!     departure type (1=reach) (2=reservoir) 9: hydrograph storage location of data to be
    !!     printed to event file 14:hydrograph storage location of data to be printed to saveconc
    !!     file
    !! @param[in] topology_data%inum1s(:)
    !!     For ICODES equal to 0: not used 1: subbasin number 2: reach number 3: reservoir number 4:
    !!     reach or res # flow is diverted from 5: hydrograph storage location of 1st dataset to be
    !!     added 7,8,9,10,11,14: file number
    !! @param[in] topology_data%inum2s(:)
    !!     For ICODES equal to 0,1,7,8,10,11: not used 2,3: inflow hydrograph storage location 4:
    !!     destination type (1=reach) (2=reservoir) 5: hydrograph storage location of 2nd dataset to
    !!     be added 9,14:print frequency (0=daily) (1=hourly)
    !! @param[in] topology_data%inum3s(:)
    !!     For ICODES equal to 0,1,2,3,5,7,8,10,11: not used 4: destination number. Subbasin, reach
    !!     or reservoir receiving water 9: print format (0=normal, fixed format) (1=txt format for
    !!     AV interface,recday)
    !! @param[in] topology_data%inum4s(:)
    !!     For ICODES equal to 0,2,3,5,7,8,9,10,11: not used 1: GIS code printed to output file
    !!     (optional) 4: rule code governing transfer of water (1=fraction transferred out) (2=min
    !!     flow left) (3=exact amount transferred)
    !! @param[in] topology_data%mhyd
    !!     maximum number of hydrograph nodes
    !! @param[in] hydrology_data%rnum1s(:)
    !!     For ICODES equal to 0,1,3,5,9: not used 2: Fraction of flow in channel 4: amount of water
    !!     transferred (as defined by INUM4S) 7,8,10,11: drainage area in square kilometers
    !!     associated with the record file
    !! @param[out] hydrology_data%hyd_dakm(:)
    !!     total drainage area of hydrograph in square kilometers (units: km**2)
    !! @param[out] hydrology_data%rch_dakm(:)
    !!     total drainage area contributing to flow at the outlet (pour point) of the reach in
    !!     square kilometers (units: km**2)
    !! @param[out] topology_data%sub_fr(:)
    !!     fraction of total watershed area contained in subbasin (units: km2/km2)
    !! @par Local definitions
    !! - icd: variable to hold value for icodes(:)
    !! - idum: hydrograph node counter
    !! - iht: variable to hold value for ihouts(:)
    !! - inm1: variable to hold value for inum1s(:)
    !! - inm2: variable to hold value for inum2s(:)
    !! - inm3: variable to hold value for inum3s(:)
    !! - inm4: variable to hold value for inum4s(:)
    !! - rnm1: variable to hold value for rnum1s(:)
    !!

    ! Local variables
    integer(int64) :: loop_index_idum
    integer(int64) :: isb, j, j1, jseq

    integer(int64) :: icd, inm1, inm2, inm3, inm4, iht
    real(real64) :: rnm1

    ! Calculate watershed area in hectares
    topology_data%da_ha = topology_data%da_km * 100.
    ! Calculate subbasin fraction of watershed area
    do loop_index_idum = 1, topology_data%subtot
      indices_data%idum = loop_index_idum
      topology_data%sub_fr(loop_index_idum) = topology_data%sub_km(loop_index_idum) / topology_data%da_km
    end do
    indices_data%idum = loop_index_idum

    ! Calculate HRU fraction of watershed area
    do loop_index_idum = 1, topology_data%nhru
      indices_data%idum = loop_index_idum
      topology_data%hru_dafr(loop_index_idum) = topology_data%hru_km(loop_index_idum) / topology_data%da_km
      isb = topology_data%hru_sub(loop_index_idum)
      if (plant_data%idplt(loop_index_idum) <= 0) then
        hydrology_data%subfr_nowtr(isb) = hydrology_data%subfr_nowtr(isb) + topology_data%hru_fr(loop_index_idum)
      else
        if (plant_data%bio_e(plant_data%idplt(loop_index_idum)) > 1.e-6) then
          hydrology_data%subfr_nowtr(isb) = hydrology_data%subfr_nowtr(isb) + topology_data%hru_fr(loop_index_idum)
        end if
      end if
    end do
    indices_data%idum = loop_index_idum

    ! Read in areas associated with .fig record files
    do loop_index_idum = 1, topology_data%mhyd
      indices_data%idum = loop_index_idum
      icd = 0
      iht = 0
      rnm1 = 0.

      icd = topology_data%icodes(loop_index_idum)
      rnm1 = hydrology_data%rnum1s(loop_index_idum)
      iht = topology_data%ihouts(loop_index_idum)

      select case (icd)
      case (0)  ! FINISH command
        exit

      case (6)  ! RECHOUR command
        hydrology_data%hyd_dakm(iht) = rnm1

      case (7)  ! RECMON command
        hydrology_data%hyd_dakm(iht) = rnm1

      case (8)  ! RECYEAR command
        hydrology_data%hyd_dakm(iht) = rnm1

      case (10)  ! RECDAY command
        hydrology_data%hyd_dakm(iht) = rnm1

      case (11)  ! RECCNST command
        hydrology_data%hyd_dakm(iht) = rnm1
      end select
    end do
    indices_data%idum = loop_index_idum

    ! Calculate subbasin areas
    ! Calculate reach and hydrograph drainage areas
    do loop_index_idum = 1, topology_data%mhyd
      indices_data%idum = loop_index_idum
      icd = 0
      iht = 0
      inm1 = 0
      inm2 = 0
      inm3 = 0
      rnm1 = 0.
      inm4 = 0

      icd = topology_data%icodes(loop_index_idum)
      iht = topology_data%ihouts(loop_index_idum)
      inm1 = topology_data%inum1s(loop_index_idum)
      inm2 = topology_data%inum2s(loop_index_idum)
      inm3 = topology_data%inum3s(loop_index_idum)
      rnm1 = hydrology_data%rnum1s(loop_index_idum)
      inm4 = topology_data%inum4s(loop_index_idum)

      select case (icd)
      case (0)  ! FINISH command
        exit

      case (1)  ! SUBBASIN command
        hydrology_data%hyd_dakm(iht) = topology_data%da_km * topology_data%sub_fr(inm1)
        hydrology_data%rch_dakm(inm1) = hydrology_data%hyd_dakm(iht)
        if (topology_data%iroutunit == 1) then
          j1 = topology_data%hru1(inm1) - 1
          do j = 1, topology_data%hrutot(inm1)
            jseq = j1 + j
            topology_data%hru_fr(jseq) = 0.
            topology_data%hru_dafr(jseq) = 0.
          end do
        end if

      case (2)  ! ROUTE command
        hydrology_data%hyd_dakm(iht) = hydrology_data%hyd_dakm(inm2)
        hydrology_data%rch_dakm(inm1) = hydrology_data%hyd_dakm(inm2)

      case (3)  ! ROUTRES command
        hydrology_data%hyd_dakm(iht) = hydrology_data%hyd_dakm(inm2)

      case (5)  ! ADD command
        hydrology_data%hyd_dakm(iht) = hydrology_data%hyd_dakm(inm1) + hydrology_data%hyd_dakm(inm2)

      case (17)  ! ROUTEUNIT command
        hydrology_data%hyd_dakm(iht) = rnm1
        j1 = topology_data%hru1(inm2) - 1
        do j = 1, topology_data%hrutot(inm2)
          jseq = j1 + j
          topology_data%hru_fr(jseq) = topology_data%hru_fr(jseq) + hydrology_data%hru_rufr(inm1, j) * &
            hydrology_data%daru_km(inm2, inm1) / topology_data%sub_km(inm2)
          topology_data%hru_dafr(jseq) = topology_data%hru_dafr(jseq) + hydrology_data%hru_rufr(inm1, j) * &
            hydrology_data%daru_km(inm2, inm1) / topology_data%da_km
        end do

      case (18)  ! ROUTEOVER command
        hydrology_data%hyd_dakm(iht) = hydrology_data%hyd_dakm(inm2)

      end select
    end do
    indices_data%idum = loop_index_idum

    return
  end subroutine rteinit
end module swat_rteinit_kernel
