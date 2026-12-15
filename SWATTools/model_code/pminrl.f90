module swat_pminrl_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, indices_data, phosphorus_data, soil_data, topology_data
  implicit none
  private
  public :: pminrl
contains

  subroutine pminrl

    !> @brief This subroutine computes p flux between the labile, active mineral
    !!
    !! @details
    !! And stable mineral p pools.
    !! bk |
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
    !! @param[out] phosphorus_data%rmp1tl
    !!     amount of phosphorus moving from the labile mineral pool to the active mineral pool in
    !!     the soil profile on the current day in the HRU (units: kg P/ha)
    !! @param[out] phosphorus_data%roctl
    !!     amount of phosphorus moving from the active mineral pool to the stable mineral pool in
    !!     the soil profile on the current day in the HRU (units: kg P/ha)
    !! @par Local definitions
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
    real(real64), parameter :: bk = .0006
    integer(int64) :: j, l
    real(real64) :: rto, rmn1, roc

    j = indices_data%ihru

    rto = 0.
    rto = phosphorus_data%psp(j) / (1.-phosphorus_data%psp(j))

    do l = 1, soil_data%sol_nly(j)
      rmn1 = 0.
      rmn1 = (phosphorus_data%sol_solp(l, j) - phosphorus_data%sol_actp(l, j) * rto)
      ! Mike changed/added per isabelle beaudin's email from 01/21/09
      if (rmn1 > 0.) rmn1 = rmn1 * 0.1
      if (rmn1 < 0.) rmn1 = rmn1 * 0.6
      ! Mike changed/added per isabelle beaudin's email from 01/21/09
      rmn1 = min(rmn1, phosphorus_data%sol_solp(l, j))

      roc = 0.
      roc = bk * (4. * phosphorus_data%sol_actp(l, j) - phosphorus_data%sol_stap(l, j))
      if (roc < 0.) roc = roc * .1
      roc = min(roc, phosphorus_data%sol_actp(l, j))

      phosphorus_data%sol_stap(l, j) = phosphorus_data%sol_stap(l, j) + roc
      if (phosphorus_data%sol_stap(l, j) < 0.) phosphorus_data%sol_stap(l, j) = 0.

      phosphorus_data%sol_actp(l, j) = phosphorus_data%sol_actp(l, j) - roc + rmn1
      if (phosphorus_data%sol_actp(l, j) < 0.) phosphorus_data%sol_actp(l, j) = 0.

      phosphorus_data%sol_solp(l, j) = phosphorus_data%sol_solp(l, j) - rmn1
      if (phosphorus_data%sol_solp(l, j) < 0.) phosphorus_data%sol_solp(l, j) = 0.

      if (indices_data%curyr > control_data%nyskip) then
        phosphorus_data%wshd_pas = phosphorus_data%wshd_pas + roc * topology_data%hru_dafr(j)
        phosphorus_data%wshd_pal = phosphorus_data%wshd_pal + rmn1 * topology_data%hru_dafr(j)
        phosphorus_data%roctl = phosphorus_data%roctl + roc
        phosphorus_data%rmp1tl = phosphorus_data%rmp1tl + rmn1
      end if

    end do

    return
  end subroutine pminrl
end module swat_pminrl_kernel
