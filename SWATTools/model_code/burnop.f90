module swat_burnop_kernel
use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: carbon_data, indices_data, management_data, nitrogen_data, phosphorus_data, &
    & plant_data
  implicit none
  private
  public :: burnop
contains

  subroutine burnop

    !> @brief This subroutine performs all management operations
    !!
    !! @param[in] ibrn
    !!     counter in readmgt
    !! @param[in] iburn(:
    !!     date of burning (units: julian date)
    !! @param[in] management_data%burn_frlb
    !!     fraction of biomass and residue that burn(input in management file) range (0 - 1.0)
    !! @param[in] management_data%nro
    !!     sequence number of year in rotation
    !! @param[in] phub
    !!     heat units to schedule burning
    !! @param[in] pburn
    !!     amount of phosphorus that burns - removed from plant phosphorus and added to soil organic
    !!     phosphorus
    !!

    ! Local variables
    real(real64) :: pburn, xx

    integer(int64) :: j

    j = indices_data%ihru

    xx = management_data%burn_frlb
    plant_data%bio_ms(j) = plant_data%bio_ms(j) * xx
    plant_data%plantn(j) = plant_data%plantn(j) * xx
    pburn = plant_data%plantp(j) * xx
    phosphorus_data%sol_orgp(1, j) = phosphorus_data%sol_orgp(1, j) + pburn
    plant_data%plantp(j) = plant_data%plantp(j) - pburn
    plant_data%sol_rsd(1, j) = plant_data%sol_rsd(1, j) * xx
    nitrogen_data%sol_fon(1, j) = nitrogen_data%sol_fon(1, j) * xx
    nitrogen_data%sol_aorgn(1, j) = nitrogen_data%sol_aorgn(1, j) * xx
    nitrogen_data%sol_orgn(1, j) = nitrogen_data%sol_orgn(1, j) * xx

    ! Insert new biomss by zhang
    ! =================================
    if (carbon_data%cswat == 2) then
      carbon_data%sol_lm(1, j) = carbon_data%sol_lm(1, j) * xx
      carbon_data%sol_ls(1, j) = carbon_data%sol_ls(1, j) * xx
      carbon_data%sol_lsc(1, j) = carbon_data%sol_lsc(1, j) * xx
      carbon_data%sol_lsn(1, j) =carbon_data%sol_lsn(1, j) * xx
      carbon_data%sol_lmc(1, j) = carbon_data%sol_lmc(1, j) * xx
      carbon_data%sol_lmn(1, j) = carbon_data%sol_lmn(1, j) * xx
      carbon_data%sol_lsl(1, j) = carbon_data%sol_lsl(1, j) * xx

      carbon_data%emitc_d(j) = carbon_data%emitc_d(j) + plant_data%bio_ms(j) * (1.-xx)
      carbon_data%emitc_d(j) = carbon_data%emitc_d(j) + plant_data%sol_rsd(1, j) * (1.-xx)
    end if
    ! Insert new biomss by zhang
    ! =================================

    return
  end subroutine burnop
end module swat_burnop_kernel
