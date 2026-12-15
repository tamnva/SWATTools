module swat_lids_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_lid_cistern_kernel, only: lid_cistern
  use swat_lid_greenroof_kernel, only: lid_greenroof
  use swat_lid_porpavement_kernel, only: lid_porpavement
  use swat_lid_raingarden_kernel, only: lid_raingarden
  use parm, only: conservation_data
  implicit none
  private
  public :: lids
contains

  subroutine lids(sb, j, k, kk, lid_prec)
    ! Kk               |none          |LID index in *.lid files

    implicit none

    ! Input variables
    integer(int64), intent(in) :: sb, j, k, kk
    real(real64), intent(in) :: lid_prec

    conservation_data%lid_farea = 0.
    conservation_data%lid_farea_sum = 0.
    conservation_data%lid_qsurf_total = 0.
    conservation_data%lid_sw_add = 0.

    if (conservation_data%gr_onoff(sb, kk)==1) then
      conservation_data%lid_farea(j, 1) = conservation_data%gr_farea(sb, kk)
      call lid_greenroof(sb, j, k, kk, lid_prec)
    end if

    if (conservation_data%rg_onoff(sb, kk)==1) then
      conservation_data%lid_farea(j, 2) = conservation_data%rg_farea(sb, kk)
      call lid_raingarden(sb, j, k, kk, lid_prec)
    end if

    if (conservation_data%cs_onoff(sb, kk)==1) then
      conservation_data%lid_farea(j, 3) = conservation_data%cs_farea(sb, kk)
      if (conservation_data%cs_grcon(sb, kk)==0) then
        call lid_cistern(sb, j, k, kk, lid_prec)
      else
        call lid_cistern(sb, j, k, kk, conservation_data%lid_qsurf(j, 1))
        conservation_data%lid_qsurf(j, 1) = 0.
      end if
    end if

    if (conservation_data%pv_onoff(sb, kk)==1) then
      conservation_data%lid_farea(j, 4) = conservation_data%pv_farea(sb, kk)
      call lid_porpavement(sb, j, k, kk, lid_prec)
    end if

    return
  end subroutine lids
end module swat_lids_kernel
