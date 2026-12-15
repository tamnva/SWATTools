module swat_readlup_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use swat_jdt_kernel, only: jdt
  use parm, only: control_data, indices_data, management_data, output_data
  implicit none
  private
  public :: readlup
contains

  subroutine readlup

    !> @brief This subroutine reads data from the HRU/subbasin management input file
    !!
    !! @details
    !! (.mgt). This file contains data related to management practices used in
    !! The HRU/subbasin.
    !! |urban.dat
    !! |daily
    !! @par Local definitions
    !! - eof: end of file flag (=-1 if eof, else = 0)
    !! @par Called routines
    !! - SWAT: Jdt
    !!

    ! Local variables
    integer(int64) :: iday, iyear
    character*13 fnam
    integer(int64) :: eof

    ! Read lup file
    do
      read (122, 100, iostat=eof) management_data%no_up, indices_data%mo, iday, iyear, fnam
      if (eof < 0) exit
      if (management_data%no_up == 0) exit

      ! Compute julian days
      management_data%ida_lup(management_data%no_up) = jdt(control_data%ndays, iday, indices_data%mo)
      control_data%iyr_lup(management_data%no_up) = iyear

      output_data%fname(management_data%no_up) = fnam
    end do

    100 format (4i5, 1x, a)

    return
  end subroutine readlup
end module swat_readlup_kernel
