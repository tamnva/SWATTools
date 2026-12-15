module swat_readtill_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: indices_data, management_data
  implicit none
  private
  public :: readtill
contains

  subroutine readtill

    !> @brief This subroutine reads input data from tillage database (till.dat)
    !!
    !! @param[in] topology_data%mtil
    !!     maximum number of tillage operations in till.dat
    !! @param[out] management_data%deptil(:)
    !!     depth of mixing caused by operation (units: mm)
    !! @param[out] management_data%effmix(:)
    !!     mixing efficiency of operation drainmod tile equations 06/2006
    !! @param[out] management_data%ranrns
    !!     random roughness of a given tillage operation drainmod tile equations 06/2006 (units: mm)
    !! @param[out] management_data%tillnm(:)
    !!     8-character name for the tillage operation (units: NA)
    !! @par Local definitions
    !! - eof: end of file flag
    !! - it: counter which represents the array storage number of the tillage data the array storage
    !! - it: number is used by the model to access data for a specific tillage operation
    !! - itnum: tillage code number (reference only)
    !!


    ! Local variables
    integer(int64) :: it, eof, j
    ! Drainmod tile equations  - addition random roughness 06/2006
    real(real64) :: emix, dtil,   rrns
    ! Drainmod tile equations  - addition random roughness 06/2006
    character (len=8) :: tlnm

    eof = 0

    j= indices_data%ihru

    do
      dtil = 0.
      emix = 0.
      it = 0
      ! Drainmod tile equations   06/2006
      rrns = 0.
      ! Drainmod tile equations   06/2006
      tlnm = ""

      ! Drainmod tile equations   06/2006
      read (105, 5000, iostat=eof) it, tlnm, emix, dtil, rrns
      ! Drainmod tile equations   06/2006

      if (eof < 0) exit

      if (it == 0) exit

      management_data%tillnm(it) = tlnm
      management_data%effmix(it) = emix
      management_data%deptil(it) = dtil
      ! Drainmod tile equations   06/2006
      management_data%ranrns(it) = rrns
      ! Drainmod tile equations   06/2006

    end do

    close (105)
    return
    ! Drainmod tile equations  - addition random roughness 06/2006
    5000 format (i4, 3x, a8, 8x, f8.3, 8x, f8.3, 8x, f8.3)
    ! Drainmod tile equations  - addition random roughness 06/2006
  end subroutine readtill
end module swat_readtill_kernel
