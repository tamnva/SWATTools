module swat_readsdr_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: hydrology_data, indices_data
  implicit none
  private
  public :: readsdr
contains

  subroutine readsdr

    !> @brief This subroutine reads data from the HRU/subbasin management input file
    !!
    !! @details
    !! (.mgt). This file contains data related to management practices used in
    !! The HRU/subbasin.
    !! |urban.dat
    !! |daily
    !! @param[out] hydrology_data%drain_co(:)
    !!     drainage coefficient (units: mm/day)
    !! @param[out] hydrology_data%latksatf(:)
    !!     multiplication factor to determine conk(j1,j) from sol_k(j1,j) for HRU
    !! @param[out] hydrology_data%pc(:)
    !!     pump capacity (default pump capacity = 1.042mm/hr or 25mm/day) (units: mm/hr)
    !! @param[out] hydrology_data%re(:)
    !!     effective radius of drains (units: mm)
    !! @param[out] hydrology_data%sdrain(:)
    !!     distance between two drain tubes or tiles (units: mm)
    !! @param[out] hydrology_data%sstmaxd(:)
    !!     static maximum depressional storage; read from .sdr (units: mm)
    !! @par Local definitions
    !! - eof: end of file flag (=-1 if eof, else = 0)
    !! - day: day operation occurs
    !! - mgt_op: operation code number 0 end of rotation year 1 plant/beginning of growing season
    !! - mgt1i: first management parameter out of .mgt file (definition changes depending on mgt_op)
    !! - mgt2i: second management parameter out of .mgt file (definition changes depending on
    !! - mgt2i: mgt_op)
    !! - mgt3i: third management parameter out of .mgt file (definition changes depending on mgt_op)
    !! - mgt4: fourth management parameter out of .mgt file (definition changes depending on mgt_op)
    !! - mgt5: fifth management parameter out of .mgt file (definition changes depending on mgt_op)
    !! - mgt6: sixth management parameter out of .mgt file (definition changes depending on mgt_op)
    !! - mgt7: seventh management parameter out of .mgt file (definition changes depending on
    !! - mgt7: mgt_op)
    !! - mgt8: eighth management parameter out of .mgt file (definition changes depending on mgt_op)
    !! - mgt9: ninth management parameter out of .mgt file (definition changes depending on mgt_op)
    !! - titldum: title line from input dataset (units: NA)
    !! @par Called routines
    !! - SWAT: Jdt
    !!


    ! Local variables
    character (len=80) :: titldum
    integer(int64) :: eof
    integer(int64) :: mon, day, mgt_op, mgt2i, mgt1i
    real(real64) :: mgt6, mgt9, mgt4, mgt5, mgt7, mgt8

    do
      read (112, 5000, iostat=eof) titldum
      if (eof < 0) exit
      ! Read scheduled operations
      read (112, *, iostat=eof) hydrology_data%re(indices_data%ihru)
      if (eof < 0) exit
      read (112, *, iostat=eof) hydrology_data%sdrain(indices_data%ihru)
      if (eof < 0) exit
      read (112, *, iostat=eof) hydrology_data%drain_co(indices_data%ihru)
      if (eof < 0) exit
      read (112, *, iostat=eof) hydrology_data%pc(indices_data%ihru)
      if (eof < 0) exit
      read (112, *, iostat=eof) hydrology_data%latksatf(indices_data%ihru)
      if (eof < 0) exit
      read (112, *, iostat=eof) hydrology_data%sstmaxd(indices_data%ihru)
      if (eof < 0) exit
    end do

    close (112)

    return
    5000 format (a)

  end subroutine readsdr
end module swat_readsdr_kernel
