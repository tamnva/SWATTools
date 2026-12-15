module swat_hruallo_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_caps_kernel, only: caps
  use parm, only: hydrology_data, management_data, pesticide_data, topology_data
  implicit none
  private
  public :: hruallo
contains

  subroutine hruallo

    !> @brief This subroutine calculates the number of management operation types, etc.
    !!
    !! @details
    !! used in the simulation. These values are used to allocate array sizes for
    !! processes occurring in the HRU.
    !! @param[out] management_data%mapp
    !!     max number of applications
    !! @param[out] topology_data%mcr
    !!     max number of crops grown per year
    !! @param[out] management_data%mcut
    !!     max number of cuttings per year
    !! @param[out] management_data%mgr
    !!     max number of grazings per year
    !! @param[out] topology_data%mlyr
    !!     max number of soil layers
    !! @param[out] management_data%mnr
    !!     max number of years of rotation
    !! @param[out] pesticide_data%pstflg(:)
    !!     flag for types of pesticide used in watershed array location is pesticide ID number 0:
    !!     pesticide not used 1: pesticide used
    !! @param[out] ap_af
    !!     number of autofertilizer operations in mgt file
    !! @param[out] ap_ai
    !!     number of autoirrigation operations in mgt file
    !! @param[out] ap_cc
    !!     number of continuous cuuting operations in mgt
    !! @param[out] ap_cf
    !!     number of continuous fertilization operations in mgt
    !! @param[out] ap_ci
    !!     number of continuous irrigation operations in mgt
    !! @param[out] ap_f
    !!     number of fertilizer operations in mgt file
    !! @param[out] ap_i
    !!     number of irrigation operations in mgt file
    !! @param[out] ap_p
    !!     number of pesticide operations in mgt file
    !! @param[out] ap_r
    !!     number of release/impound operations in mgt file
    !! @param[out] ap_s
    !!     number of sweep operations in mgt file
    !! @param[out] ap_t
    !!     number of tillage operations in mgt file
    !! @param[out] chmfile
    !!     HRU soil chemical data file name (.chm) (units: NA)
    !! @param[out] cut
    !!     number of harvest only operations in mgt file
    !! @param[out] depth(:)
    !!     depth to bottom of soil layer (units: mm)
    !! @param[out] eof
    !!     end of file flag (=-1 if eof, else =0)
    !! @param[out] grz
    !!     number of grazing operations in mgt file
    !! @param[out] hkll
    !!     number of harvest/kill operations in mgt file
    !! @param[out] hru
    !!     number of HRUs in subbasin
    !! @param[out] hrufile
    !!     name of HRU general data file name (.hru) (units: NA)
    !! @param[out] ii
    !!     counter
    !! @param[out] j
    !!     counter
    !! @param[out] k
    !!     counter
    !! @param[out] kll
    !!     number of kill operations in mgt file
    !! @param[out] lyrtot
    !!     total number of layers in profile
    !! @param[out] mgt_op
    !!     manangement operation code
    !! @param[out] mgt1i
    !!     sixth parameter in mgt file operation line
    !! @param[out] mgtfile
    !!     HRU management data file name (.mgt) (units: NA)
    !! @param[out] plt
    !!     number of plant operations in mgt file
    !! @param[out] pstnum
    !!     pesticide ID number from database file
    !! @param[out] rot
    !!     number of years in rotation used in HRU
    !! @param[out] solfile
    !!     HRU soil data file name (.sol) (units: NA)
    !! @param[out] titldum
    !!     input lines in .sub that are not processed (units: NA)
    !! @par Called routines
    !! - Intrinsic: Max
    !! - SWAT: caps
    !!

    ! Local variables
    integer(int64) :: ilnds, kk, mcri

    character (len=13) :: hrufile, mgtfile, solfile, chmfile
    character (len=80) :: titldum
    integer(int64) :: eof, j, k, lyrtot
    integer(int64) :: mgt1i, pstnum
    integer(int64) :: mgt_op
    integer(int64) :: iopera_sub
    real(real64) :: depth(25)

    do j= topology_data%mhru1, topology_data%mhru
      mgtfile = ""
      solfile = ""
      chmfile = ""
      read (25, 5300, iostat=eof)hrufile, mgtfile, solfile, chmfile, ilnds
      if (eof < 0) return
      if (ilnds > 0) then
        hydrology_data%ils_nofig = 1
      end if
      call caps(mgtfile)
      call caps(solfile)
      call caps(chmfile)
      open (9, file=solfile, recl=350)
      ! Calculate # of soil layers in profile
      depth = 0.
      lyrtot = 0
      read (9, 6000) titldum
      read (9, 6000) titldum
      read (9, 6000) titldum
      read (9, 6000) titldum
      read (9, 6000) titldum
      read (9, 6000) titldum
      read (9, 6000) titldum
      read (9, 6100) (depth(k), k = 1, 25)
      do k = 1, 25
        if (depth(k) <= 0.001) lyrtot = k - 1
        if (depth(k) <= 0.001) exit
      end do
      topology_data%mlyr = max(topology_data%mlyr, lyrtot)
      close (9)
      open (10, file=mgtfile)

      ! Calculate max number of operations per hru
      iopera_sub = 1
      mcri = 0
      do kk = 1, 30
        read (10, 6000) titldum
      end do

      do kk = 1, 2000  ! Nbs 8/25/23
        read (10, 6300, iostat=eof) mgt_op, mgt1i
        if (eof < 0) exit
        if (mgt_op == 1) then
          mcri = mcri + 1
        end if
        if (mgt_op == 4 .and. mgt1i > 0) pesticide_data%pstflg(mgt1i) = 1
        iopera_sub = iopera_sub + 1
      end do
      management_data%iopera = max(management_data%iopera, iopera_sub)
      topology_data%mcr = max(topology_data%mcr, mcri)

      close (10)  ! Nubz test

      open (11, file=chmfile)
      eof = 0
      do
        do k = 1, 11
          read (11, 6000, iostat=eof) titldum
          if (eof < 0) exit
        end do
        if (eof < 0) exit
        do
          pstnum = 0
          read (11, *, iostat=eof) pstnum
          if (eof < 0) exit
          if (pstnum > 0) pesticide_data%pstflg(pstnum) = 1
        end do
        if (eof < 0) exit
      end do
      close (11)
    end do  ! Hru loop

    return
    5000 format (6a)
    5001 format (a1, 9x, 5i6)
    5002 format(a)
    5100 format (20a4)
    5200 format (10i4)
    5300 format (4a13, 52x, i6)
    6000 format (a80)
    6100 format (27x, 25f12.2)
    6200 format (1x, i3)
    6300 format (16x, i2, 1x, i4)
  end subroutine hruallo
end module swat_hruallo_kernel
