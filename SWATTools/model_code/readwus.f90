module swat_readwus_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: hydrology_data, indices_data, topology_data
  implicit none
  private
  public :: readwus
contains

  subroutine readwus

    !> @brief This subroutine reads data from the HRU/subbasin water use input file
    !!
    !! @details
    !! (.wus). The water use file extracts water from the subbasin and it is
    !! Considered to be lost from the watershed. These variables should be used
    !! To remove water transported outside the watershed.
    !! @param[in] indices_data%i
    !!     HRU number
    !! @param[out] hydrology_data%wudeep(:,:)
    !!     average daily water removal from the deep aquifer for the month (units: 10^4 m^3/day)
    !! @param[out] hydrology_data%wupnd(:,:)
    !!     average daily water removal from the pond for the month (units: 10^4 m^3/day)
    !! @param[out] hydrology_data%wurch(:,:)
    !!     average daily water removal from the reach for the month (units: 10^4 m^3/day)
    !! @param[out] hydrology_data%wushal(:,:)
    !!     average daily water removal from the shallow aquifer for the month (units: 10^4 m^3/day)
    !! @par Local definitions
    !! - eof: end of file flag
    !! - mon: counter
    !! - titldum: title line of .wus file (units: NA)
    !!


    ! Local variables
    character (len=80) :: titldum
    integer(int64) :: eof, mon, j
    real(real64) :: swupnd(12), swush(12), swudp(12)

    eof = 0
    swupnd = 0.
    swush = 0.
    swudp = 0.

    do
      read (105, 5300, iostat=eof) titldum
      if (eof < 0) exit
      read (105, 5300, iostat=eof) titldum
      if (eof < 0) exit
      read (105, 5300, iostat=eof) titldum
      if (eof < 0) exit
      read (105, 5100, iostat=eof) (swupnd(mon), mon = 1, 6)
      if (eof < 0) exit
      read (105, 5100, iostat=eof) (swupnd(mon), mon = 7, 12)
      if (eof < 0) exit
      read (105, 5100, iostat=eof) (hydrology_data%wurch(mon, indices_data%i), mon = 1, 6)
      if (eof < 0) exit
      read (105, 5100, iostat=eof) (hydrology_data%wurch(mon, indices_data%i), mon = 7, 12)
      if (eof < 0) exit
      read (105, 5100, iostat=eof) (swush(mon), mon = 1, 6)
      if (eof < 0) exit
      read (105, 5100, iostat=eof) (swush(mon), mon = 7, 12)
      if (eof < 0) exit
      read (105, 5100, iostat=eof) (swudp(mon), mon = 1, 6)
      if (eof < 0) exit
      read (105, 5100, iostat=eof) (swudp(mon), mon = 7, 12)
      exit
    end do

    do j = 1, topology_data%hrutot(indices_data%i)
      indices_data%ihru = 0
      indices_data%ihru = topology_data%nhru + j
      do mon = 1, 12
        hydrology_data%wupnd(mon, indices_data%ihru) = swupnd(mon)
        hydrology_data%wushal(mon, indices_data%ihru) = swush(mon)
        hydrology_data%wudeep(mon, indices_data%ihru) = swudp(mon)
      end do
    end do

    close (105)

    return
    5100 format (6f10.1)
    5300 format (a80)
  end subroutine readwus
end module swat_readwus_kernel
