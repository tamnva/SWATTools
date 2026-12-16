module swat_readru_kernel
use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: hydrology_data, indices_data, sediment_data, topology_data
  implicit none
  private
  public :: readru
contains

  subroutine readru

    !> @brief This subroutine reads data from the sub input file (.sub).
    !!
    !! @details
    !! This file contains data related to routing .
    !! @param[out] da_ru
    !!     area of routing unit (units: ha)
    !! @param[out] ovsl
    !!     average slope length (units: (m))
    !! @param[out] ovs_ru
    !!     average slope steepness (units: (m))
    !! @param[out] ovn_ru
    !!     Manning's N value overland flow
    !! @param[out] chl_ru
    !!     channel length (units: (km))
    !! @param[out] chs_ru
    !!     ave slope (units: (m/m))
    !! @param[out] chw_ru
    !!     ave width (units: (mm/km))
    !! @param[out] chk_ru
    !!     eff hydr cond (units: (mm/hr))
    !! @param[out] chn_ru
    !!     Manning's N tributary channels
    !!

    ! Local variables
    integer(int64) :: ix, j
    real(real64) :: chk_ru, chl_ru, chn_ru, chs_ru, chw_ru, da_ru, ovn_ru, ovs, ovsl, sumk, tck

    character (len=80) :: titldum
    integer(int64) :: eof

    eof = 0
    do
      read (113, 5000, iostat=eof) titldum
      if (eof < 0) exit
      read (113, *, iostat=eof) da_ru
      if (eof < 0) exit
      read (113, *, iostat=eof) ovsl
      if (eof < 0) exit
      read (113, *, iostat=eof) ovs
      if (eof < 0) exit
      read (113, *, iostat=eof) ovn_ru
      if (eof < 0) exit
      read (113, *, iostat=eof) chl_ru
      if (eof < 0) exit
      read (113, *, iostat=eof) chs_ru
      if (eof < 0) exit
      read (113, *, iostat=eof) chw_ru
      if (eof < 0) exit
      read (113, *, iostat=eof) chk_ru
      if (eof < 0) exit
      read (113, *, iostat=eof) chn_ru
      if (eof < 0) exit
      exit
    end do

    if (ovsl < 1.e-6) ovsl = 50.

    do j = 1, topology_data%hrutot(indices_data%i)
      read (113, *) ix, hydrology_data%hru_rufr(hydrology_data%iru, j)
    end do

    ! Compute weighted K factor for sediment transport capacity
    sumk = 0.
    do j = 1, topology_data%hrutot(indices_data%i)
      sumk = sumk + sediment_data%usle_k(j) * hydrology_data%hru_rufr(hydrology_data%iru, j)
    end do
    hydrology_data%ru_k(indices_data%isub, hydrology_data%iru) = sumk
    hydrology_data%ru_ovsl(indices_data%isub, hydrology_data%iru) = ovsl
    hydrology_data%ru_ovs(indices_data%isub, hydrology_data%iru) = ovs
    ! FIXME: The original SWAT2012 reader commented out the read of tck, leaving
    ! this sediment transport coefficient undefined. Confirm the .ru input layout
    ! and intended default before restoring the read.
    hydrology_data%ru_ktc(indices_data%isub, hydrology_data%iru) = tck

    5000 format (a)
    return
  end subroutine readru
end module swat_readru_kernel
