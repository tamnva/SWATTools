module swat_rseday_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use parm, only: control_data, hydrology_data, output_data, topology_data
  implicit none
  private
  public :: rseday
contains

  subroutine rseday

    !> @brief This subroutine writes the daily reach output to the .sed file
    !!
    !! @param[in] hydrology_data%rch_dakm(:)
    !!     total drainage area contributing to flow at the outlet (pour point) of the reach in
    !!     square kilometers (units: km**2)
    !! @param[in] topology_data%subgis(:)
    !!     GIS code printed to output files(output.sub,.rch)
    !! @param[in] topology_data%subtot
    !!     number of subbasins in watershed
    !! @par Local definitions
    !! - ii: counter
    !! - j: counter (reach number)
    !!

    ! Local variables
    integer(int64) :: ii

    integer(int64) :: j

    do j = 1, topology_data%subtot
      write (84, 5000) j, topology_data%subgis(j), control_data%iida, hydrology_data%rch_dakm(j), &
        output_data%rchdy(5, j), output_data%rchdy(6, j), (output_data%rchdy(ii, j), ii=43, 59)
    end do

    return
    5000 format ('REACH ', i6, 1x, i8, 1x, i5, 20e12.4)
  end subroutine rseday
end module swat_rseday_kernel
