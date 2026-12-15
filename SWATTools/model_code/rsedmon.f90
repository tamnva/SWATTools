module swat_rsedmon_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use parm, only: control_data, hydrology_data, output_data, topology_data
  implicit none
  private
  public :: rsedmon
contains

  subroutine rsedmon(mdays)

    !> @brief This subroutine writes the monthly reach output to the .sed file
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

    ! Input variables
    integer(int64), intent(in) :: mdays

    ! Local variables
    integer(int64) :: ii

    integer(int64) :: j

    do j = 1, topology_data%subtot
      output_data%rchmono(58, j) = output_data%rchmono(58, j)/dfloat(mdays)
      write (84, 5000) j, topology_data%subgis(j), control_data%mo_chk, hydrology_data%rch_dakm(j), &
        output_data%rchmono(3, j), output_data%rchmono(4, j), (output_data%rchmono(ii, j), ii=42, 58)
    end do

    return
    5000 format ('REACH ', i6, 1x, i8, 1x, i5, 20e12.4)
  end subroutine rsedmon
end module swat_rsedmon_kernel
