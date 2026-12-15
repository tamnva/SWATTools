module swat_rsedaa_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: hydrology_data, output_data, topology_data
  implicit none
  private
  public :: rsedaa
contains

  subroutine rsedaa(years)

    !> @brief This subroutine writes the annual reach output to the .sed file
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
    real(real64), intent (in) :: years

    ! Local variables
    integer(int64) :: ii

    integer(int64) :: j

    do j = 1, topology_data%subtot
      write (84, 5000) j, topology_data%subgis(j), years, hydrology_data%rch_dakm(j), &
        output_data%rchaao(3, j), output_data%rchaao(4, j), (output_data%rchaao(ii, j), ii=42, 58)
    end do

    return
    5000 format ('REACH ', i6, 1x, i8, 1x, f5.1, 20e12.4)
  end subroutine rsedaa
end module swat_rsedaa_kernel
