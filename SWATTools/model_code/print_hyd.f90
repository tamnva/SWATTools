module swat_print_hyd_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use parm, only: control_data, hydrology_data, indices_data, topology_data
  implicit none
  private
  public :: print_hyd
contains

  subroutine print_hyd

    !> @brief This subroutine summarizes data for subbasins with multiple HRUs and
    !!
    !!

    ! Local variables
    integer(int64) :: ij

    ! Mauro/jerry whittaker hourly output file
    if (control_data%iphr > 0 .and. indices_data%curyr > control_data%nyskip) then
      do ij = 1, control_data%nstep
        write (83, 1000) control_data%iyr, indices_data%i, ij, topology_data%ihout, hydrology_data%hhvaroute(2, topology_data%ihout, ij)
      end do
      1000 format (4i6, 1x, e10.5)
    end if
    ! End hourly codes

    return
  end subroutine print_hyd
end module swat_print_hyd_kernel
