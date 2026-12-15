module swat_soil_write_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: carbon_data, hydrology_data, indices_data, nitrogen_data, phosphorus_data, &
    & plant_data, soil_data, topology_data
  implicit none
  private
  public :: soil_write
contains

  subroutine soil_write

    !> @brief This subroutine writes output to the output.sol file
    !!
    !!


    ! Local variables
    integer(int64) :: j, l
    real(real64) :: solp_t, solno3_t, solorgn_t, solorgp_t

    do j = 1, topology_data%nhru
      solp_t = 0.
      solno3_t = 0.
      solorgn_t = 0.
      solorgp_t = 0.
      do l = 1, soil_data%sol_nly(j)
        solp_t = solp_t + phosphorus_data%sol_solp(l, j)
        solno3_t = solno3_t + nitrogen_data%sol_no3(l, j)

        ! By Zhang
        ! ============
        if (carbon_data%cswat == 0) then
          solorgn_t = solorgn_t + nitrogen_data%sol_orgn(l, j)
        end if
        if (carbon_data%cswat == 1) then
          solorgn_t = solorgn_t + carbon_data%sol_n(l, j)
        end if
        if (carbon_data%cswat == 2) then
          solorgn_t = solorgn_t + carbon_data%sol_hsn(l, j) + carbon_data%sol_hpn(l, j)
        end if
        ! By Zhang
        ! ============

        solorgp_t = solorgp_t + phosphorus_data%sol_orgp(l, j)
      end do
      write (121, 1000) indices_data%i, topology_data%subnum(j), topology_data%hruno(j), plant_data%sol_rsd(1, j), solp_t, &
        solno3_t, solorgn_t, solorgp_t, hydrology_data%cnday(j)
    end do

    return
    1000 format ('SNU   ', i4, 1x, a5, a4, 1x, 6f10.2)
  end subroutine soil_write
end module swat_soil_write_kernel
