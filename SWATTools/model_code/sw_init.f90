module swat_sw_init_kernel
use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: soil_data, topology_data, water_state_data
  implicit none
  private
  public :: sw_init
contains

  subroutine sw_init

    ! Local variables
    integer(int64) :: j, k
    real(real64) :: sw_lo, sw_lo10, sw_up, sw_up10, thick

    integer(int64) :: ly
    real(real64) :: dep_prev
    character (len=80) :: titldum
    character (len=80) :: header

    open (1234, file='sw_data.in')
    open (1235, file='sw_data.out')

    write (1235, 100)
    100 format (2x,'HRU', 8x,'SOIL LAYER - SOL_ST(mm)', /, 12x,'    1           2           3           4           5                  &
      &           6           7           8           9          10')

    read (1234, *) titldum
    read (1234, *) header

    do j = 1, topology_data%nhru
      read (1234, *) k, sw_up10, sw_lo10
      dep_prev = 0.
      do ly = 1, soil_data%sol_nly(j)
        if (dep_prev < 100. .and. soil_data%sol_z(ly, j) < 100.) then
          water_state_data%sol_st(ly, j) = sw_up10 * soil_data%sol_ul(ly, j)
        end if
        if (dep_prev < 100. .and. soil_data%sol_z(ly, j) > 100.) then
          thick = soil_data%sol_z(ly, j) - dep_prev
          sw_up = (100. - dep_prev) / thick * soil_data%sol_ul(ly, j)
          sw_lo = (soil_data%sol_z(ly, j) - 100.) / thick * soil_data%sol_ul(ly, j)
          water_state_data%sol_st(ly, j) = sw_up10 * sw_up + sw_lo10 * sw_lo
        end if
        if (dep_prev > 100. .and. soil_data%sol_z(ly, j) > 100.) then
          water_state_data%sol_st(ly, j) = sw_lo10 * soil_data%sol_ul(ly, j)
        end if
        dep_prev = soil_data%sol_z(ly, j)
      end do
      write (1235, 101) j, (water_state_data%sol_st(ly, j), ly = 1, soil_data%sol_nly(j))
    end do

    101 format (1x, i4, 10f12.3)
    close (1234)
    close (1235)

    return
  end subroutine sw_init
end module swat_sw_init_kernel
