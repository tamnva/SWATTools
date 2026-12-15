module swat_layersplit_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: carbon_data, indices_data, nitrogen_data, phosphorus_data, salinity_data, &
    & septic_data, soil_data
  implicit none
  private
  public :: layersplit
contains

  subroutine layersplit(dep_new)

    ! Input variables
    real(real64), intent(in) :: dep_new

    ! Local variables
    integer(int64) :: jj
    real(real64) :: xx
    integer(int64) :: nly, n, j
    integer(int64) :: flag
    nly = soil_data%sol_nly(indices_data%ihru)

    ! Create a septic layer
    ! Changed all sol_zmx(ihru) in subroutine to dep_new 1/27/09 gsm
    flag = 0

    do j = 2, nly
      xx = 0.
      xx = abs(dep_new - soil_data%sol_z(j, indices_data%ihru))
      ! If values are within 10 mm of one another, reset boundary
      if (xx < 10.) then
        soil_data%sol_z(j, indices_data%ihru) = dep_new
        exit
      end if

      ! Set a soil layer at dep_new and adjust all lower layers
      if (soil_data%sol_z(j, indices_data%ihru) > dep_new) then
        flag = 1
        soil_data%sol_nly(indices_data%ihru) = soil_data%sol_nly(indices_data%ihru) + 1
        nly = nly + 1
        jj = 0
        jj = j + 1
        do n = nly, jj, -1
          soil_data%sol_z(n, indices_data%ihru) = soil_data%sol_z(n-1, indices_data%ihru)
          soil_data%sol_bd(n, indices_data%ihru) = soil_data%sol_bd(n-1, indices_data%ihru)
          soil_data%sol_awc(n, indices_data%ihru) = soil_data%sol_awc(n-1, indices_data%ihru)
          soil_data%sol_k(n, indices_data%ihru) = soil_data%sol_k(n-1, indices_data%ihru)
          carbon_data%sol_cbn(n, indices_data%ihru) = carbon_data%sol_cbn(n-1, indices_data%ihru)
          soil_data%sol_rock(n, indices_data%ihru) = soil_data%sol_rock(n-1, indices_data%ihru)  ! Armen 13 Jan 2008 MJW rev 490
          soil_data%sol_clay(n, indices_data%ihru) = soil_data%sol_clay(n-1, indices_data%ihru)
          soil_data%sol_sand(n, indices_data%ihru) = soil_data%sol_sand(n-1, indices_data%ihru)  ! Claire 2 Dec 2009 MJW rev 490
          soil_data%sol_silt(n, indices_data%ihru) = soil_data%sol_silt(n-1, indices_data%ihru)  ! Claire 2 Dec 2009 MJW rev 490
          salinity_data%sol_ec(n, indices_data%ihru) = salinity_data%sol_ec(n-1, indices_data%ihru)
          nitrogen_data%sol_no3(n, indices_data%ihru) = nitrogen_data%sol_no3(n-1, indices_data%ihru)
          nitrogen_data%sol_orgn(n, indices_data%ihru) = nitrogen_data%sol_orgn(n-1, indices_data%ihru)
          phosphorus_data%sol_orgp(n, indices_data%ihru) = phosphorus_data%sol_orgp(n-1, indices_data%ihru)
          phosphorus_data%sol_solp(n, indices_data%ihru) = phosphorus_data%sol_solp(n-1, indices_data%ihru)
          carbon_data%sol_mc(n, indices_data%ihru) = carbon_data%sol_mc(n-1, indices_data%ihru)
          carbon_data%sol_mn(n, indices_data%ihru) = carbon_data%sol_mn(n-1, indices_data%ihru)
          carbon_data%sol_mp(n, indices_data%ihru) = carbon_data%sol_mp(n-1, indices_data%ihru)
          carbon_data%sol_n(n, indices_data%ihru) = carbon_data%sol_n(n-1, indices_data%ihru)
          phosphorus_data%sol_ph(n, indices_data%ihru) = phosphorus_data%sol_ph(n-1, indices_data%ihru)  ! MJW rev 490
          phosphorus_data%sol_cal(n, indices_data%ihru) = phosphorus_data%sol_cal(n-1, indices_data%ihru)  ! MJW rev 490

        end do
        soil_data%sol_z(j, indices_data%ihru) = dep_new
      end if
      if (flag == 1) exit
    end do

    septic_data%iseptic = j
  end subroutine layersplit
end module swat_layersplit_kernel
