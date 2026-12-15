module swat_urb_bmp_kernel
use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: indices_data, nitrogen_data, phosphorus_data, sediment_data, topology_data, &
    & water_flux_data
  implicit none
  private
  public :: urb_bmp
contains

  subroutine urb_bmp
    !> @brief This subroutine
    !!
    !!

    ! Local variables
    integer(int64) :: j
    real(real64) :: sednppm, sedppm, sedpppm, solnppm, solpppm, xx

    j = 0
    j = indices_data%ihru

    ! Convert to ppm -> (kg/ha)*100./mm = ppm
    if (water_flux_data%qdr(j) > 0.1) then
      xx = 100. / water_flux_data%qdr(j)
      sedppm = 1000. * xx * sediment_data%sedyld(j) / topology_data%hru_ha(j)
      solnppm = xx * (nitrogen_data%surqno3(j) + nitrogen_data%latno3(j) + nitrogen_data%no3gw(j))
      solpppm = xx * (phosphorus_data%surqsolp(j) + phosphorus_data%minpgw(j))
      sednppm = xx * nitrogen_data%sedorgn(j)
      sedpppm = xx * (phosphorus_data%sedorgp(j) + phosphorus_data%sedminpa(j) + phosphorus_data%sedminps(j))

      if (sedppm > sediment_data%sed_con (j)) then
        sediment_data%sedyld(j) = sediment_data%sed_con(j) * topology_data%hru_ha(j) / xx / 1000.
      end if

      if (solnppm > nitrogen_data%soln_con(j)) then
        nitrogen_data%surqno3(j) = nitrogen_data%soln_con(j) / xx
        nitrogen_data%latno3(j) = nitrogen_data%soln_con(j) / xx
        nitrogen_data%no3gw(j) = nitrogen_data%soln_con(j) / xx
      end if

      if (solpppm > phosphorus_data%solp_con(j)) then
        phosphorus_data%surqsolp(j) = phosphorus_data%solp_con(j) / xx
        phosphorus_data%minpgw(j) = phosphorus_data%solp_con(j) / xx
      end if

      if (sednppm > nitrogen_data%orgn_con(j)) then
        nitrogen_data%sedorgn(j) = nitrogen_data%orgn_con(j) / xx
      end if

      if (sedpppm > phosphorus_data%orgp_con(j)) then
        nitrogen_data%sedorgn(j)= phosphorus_data%orgp_con(j) / xx
        phosphorus_data%sedminpa(j)= phosphorus_data%orgp_con(j) / xx
        phosphorus_data%sedminps(j)= phosphorus_data%orgp_con(j) / xx
      end if

    end if

    return
  end subroutine urb_bmp
end module swat_urb_bmp_kernel
