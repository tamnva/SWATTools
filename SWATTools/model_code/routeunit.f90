module swat_routeunit_kernel
use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, hydrology_data, nitrogen_data, phosphorus_data, sediment_data, topology_data, &
    & water_flux_data, weather_data
  implicit none
  private
  public :: routeunit
contains

  subroutine routeunit

    !> @brief Routine purpose.
    !!
    !! @param[in] topology_data%icodes(:)
    !!     routing command code: 0 = finish 9 = save 1 = subbasin 10 = recday 2 = route 11 = reccnst
    !!     3 = routres 12 = structure 4 = transfer 13 = 5 = add 14 = saveconc 6 = rechour 15 = 7 =
    !!     recmon 16 = autocal 8 = recyear 17 = routing unit
    !! @param[in] topology_data%ihouts(:)
    !!     outflow hydrograph storage location
    !! @param[in] topology_data%inum1s(:)
    !!     routing unit number
    !! @param[in] topology_data%inum2s(:)
    !!     subbasin number
    !! @param[in] topology_data%inum3s(:)
    !!     not used in this command
    !! @param[in] topology_data%inum4s(:)
    !!     not used in this command
    !! @param[in] hydrology_data%rnum1s(:)
    !!     drainage area of routing unit in km2
    !!
    ! Local variables
    integer(int64) :: jj, kk
    real(real64) :: sumc, sumeiq, xx
    hydrology_data%varoute(:, topology_data%ihout) = 0.
    sumc = 0.
    sumeiq = 0.
    do kk = 1, topology_data%hrutot(topology_data%inum2)
      xx = hydrology_data%hru_rufr(topology_data%inum1, kk)* hydrology_data%daru_km(topology_data%inum2, topology_data%inum1) * 100.  ! Km2*100 = ha
      if (xx > 1.e-9) then
        jj= topology_data%hru1(topology_data%inum2) + kk - 1
        sumc = sumc + sediment_data%usle_cfac(jj) * hydrology_data%hru_rufr(topology_data%inum1, kk)
        sumeiq = sumeiq + sediment_data%usle_eifac(jj) * water_flux_data%qdayout(jj) * &
          hydrology_data%hru_rufr(topology_data%inum1, kk)
        hydrology_data%varoute(1, topology_data%ihout) = 5.0 + 0.75 * weather_data%tmpav(jj)
        hydrology_data%varoute(2, topology_data%ihout) = hydrology_data%varoute(2, topology_data%ihout) + water_flux_data%qdr(jj) * xx * 10.  ! Mm*ha*10 = m3
        hydrology_data%varoute(3, topology_data%ihout) = hydrology_data%varoute(3, topology_data%ihout) + sediment_data%sedyld(jj)  ! T
        hydrology_data%varoute(4, topology_data%ihout) = hydrology_data%varoute(4, topology_data%ihout) + nitrogen_data%sedorgn(jj) * xx
        hydrology_data%varoute(5, topology_data%ihout) = hydrology_data%varoute(5, topology_data%ihout) + phosphorus_data%sedorgp(jj) * xx
        hydrology_data%varoute(6, topology_data%ihout) = hydrology_data%varoute(6, topology_data%ihout) + (nitrogen_data%latno3(jj) + nitrogen_data%no3gw(jj) &
          + nitrogen_data%surqno3(jj)) * xx
        hydrology_data%varoute(7, topology_data%ihout) = hydrology_data%varoute(7, topology_data%ihout) + (phosphorus_data%surqsolp(jj) + &
          phosphorus_data%minpgw(jj) + phosphorus_data%tilep(jj)) * xx
        hydrology_data%varoute(8, topology_data%ihout) = 0.
        hydrology_data%varoute(9, topology_data%ihout) = 0.
        hydrology_data%varoute(10, topology_data%ihout) = 0.
        ! Hydrology_data%varoute(11,ihout) = varoute(11,ihout) + (hrupstd(irtpest,1,jj)
        ! Hydrology_data%varoute(12,ihout) = varoute(12,ihout) + (hrupstd(irtpest,2,jj)
        hydrology_data%varoute(11, topology_data%ihout) = 0.
        hydrology_data%varoute(12, topology_data%ihout) = 0.
        hydrology_data%varoute(13, topology_data%ihout) = 0.
        hydrology_data%varoute(14, topology_data%ihout) = 0.
        hydrology_data%varoute(15, topology_data%ihout) = 0.
        hydrology_data%varoute(16, topology_data%ihout) = 0.
        hydrology_data%varoute(17, topology_data%ihout) = 0.
        hydrology_data%varoute(20, topology_data%ihout) = 0.
        hydrology_data%varoute(21, topology_data%ihout) = 0.
        hydrology_data%varoute(22, topology_data%ihout) = 0.
        hydrology_data%varoute(29, topology_data%ihout) = hydrology_data%varoute(29, topology_data%ihout) + water_flux_data%qdayout(jj) * xx * 10.
        hydrology_data%varoute(30, topology_data%ihout) = hydrology_data%varoute(30, topology_data%ihout) + water_flux_data%latq(jj) * xx * 10.
        hydrology_data%varoute(31, topology_data%ihout) = hydrology_data%varoute(31, topology_data%ihout) + water_flux_data%tileq(jj) * xx * 10.
        hydrology_data%varoute(32, topology_data%ihout) = hydrology_data%varoute(32, topology_data%ihout) + water_flux_data%gw_q(jj) * xx * 10.
      end if
    end do

    hydrology_data%ru_c(topology_data%inum2, topology_data%inum1) = sumc
    hydrology_data%ru_eiq(topology_data%inum2, topology_data%inum1) = sumeiq
    if (control_data%inutr == 0) then
      hydrology_data%varoute(3:28, topology_data%ihout) = 0.
    end if
    return
  end subroutine routeunit
end module swat_routeunit_kernel
