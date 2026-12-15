module swat_substor_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use parm, only: hydrology_data, indices_data, nitrogen_data, pesticide_data, topology_data, &
    & water_flux_data, water_state_data
  implicit none
  private
  public :: substor
contains

  subroutine substor

    !> @brief This subroutine stores and lags lateral soil flow and nitrate
    !!
    !! @param[in,out] water_state_data%bss(1,:)
    !!     amount of lateral flow lagged (units: mm H2O)
    !! @param[in,out] water_state_data%bss(2,:)
    !!     amount of nitrate in lateral flow lagged (units: kg N/ha)
    !! @param[in,out] water_state_data%bss(3,:)
    !!     amount of tile flow lagged (units: mm)
    !! @param[in,out] water_state_data%bss(4,:)
    !!     amount of nitrate in tile flow lagged (units: kg N/ha)
    !! @param[in] pesticide_data%hrupest(:)
    !!     pesticide use flag: 0: no pesticides used in HRU 1: pesticides used in HRU
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in,out] pesticide_data%lat_pst(:)
    !!     amount of pesticide in lateral flow in HRU for the day (units: kg pst/ha)
    !! @param[in] hydrology_data%lat_ttime(:)
    !!     Exponential of the lateral flow travel time
    !! @param[in,out] nitrogen_data%latno3(:)
    !!     amount of NO3-N in lateral flow in HRU for the day (units: kg N/ha)
    !! @param[in,out] water_flux_data%latq(:)
    !!     amount of water in lateral flow in HRU for the day (units: mm H2O)
    !! @param[in] water_flux_data%qtile(:)
    !!     amount of water in tile flow in HRU for the day (units: mm H2O)
    !! @param[in] hydrology_data%tile_ttime(:)
    !!     Exponential of tile flow travel time
    !! @param[in,out] pesticide_data%pst_lag(:,3,:)
    !!     amount of pesticide lagged (units: kg pst/ha)
    !! @param[out] water_state_data%bssprev
    !!     lateral flow lagged from prior day of simulation (units: mm H2O)
    !! @par Local definitions
    !! - j: HRU number
    !! - k: counter
    !!


    ! Local variables
    integer(int64) :: j, k

    j = indices_data%ihru

    water_state_data%bssprev = water_state_data%bss(1, j)
    water_state_data%bss(1, j) = water_state_data%bss(1, j) + water_flux_data%latq(j)
    water_state_data%bss(2, j) = water_state_data%bss(2, j) + nitrogen_data%latno3(j)
    water_state_data%bss(3, j) = water_state_data%bss(3, j) + water_flux_data%qtile
    water_state_data%bss(4, j) = water_state_data%bss(4, j) + nitrogen_data%tileno3(j)
    if (water_state_data%bss(1, j) < 1.e-6) water_state_data%bss(1, j) = 0.0
    if (water_state_data%bss(2, j) < 1.e-6) water_state_data%bss(2, j) = 0.0
    if (water_state_data%bss(3, j) < 1.e-6) water_state_data%bss(3, j) = 0.0
    if (water_state_data%bss(4, j) < 1.e-6) water_state_data%bss(4, j) = 0.0

    if (pesticide_data%hrupest(j) == 1) then
      do k = 1, topology_data%npmx
        if (pesticide_data%pst_lag(k, 3, j) < 1.e-6) pesticide_data%pst_lag(k, 3, j) = 0.0
        ! MFW, 3/3/12: Modified lagged pesticide to include decay in lag
        pesticide_data%pst_lag(k, 3, j) = (pesticide_data%pst_lag(k, 3, j) * pesticide_data%decay_s(topology_data%npno(k))) &
          + pesticide_data%lat_pst(k)
      end do
    end if

    water_flux_data%latq(j) = water_state_data%bss(1, j) * hydrology_data%lat_ttime(j)
    nitrogen_data%latno3(j) = water_state_data%bss(2, j) * hydrology_data%lat_ttime(j)
    water_flux_data%qtile = water_state_data%bss(3, j) * hydrology_data%tile_ttime(j)
    nitrogen_data%tileno3(j) = water_state_data%bss(4, j) * hydrology_data%tile_ttime(j)
    if (water_flux_data%latq(j) < 1.e-6) water_flux_data%latq(j) = 0.
    if (nitrogen_data%latno3(j) < 1.e-6) nitrogen_data%latno3(j) = 0.
    if (water_flux_data%qtile < 1.e-6) water_flux_data%qtile = 0.
    if (nitrogen_data%tileno3(j) < 1.e-6) nitrogen_data%tileno3(j) = 0.
    if (pesticide_data%hrupest(j) == 1) then
      do k = 1, topology_data%npmx
        pesticide_data%lat_pst(k) = pesticide_data%pst_lag(k, 3, j) * hydrology_data%lat_ttime(j)
      end do
    end if

    water_state_data%bss(1, j) = water_state_data%bss(1, j) - water_flux_data%latq(j)
    water_state_data%bss(2, j) = water_state_data%bss(2, j) - nitrogen_data%latno3(j)
    water_state_data%bss(3, j) = water_state_data%bss(3, j) - water_flux_data%qtile
    water_state_data%bss(4, j) = water_state_data%bss(4, j) - nitrogen_data%tileno3(j)
    if (pesticide_data%hrupest(j) == 1) then
      do k = 1, topology_data%npmx
        pesticide_data%pst_lag(k, 3, j) = pesticide_data%pst_lag(k, 3, j) - pesticide_data%lat_pst(k)
      end do
    end if

    return
  end subroutine substor
end module swat_substor_kernel
