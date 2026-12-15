module swat_resetlu_kernel
use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: hydrology_data, management_data, output_data, topology_data, water_flux_data, &
    & water_state_data
  implicit none
  private
  public :: resetlu
contains

  subroutine resetlu

    !> @brief This subroutine reads data from the HRU/subbasin management input file
    !!
    !! @details
    !! (.mgt). This file contains data related to management practices used in
    !! The HRU/subbasin.
    !! |urban.dat
    !! |daily
    !! @par Local definitions
    !! - eof: end of file flag (=-1 if eof, else = 0)
    !! @par Called routines
    !! - SWAT: Jdt
    !!

    ! Local variables
    integer(int64) :: j, mon
    real(real64) :: hru
    character(len=80) :: titldum

    open (9123, file=output_data%fname(management_data%no_lup))
    read (9123, 5101) titldum
    do j = 1, topology_data%mhru
      read (9123, *, end=99) hru, topology_data%hru_fr(j)
    end do

    ! Reset all hru_fr variables
    do j = 1, topology_data%mhru
      if (topology_data%hru_fr(j) <= 0.) topology_data%hru_fr(j) = .0000001
      topology_data%hru_km(j) = topology_data%sub_km(topology_data%hru_sub(j)) * topology_data%hru_fr(j)
      topology_data%hru_ha(j) = topology_data%hru_km(j) * 100.  ! MJW
      topology_data%hru_dafr(j) = topology_data%hru_km(j) / topology_data%da_km  ! MJW
      do mon = 1, 12
        hydrology_data%wupnd(mon, j) = hydrology_data%wupnd(mon, j) * topology_data%hru_fr(j)
        hydrology_data%wushal(mon, j) = hydrology_data%wushal(mon, j) * topology_data%hru_fr(j)
        hydrology_data%wudeep(mon, j) = hydrology_data%wudeep(mon, j) * topology_data%hru_fr(j)
      end do
      hydrology_data%pnd_psa(j) = hydrology_data%pnd_psa(j) * topology_data%hru_fr(j)
      hydrology_data%pnd_esa(j) = hydrology_data%pnd_esa(j) * topology_data%hru_fr(j)
      water_state_data%pnd_pvol(j) = water_state_data%pnd_pvol(j) * topology_data%hru_fr(j)
      water_state_data%pnd_evol(j) = water_state_data%pnd_evol(j) * topology_data%hru_fr(j)
      water_state_data%pnd_vol(j) = water_state_data%pnd_vol(j) * topology_data%hru_fr(j)
      hydrology_data%wet_nsa(j) = hydrology_data%wet_nsa(j) * topology_data%hru_fr(j)
      hydrology_data%wet_mxsa(j) = hydrology_data%wet_mxsa(j) * topology_data%hru_fr(j)
      water_state_data%wet_nvol(j) = water_state_data%wet_nvol(j) * topology_data%hru_fr(j)
      water_state_data%wet_mxvol(j) = water_state_data%wet_mxvol(j) * topology_data%hru_fr(j)
      water_state_data%wet_vol(j) = water_state_data%wet_vol(j) * topology_data%hru_fr(j)
      topology_data%hru_ha(j) = topology_data%hru_km(j) * 100.
      water_state_data%pot_volx(j) = water_state_data%pot_volxmm(j)
      water_flux_data%pot_tile(j) = water_flux_data%pot_tilemm(j)
    end do

    5101 format (a80)
    99 return
  end subroutine resetlu
end module swat_resetlu_kernel
