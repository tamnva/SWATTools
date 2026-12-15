module swat_addh_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use parm, only: control_data, hydrology_data, topology_data
  implicit none
  private
  public :: addh
contains

  subroutine addh
  !> @brief Adds loadings from two sources for routing storage.
  !!
  !! @details
  !! This subroutine adds the loadings stored in two hydrograph
  !! storage locations and writes the combined results to an
  !! output hydrograph storage location.
  !!
  !! The subroutine supports both daily and hourly routing,
  !! depending on the rainfall/runoff simulation method.
  !!
  !! @param[in,out] hhvaroute
  !!     Hourly routing storage array.
  !!     Contains routing variables for sub-daily time steps.
  !!
  !! @param[in] ievent
  !!     Rainfall/runoff simulation method code (dimensionless).
  !!     - 0: Daily rainfall with the curve number technique.
  !!     - 1: Sub-daily rainfall with the Green-Ampt method
  !!          and hourly routing.
  !!     - 3: Sub-daily rainfall with the Green-Ampt method
  !!          and hourly routing.
  !!
  !! @param[in] ihout
  !!     Index of the output hydrograph storage location.
  !!
  !! @param[in] inum1
  !!     Index of the first input hydrograph storage location
  !!     to be added.
  !!
  !! @param[in] inum2
  !!     Index of the second input hydrograph storage location
  !!     to be added.
  !!
  !! @param[in] mvaro
  !!     Maximum number of variables routed through the reach
  !!     (dimensionless).
  !!
  !! @param[in,out] varoute
  !!     Daily routing storage array.
  !!     Contains routing variables for daily time steps.
  !!
  !! @note
  !!     The routing storage arrays are modified by this
  !!     subroutine to store the combined hydrograph loadings.
  !!
  !! @author
  !!     SWAT rev. 692 team
  !!     Tam Nguyen (2026-12-03)
  !!
  !! @date
  !!     2026-12-03

    ! Local variables
    integer(int64) :: k

    integer(int64) :: ii, kk

    ! Zero flow out variables
    hydrology_data%varoute(1:topology_data%mvaro, topology_data%ihout) = 0.

    ! Add loadings and store in new hydrograph location
    if (hydrology_data%varoute(2, topology_data%inum1) + hydrology_data%varoute(2, topology_data%inum2) > 0.1) then
      hydrology_data%varoute(1, topology_data%ihout) = (hydrology_data%varoute(1, topology_data%inum1) * hydrology_data%varoute(2, topology_data%inum1) + &
        hydrology_data%varoute(1, topology_data%inum2) * hydrology_data%varoute(2, topology_data%inum2)) / &
        (hydrology_data%varoute(2, topology_data%inum1) + hydrology_data%varoute(2, topology_data%inum2))
      hydrology_data%varoute(18, topology_data%ihout) = (hydrology_data%varoute(18, topology_data%inum1) * hydrology_data%varoute(2, topology_data%inum1) + &
        hydrology_data%varoute(18, topology_data%inum2) * hydrology_data%varoute(2, topology_data%inum2)) / &
        (hydrology_data%varoute(2, topology_data%inum1) + hydrology_data%varoute(2, topology_data%inum2))
      hydrology_data%varoute(19, topology_data%ihout) = (hydrology_data%varoute(19, topology_data%inum1) * hydrology_data%varoute(2, topology_data%inum1) + &
        hydrology_data%varoute(19, topology_data%inum2) * hydrology_data%varoute(2, topology_data%inum2)) / &
        (hydrology_data%varoute(2, topology_data%inum1) + hydrology_data%varoute(2, topology_data%inum2))
    end if
    do ii = 2, 17
      hydrology_data%varoute(ii, topology_data%ihout) = hydrology_data%varoute(ii, topology_data%inum1) + hydrology_data%varoute(ii, topology_data%inum2)
    end do
    do ii = 20, topology_data%mvaro
      hydrology_data%varoute(ii, topology_data%ihout) = hydrology_data%varoute(ii, topology_data%inum1) + hydrology_data%varoute(ii, topology_data%inum2)
    end do
    if (hydrology_data%varoute(2, topology_data%ihout) < 0.) hydrology_data%varoute(2, topology_data%ihout) = 0.

    ! Add hydrograph points (hourly time step)
    if (control_data%ievent > 0) then
      do kk = 1, control_data%nstep  ! Modified for urban modeling by J.Jeong 4/15/2008
        if (hydrology_data%hhvaroute(2, topology_data%inum1, kk) + hydrology_data%hhvaroute(2, topology_data%inum2, kk) > 0.1) then
          hydrology_data%hhvaroute(1, topology_data%ihout, kk) = (hydrology_data%hhvaroute(1, topology_data%inum1, kk) * &
            hydrology_data%hhvaroute(2, topology_data%inum1, kk) + hydrology_data%hhvaroute(1, topology_data%inum2, kk) * &
            hydrology_data%hhvaroute(2, topology_data%inum2, kk)) / (hydrology_data%hhvaroute(2, topology_data%inum1, kk) + &
            hydrology_data%hhvaroute(2, topology_data%inum2, kk))
        end if
      end do
      do kk = 1, control_data%nstep  ! Modified for urban modeling by J.Jeong 4/15/2008
        hydrology_data%hhvaroute(2:topology_data%mvaro, topology_data%ihout, kk) = &
          hydrology_data%hhvaroute(2:topology_data%mvaro, topology_data%inum1, kk) + &
          hydrology_data%hhvaroute(2:topology_data%mvaro, topology_data%inum2, kk)
      end do

      do k = 1, control_data%nstep
        hydrology_data%qhy(k, topology_data%ihout, hydrology_data%ihx(1))=hydrology_data%qhy(k, topology_data%inum1, hydrology_data%ihx(1))+hydrology_data%qhy(k, topology_data%inum2, hydrology_data%ihx(1))  ! Flood routing jaehak 2017
      end do

    end if

    do ii = 29, topology_data%mvaro
      hydrology_data%varoute(ii, topology_data%inum1) = 0.
      hydrology_data%varoute(ii, topology_data%inum2) = 0.
    end do

    return
  end subroutine addh
end module swat_addh_kernel
