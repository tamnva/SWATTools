module swat_lid_cistern_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: conservation_data, topology_data
  implicit none
  private
  public :: lid_cistern
contains

  subroutine lid_cistern(sb, j, k, jj, lid_prec)

    !> @brief Simulate cistern processes
    !!
    !! @param[in] sb
    !!     Subbasin number
    !! @param[in] j
    !!     HRU number
    !! @param[in] k
    !!     Subdaily time index
    !! @param[in] jj
    !!     LID index in *.lid files
    !! @param[in] lid_prec
    !!     Precipitation depth a LID receives in a simulation time interval (units: mm)
    !! @param[in] control_data%idt
    !!     Simulation time interval for sub-daily modeling (units: minutes)
    !! @param[in] ihru
    !!     HRU number
    !! @param[in] control_data%nstep
    !!     Number of time intervals for a day
    !! @param[in] conservation_data%urblu(:)
    !!     Urban land type identification number from urban.dat
    !! @param[in] lid_vol
    !!     Volume of a cistern storage (units: m3)
    !! @param[out] conservation_data%lid_qsurf
    !!     Depth of runoff generated on a LID in a given time interval (units: mm H2O)
    !! @par Local definitions
    !! - dt: Time interval in hours (units: hour)
    !! - lid_cumr: Cumulative amount of rainfall a LID receives in a time interval Cumulative amount
    !! - lid_cumr: of rainfall a LID receives in a time interval (units: mm H2O)
    !! - lid_exinc: Amount of excess rainfall (units: mm H2O)
    !! - lid_str: Volume of stored water in the cistern (units: m3)
    !! - lid_vbypass: Volume of flow bypassing the cistern (units: m3)
    !! - lid_bypass: Depth of flow bypassing the cistern (units: mm)
    !! - lid_irr: Volume of water taken from the cistern for irrigation (units: m3)
    !! @par Called routines
    !! - None
    !!

    implicit none

    ! Input variables
    integer(int64), intent(in) :: sb, j, k, jj
    real(real64), intent(in) :: lid_prec

    ! Local variables
    real(real64) :: lid_str, lid_vbypass, lid_bypass, lid_irr, lid_vol, &
      lid_cumirr

    lid_vol = conservation_data%cs_vol(sb, jj)  ! M3 volume for this HRU
    lid_bypass = 0.

    if (conservation_data%cs_grcon(sb, jj)==0) then
      lid_str = lid_prec * conservation_data%lid_farea(j, 3) * conservation_data%fcimp(conservation_data%urblu(j)) &
        * topology_data%hru_ha(j) * 10.  ! M3
    else
      lid_str = lid_prec * topology_data%hru_ha(j) * 10.  ! M3
    end if

    if (conservation_data%lid_str_last(j, 3)+lid_str > lid_vol) then
      lid_vbypass = conservation_data%lid_str_last(j, 3) + lid_str - lid_vol
      conservation_data%lid_str_last(j, 3) = lid_vol
      lid_str = max(0., lid_str - lid_vbypass)
      lid_bypass = lid_vbypass / (10. * topology_data%hru_ha(j))  ! M3 to mm
    else
      lid_vbypass = 0.
      conservation_data%lid_str_last(j, 3) = conservation_data%lid_str_last(j, 3) + lid_str  ! Current storage volume, m3
    end if

    conservation_data%lid_str_curday(j, 3) = conservation_data%lid_str_curday(j, 3) + lid_str  ! Cumulative storage volume for the day, m3
    conservation_data%lid_qsurf(j, 3) = lid_bypass  ! Mm
    conservation_data%lid_qsurf_curday(j, 3) = conservation_data%lid_qsurf_curday(j, 3) + conservation_data%lid_qsurf(j, 3)  ! Mm

    return
  end subroutine lid_cistern
end module swat_lid_cistern_kernel
