module swat_readatmodep_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use parm, only: control_data, indices_data, input_data, nitrogen_data, topology_data
  implicit none
  private
  public :: readatmodep
contains

  subroutine readatmodep

    !> @brief This subroutine reads the atmospheric deposition values
    !!
    !! @param[in] nitrogen_data%drydep_no3
    !!     atmospheric dry deposition of nitrates (units: kg/ha/yr)
    !! @param[in] nitrogen_data%drydep_nh4
    !!     atmospheric dry deposition of ammonia (units: kg/ha/yr)
    !! @param[in] nitrogen_data%rammo_sub
    !!     atmospheric deposition of ammonium values for entire watershed (units: mg/l)
    !! @param[in] nitrogen_data%rcn_sub
    !!     atmospheric deposition of nitrate for entire watershed (units: mg/l)
    !! @par Local definitions
    !! - eof: end of file flag (=-1 if eof, else = 0)
    !!

    ! Local variables
    integer(int64) :: loop_index_isub
    integer(int64) :: idap, iii, imo, iyp, mo_max, momax
    character (len=80) :: titldum
    integer(int64) :: eof

    eof = 0

    if (control_data%idaf > 0) then
      control_data%id1 = control_data%idaf
    else
      control_data%id1 = 1
    end if

    nitrogen_data%rcn_sub = nitrogen_data%rcn_sub_bsn

    ! Atmosperic deposition filename present in file.cio
    if (input_data%atmofile /= '             ') then
      open (127, file=input_data%atmofile)
      do iii = 1, 5
        read (127, 5101) titldum
      end do

      select case (control_data%iatmodep)
      case (0)
        do loop_index_isub = 1, topology_data%subtot
          indices_data%isub = loop_index_isub
          read (127, *, iostat=eof) nitrogen_data%rammo_sub(loop_index_isub), nitrogen_data%rcn_sub(loop_index_isub), &
            nitrogen_data%drydep_nh4(loop_index_isub), nitrogen_data%drydep_no3(loop_index_isub)
          if (eof < 0) exit
        end do
        indices_data%isub = loop_index_isub
        close (127)
      case (1)
        read (127, *, iostat=eof) control_data%mo_atmo1, control_data%iyr_atmo1, mo_max
        iii = 0
        momax = 12 * control_data%nbyr
        do iii = 1, topology_data%msub
          read (127, *) (nitrogen_data%rammo_mo(imo, iii), imo = 1, mo_max)
          read (127, *) (nitrogen_data%rcn_mo(imo, iii), imo = 1, mo_max)
          read (127, *) (nitrogen_data%drydep_nh4_mo(imo, iii), imo = 1, mo_max)
          read (127, *) (nitrogen_data%drydep_no3_mo(imo, iii), imo = 1, mo_max)
        end do
        close (127)
      case (2)
        read (127, *) input_data%matmo  ! Maximum number of subbasins
        do
          iyp = 0
          idap = 0
          read (127, *, iostat=eof) iyp, idap
          if (eof < 0) exit
          if (iyp + idap <= 0) exit
          if (iyp == control_data%iyr .and. idap == control_data%id1) then
            backspace (127)
            exit
          end if
        end do

      end select

    else
      ! No filename present in file.cio - set defaults
      nitrogen_data%rammo_sub = 0.
      nitrogen_data%rcn_sub = nitrogen_data%rcn_sub_bsn
    end if

    5101 format (a80)
    return
  end subroutine readatmodep
end module swat_readatmodep_kernel
