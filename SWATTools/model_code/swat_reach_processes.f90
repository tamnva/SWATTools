module swat_reach_processes
use, intrinsic :: iso_fortran_env, only: int64
  use swat_hhnoqual_kernel, only: hhnoqual
  use swat_hhwatqual_kernel, only: hhwatqual
  use swat_noqual_kernel, only: noqual
  use swat_rtday_kernel, only: rtday
  use swat_rthmusk_kernel, only: rthmusk
  use swat_rthvsc_kernel, only: rthvsc
  use swat_rtmusk_kernel, only: rtmusk
  use swat_watqual_kernel, only: watqual
  use swat_watqual2_kernel, only: watqual2
  use parm, only: control_data
  implicit none
  private
  public :: reach_processes

  integer(int64), parameter :: transport_only = 0
  integer(int64), parameter :: stream_reactions = 1
  integer(int64), parameter :: daily_extended_reactions = 2
  integer(int64), parameter :: variable_travel_time = 0
  integer(int64), parameter :: muskingum = 1

  type :: reach_processes
    private
    integer(int64) :: water_method = variable_travel_time
    integer(int64) :: nutrient_mode = transport_only
  contains
    procedure :: configure
    procedure :: advance_water
    procedure :: advance_nutrients
  end type reach_processes

contains

  subroutine advance_water(self, subdaily)
    ! Input variables
    class(reach_processes), intent(in) :: self
    logical, intent(in) :: subdaily

    select case (self%water_method)
    case (variable_travel_time)
      if (subdaily) then
        call rthvsc()
      else
        call rtday()
      end if
    case (muskingum)
      if (subdaily) then
        call rthmusk()
      else
        call rtmusk()
      end if
    end select
  end subroutine advance_water

  subroutine configure(self, water_method, basin_mode, reactions_enabled)
    ! Input variables
    integer(int64), intent(in) :: water_method
    logical, intent(in) :: reactions_enabled

    ! In out variables
    class(reach_processes), intent(inout) :: self
    integer(int64), intent(inout) :: basin_mode

    if (.not. reactions_enabled) basin_mode = transport_only
    self%water_method = water_method
    self%nutrient_mode = basin_mode
  end subroutine configure

  subroutine advance_nutrients(self, subdaily)
    ! Input variables
    class(reach_processes), intent(in) :: self
    logical, intent(in) :: subdaily

    if (control_data%inutr == 0) return

    ! These kernels mix and transform constituents after water routing.
    select case (self%nutrient_mode)
    case (transport_only)
      if (subdaily) then
        call hhnoqual()
      else
        call noqual()
      end if
    case (stream_reactions)
      if (subdaily) then
        call hhwatqual()
      else
        call watqual()
      end if
    case (daily_extended_reactions)
      if (.not. subdaily) call watqual2()
    end select
  end subroutine advance_nutrients
end module swat_reach_processes
