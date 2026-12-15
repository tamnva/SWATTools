module swat_volq_kernel
  use swat_surq_daycn_kernel, only: surq_daycn
  use swat_surq_greenampt_kernel, only: surq_greenampt
  use parm, only: control_data
  implicit none
  private
  public :: volq
contains

  subroutine volq

    !> @brief To calculate surface runoff
    !!
    !! @param[in] control_data%ievent
    !!     rainfall/runoff code 0 daily rainfall/curve number technique 1 sub-daily
    !!     rainfall/Green&Ampt/hourly routing 3 sub-daily rainfall/Green&Ampt/hourly routing
    !! @par Called routines
    !! - SWAT: surq_daycn, surq_breakcn, surq_greenampt, dir_rnff
    !! - SWAT: surq_hourly
    !!


    ! Compute surface runoff for day
    select case (control_data%ievent)
    case (0)
      call surq_daycn()
    case (1)
      call surq_greenampt()
    end select

    return
  end subroutine volq
end module swat_volq_kernel
