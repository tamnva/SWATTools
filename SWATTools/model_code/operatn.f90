module swat_operatn_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_sched_mgt_kernel, only: sched_mgt
  use parm, only: control_data, indices_data, management_data, plant_data
  implicit none
  private
  public :: operatn
contains

  subroutine operatn

    !> @brief This subroutine performs all management operations
    !!
    !! @param[in] weather_data%dayl(:)
    !!     day length for current day (units: hours)
    !! @param[in] weather_data%daylmn(:)
    !!     shortest daylength occurring during the year (units: hours)
    !! @param[in] plant_data%dormhr(:)
    !!     time threshold used to define dormant period for plant (when daylength is within the time
    !!     specified by dormhr from the minimum daylength for the area, the plant will go dormant)
    !!     (units: hours)
    !! @param[in] plant_data%phubase(:)
    !!     base zero total heat units (used when no land cover is growing (units: heat units)
    !! @param[in] management_data%icr(:)
    !!     sequence number of crop grown within a year
    !! @param[in] control_data%iida
    !!     day being simulated (current julian date) (units: julian date)
    !! @param[in] plant_data%idc(:)
    !!     crop/landcover category: 1 warm season annual legume 2 cold season annual legume 3
    !!     perennial legume 4 warm season annual 5 cold season annual 6 perennial 7 trees
    !! @param[in] plant_data%idplt(:)
    !!     land cover code from crop.dat
    !! @param[in] plant_data%igro(:)
    !!     land cover status code: 0 no land cover currently growing 1 land cover growing
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] iop(:,:,:)
    !!     date of tillage operation (units: julian date)
    !! @param[in] management_data%ncut(:)
    !!     sequence number of harvest operation within current year
    !! @param[in] management_data%nro(:)
    !!     sequence number of year in rotation
    !! @param[in] management_data%ntil(:)
    !!     sequence number of tillage operation within current year
    !! @param[in] plant_data%phuacc(:)
    !!     fraction of plant heat units accumulated
    !! @param[in] phut(:,:,:)
    !!     fraction of heat units (base zero or plant) at which tillage occurs
    !! @par Local definitions
    !! - aphu: fraction of total heat units accumulated (units: heat units)
    !! - j: HRU number
    !! @par Called routines
    !! - SWAT: plantop, dormant, harvkillop, harvestop, killop, tillmix
    !!


    ! Local variables
    integer(int64) :: j
    real(real64) :: aphu

    j = indices_data%ihru

    ! Operations performed only when no land cover growing

    do while (management_data%idop(management_data%nop(j), j) > 0 .and. control_data%iida == management_data%idop(management_data%nop(j), j))
      call sched_mgt()
      if (management_data%mgtop(management_data%nop(j), j) == 17) then
        call sched_mgt()
      end if
      if (management_data%yr_skip(j) == 1) exit
    end do

    if (plant_data%igro(j) == 0) then
      aphu = plant_data%phubase(j)
    else
      aphu = plant_data%phuacc(j)
    end if
    if (plant_data%dorm_flag == 1) aphu = 999.
    do while (plant_data%phu_op(management_data%nop(j), j) > 0. .and. aphu > plant_data%phu_op(management_data%nop(j), j))
      call sched_mgt()
      if (plant_data%igro(j) == 0) then
        aphu = plant_data%phubase(j)
      else
        aphu = plant_data%phuacc(j)
      end if
      if (plant_data%dorm_flag == 1) aphu = 999.
      if (management_data%mgtop(management_data%nop(j), j) == 17) then
        call sched_mgt()
      end if
      if (management_data%yr_skip(j) == 1) exit
    end do

    return
    1000 format (4i10, a10)
  end subroutine operatn
end module swat_operatn_kernel
