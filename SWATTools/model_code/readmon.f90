module swat_readmon_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use parm, only: bacteria_data, control_data, indices_data, input_data, nitrogen_data, &
    & pesticide_data, phosphorus_data, sediment_data, water_quality_data
  implicit none
  private
  public :: readmon
contains

  subroutine readmon

    !> @brief reads in the input data for the recmon command
    !!
    !! @param[in] indices_data%i
    !!     file number
    !! @param[in] control_data%nbyr
    !!     number of years simulated
    !! @param[out] bacteria_data%bactlpmon(:,:,:)
    !!     average amount of less persistent bacteria loaded to stream on a given day in the month
    !!     (units: # bact/day)
    !! @param[out] bacteria_data%bactpmon(:,:,:)
    !!     average amount of persistent bacteria loaded to stream on a given day in the month
    !!     (units: # bact/day)
    !! @param[out] water_quality_data%cbodmon(:,:,:)
    !!     average daily loading of CBOD in month (units: kg/day)
    !! @param[out] water_quality_data%chlamon(:,:,:)
    !!     average daily loading of chlorophyll-a in month (units: kg/day)
    !! @param[out] water_quality_data%cmtl1mon(:,:,:)
    !!     average amount of conservative metal #1 loaded to stream on a given day in the month
    !!     (units: # bact/day)
    !! @param[out] water_quality_data%cmtl2mon(:,:,:)
    !!     average amount of conservative metal #2 loaded to stream on a given day in the month
    !!     (units: # bact/day)
    !! @param[out] water_quality_data%cmtl3mon(:,:,:)
    !!     average amount of conservative metal #3 loaded to stream on a given day in the month
    !!     (units: # bact/day)
    !! @param[out] water_quality_data%disoxmon(:,:,:)
    !!     average daily loading of dissolved O2 in month (units: kg/day)
    !! @param[out] input_data%flomon(:,:,:)
    !!     average daily water loading for month (units: m**3/d)
    !! @param[out] phosphorus_data%minpmon(:,:,:)
    !!     average daily mineral P loading for month (units: kg P/day)
    !! @param[out] nitrogen_data%nh3mon(:,:,:)
    !!     average amount of NH3-N loaded to stream on a given day in the month (units: kg N/day)
    !! @param[out] nitrogen_data%no2mon(:,:,:)
    !!     average amount of NO2-N loaded to stream on a given day in the month (units: kg N/day)
    !! @param[out] nitrogen_data%no3mon(:,:,:)
    !!     average daily NO3-N loading for month (units: kg N/day)
    !! @param[out] nitrogen_data%orgnmon(:,:,:)
    !!     average daily organic N loading for month (units: kg N/day)
    !! @param[out] phosphorus_data%orgpmon(:,:,:)
    !!     average daily organic P loading for month (units: kg P/day)
    !! @param[out] sediment_data%sedmon(:,:,:)
    !!     average daily sediment loading for month (units: metric tons/d)
    !! @param[out] pesticide_data%solpstmon(:,:,:)
    !!     average daily soluble pesticide loading for month (units: mg pst/day)
    !! @param[out] pesticide_data%srbpstmon(:,:,:)
    !!     average daily sorbed pesticide loading for month (units: mg pst/day)
    !! @par Local definitions
    !! - eof: end of file flag (=-1 at end of file)
    !! - ia1: dummy variable
    !! - ia2: dummy variable
    !! - ii: counter
    !! - iya: counter
    !! - mon: month counter
    !! - titldum: description line (units: NA)
    !!


    ! Local variables
    character (len=80) :: titldum
    integer(int64) :: ii, iya, mon, eof, ia1, ia2, begmon

    ! Initialize variables
    eof = 0

    do ii = 1, 6
      read (107, 5000) titldum
    end do

    ! Read until the year is the beginning year of simulation
    iya = 1
    mon = 1
    do
      read (107, *, iostat=eof) ia1, ia2, &
        input_data%flomon(indices_data%i, iya, mon), &
        sediment_data%sedmon(indices_data%i, iya, mon), &
        nitrogen_data%orgnmon(indices_data%i, iya, mon), &
        phosphorus_data%orgpmon(indices_data%i, iya, mon), &
        nitrogen_data%no3mon(indices_data%i, iya, mon), &
        nitrogen_data%nh3mon(indices_data%i, iya, mon), &
        nitrogen_data%no2mon(indices_data%i, iya, mon), &
        phosphorus_data%minpmon(indices_data%i, iya, mon), &
        water_quality_data%cbodmon(indices_data%i, iya, mon), &
        water_quality_data%disoxmon(indices_data%i, iya, mon), &
        water_quality_data%chlamon(indices_data%i, iya, mon), &
        pesticide_data%solpstmon(indices_data%i, iya, mon), &
        pesticide_data%srbpstmon(indices_data%i, iya, mon), &
        bacteria_data%bactpmon(indices_data%i, iya, mon), &
        bacteria_data%bactlpmon(indices_data%i, iya, mon), &
        water_quality_data%cmtl1mon(indices_data%i, iya, mon), &
        water_quality_data%cmtl2mon(indices_data%i, iya, mon), &
        water_quality_data%cmtl3mon(indices_data%i, iya, mon)

      if (ia2 == control_data%iyr) exit
      if (eof < 0) exit
    end do

    do iya = 1, control_data%nbyr+2  ! 2 extra for scenarios
      if (iya == 1) then
        begmon = 2
      else
        begmon = 1
      end if
      do mon = begmon, 12
        read (107, *, iostat=eof) ia1, ia2, &
          input_data%flomon(indices_data%i, iya, mon), &
          sediment_data%sedmon(indices_data%i, iya, mon), &
          nitrogen_data%orgnmon(indices_data%i, iya, mon), &
          phosphorus_data%orgpmon(indices_data%i, iya, mon), &
          nitrogen_data%no3mon(indices_data%i, iya, mon), &
          nitrogen_data%nh3mon(indices_data%i, iya, mon), &
          nitrogen_data%no2mon(indices_data%i, iya, mon), &
          phosphorus_data%minpmon(indices_data%i, iya, mon), &
          water_quality_data%cbodmon(indices_data%i, iya, mon), &
          water_quality_data%disoxmon(indices_data%i, iya, mon), &
          water_quality_data%chlamon(indices_data%i, iya, mon), &
          pesticide_data%solpstmon(indices_data%i, iya, mon), &
          pesticide_data%srbpstmon(indices_data%i, iya, mon), &
          bacteria_data%bactpmon(indices_data%i, iya, mon), &
          bacteria_data%bactlpmon(indices_data%i, iya, mon), &
          water_quality_data%cmtl1mon(indices_data%i, iya, mon), &
          water_quality_data%cmtl2mon(indices_data%i, iya, mon), &
          water_quality_data%cmtl3mon(indices_data%i, iya, mon)
        if (eof < 0) exit
      end do
      if (eof < 0) exit
    end do

    close (107)

    return
    5000 format (a80)
  end subroutine readmon
end module swat_readmon_kernel
