module swat_readyr_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use parm, only: bacteria_data, control_data, indices_data, input_data, nitrogen_data, &
    & pesticide_data, phosphorus_data, sediment_data, water_quality_data
  implicit none
  private
  public :: readyr
contains

  subroutine readyr

    !> @brief reads in the input data for the recyear command
    !!
    !! @param[in] indices_data%i
    !!     file number
    !! @param[in] control_data%nbyr
    !!     number of years simulated
    !! @param[out] bacteria_data%bactlpyr(:,:)
    !!     average daily loading of less persistent bacteria for year (units: # bact/day)
    !! @param[out] bacteria_data%bactpyr(:,:)
    !!     average daily loading of persistent bacteria for year (units: # bact/day)
    !! @param[out] water_quality_data%cbodyr(:,:)
    !!     average daily loading of CBOD in year (units: kg/day)
    !! @param[out] water_quality_data%chlayr(:,:)
    !!     average daily loading of chlorophyll-a in year (units: kg/day)
    !! @param[out] water_quality_data%cmtl1yr(:,:)
    !!     average daily loading of conservative metal #1 for year (units: kg/day)
    !! @param[out] water_quality_data%cmtl2yr(:,:)
    !!     average daily loading of conservative metal #2 for year (units: kg/day)
    !! @param[out] water_quality_data%cmtl3yr(:,:)
    !!     average daily loading of conservative metal #3 for year (units: kg/day)
    !! @param[out] water_quality_data%disoxyr(:,:)
    !!     average daily loading of dissolved O2 in year (units: kg/day)
    !! @param[out] input_data%floyr(:,:)
    !!     average daily water loading for year (units: m**3/d)
    !! @param[out] phosphorus_data%minpyr(:,:)
    !!     average daily mineral P loading for year (units: kg P/day)
    !! @param[out] nitrogen_data%nh3yr(:,:)
    !!     average daily NH3-N loading for year (units: kg N/day)
    !! @param[out] nitrogen_data%no2yr(:,:)
    !!     average daily NO2-N loading for year (units: kg N/day)
    !! @param[out] nitrogen_data%no3yr(:,:)
    !!     average daily NO3-N loading for year (units: kg N/day)
    !! @param[out] nitrogen_data%orgnyr(:,:)
    !!     average daily organic N loading for year (units: kg N/day)
    !! @param[out] phosphorus_data%orgpyr(:,:)
    !!     average daily organic P loading for year (units: kg P/day)
    !! @param[out] sediment_data%sedyr(:,:)
    !!     average daily sediment loading for year (units: metric tons/d)
    !! @param[out] pesticide_data%solpstyr(:,:)
    !!     average daily soluble pesticide loading for year (units: mg pst/day)
    !! @param[out] pesticide_data%srbpstyr(:,:)
    !!     average daily sorbed pesticide loading for year (units: mg pst/day)
    !! @par Local definitions
    !! - eof: end of file flag (=-1 at end of file)
    !! - ii: counter
    !! - iya: counter
    !! - titldum: description line (units: NA)
    !!


    ! Local variables
    character (len=80) :: titldum
    integer(int64) :: ii, iya, eof, ia1

    ! Initialize variables
    eof = 0

    do ii = 1, 6
      read (108, 5000) titldum
    end do

    ! Read until the year is the beginning year of simulation
    iya = 1
    do
      read (108, *, iostat=eof) ia1, input_data%floyr(indices_data%i, iya), &
        sediment_data%sedyr(indices_data%i, iya), &
        nitrogen_data%orgnyr(indices_data%i, iya), &
        phosphorus_data%orgpyr(indices_data%i, iya), &
        nitrogen_data%no3yr(indices_data%i, iya), &
        nitrogen_data%nh3yr(indices_data%i, iya), &
        nitrogen_data%no2yr(indices_data%i, iya), &
        phosphorus_data%minpyr(indices_data%i, iya), &
        water_quality_data%cbodyr(indices_data%i, iya), &
        water_quality_data%disoxyr(indices_data%i, iya), &
        water_quality_data%chlayr(indices_data%i, iya), &
        pesticide_data%solpstyr(indices_data%i, iya), &
        pesticide_data%srbpstyr(indices_data%i, iya), &
        bacteria_data%bactpyr(indices_data%i, iya), &
        bacteria_data%bactlpyr(indices_data%i, iya), &
        water_quality_data%cmtl1yr(indices_data%i, iya), &
        water_quality_data%cmtl2yr(indices_data%i, iya), &
        water_quality_data%cmtl3yr(indices_data%i, iya)
      if (ia1 == control_data%iyr) exit
      if (eof < 0) exit
    end do

    do iya = 2, control_data%nbyr+2  ! 2 extra for forecast scenarios
      read (108, *, iostat=eof) ia1, input_data%floyr(indices_data%i, iya), &
        sediment_data%sedyr(indices_data%i, iya), &
        nitrogen_data%orgnyr(indices_data%i, iya), &
        phosphorus_data%orgpyr(indices_data%i, iya), &
        nitrogen_data%no3yr(indices_data%i, iya), &
        nitrogen_data%nh3yr(indices_data%i, iya), &
        nitrogen_data%no2yr(indices_data%i, iya), &
        phosphorus_data%minpyr(indices_data%i, iya), &
        water_quality_data%cbodyr(indices_data%i, iya), &
        water_quality_data%disoxyr(indices_data%i, iya), &
        water_quality_data%chlayr(indices_data%i, iya), &
        pesticide_data%solpstyr(indices_data%i, iya), &
        pesticide_data%srbpstyr(indices_data%i, iya), &
        bacteria_data%bactpyr(indices_data%i, iya), &
        bacteria_data%bactlpyr(indices_data%i, iya), &
        water_quality_data%cmtl1yr(indices_data%i, iya), &
        water_quality_data%cmtl2yr(indices_data%i, iya), &
        water_quality_data%cmtl3yr(indices_data%i, iya)
      if (eof < 0) exit
    end do

    close (108)

    return
    5000 format (a80)
  end subroutine readyr
end module swat_readyr_kernel
