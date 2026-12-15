module swat_readcnst_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use parm, only: bacteria_data, indices_data, input_data, nitrogen_data, pesticide_data, &
    & phosphorus_data, sediment_data, water_quality_data
  implicit none
  private
  public :: readcnst
contains

  subroutine readcnst

    !> @brief reads in the loading information for the reccnst command
    !!
    !! @param[in] indices_data%i
    !!     file number associated with reccnst command
    !! @param[out] bacteria_data%bactlpcnst(:)
    !!     average daily less persistent bacteria loading to reach (units: # bact/day)
    !! @param[out] bacteria_data%bactpcnst(:)
    !!     average daily persistent bacteria loading to reach (units: # bact/day)
    !! @param[out] water_quality_data%cbodcnst(:)
    !!     average daily loading of CBOD to reach (units: kg/day)
    !! @param[out] water_quality_data%chlacnst(:)
    !!     average daily loading of chlorophyll-a (units: kg/day)
    !! @param[out] water_quality_data%cmtl1cnst(:)
    !!     average daily conservative metal #1 loading (units: kg/day)
    !! @param[out] water_quality_data%cmtl2cnst(:)
    !!     average daily conservative metal #2 loading (units: kg/day)
    !! @param[out] water_quality_data%cmtl3cnst(:)
    !!     average daily conservative metal #3 loading (units: kg/day)
    !! @param[out] water_quality_data%disoxcnst(:)
    !!     average daily loading of dissolved O2 (units: kg/day)
    !! @param[out] input_data%flocnst(:)
    !!     average daily water loading to reach (units: m^3 H2O/day)
    !! @param[out] phosphorus_data%minpcnst(:)
    !!     average daily soluble P loading to reach (units: kg P/day)
    !! @param[out] nitrogen_data%nh3cnst(:)
    !!     average daily ammonia loading to reach (units: kg N/day)
    !! @param[out] nitrogen_data%no2cnst(:)
    !!     average daily nitrite loading to reach (units: kg N/day)
    !! @param[out] nitrogen_data%no3cnst(:)
    !!     average daily nitrate loading to reach (units: kg N/day)
    !! @param[out] nitrogen_data%orgncnst(:)
    !!     average daily organic N loading to reach (units: kg N/day)
    !! @param[out] phosphorus_data%orgpcnst(:)
    !!     average daily organic P loading to reach (units: kg P/day)
    !! @param[out] sediment_data%sedcnst(:)
    !!     average daily sediment loading for reach (units: metric tons/d)
    !! @param[out] pesticide_data%solpstcnst(:)
    !!     average daily soluble pesticide loading (units: mg/day)
    !! @param[out] pesticide_data%srbpstcnst(:)
    !!     average daily sorbed pesticide loading (units: mg/day)
    !! @par Local definitions
    !! - ii: counter
    !! - titldum: description line (units: NA)
    !!


    ! Local variables
    character (len=80) :: titldum
    integer(int64) :: ii

    do ii = 1, 6
      read (109, 5000) titldum
    end do
    read (109, *) input_data%flocnst(indices_data%i), sediment_data%sedcnst(indices_data%i), nitrogen_data%orgncnst(indices_data%i), phosphorus_data%orgpcnst(indices_data%i), &
      nitrogen_data%no3cnst(indices_data%i), nitrogen_data%nh3cnst(indices_data%i), nitrogen_data%no2cnst(indices_data%i), phosphorus_data%minpcnst(indices_data%i), &
      water_quality_data%cbodcnst(indices_data%i), water_quality_data%disoxcnst(indices_data%i), water_quality_data%chlacnst(indices_data%i), &
      pesticide_data%solpstcnst(indices_data%i), pesticide_data%srbpstcnst(indices_data%i), bacteria_data%bactpcnst(indices_data%i), &
      bacteria_data%bactlpcnst(indices_data%i), water_quality_data%cmtl1cnst(indices_data%i), water_quality_data%cmtl2cnst(indices_data%i), &
      water_quality_data%cmtl3cnst(indices_data%i)

    close (109)

    return
    5000 format (a80)
  end subroutine readcnst
end module swat_readcnst_kernel
