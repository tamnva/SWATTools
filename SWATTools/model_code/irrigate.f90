module swat_irrigate_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, hydrology_data, indices_data, management_data, output_data, &
    & water_flux_data, weather_data
  implicit none
  private
  public :: irrigate
contains

  subroutine irrigate(jj, volmm)

    !> @brief This subroutine applies irrigation water to HRU
    !!
    !! @param[in,out] management_data%aairr(:)
    !!     average annual amount of irrigation water applied to HRU (units: mm H2O)
    !! @param[in] indices_data%curyr
    !!     current year of simulation
    !! @param[in,out] management_data%irn(:)
    !!     average annual number of irrigation applications in HRU
    !! @param[in] control_data%nyskip
    !!     number of years to skip output summarization and printing
    !! @param[in] soil_data%sol_fc(:,:)
    !!     amount of water available to plants in soil layer at field capacity (fc - wp) (units: mm
    !!     H2O)
    !! @param[in] soil_data%sol_nly(:)
    !!     number of soil layers
    !! @param[in,out] water_state_data%sol_st(:,:)
    !!     amount of water stored in the soil layer on any given day (less wp water) (units: mm H2O)
    !! @param[in,out] output_data%hrumono(22,:)
    !!     amount of irrigation water applied to HRU during month (units: mm H2O)
    !! @param[out] weather_data%aird(:)
    !!     amount of water applied to HRU on current day (units: mm H2O)
    !! @param[out] water_state_data%sol_sw(:)
    !!     amount of water stored in the soil profile on any given day (units: mm H2O)
    !! @par Local definitions
    !! - fcx: amount of water stored in soil layer when moisture content is at field capacity
    !! - fcx: (units: mm H2O)
    !! - jj: HRU number
    !! - k: counter (soil layers)
    !! - stx: amount of water stored in soil layer on current day (units: mm H2O)
    !! - volmm: depth irrigation water applied to HRU (units: mm H2O)
    !! - yy: amount of water added to soil layer (units: mm H2O)
    !!


    ! Input variables
    integer(int64), intent (in) :: jj

    ! In out variables
    real(real64), intent (in out) :: volmm

    ! Initialize variable for HRU
    ! (because irrigation can be applied in different command loops
    ! The variable is initialized here)

    weather_data%aird(jj) = volmm * (1. - hydrology_data%sq_rto)
    water_flux_data%qird(jj) = volmm * hydrology_data%sq_rto

    ! Summary calculations
    if (indices_data%curyr > control_data%nyskip) then
      management_data%irn(jj) = management_data%irn(jj) + 1
      management_data%aairr(jj) = management_data%aairr(jj) + weather_data%aird(jj)
      output_data%hrumono(22, jj) = output_data%hrumono(22, jj) + weather_data%aird(jj)
    end if

    return
  end subroutine irrigate
end module swat_irrigate_kernel
