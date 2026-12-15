module swat_crackflow_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, indices_data, water_flux_data, watershed_data
  implicit none
  private
  public :: crackflow
contains

  subroutine crackflow

    !> @brief This surboutine modifies surface runoff to account for crack flow
    !!
    !! @param[in,out] water_flux_data%hhqday(:)
    !!     surface runoff for the hour in HRUS (units: mm H2O)
    !! @param[in] control_data%ievent
    !!     rainfall/runoff code 0 daily rainfall/curve number technique 1 sub-daily
    !!     rainfall/Green&Ampt/hourly routing 3 sub-daily rainfall/Green&Ampt/hourly routing
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in,out] water_flux_data%surfq(:)
    !!     surface runoff in the HRU for the day (units: mm H2O)
    !! @param[in] watershed_data%voltot
    !!     total volume of cracks expressed as depth per unit area (units: mm)
    !! @par Local definitions
    !! - ii: counter
    !! - j: HRU number
    !! - voli: volume available for crack flow
    !!


    ! Local variables
    integer(int64) :: j, ii
    real(real64) :: voli

    j = indices_data%ihru

    ! Subtract crack flow from surface runoff
    if (water_flux_data%surfq(j) > watershed_data%voltot) then
      water_flux_data%surfq(j) = water_flux_data%surfq(j) - watershed_data%voltot
    else
      water_flux_data%surfq(j) = 0.
    end if

    if (control_data%ievent > 0) then
      voli = watershed_data%voltot
      do ii = 1, control_data%nstep  ! J.jeong 4/24/2009
        if (water_flux_data%hhqday(ii) > voli) then
          water_flux_data%hhqday(ii) = water_flux_data%hhqday(ii) - voli
          voli = 0.
        else
          voli = voli - water_flux_data%hhqday(ii)
          water_flux_data%hhqday(ii) = 0.
        end if
      end do
    end if

    return
  end subroutine crackflow
end module swat_crackflow_kernel
