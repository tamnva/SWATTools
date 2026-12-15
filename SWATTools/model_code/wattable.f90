module swat_wattable_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, indices_data, water_flux_data, water_state_data, weather_data
  implicit none
  private
  public :: wattable
contains

  subroutine wattable

    !> @brief This subroutine is the master soil percolation component.
    !!
    !! @param[in] control_data%icrk
    !!     crack flow code 1 simulate crack flow in watershed
    !! @param[in] water_flux_data%inflpcp
    !!     amount of precipitation that infiltrates into soil (enters soil) (units: mm H2O)
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] soil_data%sol_fc(:,:)
    !!     amount of water available to plants in soil layer at field capacity (fc - wp) (units: mm
    !!     H2O)
    !! @param[in] soil_data%sol_nly(:)
    !!     number of layers in soil profile
    !! @param[in,out] water_state_data%sol_st(:,:)
    !!     amount of water stored in the soil layer on the current day (less wp water) (units: mm
    !!     H2O)
    !! @param[in] soil_data%sol_ul(:,:)
    !!     amount of water held in the soil layer at saturation (units: mm H2O)
    !! @param[in] watershed_data%voltot
    !!     total volume of cracks expressed as depth per unit area (units: mm)
    !! @param[in] watab
    !!     water table based on 30 day antecedent climate (precip,et) (units: mm)
    !! @param[out] soil_data%flat(:,:)
    !!     lateral flow storage array (units: mm H2O)
    !! @param[out] water_flux_data%latlyr
    !!     lateral flow in soil layer for the day (units: mm H2O)
    !! @param[out] water_flux_data%latq(:)
    !!     total lateral flow in soil profile for the day in HRU (units: mm H2O)
    !! @param[out] hydrology_data%lyrtile
    !!     drainage tile flow in soil layer for day (units: mm H2O)
    !! @param[out] water_flux_data%qtile
    !!     drainage tile flow in soil profile for the day (units: mm H2O)
    !! @param[out] septic_data%sepday
    !!     micropore percolation from soil layer (units: mm H2O)
    !! @param[out] septic_data%sepbtm(:)
    !!     percolation from bottom of soil profile for the day in HRU (units: mm H2O)
    !! @param[out] soil_data%sol_prk(:,:)
    !!     percolation storage array (units: mm H2O)
    !! @param[out] water_state_data%sol_sw(:)
    !!     amount of water stored in the soil profile on current day (units: mm H2O)
    !! @param[out] water_state_data%sw_excess
    !!     amount of water in excess of field capacity stored in soil layer on the current day
    !!     (units: mm H2O)
    !! @par Local definitions
    !! - j: HRU number
    !! - j1: counter
    !! @par Called routines
    !! - Intrinsic: Max
    !! - SWAT: percmacro, percmicro
    !!

    ! Local variables
    integer(int64) :: i30
    real(real64) :: eo_sum, rfqeo_sum, w1, wtl

    integer(int64) :: j

    real(real64) :: w2

    j = indices_data%ihru
    water_state_data%wtab_mn(j) = 0.
    water_state_data%wtab_mx(j) = 2.5

    ! Compute 30 day sums
    water_flux_data%rfqeo_30d(control_data%nd_30, j) = weather_data%precipday - water_flux_data%qday - water_flux_data%pet_day
    water_flux_data%eo_30d(control_data%nd_30, j) = water_flux_data%pet_day
    rfqeo_sum = 0.
    eo_sum = 0.

    do i30 = 1, 30
      rfqeo_sum = rfqeo_sum + water_flux_data%rfqeo_30d(i30, j)
      eo_sum = eo_sum + water_flux_data%eo_30d(i30, j)
    end do

    if (eo_sum > 1.e-4) then
      w2 = rfqeo_sum / eo_sum
    else
      w2 = 0.
    end if
    w1 = dmin1 (0.1, abs(w2))
    if (w2 > 0.) then
      wtl = water_state_data%wtab_mn(j)
    else
      wtl = water_state_data%wtab_mx(j)
    end if
    if (water_state_data%wtab(j) < 1.e-6) water_state_data%wtab(j) = 0.0
    water_state_data%wtab(j) = water_state_data%wtab(j) - w1 * (water_state_data%wtab(j) - wtl)

    return
  end subroutine wattable
end module swat_wattable_kernel
