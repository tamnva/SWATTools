module swat_gw_no3_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: indices_data, nitrogen_data, water_flux_data, water_state_data
  implicit none
  private
  public :: gw_no3
contains

  subroutine gw_no3

    !> @brief This subroutine estimates groundwater contribution to Streamflow
    !!
    !! @param[in] hydrology_data%alpha_bf(:)
    !!     alpha factor for groundwater recession curve (units: 1/days)
    !! @param[in] hydrology_data%alpha_bfe(:)
    !!     Exp(-alpha_bf(:))
    !! @param[in,out] water_state_data%deepst(:)
    !!     depth of water in deep aquifer (units: mm H2O)
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] water_flux_data%gw_delaye(:)
    !!     Exp(-1./(delay(:)) where delay(:) is the groundwater delay (time required for water
    !!     leaving the bottom of the root zone to reach the shallow aquifer; units-days)
    !! @param[in] hydrology_data%gw_revap(:)
    !!     revap coeff: this variable controls the amount of water moving from the shallow aquifer
    !!     to the root zone as a result of soil moisture depletion
    !! @param[in] hydrology_data%gw_spyld(:)
    !!     specific yield for shallow aquifer (units: m**3/m**3)
    !! @param[in,out] water_state_data%gwht(:)
    !!     groundwater height (units: m)
    !! @param[in] hydrology_data%gwqmn(:)
    !!     threshold depth of water in shallow aquifer required before groundwater flow will occur
    !!     (units: mm H2O)
    !! @param[in] water_flux_data%pet_day
    !!     potential evapotranspiration on current day in HRU (units: mm H2O)
    !! @param[in,out] water_flux_data%rchrg(:)
    !!     amount of water entering shallow aquifer on previous day in HRU (units: mm H2O)
    !! @param[in] water_flux_data%rchrg_dp(:)
    !!     recharge to deep aquifer: the fraction of root zone percolation that reaches the deep
    !!     aquifer
    !! @param[in] hydrology_data%revapmn(:)
    !!     threshold depth of water in shallow aquifer required to allow revap to occur (units: mm
    !!     H2O)
    !! @param[in] septic_data%sepbtm
    !!     percolation from bottom of soil profile for the day in HRU (units: mm H2O)
    !! @param[in,out] water_state_data%shallst(:)
    !!     depth of water in shallow aquifer (units: mm H2O)
    !! @param[out] water_flux_data%gw_q(:)
    !!     groundwater contribution to streamflow from HRU on current day (units: mm H2O)
    !! @param[out] water_flux_data%gwseep
    !!     amount of water recharging deep aquifer on current day in HRU (units: mm H2O)
    !! @param[out] water_flux_data%revapday
    !!     amount of water moving from the shallow aquifer into the soil profile or being taken up
    !!     by plant roots in the shallow aquifer (units: mm H2O)
    !! @par Local definitions
    !! - j: HRU number
    !! - rchrg1: amount of water entering shallow aquifer on previous day (units: mm H2O)
    !! @par Called routines
    !! - Intrinsic: Max
    !!
    !!  Revap is subtracted and rchrg is delayed (johnson, 1977)

    ! Local variables
    real(real64) :: xx

    integer(int64) :: j
    real(real64) :: rchrgn1, revapn, gwseepn

    j = indices_data%ihru

    rchrgn1 = 0.
    rchrgn1 = nitrogen_data%rchrg_n(j)
    if (rchrgn1 < 1.e-6) rchrgn1 = 0.0

    ! Compute nitrate aquifer loading from recharge for current day
    nitrogen_data%rchrg_n(j) = 0.
    nitrogen_data%rchrg_n(j) = (1.- water_flux_data%gw_delaye(j)) * nitrogen_data%percn(j) + water_flux_data%gw_delaye(j) &
      * rchrgn1
    nitrogen_data%shallst_n(j) = nitrogen_data%shallst_n(j) + nitrogen_data%rchrg_n(j)

    if (nitrogen_data%shallst_n(j) < 1.e-6) nitrogen_data%shallst_n(j) = 0.0
    if (water_state_data%shallst(j) < 1.e-6) water_state_data%shallst(j) = 0.0
    if (water_flux_data%gw_q(j) < 1.e-6) water_flux_data%gw_q(j) = 0.0
    if (water_flux_data%revapday < 1.e-6) water_flux_data%revapday = 0.0
    if (water_flux_data%gwseep < 1.e-6) water_flux_data%gwseep = 0.0

    ! Compute nitrate groundwater contribution to streamflow for day
    xx = water_state_data%shallst(j) + water_flux_data%gw_q(j) + water_flux_data%revapday + water_flux_data%gwseep
    if (xx > 1.) then
      xx = nitrogen_data%shallst_n(j) / (water_state_data%shallst(j) + water_flux_data%gw_q(j) + water_flux_data%revapday + water_flux_data%gwseep)
    else
      xx = 0.
    end if
    if (xx < 1.e-6) xx = 0.0
    nitrogen_data%no3gw(j) = xx * water_flux_data%gw_q(j)

    revapn = xx * water_flux_data%revapday
    gwseepn = xx * water_flux_data%gwseep

    revapn = dmax1(1.e-6, revapn)
    gwseepn = dmax1(1.e-6, gwseepn)

    ! Subtract nitrate losses from the shallow aquifer
    nitrogen_data%shallst_n(j) = nitrogen_data%shallst_n(j) - nitrogen_data%no3gw(j) - revapn - gwseepn
    nitrogen_data%shallst_n(j) = dmax1 (0., nitrogen_data%shallst_n(j))

    ! Compute nitrate losses in the groundwater
    nitrogen_data%shallst_n(j) = nitrogen_data%shallst_n(j) * nitrogen_data%gw_nloss(j)
    nitrogen_data%shallst_n(j) = dmax1(0., nitrogen_data%shallst_n(j))

    return
  end subroutine gw_no3
end module swat_gw_no3_kernel
