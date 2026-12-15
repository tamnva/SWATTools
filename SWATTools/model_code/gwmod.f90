module swat_gwmod_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: conservation_data, hydrology_data, indices_data, septic_data, water_flux_data, &
    & water_state_data
  implicit none
  private
  public :: gwmod
contains

  subroutine gwmod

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
    !! @param[in] septic_data%sepbtm(:)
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
    !! - rchrg_karst: amount of water from secondary channels, ponds, and wetlands (units: mm H2O)
    !! @par Called routines
    !! - Intrinsic: Max
    !!
    !!  Revap is subtracted and rchrg is delayed (johnson, 1977)


    ! Local variables
    integer(int64) :: j
    real(real64) :: rchrg1, rchrg_karst

    j = indices_data%ihru

    rchrg1 = 0.
    rchrg_karst = 0.
    rchrg1 = water_flux_data%rchrg(j) + water_flux_data%rchrg_src(j)

    ! Add seepage from secondary channels, ponds, and wetlands;
    rchrg_karst = water_flux_data%tloss + hydrology_data%twlpnd(j) + hydrology_data%twlwet(j)
    hydrology_data%twlpnd(j) = 0.
    hydrology_data%twlwet(j) = 0.

    ! Compute shallow aquifer level for current day, assumes karst losses
    ! Infiltrate at the same speed as what goes through the soil profile.
    water_flux_data%rchrg(j) = 0.
    water_flux_data%rchrg(j) = (1.-water_flux_data%gw_delaye(j)) * (septic_data%sepbtm(j) + hydrology_data%gwq_ru(j) + &
      rchrg_karst) + water_flux_data%gw_delaye(j) * rchrg1
    if (water_flux_data%rchrg(j) < 1.e-6) water_flux_data%rchrg(j) = 0.
    hydrology_data%gwq_ru(j) = 0.

    ! Compute deep aquifer level for day
    water_flux_data%gwseep = water_flux_data%rchrg(j) * water_flux_data%rchrg_dp(j)
    water_state_data%deepst(j) = water_state_data%deepst(j) + water_flux_data%gwseep

    water_state_data%shallst(j) = water_state_data%shallst(j) + (water_flux_data%rchrg(j) - water_flux_data%gwseep)
    water_state_data%gwht(j) = water_state_data%gwht(j) * hydrology_data%alpha_bfe(j) + water_flux_data%rchrg(j) * (1. - hydrology_data%alpha_bfe(j)) &
      / (800. * hydrology_data%gw_spyld(j) * hydrology_data%alpha_bf(j) + 1.e-6)
    water_state_data%gwht(j) = max(1.e-6, water_state_data%gwht(j))

    ! Compute groundwater contribution to streamflow for day
    if (water_state_data%shallst(j) > hydrology_data%gwqmn(j)) then
      water_flux_data%gw_q(j) = water_flux_data%gw_q(j) * hydrology_data%alpha_bfe(j) + (water_flux_data%rchrg(j) - water_flux_data%gwseep ) * &
        (1. - hydrology_data%alpha_bfe(j))
    else
      water_flux_data%gw_q(j) = 0.
    end if

    ! Bmp adjustment
    water_flux_data%gw_q(j) = water_flux_data%gw_q(j) * conservation_data%bmp_flos(j)

    ! Compute revap to soil profile/plant roots
    water_flux_data%revapday = hydrology_data%gw_revap(j) * water_flux_data%pet_day
    if (water_state_data%shallst(j) < hydrology_data%revapmn(j)) then
      water_flux_data%revapday = 0.
    else
      water_state_data%shallst(j) = water_state_data%shallst(j) - water_flux_data%revapday
      if (water_state_data%shallst(j) < hydrology_data%revapmn(j)) then
        water_flux_data%revapday = water_state_data%shallst(j) + water_flux_data%revapday - hydrology_data%revapmn(j)
        water_state_data%shallst(j) = hydrology_data%revapmn(j)
      end if
    end if

    ! Remove ground water flow from shallow aquifer storage
    if (water_state_data%shallst(j) >= hydrology_data%gwqmn(j)) then
      water_state_data%shallst(j) = water_state_data%shallst(j) - water_flux_data%gw_q(j)
      if (water_state_data%shallst(j) < hydrology_data%gwqmn(j)) then
        water_flux_data%gw_q(j) = water_state_data%shallst(j) + water_flux_data%gw_q(j) - hydrology_data%gwqmn(j)
        water_state_data%shallst(j) = hydrology_data%gwqmn(j)
      end if
    else
      water_flux_data%gw_q(j) = 0.
    end if

    return
  end subroutine gwmod
end module swat_gwmod_kernel
