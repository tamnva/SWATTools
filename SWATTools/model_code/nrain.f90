module swat_nrain_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, indices_data, nitrogen_data, topology_data, weather_data
  implicit none
  private
  public :: nrain
contains

  subroutine nrain

    !> @brief This subroutine adds nitrate from rainfall to the soil profile
    !!
    !! @param[in] indices_data%curyr
    !!     current year of simulation
    !! @param[in] nitrogen_data%drydep_no3
    !!     atmospheric dry deposition of nitrates (units: kg/ha/yr)
    !! @param[in] nitrogen_data%drydep_nh4
    !!     atmospheric dry deposition of ammonia (units: kg/ha/yr)
    !! @param[in] topology_data%hru_dafr(:)
    !!     fraction of watershed in HRU
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] control_data%nyskip
    !!     number of years to skip output summarization and printing
    !! @param[in] weather_data%precipday
    !!     precipitation for the day in HRU (units: mm H2O)
    !! @param[in] nitrogen_data%rcn
    !!     Concentration of nitrogen in the rainfall (units: mg/L)
    !! @param[in,out] nitrogen_data%sol_no3(:,:)
    !!     amount of nitrogen stored in the nitrate pool in soil layer (units: kg N/ha)
    !! @param[in,out] nitrogen_data%wshd_raino3
    !!     average annual amount of NO3 added to soil by rainfall in watershed (units: kg N/ha)
    !! @param[out] nitrogen_data%no3pcp
    !!     nitrate added to the soil in rainfall (units: kg N/ha)
    !! @par Local definitions
    !! - j: HRU number
    !!


    ! Local variables
    integer(int64) :: j
    real(real64) :: nh3pcp

    j = indices_data%ihru

    select case (control_data%iatmodep)
    case (0)  ! Average annual
      ! Calculate nitrate in precipitation
      nh3pcp = .01 * nitrogen_data%rammo_sub(topology_data%hru_sub(j)) * weather_data%precipday
      nitrogen_data%no3pcp = .01 * nitrogen_data%rcn_sub(topology_data%hru_sub(j)) * weather_data%precipday
      nitrogen_data%sol_nh3(1, j) = nitrogen_data%sol_nh3(1, j) + nh3pcp + &
        nitrogen_data%drydep_nh4(topology_data%hru_sub(j))/365.
      nitrogen_data%sol_no3(1, j) = nitrogen_data%sol_no3(1, j) + nitrogen_data%no3pcp + &
        nitrogen_data%drydep_no3(topology_data%hru_sub(j))/365.

    case (1)  ! Monthly
      nh3pcp = .01 * nitrogen_data%rammo_mo(indices_data%mo_atmo, topology_data%hru_sub(j)) * weather_data%precipday
      nitrogen_data%no3pcp = .01 * nitrogen_data%rcn_mo(indices_data%mo_atmo, topology_data%hru_sub(j)) * weather_data%precipday
      nitrogen_data%sol_nh3(1, j) = nitrogen_data%sol_nh3(1, j) + nh3pcp + &
        nitrogen_data%drydep_nh4_mo(indices_data%mo_atmo, topology_data%hru_sub(j)) / control_data%ndays(indices_data%i_mo+1)  ! Nbs/mjw 051515
      nitrogen_data%sol_no3(1, j) = nitrogen_data%sol_no3(1, j) + nitrogen_data%no3pcp + &
        nitrogen_data%drydep_no3_mo(indices_data%mo_atmo, topology_data%hru_sub(j)) / control_data%ndays(indices_data%i_mo+1)  ! Nbs/mjw 050515

    case (2)  ! Daily
      nh3pcp = .01 * nitrogen_data%rammo_d(topology_data%hru_sub(j)) * weather_data%precipday
      nitrogen_data%no3pcp = .01 * nitrogen_data%rcn_d(topology_data%hru_sub(j)) * weather_data%precipday
      nitrogen_data%sol_nh3(2, j) = nitrogen_data%sol_nh3(2, j) + nh3pcp  + &
        nitrogen_data%drydep_nh4_d(topology_data%hru_sub(j))
      nitrogen_data%sol_no3(2, j) = nitrogen_data%sol_no3(2, j) + nitrogen_data%no3pcp + &
        nitrogen_data%drydep_no3_d(topology_data%hru_sub(j))
    end select

    ! Summary calculations
    if (indices_data%curyr > control_data%nyskip) then
      nitrogen_data%wshd_raino3 = nitrogen_data%wshd_raino3 + nitrogen_data%no3pcp * topology_data%hru_dafr(j)
    end if

    return
  end subroutine nrain
end module swat_nrain_kernel
