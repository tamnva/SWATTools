module swat_solp_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, hydrology_data, indices_data, phosphorus_data, septic_data, &
    & soil_data, topology_data, water_flux_data
  implicit none
  private
  public :: solp
contains

  subroutine solp

    !> @brief This subroutine calculates the amount of phosphorus lost from the soil
    !!
    !! @details
    !! Profile in runoff and the movement of soluble phosphorus from the first
    !! To the second layer via percolation
    !! @param[in] soil_data%conv_wt(:,:)
    !!     factor which converts kg/kg soil to kg/ha
    !! @param[in] indices_data%curyr
    !!     current year of simulation
    !! @param[in] topology_data%hru_dafr(:)
    !!     fraction of watershed area located in HRU
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] control_data%nyskip
    !!     number of years to skip output summarization and printing
    !! @param[in] phosphorus_data%phoskd
    !!     Phosphorus soil partitioning coefficient Ratio of phosphorus attached to sediment to
    !!     phosphorus dissolved in soil water
    !! @param[in] pperco
    !!     phosphorus percolation coefficient (0-1) 0:concentration of soluble P in surface runoff
    !!     is zero 1:percolate has same concentration of soluble P as surface runoff
    !! @param[in] soil_data%sol_bd(:,:)
    !!     bulk density of the soil (units: Mg/m**3)
    !! @param[in] soil_data%sol_nly(:)
    !!     number of layers in soil profile
    !! @param[in] soil_data%sol_prk(:,:)
    !!     percolation from soil layer on current day (units: mm H2O)
    !! @param[in,out] phosphorus_data%sol_solp(:,:)
    !!     amount of phosohorus stored in solution (units: kg P/ha)
    !! @param[in] soil_data%sol_z(:,:)
    !!     depth to bottom of soil layer (units: mm)
    !! @param[in] water_flux_data%surfq(:)
    !!     surface runoff generated on day in HRU (units: mm H2O)
    !! @param[in,out] phosphorus_data%wshd_plch
    !!     average annual amount of phosphorus leached into second soil layer (units: kg P/ha)
    !! @param[out] phosphorus_data%surqsolp(:)
    !!     amount of soluble phosphorus in surface runoff in HRU for the day (units: kg P/ha)
    !! @par Local definitions
    !! - j: HRU number
    !! - vap: amount of P leached from soil layer (units: kg P/ha)
    !! - xx: variable to hold intermediate calculation result
    !! @par Called routines
    !! - Intrinsic: Min, Max
    !!

    ! Local variables
    integer(int64) :: ii

    integer(int64) :: j
    real(real64) :: xx, vap

    j = indices_data%ihru
    water_flux_data%vap_tile = 0

    ! Compute soluble P lost in surface runoff
    xx = 0.
    xx = soil_data%sol_bd(1, j) * soil_data%sol_z(1, j) * phosphorus_data%phoskd(j)
    phosphorus_data%surqsolp(j) = phosphorus_data%sol_solp(1, j) * water_flux_data%surfq(j) / xx
    ! Units ==> surqsolp = [kg/ha * mm] / [t/m^3 * mm * m^3/t] = kg/ha
    phosphorus_data%surqsolp(j) = min(phosphorus_data%surqsolp(j), phosphorus_data%sol_solp(1, j))
    phosphorus_data%surqsolp(j) = max(phosphorus_data%surqsolp(j), 0.)
    phosphorus_data%sol_solp(1, j) = phosphorus_data%sol_solp(1, j) - phosphorus_data%surqsolp(j)

    ! Compute soluble P leaching
    vap = 0.
    vap = phosphorus_data%sol_solp(1, j) * soil_data%sol_prk(1, j) / ((soil_data%conv_wt(1, j) / 1000.) &
      * phosphorus_data%pperco_sub(1, j))
    vap = min(vap, .5 * phosphorus_data%sol_solp(1, j))
    phosphorus_data%sol_solp(1, j) = phosphorus_data%sol_solp(1, j) - vap

    ! Estimate soluble p in tiles due to crack flow
    if (hydrology_data%ldrain(j) > 0) then
      xx = min(1., soil_data%sol_crk(j) / 3.0)
      water_flux_data%vap_tile = xx * vap
      vap = vap - water_flux_data%vap_tile
    end if

    if (water_flux_data%qtile < 1.e-6) water_flux_data%vap_tile = 0.

    if (soil_data%sol_nly(j) >= 2) then
      phosphorus_data%sol_solp(2, j) = phosphorus_data%sol_solp(2, j) + vap
    end if

    do ii = 2, soil_data%sol_nly(j)
      vap = 0.
      if (ii /= septic_data%i_sep(j)) then
        vap = phosphorus_data%sol_solp(ii, j) * soil_data%sol_prk(ii, j) / ((soil_data%conv_wt(ii, j) &
          / 1000.) * phosphorus_data%pperco_sub(ii, j))
        vap = min(vap, .2 * phosphorus_data%sol_solp(ii, j))
        phosphorus_data%sol_solp(ii, j) = phosphorus_data%sol_solp(ii, j) - vap
        if (ii == soil_data%sol_nly(j)) then
          phosphorus_data%sol_solp(ii+1, j) = phosphorus_data%sol_solp(ii+1, j) + vap
        end if
        ! *                                         * pperco_sub(ii,j))
      end if
    end do
    septic_data%percp(j) = vap
    phosphorus_data%tilep(j) = water_flux_data%vap_tile

    ! Summary calculation
    if (indices_data%curyr > control_data%nyskip) then
      phosphorus_data%wshd_plch = phosphorus_data%wshd_plch + vap * topology_data%hru_dafr(j)
      phosphorus_data%wshd_ptile = phosphorus_data%wshd_ptile + water_flux_data%vap_tile * topology_data%hru_dafr(j)
    end if

    return
  end subroutine solp
end module swat_solp_kernel
