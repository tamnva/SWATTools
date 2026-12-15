module swat_depstor_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: carbon_data, hydrology_data, indices_data, management_data, sediment_data, &
    & soil_data, weather_data
  implicit none
  private
  public :: depstor
contains

  subroutine depstor

    !> @brief This subroutine computes maximum surface depressional storage depth based on
    !!
    !! @details
    !! Random and oriented roughness and slope steepness
    !! @param[in] hydrology_data%hru_slp(:)
    !!     average slope steepness in HRU (units: m/m)
    !! @param[in] control_data%iida
    !!     day being simulated (current julian day) (units: julian date)
    !! @param[in] iop(:,:,:)
    !!     date of tillage operation (units: julian date)
    !! @param[in] mgt_op
    !!     operation code number
    !! @param[in] weather_data%precipday
    !!     precipitation for the day in HRU (units: mm H2O)
    !! @param[in] management_data%ranrns_hru(:)
    !!     random roughness for a given HRU (units: mm)
    !! @param[in] soil_data%sol_bd(1,:)
    !!     bulk density of top soil layer in HRU (units: Mg/m^3)
    !! @param[in] carbon_data%sol_cbn(1,:)
    !!     percent organic carbon in top soil layer in HRU (units: %)
    !! @param[in] soil_data%sol_clay(1,:)
    !!     percent clay content in top soil layer in HRU (units: %)
    !! @param[in] plant_data%sol_rsd(1,:)
    !!     amount of organic matter in the top soil layer classified as residue in HRU (units:
    !!     kg/ha)
    !! @param[in] sol_ori(:)
    !!     oriented roughness (ridges) at time of a given tillage operation (units: mm)
    !! @param[in] soil_data%sol_z(1,:)
    !!     depth to bottom of top soil layer (units: mm)
    !! @param[in] sediment_data%usle_ei
    !!     USLE rainfall erosion index (units: 100(ft-tn in)/(acre-hr))
    !! @param[out] hydrology_data%stmaxd(:)
    !!     maximum surface depressional storage for day in a given HRU (units: mm)
    !! @par Local definitions
    !! - sediment_data%cumei(:): cumulative USLE rainfall erosion index since last tillage operation
    !! - sediment_data%cumei(:): (units: Mj*mm/ha*hr)
    !! - management_data%cumrt(:): cumulative rainfall since last tillage operation (units: mm H2O)
    !! - df: oriented and random roughness decay factor - based on cumulative EI and cumulative
    !! - df: precipday
    !! - ei: USLE rainfall erosion index (units: Mj*mm/ha*hr)
    !! - hru_slpp: average percent slope steepness (units: %)
    !! - sol_orgm: percent organic matter content in soil material (units: %)
    !! - sol_rrr: random roughness after a rain event (units: cm)
    !! - sol_orr: oriented roughness (ridges) after a rain event (units: cm)
    !! - j: HRU number
    !! @par Called routines
    !! - Intrinsic:exp
    !! - SWAT:eiusle
    !!

    ! Local variables
    real(real64) :: xx

    integer(int64) :: j
    real(real64) :: df, hru_slpp, sol_orgm, sol_orr, sol_rrr, ei
    j = indices_data%ihru

    ! Calculate current cummulative erosivity and rainfall
    ei = sediment_data%usle_ei*18.7633
    if (management_data%itill(j) ==1) then
      sediment_data%cumeira(j) = sediment_data%cumeira(j) + ei
      sediment_data%cumei(j) = sediment_data%cumeira(j) - ei
      management_data%cumrai(j) = management_data%cumrai(j) + weather_data%precipday
      management_data%cumrt(j) = management_data%cumrai(j) - weather_data%precipday
    end if
    ! Calculate the decay factor df based on %clay and %organic matter or %organic carbon
    sol_orgm = carbon_data%sol_cbn(1, j)/0.58
    xx = (0.943 - 0.07 * soil_data%sol_clay(1, j) + 0.0011 * soil_data%sol_clay(1, j)**2 &
      - 0.67 * sol_orgm + 0.12 * sol_orgm**2)
    if (xx > 1.) then
      df = 1.
    else
      df = exp (xx)
    end if

    ! Determine the current random and oriented roughness using cumei and cumrt and initial
    ! Random and oriented roughness values

    sol_rrr = 0.1*management_data%ranrns_hru(j) &
      * exp(df*(-0.0009*sediment_data%cumei(j)-0.0007 * management_data%cumrt(j)))


    ! Compute the current maximum depressional storage using percent slope steepness
    ! And current random and oriented roughness values determined above
    hru_slpp = hydrology_data%hru_slp(j)*100
    hydrology_data%stmaxd(j)= 0.112*sol_rrr+0.031*sol_rrr**2-0.012*sol_rrr*hru_slpp

    return
  end subroutine depstor
end module swat_depstor_kernel
