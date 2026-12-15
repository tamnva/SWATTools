module swat_npup_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_nuts_kernel, only: nuts
  use parm, only: control_data, indices_data, phosphorus_data, plant_data, soil_data, topology_data, &
    & watershed_data
  implicit none
  private
  public :: npup
contains

  subroutine npup

    !> @brief This subroutine calculates plant phosphorus uptake
    !!
    !! @param[in] indices_data%curyr
    !!     current year of simulation
    !! @param[in] plant_data%bio_ms(:)
    !!     land cover/crop biomass (dry weight) (units: kg/ha)
    !! @param[in] plant_data%bio_p1(:)
    !!     1st shape parameter for plant P uptake equation
    !! @param[in] plant_data%bio_p2(:)
    !!     2st shape parameter for plant P uptake equation
    !! @param[in] plant_data%bioday
    !!     biomass generated on current day in HRU (units: kg)
    !! @param[in] topology_data%hru_dafr(:)
    !!     fraction of watershed area in HRU (units: km**2/km**2)
    !! @param[in] management_data%icr(:)
    !!     sequence number of crop grown within the current year
    !! @param[in] plant_data%idplt(:)
    !!     land cover code from crop.dat
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] management_data%nro(:)
    !!     sequence number of year in rotation
    !! @param[in] control_data%nyskip
    !!     number of years to skip output summarization/ printing
    !! @param[in] phosphorus_data%p_updis
    !!     phosphorus uptake distribution parameter This parameter controls the amount of phosphorus
    !!     removed from the different soil layers by the plant. In particular, this parameter allows
    !!     the amount of phosphorus removed from the surface layer via plant uptake to be
    !!     controlled. While the relationship between UBP and P uptake from the surface layer is
    !!     affected by the depth of the soil profile, in general, as UBP increases the amount of P
    !!     removed from the surface layer relative to the amount removed from the entire profile
    !!     increases
    !! @param[in] plant_data%phuacc(:)
    !!     fraction of plant heat units accumulated
    !! @param[in,out] plant_data%plantp(:)
    !!     amount of phosphorus stored in plant (units: kg P/ha)
    !! @param[in] plant_data%pltpfr(1,:)
    !!     phosphorus uptake parameter #1: normal fraction of P in crop biomass at emergence (units:
    !!     kg P/kg biomass)
    !! @param[in] plant_data%pltpfr(3,:)
    !!     phosphorus uptake parameter #3: normal fraction of P in crop biomass at maturity (units:
    !!     kg P/kg biomass)
    !! @param[in] soil_data%sol_nly(:)
    !!     number of soil layers in profile
    !! @param[in,out] phosphorus_data%sol_solp(:,:)
    !!     amount of phosohorus stored in solution (units: kg P/ha)
    !! @param[in] soil_data%sol_z(:,:)
    !!     depth to bottom of soil layer (units: mm)
    !! @param[in] watershed_data%uobp
    !!     phosphorus uptake normalization parameter This variable normalizes the phosphorus uptake
    !!     so that the model can easily verify that uptake from the different soil layers sums to
    !!     1.0
    !! @param[in,out] phosphorus_data%wshd_pup
    !!     average annual amount of plant uptake of phosphorus (units: kg P/ha)
    !! @param[out] plant_data%pltfr_p(:)
    !!     fraction of plant biomass that is phosphorus
    !! @param[out] plant_data%pplnt(:)
    !!     plant uptake of phosphorus in HRU for the day (units: kg P/ha)
    !! @param[out] plant_data%strsp(:)
    !!     fraction of potential plant growth achieved on the day where the reduction is caused by
    !!     phosphorus stress
    !! @par Local definitions
    !! - gx: lowest depth in layer from which phosphorus may be removed (units: mm)
    !! - icrop: land cover code
    !! - ir: flag for bottom of root zone
    !! - j: HRU number
    !! - l: counter (soil layers)
    !! - uapd: plant demand of phosphorus (units: kg P/ha)
    !! - uapl: amount of phosphorus removed from layer (units: kg P/ha)
    !! - up2: optimal plant phosphorus content (units: kg P/ha)
    !! - upmx: maximum amount of phosphorus that can be removed from the soil layer (units: kg P/ha)
    !! @par Called routines
    !! - Intrinsic: Exp, Min
    !! - SWAT: nuts
    !!


    ! Local variables
    integer(int64) :: j, icrop, l, ir
    real(real64) :: up2, uapd, upmx, uapl, gx

    j = indices_data%ihru

    icrop = 0
    icrop = plant_data%idplt(j)
    plant_data%pltfr_p(j) = (plant_data%pltpfr(1, icrop) - plant_data%pltpfr(3, icrop)) * (1. - plant_data%phuacc(j) &
      / (plant_data%phuacc(j) + exp(plant_data%bio_p1(icrop) - plant_data%bio_p2(icrop) * plant_data%phuacc(j)))) &
      + plant_data%pltpfr(3, icrop)

    up2 = 0.
    uapd = 0.
    up2 = plant_data%pltfr_p(j) * plant_data%bio_ms(j)
    if (up2 < plant_data%plantp(j)) up2 = plant_data%plantp(j)
    uapd = up2 - plant_data%plantp(j)
    uapd = 1.5 * uapd  ! Luxury p uptake

    plant_data%strsp(j) = 1.
    ir = 0.
    if (uapd < 1.e-6) return

    do l = 1, soil_data%sol_nly(j)
      if (ir > 0) exit

      gx = 0.
      if (soil_data%sol_rd <= soil_data%sol_z(l, j)) then
        gx = soil_data%sol_rd
        ir = 1
      else
        gx = soil_data%sol_z(l, j)
      end if

      upmx = 0.
      uapl = 0.
      upmx = uapd * (1. - exp(-phosphorus_data%p_updis * gx / soil_data%sol_rd)) / watershed_data%uobp
      uapl = min(upmx - plant_data%pplnt(j), phosphorus_data%sol_solp(l, j))
      plant_data%pplnt(j) = plant_data%pplnt(j) + uapl
      phosphorus_data%sol_solp(l, j) = phosphorus_data%sol_solp(l, j) - uapl
    end do
    if (plant_data%pplnt(j) < 0.) plant_data%pplnt(j) = 0.

    plant_data%plantp(j) = plant_data%plantp(j) + plant_data%pplnt(j)

    ! Compute phosphorus stress
    call nuts(plant_data%plantp(j), up2, plant_data%strsp(j))

    ! Summary calculations
    if (indices_data%curyr > control_data%nyskip) then
      phosphorus_data%wshd_pup = phosphorus_data%wshd_pup + plant_data%pplnt(j) * topology_data%hru_dafr(j)
    end if

    return
  end subroutine npup
end module swat_npup_kernel
