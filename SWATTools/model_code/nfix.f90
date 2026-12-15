module swat_nfix_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, indices_data, nitrogen_data, plant_data, soil_data, topology_data, &
    & water_state_data
  implicit none
  private
  public :: nfix
contains

  subroutine nfix

    !> @brief This subroutine estimates nitrogen fixation by legumes
    !!
    !! @param[in] indices_data%curyr
    !!     current year of simulation
    !! @param[in] topology_data%hru_dafr(:)
    !!     fraction of watershed area in HRU (units: km**2/km**2)
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] nitrogen_data%nplnt(:)
    !!     plant uptake of nitrogen in HRU for the day (units: kg N/ha)
    !! @param[in] control_data%nyskip
    !!     number of years to skip output printing/ summarization
    !! @param[in] plant_data%phuacc(:)
    !!     fraction of plant heat units accumulated
    !! @param[in] soil_data%sol_nly(:)
    !!     number of layers in soil profile
    !! @param[in] nitrogen_data%sol_no3(:,:)
    !!     amount of nitrogen stored in the nitrate pool of the layer (units: kg N/ha)
    !! @param[in] soil_data%sol_sumfc(:)
    !!     amount of water held in the soil profile at field capacity (units: mm H2O)
    !! @param[in] water_state_data%sol_sw(:)
    !!     amount of water stored in the soil profile on any given day (units: mm H2O)
    !! @param[in] nitrogen_data%uno3d
    !!     plant nitrogen deficiency for day in HRU (units: kg N/ha)
    !! @param[out] nitrogen_data%fixn
    !!     amount of nitrogen added to the plant via fixation on the day in HRU (units: kg N/ha)
    !! @param[out] nitrogen_data%wshd_fixn
    !!     average annual amount of nitrogen added to plant biomass via fixation (units: kg N/ha)
    !! @par Local definitions
    !! - nitrogen_data%fixco: nitrogen fixation coefficient fxg | fxn | fxr | fxw |
    !! - j: HRU number
    !! - l: counter (soil layer)
    !! - sumn: total amount of nitrate stored in soil profile (units: kg N/ha)
    !! - uno3l: plant nitrogen demand (units: kg N/ha)
    !! @par Called routines
    !! - Intrinsic: Max, Min
    !!


    ! Local variables
    integer(int64) :: j, l
    real(real64) :: uno3l, fxw, sumn, fxn, fxg, fxr

    j = indices_data%ihru

    ! Compute the difference between supply and demand
    if (nitrogen_data%uno3d > nitrogen_data%nplnt(j)) then
      uno3l = 0.
      uno3l = nitrogen_data%uno3d - nitrogen_data%nplnt(j)
    else
      ! If supply is being met, fixation=0 and return
      nitrogen_data%fixn = 0.
      return
    end if

    ! Compute fixation as a function of no3, soil water, and growth stage

    ! Compute soil water factor
    fxw = 0.
    fxw = water_state_data%sol_sw(j) / (.85 * soil_data%sol_sumfc(j))

    ! Compute no3 factor
    sumn = 0.
    fxn = 0.
    do l = 1, soil_data%sol_nly(j)
      sumn = sumn + nitrogen_data%sol_no3(l, j)
    end do
    if (sumn > 300.) fxn = 0.
    if (sumn > 100. .and. sumn <= 300.) fxn = 1.5 - .0005 * sumn
    if (sumn <= 100.) fxn = 1.

    ! Compute growth stage factor
    fxg = 0.
    if (plant_data%phuacc(j) > .15 .and. plant_data%phuacc(j) <= .30) then
      fxg = 6.67 * plant_data%phuacc(j) - 1.
    end if
    if (plant_data%phuacc(j) > .30 .and. plant_data%phuacc(j) <= .55) fxg = 1.
    if (plant_data%phuacc(j) > .55 .and. plant_data%phuacc(j) <= .75) then
      fxg = 3.75 - 5. * plant_data%phuacc(j)
    end if

    fxr = min(1., fxw, fxn) * fxg
    fxr = max(0., fxr)

    nitrogen_data%fixn = min(6., fxr * uno3l)
    nitrogen_data%fixn = nitrogen_data%fixco * nitrogen_data%fixn + (1. - nitrogen_data%fixco) * uno3l
    ! If fixco=0 then fix the entire demand
    nitrogen_data%fixn = min(nitrogen_data%fixn, uno3l)
    nitrogen_data%fixn = min(nitrogen_data%nfixmx, nitrogen_data%fixn)

    ! Summary calculations
    if (indices_data%curyr > control_data%nyskip) then
      nitrogen_data%wshd_fixn = nitrogen_data%wshd_fixn + nitrogen_data%fixn * topology_data%hru_dafr(j)
    end if

    return
  end subroutine nfix
end module swat_nfix_kernel
