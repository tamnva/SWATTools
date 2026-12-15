module swat_plantop_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use swat_curno_kernel, only: curno
  use parm, only: indices_data, management_data, plant_data
  implicit none
  private
  public :: plantop
contains

  subroutine plantop

    !> @brief This subroutine performs the plant operation
    !!
    !! @param[in] plant_data%lai_init
    !!     initial leaf area index of transplants
    !! @param[in] plant_data%bio_init
    !!     initial biomass of transplants (units: kg/ha)
    !! @param[in] plant_data%cnop
    !!     SCS runoff curve number for moisture condition II
    !! @param[in,out] management_data%icr(:)
    !!     sequence number of crop grown within the current year
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] management_data%nro(:)
    !!     sequence number of year in rotation
    !! @param[out] plant_data%bio_ms(:)
    !!     land cover/crop biomass (dry weight) (units: kg/ha)
    !! @param[out] plant_data%hvstiadj(:)
    !!     optimal harvest index for current time during growing season (units: (kg/ha)/(kg/ha))
    !! @param[out] plant_data%idorm(:)
    !!     dormancy status code: 0 land cover growing (not dormant) 1 land cover dormant
    !! @param[out] plant_data%igro(:)
    !!     land cover status code: 0 no land cover currently growing 1 land cover growing
    !! @param[out] plant_data%laiday(:)
    !!     leaf area index plant_data%laimxfr(:) | plant_data%olai(:) | (units: m**2/m**2)
    !! @param[out] plant_data%phuacc(:)
    !!     fraction of plant heat units accumulated
    !! @param[out] plant_data%plantn(:)
    !!     amount of nitrogen in plant biomass (units: kg N/ha)
    !! @param[out] plant_data%plantp(:)
    !!     amount of phosphorus in plant biomass (units: kg P/ha)
    !! @param[out] plant_data%plt_et(:)
    !!     actual ET simulated during life of plant (units: mm H2O)
    !! @param[out] plant_data%plt_pet(:)
    !!     potential ET simulated during life of plant (units: mm H2O)
    !! @param[out] plant_data%rwt(:)
    !!     fraction of total plant biomass that is in roots
    !! @par Local definitions
    !! - j: HRU number
    !! @par Called routines
    !! - SWAT: curno
    !!


    ! Local variables
    integer(int64) :: j

    j = indices_data%ihru

    plant_data%igro(j) = 1
    plant_data%idorm(j) = 0
    plant_data%phuacc(j) = 0.
    plant_data%plantn(j) = 0.
    plant_data%plantp(j) = 0.
    plant_data%plt_et(j) = 0.
    plant_data%plt_pet(j) = 0.
    plant_data%laimxfr(j) = 0.
    plant_data%hvstiadj(j) = 0.
    plant_data%olai(j) = 0.
    plant_data%rwt(j) = 0.
    management_data%icr(j) = management_data%icr(j) + 1
    ! Added for Srini in output.mgt per JGA by gsm 9/8/2011
    plant_data%strsw_sum = 0.
    plant_data%strstmp_sum = 0.
    plant_data%strsn_sum = 0.
    plant_data%strsp_sum = 0.
    plant_data%strsa_sum = 0.

    if (management_data%icr(j) > management_data%icrmx(j)) then
      management_data%icr(j) = 1
    end if

    ! Initialize transplant variables
    if (plant_data%lai_init > 0.) then
      plant_data%laiday(j) = plant_data%lai_init
      plant_data%bio_ms(j) = plant_data%bio_init
    end if

    ! Compare maximum rooting depth in soil to maximum rooting depth of plant
    ! Soil_data%sol_zmx(ihru) = Min(sol_zmx(ihru),plt_zmx)

    ! Reset curve number if given in .mgt file
    if (plant_data%cnop > 0.) call curno(plant_data%cnop, j)

    return
  end subroutine plantop
end module swat_plantop_kernel
