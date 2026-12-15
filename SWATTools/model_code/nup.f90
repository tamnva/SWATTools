module swat_nup_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_nfix_kernel, only: nfix
  use swat_nuts_kernel, only: nuts
  use parm, only: indices_data, nitrogen_data, plant_data, soil_data, watershed_data
  implicit none
  private
  public :: nup
contains

  subroutine nup

    !> @brief This subroutine calculates plant nitrogen uptake
    !!
    !! @param[in] plant_data%bio_ms(:)
    !!     land cover/crop biomass (dry weight) (units: kg/ha)
    !! @param[in] plant_data%bio_n1(:)
    !!     1st shape parameter for plant N uptake equation
    !! @param[in] plant_data%bio_n2(:)
    !!     2nd shape parameter for plant N uptake equation
    !! @param[in] plant_data%bioday
    !!     biomass generated on current day in HRU (units: kg)
    !! @param[in] nitrogen_data%fixn
    !!     amount of nitrogen added to soil via fixation on the day in HRU (units: kg N/ha)
    !! @param[in] management_data%icr(:)
    !!     sequence number of crop grown within the current year
    !! @param[in] plant_data%idc(:)
    !!     crop/landcover category: 1 warm season annual legume 2 cold season annual legume 3
    !!     perennial legume 4 warm season annual 5 cold season annual 6 perennial 7 trees
    !! @param[in] plant_data%idplt(:)
    !!     land cover code from crop.dat
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] management_data%nro(:)
    !!     sequence number of year in rotation
    !! @param[in] plant_data%phuacc(:)
    !!     fraction of plant heat units accumulated
    !! @param[in,out] plant_data%plantn(:)
    !!     amount of nitrogen in plant biomass (units: kg N/ha)
    !! @param[in] plant_data%pltnfr(1,:)
    !!     nitrogen uptake parameter #1: normal fraction of N in crop biomass at emergence (units:
    !!     kg N/kg biomass)
    !! @param[in] plant_data%pltnfr(3,:)
    !!     nitrogen uptake parameter #3: normal fraction of N in crop biomass at maturity (units: kg
    !!     N/kg biomass)
    !! @param[in] soil_data%sol_nly(:)
    !!     number of soil layers in profile
    !! @param[in,out] nitrogen_data%sol_no3(:,:)
    !!     amount of nitrogen stored in the nitrate pool. (units: kg N/ha)
    !! @param[in] soil_data%sol_z(:,:)
    !!     depth to bottom of soil layer (units: mm)
    !! @param[in] nitrogen_data%n_updis
    !!     nitrogen uptake distribution parameter This parameter controls the amount of nitrogen
    !!     removed from the different soil layers by the plant. In particular, this parameter allows
    !!     the amount of nitrogen removed from the surface layer via plant uptake to be controlled.
    !!     While the relationship between UBN and N removed from the surface layer is affected by
    !!     the depth of the soil profile, in general, as UBN increases the amount of N removed from
    !!     the surface layer relative to the amount removed from the entire profile increases
    !! @param[in] watershed_data%uobn
    !!     nitrogen uptake normalization parameter This variable normalizes the nitrogen uptake so
    !!     that the model can easily verify that upake from the different soil layers sums to 1.0
    !! @param[out] nitrogen_data%nplnt(:)
    !!     plant uptake of nitrogen in HRU for the day (units: kg N/ha)
    !! @param[out] plant_data%pltfr_n(:)
    !!     fraction of plant biomass that is nitrogen
    !! @param[out] plant_data%strsn(:)
    !!     fraction of potential plant growth achieved on the day where the reduction is caused by
    !!     nitrogen stress
    !! @param[out] nitrogen_data%uno3d
    !!     plant nitrogen deficiency for day in HRU (units: kg N/ha)
    !! @par Local definitions
    !! - gx: lowest depth in layer from which nitrogen may be removed (units: mm)
    !! - icrop: land cover code
    !! - ir: flag to denote bottom of root zone reached
    !! - j: HRU number
    !! - l: counter (soil layer)
    !! - un2: ideal plant nitrogen content (units: kg N/ha)
    !! - unmx: maximum amount of nitrogen that can be removed from soil layer (units: kg N/ha)
    !! - uno3l: amount of nitrogen removed from soil layer (units: kg N/ha)
    !! @par Called routines
    !! - Intrinsic: Exp, Min
    !! - SWAT: nfix, nuts
    !!

    ! Local variables
    real(real64) :: tno3, up_reduc, xx

    integer(int64) :: j, icrop, l, ir
    real(real64) :: un2, unmx, uno3l, gx

    j = indices_data%ihru

    tno3 = 0.
    do l = 1, soil_data%sol_nly(j)
      tno3 = tno3 + nitrogen_data%sol_no3(l, j)
    end do
    tno3 = tno3 / nitrogen_data%n_reduc(j)
    up_reduc = tno3 / (tno3 + exp(1.56 - 4.5 * tno3))

    icrop = plant_data%idplt(j)
    plant_data%pltfr_n(j) = (plant_data%pltnfr(1, icrop) - plant_data%pltnfr(3, icrop)) * (1. - plant_data%phuacc(j) &
      / (plant_data%phuacc(j) + exp(plant_data%bio_n1(icrop) - plant_data%bio_n2(icrop) * &
      plant_data%phuacc(j)))) + plant_data%pltnfr(3, icrop)

    un2 = 0.
    un2 = plant_data%pltfr_n(j) * plant_data%bio_ms(j)
    if (un2 < plant_data%plantn(j)) un2 = plant_data%plantn(j)
    nitrogen_data%uno3d = un2 - plant_data%plantn(j)
    nitrogen_data%uno3d = min(4. * plant_data%pltnfr(3, icrop) * plant_data%bioday, nitrogen_data%uno3d)

    plant_data%strsn(j) = 1.
    ir = 0
    if (nitrogen_data%uno3d < 1.e-6) return

    do l = 1, soil_data%sol_nly(j)
      if (ir > 0) exit

      gx = 0.
      if (soil_data%sol_rd <= soil_data%sol_z(l, j)) then
        gx = soil_data%sol_rd
        ir = 1
      else
        gx = soil_data%sol_z(l, j)
      end if

      unmx = 0.
      uno3l = 0.
      unmx = nitrogen_data%uno3d * (1. - exp(-nitrogen_data%n_updis * gx / soil_data%sol_rd)) / watershed_data%uobn
      uno3l = min(unmx - nitrogen_data%nplnt(j), nitrogen_data%sol_no3(l, j))
      nitrogen_data%nplnt(j) = nitrogen_data%nplnt(j) + uno3l
      nitrogen_data%sol_no3(l, j) = nitrogen_data%sol_no3(l, j) - uno3l
    end do
    if (nitrogen_data%nplnt(j) < 0.) nitrogen_data%nplnt(j) = 0.

    ! If crop is a legume, call nitrogen fixation routine
    select case (plant_data%idc(plant_data%idplt(j)))
    case (1, 2, 3)
      call nfix()
    end select

    nitrogen_data%nplnt(j) = nitrogen_data%nplnt(j) + nitrogen_data%fixn
    plant_data%plantn(j) = plant_data%plantn(j) + nitrogen_data%nplnt(j)

    ! Compute nitrogen stress
    select case (plant_data%idc(plant_data%idplt(j)))
    case (1, 2, 3)
      plant_data%strsn(j) = 1.
    case default
      call nuts(plant_data%plantn(j), un2, plant_data%strsn(j))
      if (nitrogen_data%uno3d > 1.e-5) then
        xx = nitrogen_data%nplnt(j) / nitrogen_data%uno3d
      else
        xx = 1.
      end if
      plant_data%strsn(j) = dmax1(plant_data%strsn(j), xx)
      plant_data%strsn(j) = dmin1(plant_data%strsn(j), 1.)
    end select

    return
  end subroutine nup
end module swat_nup_kernel
