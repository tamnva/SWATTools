module swat_swu_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: indices_data, plant_data, soil_data, topology_data, water_flux_data, &
    & water_state_data, watershed_data
  implicit none
  private
  public :: swu
contains

  subroutine swu

    !> @brief This subroutine distributes potential plant evaporation through
    !!
    !! @details
    !! The root zone and calculates actual plant water use based on soil
    !! Water availability. Also estimates water stress factor.
    !! gx |
    !! ir |
    !! @param[in] water_flux_data%ep_max
    !!     maximum amount of transpiration (plant et) that can occur on current day in HRU (units:
    !!     mm H2O)
    !! @param[in] plant_data%epco(:)
    !!     plant water uptake compensation factor (0-1)
    !! @param[in] management_data%icr(:)
    !!     sequence number of crop grown within the current year
    !! @param[in] plant_data%idc(:)
    !!     crop/landcover category: 1 warm season annual legume 2 cold season annual legume 3
    !!     perennial legume 4 warm season annual 5 cold season annual 6 perennial 7 trees
    !! @param[in] plant_data%idplt(:)
    !!     land cover code from crop.dat
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] management_data%iwatable
    !!     high water table code: 0 no high water table 1 high water table
    !! @param[in] management_data%nro(:)
    !!     sequence number of year in rotation
    !! @param[in] plant_data%phuacc(:)
    !!     fraction of plant heat units accumulated
    !! @param[in] soil_data%sol_fc(:,:)
    !!     amount of water available to plants in soil layer at field capacity (fc - wp water)
    !!     (units: mm H2O)
    !! @param[in] soil_data%sol_nly(:)
    !!     number of soil layers in profile
    !! @param[in,out] water_state_data%sol_st(:,:)
    !!     amount of water stored in the soil layer on current day (units: mm H2O)
    !! @param[in] soil_data%sol_ul(:,:)
    !!     amount of water held in the soil layer at saturation (units: mm H2O)
    !! @param[in] soil_data%sol_z(:,:)
    !!     depth to bottom of soil layer (units: mm)
    !! @param[in] soil_data%sol_zmx(:)
    !!     maximum rooting depth (units: mm)
    !! @param[in] soil_data%stsol_rd(:)
    !!     storing last soil root depth for use in harvestkillop/killop (units: mm)
    !! @param[in] watershed_data%ubw
    !!     water uptake distribution parameter This parameter controls the amount of water removed
    !!     from the different soil layers by the plant. In particular, this parameter allows the
    !!     amount of water removed from the surface layer via plant uptake to be controlled. While
    !!     the relationship between UBW and H2O removed from the surface layer is affected by the
    !!     depth of the soil profile, in general, as UBW increases the amount of water removed from
    !!     the surface layer relative to the amount removed from the entire profile increases
    !! @param[in] watershed_data%uobw
    !!     water uptake normalization parameter This variable normalizes the water uptake so that
    !!     the model can easily verify that uptake from the different soil layers sums to 1.0
    !! @param[out] water_flux_data%ep_day
    !!     actual amount of transpiration that occurs on day in HRU (units: mm H2O)
    !! @param[out] soil_data%sol_rd
    !!     current rooting depth (units: mm)
    !! @param[out] water_state_data%sol_sw(:)
    !!     amount of water stored in soil profile on current day (units: mm H2O)
    !! @param[out] plant_data%strsw(:)
    !!     fraction of potential plant growth achieved on the day where the reduction is caused by
    !!     water stress
    !! @par Local definitions
    !! - j: HRU number
    !! - k: counter (soil layer)
    !! - reduc: fraction of water uptake by plants achieved where the reduction is caused by low
    !! - reduc: water content sum | sump |
    !! - wuse(:): water uptake by plants in each soil layer (units: mm H2O)
    !! - xx: water uptake by plants from all layers (units: mm H2O)
    !! @par Called routines
    !! - Intrinsic: Exp, Max
    !!

    ! Local variables
    real(real64) :: pl_aerfac, satco, scparm

    integer(int64) :: j, k, ir
    real(real64) :: rdmax
    real(real64), dimension(topology_data%mlyr) :: wuse
    real(real64) :: sum, xx, gx, reduc, sump

    j = indices_data%ihru

    if (plant_data%idplt(j) > 0) then
      rdmax = min (soil_data%sol_zmx(j), 1000. * plant_data%rdmx(plant_data%idplt(j)))
    else
      rdmax = soil_data%sol_zmx(j)
    end if
    select case (plant_data%idc(plant_data%idplt(j)))
    case (1, 2, 4, 5)
      soil_data%sol_rd = 2.5 * plant_data%phuacc(j) * rdmax
      if (soil_data%sol_rd > rdmax) soil_data%sol_rd = rdmax
      if (soil_data%sol_rd < 10.) soil_data%sol_rd = 10.
    case default
      soil_data%sol_rd = rdmax
    end select

    soil_data%stsol_rd(j) = soil_data%sol_rd  ! Cole armen 26 Feb

    if (water_flux_data%ep_max <= 0.01) then
      plant_data%strsw(j) = 1.
    else
      ! Initialize variables
      gx = 0.
      ir = 0
      sump = 0.
      wuse = 0.
      xx = 0.

      ! Compute aeration stress
      if (water_state_data%sol_sw(j) > soil_data%sol_sumfc(j)) then
        satco = (water_state_data%sol_sw(j) - soil_data%sol_sumfc(j)) / (soil_data%sol_sumul(j) - &
          soil_data%sol_sumfc(j))
        pl_aerfac = .85
        scparm = 100. * (satco - pl_aerfac) / (1.0001 - pl_aerfac)
        if (scparm > 0.) then
          plant_data%strsa(j) = 1. - (scparm / (scparm + exp(2.9014 - .03867 * &
            scparm)))
        else
          plant_data%strsa(j) = 1.
        end if
      end if

      do k = 1, soil_data%sol_nly(j)
        if (ir > 0) exit

        if (soil_data%sol_rd <= soil_data%sol_z(k, j)) then
          gx = soil_data%sol_rd
          ir = k
        else
          gx = soil_data%sol_z(k, j)
        end if

        sum = 0.
        if (soil_data%sol_rd <= 0.01) then
          sum = water_flux_data%ep_max / watershed_data%uobw
        else
          sum = water_flux_data%ep_max * (1. - exp(-watershed_data%ubw * gx / soil_data%sol_rd)) / watershed_data%uobw
        end if

        ! Don't allow compensation for aeration stress
        wuse(k) = sum - sump + 1. * plant_data%epco(j)
        wuse(k) = sum - sump + (sump - xx) * plant_data%epco(j)
        sump = sum

        ! Commented aeration stress out !!!
        ! Adjust uptake if sw is greater than 90% of plant available water
        ! Aeration stress
        ! Yy = air_str(idplt(j))

        ! Adjust uptake if sw is less than 25% of plant available water
        reduc = 0.
        if (water_state_data%sol_st(k, j) < soil_data%sol_fc(k, j)/4.) then
          reduc = exp(5. * (4. * water_state_data%sol_st(k, j) / soil_data%sol_fc(k, j) - 1.))
        else
          reduc = 1.
        end if
        wuse(k) = wuse(k) * reduc

        if (water_state_data%sol_st(k, j) < wuse(k)) then
          wuse(k) = water_state_data%sol_st(k, j)
        end if

        water_state_data%sol_st(k, j) = max(1.e-6, water_state_data%sol_st(k, j) - wuse(k))
        xx = xx + wuse(k)
      end do

      ! Update total soil water in profile
      water_state_data%sol_sw(j) = 0.
      do k = 1, soil_data%sol_nly(j)
        water_state_data%sol_sw(j) = water_state_data%sol_sw(j) + water_state_data%sol_st(k, j)
      end do

      plant_data%strsw(j) = xx / water_flux_data%ep_max
      water_flux_data%ep_day = xx
    end if

    return
  end subroutine swu
end module swat_swu_kernel
