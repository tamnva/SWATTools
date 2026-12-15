module swat_soil_phys_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_curno_kernel, only: curno
  use parm, only: control_data, hydrology_data, indices_data, sediment_data, soil_data, &
    & topology_data, water_state_data, watershed_data
  implicit none
  private
  public :: soil_phys
contains

  subroutine soil_phys

    !> @brief This subroutine initializes soil physical properties
    !!
    !! @param[in] hydrology_data%cn2(:)
    !!     SCS runoff curve number for moisture condition II
    !! @param[in] hydrology_data%ddrain(:)
    !!     depth to the sub-surface drain (units: mm)
    !! @param[in] soil_data%ffc(:)
    !!     initial HRU soil water content expressed as fraction of field capacity
    !! @param[in] topology_data%hru_dafr(:)
    !!     fraction of total watershed area contained in HRU (units: km2/km2)
    !! @param[in] indices_data%i
    !!     HRU number
    !! @param[in] control_data%ievent
    !!     rainfall/runoff code 0 daily rainfall/curve number technique 1 sub-daily
    !!     rainfall/Green&Ampt/hourly routing 3 sub-daily rainfall/Green&Ampt/hourly routing
    !! @param[in,out] rock(:)
    !!     percent of rock fragments in soil layer (units: %)
    !! @param[in] soil_data%sol_silt(:,:)
    !!     percent silt content in soil material (units: %)
    !! @param[in] soil_data%sol_awc(:,:)
    !!     available water capacity of soil layer (units: mm H20/mm soil)
    !! @param[in] soil_data%sol_bd(:,:)
    !!     bulk density of the soil (units: Mg/m**3)
    !! @param[in] soil_data%sol_clay(:,:)
    !!     percent clay content in soil material (units: %)
    !! @param[in] soil_data%sol_crk(:)
    !!     crack volume potential of soil
    !! @param[in] water_state_data%sno_hru(:)
    !!     amount of water stored as snow (units: mm H2O)
    !! @param[in] soil_data%sol_k(:,:)
    !!     saturated hydraulic conductivity of soil layer (units: mm/hr)
    !! @param[in] soil_data%sol_nly(:)
    !!     number of soil layers
    !! @param[in] soil_data%sol_z(:,:)
    !!     depth to bottom of soil layer (units: mm)
    !! @param[in] sediment_data%usle_k(:)
    !!     USLE equation soil erodibility (K) factor
    !! @param[in] sediment_data%usle_ls(:)
    !!     USLE equation length slope (LS) factor
    !! @param[in] sediment_data%usle_p(:)
    !!     USLE equation support practice (P) factor
    !! @param[out] soil_data%crdep(:,:)
    !!     maximum or potential crack volume (units: mm)
    !! @param[out] hydrology_data%ldrain(:)
    !!     soil layer where drainage tile is located
    !! @param[out] soil_data%sol_avbd(:)
    !!     average bulk density for soil profile (units: Mg/m^3)
    !! @param[out] soil_data%sol_avpor(:)
    !!     average porosity for entire soil profile
    !! @param[out] soil_data%sol_fc(:,:)
    !!     amount of water available to plants in soil layer at field capacity (fc - wp) (units: mm
    !!     H2O)
    !! @param[out] soil_data%sol_hk(:,:)
    !!     beta coefficent to calculate hydraulic conductivity
    !! @param[out] soil_data%sol_por(:,:)
    !!     total porosity of soil layer expressed as a fraction of the total volume
    !! @param[out] water_state_data%sol_st(:,:)
    !!     amount of water stored in the soil layer on any given day (less wp water) (units: mm H2O)
    !! @param[out] soil_data%sol_sumfc(:)
    !!     amount of water held in soil profile at field capacity (units: mm H2O)
    !! @param[out] soil_data%sol_sumul(:)
    !!     amount of water held in soil profile at saturation (units: mm H2O)
    !! @param[out] water_state_data%sol_sw(:)
    !!     amount of water stored in soil profile on any given day (units: mm H2O)
    !! @param[out] soil_data%sol_ul(:,:)
    !!     amount of water held in the soil layer at saturation (sat - wp water) (units: mm H2O)
    !! @param[out] soil_data%sol_up(:,:)
    !!     water content of soil at -0.033 MPa (field capacity) (units: mm H2O/mm soil)
    !! @param[out] soil_data%sol_wp(:,:)
    !!     water content of soil at -1.5 MPa (wilting point) (units: mm H20/mm soil)
    !! @param[out] soil_data%sol_wpmm(:,:)
    !!     water content of soil at -1.5 MPa (wilting point) (units: mm H20)
    !! @param[out] sediment_data%usle_mult(:)
    !!     product of USLE K,P,LS,exp(rock)
    !! @param[out] water_state_data%volcr(:,:)
    !!     crack volume for soil layer (units: mm)
    !! @param[out] hydrology_data%wfsh(:)
    !!     wetting front matric potential (units: mm)
    !! @param[out] watershed_data%wshd_snob
    !!     average amount of water stored in snow at the beginning of the simulation for the entire
    !!     watershed (units: mm H20)
    !! @param[out] watershed_data%wshd_sw
    !!     average amount of water stored in soil for the entire watershed (units: mm H2O)
    !! @par Local definitions
    !! - dg: depth of layer (units: mm)
    !! - j: counter
    !! - nly: number of soil layers
    !! - pormm: porosity in mm depth (units: mm)
    !! - soil_data%sol_sand(:,:): percent sand content in soil material (units: %)
    !! - sumpor: porosity of profile (units: mm)
    !! - xx: variable to hold value
    !! @par Called routines
    !! - Intrinsic: Exp, Sqrt
    !! - SWAT: Curno
    !!

    ! Local variables
    real(real64) :: cl, drpor, sa, si

    integer(int64) :: nly, j
    real(real64) :: xx, sumpor, dg, pormm

    nly = 0

    nly = soil_data%sol_nly(indices_data%i)

    ! Calculate composite usle value
    soil_data%sol_rock(1, indices_data%i) = exp(-.053 * soil_data%sol_rock(1, indices_data%i))
    sediment_data%usle_mult(indices_data%i) = soil_data%sol_rock(1, indices_data%i) * sediment_data%usle_k(indices_data%i) * sediment_data%usle_p(indices_data%i) &
      * sediment_data%usle_ls(indices_data%i) * 11.8

    ! Calculate water content of soil at -1.5 MPa and -0.033 MPa
    do j = 1, nly
      soil_data%sol_wp(j, indices_data%i) = 0.4 * soil_data%sol_clay(j, indices_data%i) * soil_data%sol_bd(j, indices_data%i) / 100.
      if (soil_data%sol_wp(j, indices_data%i) <= 0.) soil_data%sol_wp(j, indices_data%i) = .005
      soil_data%sol_up(j, indices_data%i) = soil_data%sol_wp(j, indices_data%i) + soil_data%sol_awc(j, indices_data%i)
      soil_data%sol_por(j, indices_data%i) = 1. - soil_data%sol_bd(j, indices_data%i) / 2.65
      if (soil_data%sol_up(j, indices_data%i) >= soil_data%sol_por(j, indices_data%i)) then
        soil_data%sol_up(j, indices_data%i) = soil_data%sol_por(j, indices_data%i) - .05
        soil_data%sol_wp(j, indices_data%i) = soil_data%sol_up(j, indices_data%i) - soil_data%sol_awc(j, indices_data%i)
        if (soil_data%sol_wp(j, indices_data%i) <= 0.) then
          soil_data%sol_up(j, indices_data%i) = soil_data%sol_por(j, indices_data%i) * .75
          soil_data%sol_wp(j, indices_data%i) = soil_data%sol_por(j, indices_data%i) * .25
        end if
      end if
      ! Compute drainable porosity and variable water table factor - Daniel
      drpor = soil_data%sol_por(j, indices_data%i) - soil_data%sol_up(j, indices_data%i)
      water_state_data%vwt(j, indices_data%i)= ((437.13 * drpor**2)-(95.08 * drpor)+8.257)
    end do

    sa = soil_data%sol_sand(1, indices_data%i) / 100.
    cl = soil_data%sol_clay(1, indices_data%i) / 100.
    si = soil_data%sol_silt(1, indices_data%i) / 100.
    ! Determine detached sediment size distribution
    ! Typical for mid-western soils in USA (Foster et al., 1980)
    ! Based on SWRRB
    sediment_data%det_san(indices_data%i) = 2.49 * sa * (1. - cl)  ! Sand fraction
    sediment_data%det_sil(indices_data%i) = 0.13 * si  ! Silt fraction
    sediment_data%det_cla(indices_data%i) = 0.20 * cl  ! Clay fraction
    if (cl < .25) then
      sediment_data%det_sag(indices_data%i) = 2.0 * cl  ! Small aggregate fraction
    else if (cl > .5) then
      sediment_data%det_sag(indices_data%i) = .57
    else
      sediment_data%det_sag(indices_data%i) = .28 * (cl - .25) + .5
    end if

    sediment_data%det_lag(indices_data%i) = 1. - sediment_data%det_san(indices_data%i) - sediment_data%det_sil(indices_data%i) - sediment_data%det_cla(indices_data%i) &
      - sediment_data%det_sag(indices_data%i)  ! Large Aggregate fraction

    ! Error check. May happen for soils with more sand
    ! Soil not typical of mid-western USA
    ! The fraction wont add upto 1.0
    if (sediment_data%det_lag(indices_data%i) < 0.) then
      sediment_data%det_san(indices_data%i) = sediment_data%det_san(indices_data%i)/(1 - sediment_data%det_lag(indices_data%i))
      sediment_data%det_sil(indices_data%i) = sediment_data%det_sil(indices_data%i)/(1 - sediment_data%det_lag(indices_data%i))
      sediment_data%det_cla(indices_data%i) = sediment_data%det_cla(indices_data%i)/(1 - sediment_data%det_lag(indices_data%i))
      sediment_data%det_sag(indices_data%i) = sediment_data%det_sag(indices_data%i)/(1 - sediment_data%det_lag(indices_data%i))
      sediment_data%det_lag(indices_data%i) = 0.
    end if

    ! Initialize water/drainage coefs for each soil layer
    xx = 0.
    sumpor = 0.
    do j = 1, nly
      dg = 0.
      pormm = 0.
      dg = soil_data%sol_z(j, indices_data%i) - xx
      pormm = soil_data%sol_por(j, indices_data%i) * dg
      sumpor = sumpor + pormm
      soil_data%sol_ul(j, indices_data%i) = (soil_data%sol_por(j, indices_data%i) - soil_data%sol_wp(j, indices_data%i)) * dg
      soil_data%sol_sumul(indices_data%i) = soil_data%sol_sumul(indices_data%i) + soil_data%sol_ul(j, indices_data%i)
      soil_data%sol_fc(j, indices_data%i) = dg * (soil_data%sol_up(j, indices_data%i) - soil_data%sol_wp(j, indices_data%i))
      soil_data%sol_sumfc(indices_data%i) = soil_data%sol_sumfc(indices_data%i) + soil_data%sol_fc(j, indices_data%i)
      water_state_data%sol_st(j, indices_data%i) = soil_data%sol_fc(j, indices_data%i) * soil_data%ffc(indices_data%i)
      soil_data%sol_hk(j, indices_data%i) = (soil_data%sol_ul(j, indices_data%i) - soil_data%sol_fc(j, indices_data%i)) / soil_data%sol_k(j, indices_data%i)
      if (soil_data%sol_hk(j, indices_data%i) < 1.) soil_data%sol_hk(j, indices_data%i) = 1.
      water_state_data%sol_sw(indices_data%i) = water_state_data%sol_sw(indices_data%i) + water_state_data%sol_st(j, indices_data%i)
      soil_data%sol_wpmm(j, indices_data%i) = soil_data%sol_wp(j, indices_data%i) * dg
      soil_data%sol_sumwp(indices_data%i) = soil_data%sol_sumwp(indices_data%i) + soil_data%sol_wpmm(j, indices_data%i)
      soil_data%crdep(j, indices_data%i) = soil_data%sol_crk(indices_data%i) * 0.916 * exp(-.0012 * soil_data%sol_z(j, indices_data%i)) * dg
      water_state_data%volcr(j, indices_data%i) = soil_data%crdep(j, indices_data%i) * (soil_data%sol_fc(j, indices_data%i) - water_state_data%sol_st(j, indices_data%i)) / &
        (soil_data%sol_fc(j, indices_data%i))
      xx = soil_data%sol_z(j, indices_data%i)
    end do
    ! Initialize water table depth and soil water for Daniel
    ! Initializing water table depth and soil water revised by D. Moriasi 4/8/2014
    do j = 1, nly
      water_state_data%sol_stpwt(j, indices_data%i) = water_state_data%sol_st(j, indices_data%i)
    end do
    water_state_data%sol_swpwt(indices_data%i) = water_state_data%sol_sw(indices_data%i)
    water_state_data%wat_tbl(indices_data%i) = hydrology_data%dep_imp(indices_data%i)- (water_state_data%shallst(indices_data%i)/soil_data%sol_por(nly, indices_data%i))

    ! Initializing water table depth and soil water revised by D. Moriasi 4/8/2014
    ! Initialize water table depth and soil water for Daniel
    soil_data%sol_avpor(indices_data%i) = sumpor / soil_data%sol_z(nly, indices_data%i)
    soil_data%sol_avbd(indices_data%i) = 2.65 * (1. - soil_data%sol_avpor(indices_data%i))

    ! Define soil layer that the drainage tile is in
    if (hydrology_data%ddrain(indices_data%i) > 0.) then
      do j = 1, nly
        if (hydrology_data%ddrain(indices_data%i) < soil_data%sol_z(j, indices_data%i)) hydrology_data%ldrain(indices_data%i) = j
        if (hydrology_data%ddrain(indices_data%i) < soil_data%sol_z(j, indices_data%i)) exit
      end do
    else
      hydrology_data%ldrain(indices_data%i) = 0
    end if

    ! Calculate infiltration parameters for subdaily time step
    if (control_data%ievent > 0) then
      soil_data%sol_sand = 0.
      soil_data%sol_sand(1, indices_data%i) = 100. - soil_data%sol_clay(1, indices_data%i) - soil_data%sol_silt(1, indices_data%i)
      hydrology_data%wfsh(indices_data%i) = 10. * exp(6.5309 - 7.32561 * soil_data%sol_por(1, indices_data%i) + &
        3.809479 * soil_data%sol_por(1, indices_data%i) ** 2 + 0.001583 * soil_data%sol_clay(1, indices_data%i) ** 2 + &
        0.000344 * soil_data%sol_sand(1, indices_data%i) * soil_data%sol_clay(1, indices_data%i) - 0.049837 * &
        soil_data%sol_por(1, indices_data%i) * soil_data%sol_sand(1, indices_data%i) &
        + 0.001608 * soil_data%sol_por(1, indices_data%i) ** 2 * soil_data%sol_sand(1, indices_data%i) ** 2 + &
        0.001602 * soil_data%sol_por(1, indices_data%i) ** 2 * soil_data%sol_clay(1, indices_data%i) ** 2 - &
        0.0000136 * soil_data%sol_sand(1, indices_data%i) ** 2 * soil_data%sol_clay(1, indices_data%i) - &
        0.003479 * soil_data%sol_clay(1, indices_data%i) ** 2 * soil_data%sol_por(1, indices_data%i) - &
        0.000799 * soil_data%sol_sand(1, indices_data%i) ** 2 * soil_data%sol_por(1, indices_data%i))
    end if

    ! Initialize watershed water parameters
    watershed_data%wshd_sw = watershed_data%wshd_sw + water_state_data%sol_sw(indices_data%i) * topology_data%hru_dafr(indices_data%i)
    watershed_data%wshd_snob = watershed_data%wshd_snob + water_state_data%sno_hru(indices_data%i) * topology_data%hru_dafr(indices_data%i)

    call curno(hydrology_data%cn2(indices_data%i), indices_data%i)  ! J.Jeong 4/18/2008

    return
  end subroutine soil_phys
end module swat_soil_phys_kernel
