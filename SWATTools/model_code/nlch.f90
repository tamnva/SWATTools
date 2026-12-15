module swat_nlch_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: conservation_data, hydrology_data, indices_data, nitrogen_data, septic_data, &
    & soil_data, water_flux_data, weather_data
  implicit none
  private
  public :: nlch
contains

  subroutine nlch

    !> @brief This subroutine simulates the loss of nitrate via surface runoff,
    !!
    !! @details
    !! Lateral flow, tile flow, and percolation out of the profile
    !! @param[in] nitrogen_data%anion_excl(:)
    !!     fraction of porosity from which anions are excluded
    !! @param[in] soil_data%flat(:,:)
    !!     lateral flow in soil layer on current day (units: mm H2O)
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] nitrogen_data%nperco
    !!     nitrate percolation coefficient (0-1) 0:concentration of nitrate in surface runoff is
    !!     zero 1:surface runoff has same concentration of nitrate as percolate
    !! @param[in] soil_data%sol_nly(:)
    !!     number of layers in soil profile
    !! @param[in,out] nitrogen_data%sol_no3(:,:)
    !!     amount of nitrogen stored in the nitrate pool in soil layer (units: kg N/ha)
    !! @param[in] soil_data%sol_prk(:,:)
    !!     percolation from soil layer on current day (units: mm H2O)
    !! @param[in] soil_data%sol_ul(:,:)
    !!     amount of water held in the soil layer at saturation (units: mm H2O)
    !! @param[in] water_flux_data%surfq(:)
    !!     surface runoff generated on day in HRU (units: mm H2O)
    !! @param[out] nitrogen_data%latno3(:)
    !!     amount of nitrate transported with lateral flow (units: kg N/ha)
    !! @param[out] nitrogen_data%percn(:)
    !!     amount of nitrate percolating past bottom of soil profile (units: kg N/ha)
    !! @param[out] nitrogen_data%surqno3(:)
    !!     amount of nitrate transported with surface runoff (units: kg N/ha)
    !! @par Local definitions
    !! - co: concentration of nitrate in solution (units: kg N/mm)
    !! - cosurf: concentration of nitrate in surface runoff (units: kg N/mm)
    !! - j: HRU number
    !! - jj: counter (soil layers)
    !! - percnlyr: nitrate leached to next lower layer with percolation (units: kg N/ha)
    !! - sro: surface runoff (units: mm H2O)
    !! - ssfnlyr: nitrate transported in lateral flow from layer vno3 | (units: kg N/ha)
    !! - vv: water mixing with nutrient in layer (units: mm H2O)
    !! @par Called routines
    !! - Intrinsic: Exp, Max, Min
    !!

    ! Local variables
    real(real64) :: tno3, tno3ln, vno3_c, ww, ww1

    integer(int64) :: j, jj
    real(real64) :: sro, ssfnlyr, percnlyr, vv, vno3, co
    real(real64) :: cosurf, nloss

    j = indices_data%ihru

    percnlyr = 0.

    tno3 = 0.
    do jj = 1, soil_data%sol_nly(j)
      tno3 = tno3 + nitrogen_data%sol_no3(jj, j)
    end do

    do jj = 1, soil_data%sol_nly(j)

      ! Add nitrate leached from layer above
      nitrogen_data%sol_no3(jj, j) = nitrogen_data%sol_no3(jj, j) + percnlyr
      if (nitrogen_data%sol_no3(jj, j) < 1.e-6) nitrogen_data%sol_no3(jj, j) = 0.0

      ! Determine concentration of nitrate in mobile water
      sro = 0.
      vv = 0.
      vno3 = 0.
      co = 0.
      if (jj == 1) then
        sro = water_flux_data%surfq(j)
      else
        sro = 0.
      end if
      vv = soil_data%sol_prk(jj, j) + sro + soil_data%flat(jj, j) + 1.e-10
      if (hydrology_data%ldrain(j) == jj) vv = vv + water_flux_data%qtile
      ww = -vv / ((1. - nitrogen_data%anion_excl(j)) * soil_data%sol_ul(jj, j))
      vno3 = nitrogen_data%sol_no3(jj, j) * (1. - exp(ww))
      if (vv > 1.e-10)  co = max(vno3 / vv, 0.)

      ! Calculate nitrate in surface runoff
      cosurf = 0.
      if (septic_data%isep_opt(j)==2) then
        cosurf = 1.0 * co  ! N percolation does not apply to failing septic HRUs
      else
        cosurf = nitrogen_data%nperco(j) * co
      end if
      if (jj == 1) then
        nitrogen_data%surqno3(j) = water_flux_data%surfq(j) * cosurf
        nitrogen_data%surqno3(j) = min(nitrogen_data%surqno3(j), nitrogen_data%sol_no3(jj, j))
        ! Bmp adjustment
        nitrogen_data%surqno3(j) = nitrogen_data%surqno3(j) * conservation_data%bmp_sn(j)
        nitrogen_data%sol_no3(jj, j) = nitrogen_data%sol_no3(jj, j) - nitrogen_data%surqno3(j)
      end if
      ! Daniel 1/2012
      ! Calculate nitrate in tile flow
      if (hydrology_data%ldrain(j) == jj) then
        weather_data%alph_e(j) = exp(-1./(nitrogen_data%n_lag(j) + 1.e-6))
        ww1 = -1./ ((1. - nitrogen_data%anion_excl(j)) * soil_data%sol_ul(jj, j))
        vno3_c = nitrogen_data%sol_no3(jj, j) * (1. - exp(ww1))
        if (tno3 > 1.001) then
          tno3ln = nitrogen_data%n_lnco(j) * (log(tno3)) ** nitrogen_data%n_ln(j)
        else
          tno3ln = 0.
        end if
        vno3_c = tno3ln * (1. - exp(ww1))
        hydrology_data%co_p(j) = hydrology_data%co_p(j) * (1. - weather_data%alph_e(j)) + vno3_c * weather_data%alph_e(j)
        nitrogen_data%tileno3(j) = co * water_flux_data%qtile  ! Daniel 1/2012
        nitrogen_data%tileno3(j) = min(nitrogen_data%tileno3(j), nitrogen_data%sol_no3(jj, j))
        ! Bmp adjustment
        nitrogen_data%tileno3(j) = nitrogen_data%tileno3(j) * conservation_data%bmp_snt(j)
        nitrogen_data%sol_no3(jj, j) = nitrogen_data%sol_no3(jj, j) - nitrogen_data%tileno3(j)
      end if
      ! Daniel 1/2012

      ! Calculate nitrate in lateral flow
      ssfnlyr = 0.
      if (jj == 1) then
        ssfnlyr = cosurf * soil_data%flat(jj, j)
      else
        ssfnlyr = co * soil_data%flat(jj, j)
      end if
      ssfnlyr = min(ssfnlyr, nitrogen_data%sol_no3(jj, j))
      nitrogen_data%latno3(j) = nitrogen_data%latno3(j) + ssfnlyr
      nitrogen_data%sol_no3(jj, j) = nitrogen_data%sol_no3(jj, j) - ssfnlyr

      ! Calculate nitrate in percolate
      percnlyr = 0.
      percnlyr = co * soil_data%sol_prk(jj, j)
      percnlyr = min(percnlyr, nitrogen_data%sol_no3(jj, j))
      nitrogen_data%sol_no3(jj, j) = nitrogen_data%sol_no3(jj, j) - percnlyr
    end do

    ! Calculate nitrate leaching from soil profile
    nitrogen_data%percn(j) = percnlyr

    nloss = (2.18 * hydrology_data%dis_stream(j) - 8.63) / 100.
    nloss = dmax1(0., nloss)
    nloss = dmin1(1., nloss)
    nitrogen_data%latno3(j) = (1. - nloss) * nitrogen_data%latno3(j)

    return
  end subroutine nlch
end module swat_nlch_kernel
