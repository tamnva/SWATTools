module swat_nitvol_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, indices_data, nitrogen_data, septic_data, soil_data, topology_data, &
    & water_state_data
  implicit none
  private
  public :: nitvol
contains

  subroutine nitvol

    !> @brief This subroutine estimates daily mineralization (NH3 to NO3)
    !!
    !! @details
    !! And volatilization of NH3
    !! akn |
    !! akv |
    !! @param[in] indices_data%curyr
    !!     current year of simulation
    !! @param[in] topology_data%hru_dafr(:)
    !!     fraction of watershed area in HRU (units: km**2/km**2)
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] control_data%nyskip
    !!     number of years to skip output summarization and printing
    !! @param[in] soil_data%sol_fc(:,:)
    !!     amount of water available to plants in soil layer at field capacity (fc - wp) (units: mm
    !!     H2O)
    !! @param[in,out] nitrogen_data%sol_nh3(:,:)
    !!     amount of nitrogen stored in the ammonium pool in soil layer (units: kg N/ha)
    !! @param[in] soil_data%sol_nly(:)
    !!     number of layers in soil profile
    !! @param[in,out] nitrogen_data%sol_no3(:,:)
    !!     amount of nitrogen stored in the nitrate pool in soil layer (units: kg N/ha)
    !! @param[in] water_state_data%sol_st(:,:)
    !!     amount of water stored in the soil layer on any given day (less wp water) (units: mm H2O)
    !! @param[in] soil_data%sol_tmp(:,:)
    !!     daily average temperature of soil layer (units: deg C)
    !! @param[in] soil_data%sol_wpmm(:,:)
    !!     water content of soil at -1.5 MPa (wilting point) (units: mm H20)
    !! @param[in] soil_data%sol_z(:,:)
    !!     depth to bottom of soil layer (units: mm)
    !! @param[in,out] nitrogen_data%wshd_nitn
    !!     average annual amount of nitrogen moving from the NH3 to the NO3 pool by nitrification in
    !!     the watershed (units: kg N/ha)
    !! @param[in,out] nitrogen_data%wshd_voln
    !!     average annual amount if nitrogen lost by ammonia volatilization in watershed (units: kg
    !!     N/ha)
    !! @par Local definitions
    !! - cecf: volatilization CEC factor dmidl | dpf |
    !! - j: HRU number
    !! - k: counter (soil layer)
    !! - rnit: amount of nitrogen moving from the NH3 to the NO3 pool (nitrification) in the layer
    !! - rnit: rnv | (units: kg N/ha)
    !! - rvol: amount of nitrogen lost from the NH3 pool due to volatilization sw25 | swf | swwp |
    !! - rvol: tf | xx | (units: kg N/ha)
    !! @par Called routines
    !! - Intrinsic: Exp, Max
    !!

    ! Local variables
    integer(int64) :: j, k
    real(real64) :: sw25, swwp, swf, xx, dmidl, dpf, akn, akv, rnv, rnit, rvol
    real(real64) :: tf
    real(real64) :: cecf = 0.15

    j = indices_data%ihru

    do k = 1, soil_data%sol_nly(j)
      tf = 0.
      tf = .41 * (soil_data%sol_tmp(k, j) - 5.) / 10.

      if (nitrogen_data%sol_nh3(k, j) > 0. .and. tf >= 0.001) then
        sw25 = 0.
        swwp = 0.
        sw25 = soil_data%sol_wpmm(k, j) + 0.25 * soil_data%sol_fc(k, j)
        swwp = soil_data%sol_wpmm(k, j) + water_state_data%sol_st(k, j)
        if (swwp < sw25) then
          swf = 0.
          swf = (swwp - soil_data%sol_wpmm(k, j)) /(sw25 - soil_data%sol_wpmm(k, j))
        else
          swf = 1.
        end if

        if (k == 1) then
          xx = 0.
        else
          xx = 0.
          xx = soil_data%sol_z(k-1, j)
        end if

        dmidl = 0.
        dpf = 0.
        akn = 0.
        akv = 0.
        rnv = 0.
        rnit = 0.
        rvol = 0.
        dmidl = (soil_data%sol_z(k, j) + xx) / 2.
        dpf = 1. - dmidl / (dmidl + exp(4.706 - .0305 * dmidl))
        akn = tf * swf
        akv = tf * dpf * cecf
        rnv = nitrogen_data%sol_nh3(k, j) * (1. - exp(-akn - akv))
        rnit = 1. - exp(-akn)
        rvol = 1. - exp(-akv)

        ! Calculate nitrification (NH3 => NO3)
        ! Apply septic algorithm only to active septic systems
        if (k/=septic_data%i_sep(j).or.septic_data%isep_opt(j)/= 1) then  ! J.Jeong for septic, biozone layer
          if (rvol + rnit > 1.e-6) then
            rvol = rnv * rvol / (rvol + rnit)
            rnit = rnv - rvol
            if (rnit < 0.) rnit = 0.
            nitrogen_data%sol_nh3(k, j) = max(1.e-6, nitrogen_data%sol_nh3(k, j) - rnit)
          end if
          if (nitrogen_data%sol_nh3(k, j) < 0.) then
            rnit = rnit + nitrogen_data%sol_nh3(k, j)
            nitrogen_data%sol_nh3(k, j) = 0.
          end if
          nitrogen_data%sol_no3(k, j) = nitrogen_data%sol_no3(k, j) + rnit

          ! Calculate ammonia volatilization
          nitrogen_data%sol_nh3(k, j) = max(1.e-6, nitrogen_data%sol_nh3(k, j) - rvol)
          if (nitrogen_data%sol_nh3(k, j) < 0.) then
            rvol = rvol + nitrogen_data%sol_nh3(k, j)
            nitrogen_data%sol_nh3(k, j) = 0.
          end if

          ! Summary calculations
          if (indices_data%curyr > control_data%nyskip) then
            nitrogen_data%wshd_voln = nitrogen_data%wshd_voln + rvol * topology_data%hru_dafr(j)
            nitrogen_data%wshd_nitn = nitrogen_data%wshd_nitn + rnit * topology_data%hru_dafr(j)
          end if
        end if
      end if

    end do

    return
  end subroutine nitvol
end module swat_nitvol_kernel
