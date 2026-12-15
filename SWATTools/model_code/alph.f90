module swat_alph_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_atri_kernel, only: atri
  use parm, only: control_data, hydrology_data, indices_data, sediment_data, topology_data, &
    & water_flux_data, water_state_data, weather_data
  implicit none
  private
  public :: alph
contains

  subroutine alph(iwave)

    !> @brief This subroutine computes alpha, a dimensionless parameter that Expresses the fraction of total rainfall that occurs during 0.5h
    !!
    !! @param[in] weather_data%amp_r(:,:)
    !!     alpha factor for rain(mo max 0.5h rain)
    !! @param[in] topology_data%idg(:)
    !!     array location of random number seed used for a given process
    !! @param[in] control_data%idt
    !!     length of time step used to report precipitation data for sub-daily modeling (units:
    !!     minutes)
    !! @param[in] control_data%ievent
    !!     rainfall/runoff code 0 daily rainfall/curve number technique 1 sub-daily
    !!     rainfall/Green&Ampt/hourly routing 3 sub-daily rainfall/Green&Ampt/hourly routing
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] iwave
    !!     flag to differentiate calculation of HRU and subbasin sediment calculation iwave = 0 for
    !!     HRU MUSLE(sedyld) each hru is calculated independently using hru area and adjusted
    !!     channel length iwave = 1 subbasin # for subbasin MUSLE is computed for entire subbasin
    !!     using hru weighted KLSCP
    !! @param[in] indices_data%i_mo
    !!     month being simulated
    !! @param[in] control_data%nstep
    !!     number of lines of rainfall data for each day
    !! @param[in] hydrology_data%ovrlnd(:)
    !!     overland flow onto HRU from upstream routing unit (units: mm H2O)
    !! @param[in] weather_data%precipday
    !!     amount of water reaching soil surface in HRU (units: mm H2O)
    !! @param[in] weather_data%precipdt(:)
    !!     precipitation in time step for HRU (units: mm H2O)
    !! @param[in] control_data%rndseed(:,:)
    !!     random number generator seed
    !! @param[in] water_flux_data%snomlt
    !!     amount of snow melt in HRU on current day (units: mm H2O)
    !! @param[in] weather_data%sub_precip(:)
    !!     amount of water reaching soil surface in subbasin (units: mm H2O)
    !! @param[in] water_state_data%sub_snom(:)
    !!     amount of snow melt in subbasin on day (units: mm H2O)
    !! @param[out] weather_data%al5
    !!     fraction of total rainfall on day that occurs during 0.5h highest intensity rainfall
    !! @par Local definitions
    !! - ab: lowest value al5 can have (units: mm H2O)
    !! - ajp: highest value al5 can have (units: mm H2O)
    !! - j: HRU number
    !! - jj: counter
    !! - k: number of time steps equivalent to 30 minutes
    !! - kk: counter
    !! - preceff: amount of rainfall on day in HRU (units: mm H2O)
    !! - rainsum: sum of rainfall during 30 min period (units: mm H2O)
    !! @par Called routines
    !! - SWAT: Exp, Atri
    !!

    ! Input variables
    integer(int64), intent (in) :: iwave

    ! Local variables
    real(real64) :: xx

    integer(int64) :: j, k, kk, jj
    real(real64) :: ab, ajp, preceff, rainsum

    j = indices_data%ihru
    ab = 0.02083

    select case (control_data%ievent)
    case(0)  ! Daily rainfall, estimate al5
      preceff = 0.
      if (iwave > 0) then
        ! Subbasin sediment calculations
        if (weather_data%sub_precip(iwave) > water_state_data%sub_snom(iwave)) then
          preceff = weather_data%sub_precip(iwave) - water_state_data%sub_snom(iwave)
        else
          preceff = 0.
        end if
      else
        ! HRU sediment calculations
        if (weather_data%precipday > water_flux_data%snomlt) then
          preceff = weather_data%precipday - water_flux_data%snomlt
        else
          preceff = 0.
        end if
        if (preceff > hydrology_data%ovrlnd(j)) then
          preceff = preceff - hydrology_data%ovrlnd(j)
        else
          preceff = 0.
        end if
      end if

      ajp = 0.
      xx = (-125. / (preceff + 5.))
      ajp = 1. - exp(xx)
      if (sediment_data%ised_det == 0) then
        weather_data%al5 = atri(ab, weather_data%amp_r(indices_data%i_mo, topology_data%hru_sub(j)), ajp, control_data%rndseed(topology_data%idg(6), j))
      else
        weather_data%al5 = weather_data%amp_r(indices_data%i_mo, topology_data%hru_sub(j))
      end if

    case (1)  ! Subdaily rainfall, get from pcp data
      if (control_data%idt <= 30) then
        k = 30 / control_data%idt
        k = k - 1
        do kk = 1, control_data%nstep+1-k
          rainsum = 0.
          do jj = 0, k
            if (weather_data%precipdt(kk+jj) > (water_flux_data%snomlt+hydrology_data%ovrlnd(j))/control_data%nstep) then
              rainsum = rainsum + weather_data%precipdt(kk+jj) - &
                (water_flux_data%snomlt + hydrology_data%ovrlnd(j)) / control_data%nstep
            end if
          end do
          weather_data%al5 = max(weather_data%al5, rainsum)
        end do
        if (water_flux_data%subp(j) > 0.01) then
          weather_data%al5 = weather_data%al5 / water_flux_data%subp(j)
          weather_data%al5 = min(weather_data%al5, .99)
        else
          weather_data%al5 = ab
        end if
      else
        preceff = 0.
        if (iwave > 0) then
          ! Subbasin sediment calculations
          if (weather_data%sub_precip(iwave) > water_state_data%sub_snom(iwave)) then
            preceff = weather_data%sub_precip(iwave) - water_state_data%sub_snom(iwave)
          else
            preceff = 0.
          end if
        else
          ! HRU sediment calculations
          if (weather_data%precipday > water_flux_data%snomlt) then
            preceff = weather_data%precipday - water_flux_data%snomlt
          else
            preceff = 0.
          end if
          if (preceff > hydrology_data%ovrlnd(j)) then
            preceff = preceff - hydrology_data%ovrlnd(j)
          else
            preceff = 0.
          end if
        end if

        ajp = 0.
        xx = (-125. / (preceff + 5.))
        ajp = 1. - exp(xx)
        if (sediment_data%ised_det == 0) then
          weather_data%al5 = atri(ab, weather_data%amp_r(indices_data%i_mo, topology_data%hru_sub(j)), ajp, &
            control_data%rndseed(topology_data%idg(6), j))
        else
          weather_data%al5 = weather_data%amp_r(indices_data%i_mo, topology_data%hru_sub(j))
        end if
      end if

    end select

    return
  end subroutine alph
end module swat_alph_kernel
