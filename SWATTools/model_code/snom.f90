module swat_snom_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, indices_data, topology_data, water_flux_data, water_state_data, &
    & weather_data
  implicit none
  private
  public :: snom
contains

  subroutine snom

    !> @brief This subroutine predicts daily snom melt when the average air
    !!
    !! @details
    !! Temperature exceeds 0 degrees Celcius
    !! @param[in] weather_data%elevb(:,:)
    !!     elevation at center of band (units: m)
    !! @param[in] weather_data%elevb_fr(:,:)
    !!     fraction of subbasin area within elevation band
    !! @param[in] control_data%iida
    !!     day being simulated (current julian date) (units: julian date)
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] weather_data%pcpband(:,:)
    !!     precipitation for the day in band in HRU (units: mm H2O)
    !! @param[in,out] weather_data%precipday
    !!     precipitation on the current day in the HRU (units: mm H2O)
    !! @param[in] weather_data%sub_sftmp
    !!     Snowfall temperature Mean air temperature at which precipitation is equally likely to be
    !!     rain as snow/freezing rain. (units: deg C)
    !! @param[in] weather_data%sub_smfmn
    !!     Minimum melt rate for snow during year (Dec. 21) where deg C refers to the air
    !!     temperature (units: mm/deg C/day)
    !! @param[in] weather_data%sub_smfmx
    !!     Maximum melt rate for snow during year (June 21) where deg C refers to the air
    !!     temperature SMFMX and SMFMN allow the rate of snow melt to vary through the year. These
    !!     parameters are accounting for the impact of soil temperature on snow melt. (units: mm/deg
    !!     C/day)
    !! @param[in] weather_data%sub_smtmp
    !!     Snow melt base temperature Mean air temperature at which snow melt will occur. (units:
    !!     deg C)
    !! @param[in,out] water_state_data%sno_hru(:)
    !!     amount of water in snow in HRU on current day (units: mm H2O)
    !! @param[in] weather_data%snocov1
    !!     1st shape parameter for snow cover equation This parameter is determined by solving the
    !!     equation for 50% snow cover
    !! @param[in] weather_data%snocov2
    !!     2nd shape parameter for snow cover equation This parameter is determined by solving the
    !!     equation for 95% snow cover
    !! @param[in] weather_data%snocovmx
    !!     Minimum snow water content that corresponds to 100% snow cover. If the snow water content
    !!     is less than SNOCOVMX, then a certain percentage of the ground will be bare. (units: mm
    !!     H2O)
    !! @param[in,out] water_state_data%snoeb(:,:)
    !!     snow water content in elevation band on current day (units: mm H2O)
    !! @param[in,out] weather_data%snotmp(:)
    !!     temperature of snow pack in HRU (units: deg C)
    !! @param[in,out] weather_data%snotmpeb(:,:)
    !!     temperature of snow pack in elevation band (units: deg C)
    !! @param[in] weather_data%tavband(:,:)
    !!     average temperature for the day in band in HRU (units: deg C)
    !! @param[in] weather_data%sub_timp
    !!     Snow pack temperature lag factor (0-1) 1 = no lag (snow pack temp=current day air temp)
    !!     as the lag factor goes to zero, the snow pack's temperature will be less influenced by
    !!     the current day's air temperature
    !! @param[in] weather_data%tmpav(:)
    !!     average air temperature on current day for HRU (units: deg C)
    !! @param[in] weather_data%tmx(:)
    !!     maximum air temperature on current day for HRU (units: deg C)
    !! @param[in] weather_data%tmxband(:,:)
    !!     maximum temperature for the day in band in HRU (units: deg C)
    !! @param[out] weather_data%precipdt(:)
    !!     precipitation for the time step during day (units: mm H2O)
    !! @param[out] water_flux_data%snofall
    !!     amount of precipitation falling as freezing rain/snow on day in HRU (units: mm H2O)
    !! @param[out] water_flux_data%snomlt
    !!     amount of water in snow melt for the day in HRU (units: mm H2O)
    !! @par Local definitions
    !! - ib: counter
    !! - j: HRU number smfac |
    !! - smleb: amount of snow melt in elevation band on current day (units: mm H2O)
    !! - smp: precipitation on current day for HRU (units: mm H2O)
    !! - snocov: fraction of HRU area covered with snow
    !! - sum: snow water content in HRU on current day (units: mm H2O)
    !! - xx: ratio of amount of current day's snow water content to the minimum amount needed to
    !! - xx: cover ground completely
    !! @par Called routines
    !! - Intrinsic: real*8, Sin, Exp
    !!

    ! Local variables
    integer(int64) :: ii
    real(real64) :: ratio

    integer(int64) :: j, ib
    real(real64) :: sum, smp, smfac, smleb
    real(real64) :: xx, snocov

    j = indices_data%ihru
    sum =0.
    smp =0.
    indices_data%isub = topology_data%hru_sub(j)

    if (weather_data%elevb(1, indices_data%isub) > 0. .and. weather_data%elevb_fr(1, indices_data%isub) > 0.) then
      ! Elevation bands
      ! Compute snow fall and melt for each elevation band
      do ib = 1, 10
        if (water_flux_data%subp(j) > 0.) then
          ratio = weather_data%precipday / water_flux_data%subp(j)
          weather_data%pcpband(ib, j) = ratio * weather_data%pcpband(ib, j)
        else
          weather_data%pcpband(ib, j) = 0.
        end if
        if (weather_data%elevb_fr(ib, indices_data%isub) < 0.) exit
        weather_data%snotmpeb(ib, j) = weather_data%snotmpeb(ib, j) * (1.-weather_data%sub_timp(ib, indices_data%isub)) + &
          weather_data%tavband(ib, j) * weather_data%sub_timp(ib, indices_data%isub)

        if (weather_data%tavband(ib, j) < weather_data%sub_sftmp(ib, indices_data%isub)) then

          ! Compute snow fall if temperature is below sftmp
          water_state_data%snoeb(ib, j) = water_state_data%snoeb(ib, j) + weather_data%pcpband(ib, j)
          water_flux_data%snofall = water_flux_data%snofall + weather_data%pcpband(ib, j) * weather_data%elevb_fr(ib, indices_data%isub)

        else

          ! Compute snow melt if temperature is above smtmp
          if (weather_data%tmxband(ib, j) > weather_data%sub_smtmp(ib, indices_data%isub)) then
            smfac = 0.
            smleb = 0.
            smfac = (weather_data%sub_smfmx(ib, indices_data%isub) + weather_data%sub_smfmn(ib, indices_data%isub)) / 2. + &
              sin((control_data%iida - 81) / 58.09) * &
              (weather_data%sub_smfmx(ib, indices_data%isub) - weather_data%sub_smfmn(ib, indices_data%isub)) / 2.  ! 365/2pi = 58.09
            smleb = smfac * (((weather_data%snotmpeb(ib, j) + weather_data%tmxband(ib, j)) / 2.) &
              - weather_data%sub_smtmp(ib, indices_data%isub))

            ! Adjust for areal extent of snow cover
            if (water_state_data%snoeb(ib, j) < weather_data%snocovmx) then
              xx = 0.
              snocov = 0.
              xx = water_state_data%snoeb(ib, j) / weather_data%snocovmx
              snocov = xx / (xx + exp(weather_data%snocov1 - weather_data%snocov2 * xx))
            else
              snocov = 1.
            end if
            smleb = smleb * snocov
            if (smleb < 0.) smleb = 0.
            if (smleb > water_state_data%snoeb(ib, j)) smleb = water_state_data%snoeb(ib, j)
            water_state_data%snoeb(ib, j) = water_state_data%snoeb(ib, j) - smleb
            water_flux_data%snomlt = water_flux_data%snomlt + smleb * weather_data%elevb_fr(ib, indices_data%isub)
          end if
        end if
        sum = sum + water_state_data%snoeb(ib, j) * weather_data%elevb_fr(ib, indices_data%isub)
        smp = smp + weather_data%pcpband(ib, j) * weather_data%elevb_fr(ib, indices_data%isub)

      end do

      ! Add/sub aggregate snow fall and melt from effective precip
      ! And snow cover
      weather_data%precipday = smp + water_flux_data%snomlt - water_flux_data%snofall
      if (weather_data%precipday < 0.) weather_data%precipday = 0.
      if (control_data%nstep > 0) then
        do ii = 1, control_data%nstep
          weather_data%precipdt(ii+1) = weather_data%precipdt(ii+1) + (water_flux_data%snomlt - water_flux_data%snofall) / control_data%nstep
          if (weather_data%precipdt(ii+1) < 0.) weather_data%precipdt(ii+1) = 0.
        end do
      end if
      water_state_data%sno_hru(j) = sum

    else
      ! No elevation bands

      ib = 1

      ! Estimate snow pack temperature
      weather_data%snotmp(j)=weather_data%snotmp(j) * (1. - weather_data%sub_timp(ib, indices_data%isub)) + weather_data%tmpav(j) * &
        weather_data%sub_timp(ib, indices_data%isub)

      if (weather_data%tmpav(j) <= weather_data%sub_sftmp(ib, indices_data%isub)) then
        ! Calculate snow fall
        water_state_data%sno_hru(j) = water_state_data%sno_hru(j) + weather_data%precipday
        water_flux_data%snofall = weather_data%precipday
        weather_data%precipday = 0.
        weather_data%precipdt = 0.
      end if

      if (weather_data%tmx(j) > weather_data%sub_smtmp(ib, indices_data%isub) .and. water_state_data%sno_hru(j) > 0.) then
        ! Adjust melt factor for time of year
        smfac = 0.
        water_flux_data%snomlt = 0.
        smfac = (weather_data%sub_smfmx(ib, indices_data%isub) + weather_data%sub_smfmn(ib, indices_data%isub)) / 2. + &
          sin((control_data%iida - 81) / 58.09) * &
          (weather_data%sub_smfmx(ib, indices_data%isub) - weather_data%sub_smfmn(ib, indices_data%isub)) / 2.  ! 365/2pi = 58.09
        water_flux_data%snomlt = smfac * (((weather_data%snotmp(j)+weather_data%tmx(j))/2.)-weather_data%sub_smtmp(ib, indices_data%isub))

        ! Adjust for areal extent of snow cover
        if (water_state_data%sno_hru(j) < weather_data%snocovmx) then
          xx = 0.
          xx = water_state_data%sno_hru(j) / weather_data%snocovmx
          snocov = xx / (xx + exp(weather_data%snocov1 - weather_data%snocov2 * xx))
        else
          snocov = 1.
        end if
        water_flux_data%snomlt = water_flux_data%snomlt * snocov
        if (water_flux_data%snomlt < 0.) water_flux_data%snomlt = 0.
        if (water_flux_data%snomlt > water_state_data%sno_hru(j)) water_flux_data%snomlt = water_state_data%sno_hru(j)
        water_state_data%sno_hru(j) = water_state_data%sno_hru(j) - water_flux_data%snomlt
        weather_data%precipday = weather_data%precipday + water_flux_data%snomlt
        if (control_data%nstep > 0) then
          do ii = 1, control_data%nstep
            weather_data%precipdt(ii+1) = weather_data%precipdt(ii+1) + water_flux_data%snomlt / control_data%nstep
          end do
        end if
        if (weather_data%precipday < 0.) weather_data%precipday = 0.
      else
        water_flux_data%snomlt = 0.
      end if
    end if
    return
  end subroutine snom
end module swat_snom_kernel
