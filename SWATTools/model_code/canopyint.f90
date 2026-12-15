module swat_canopyint_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, indices_data, plant_data, water_state_data, weather_data
  implicit none
  private
  public :: canopyint
contains

  subroutine canopyint

    !> @brief This subroutine computes canopy interception of rainfall
    !!
    !! @details
    !! Used for methods other than curve number
    !! @param[in] plant_data%blai(:)
    !!     maximum (potential) leaf area index
    !! @param[in] plant_data%canmx(:)
    !!     maximum canopy storage (units: mm H2O)
    !! @param[in,out] water_state_data%canstor(:)
    !!     amount of water held in canopy storage (units: mm H2O)
    !! @param[in] management_data%icr(:)
    !!     sequence number of crop grown within a year
    !! @param[in] plant_data%idplt(:,:,:)
    !!     land cover code from crop.dat
    !! @param[in] control_data%ievent
    !!     rainfall/runoff code 0 daily rainfall/curve number technique 1 sub-daily
    !!     rainfall/Green&Ampt/hourly routing 3 sub-daily rainfall/Green&Ampt/hourly routing
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] plant_data%laiday(:)
    !!     leaf area index (units: m**2/m**2)
    !! @param[in] management_data%nro(:)
    !!     sequence number of year in rotation
    !! @param[in,out] weather_data%precipday
    !!     precipitation for the day in HRU (units: mm H2O)
    !! @param[in,out] weather_data%precipdt(:)
    !!     precipitation in time step for HRU (units: mm H2O)
    !! @par Local definitions
    !! - canmxl: maximum canopy storage at current day's leaf area (units: mm H2O)
    !! - canstori: initial canopy storage water content (units: mm H2O)
    !! - ii: counter
    !! - j: HRU number
    !! - xx: precipitation prior to canopy interception (units: mm H2O)
    !!


    ! Local variables
    integer(int64) :: j, ii
    real(real64) :: xx, canmxl, canstori

    j = indices_data%ihru

    if (plant_data%blai(plant_data%idplt(j)) < 0.001) return

    select case (control_data%ievent)
    case (1)

      canstori = 0.
      canmxl = 0.
      canstori = water_state_data%canstor(j)
      canmxl = plant_data%canmx(j) * plant_data%laiday(j) / plant_data%blai(plant_data%idplt(j))
      do ii = 2, control_data%nstep+1
        xx = 0.
        xx = weather_data%precipdt(ii)
        weather_data%precipdt(ii) = weather_data%precipdt(ii) - (canmxl - water_state_data%canstor(j))

        if (weather_data%precipdt(ii) < 0.) then
          water_state_data%canstor(j) = water_state_data%canstor(j) + xx
          weather_data%precipdt(ii) = 0.
        else
          water_state_data%canstor(j) = canmxl
        end if
      end do
      if (water_state_data%canstor(j) > canstori) then
        do ii = 1, control_data%nstep
          xx = 0.
          xx = weather_data%precipdt(ii)
          weather_data%precipdt(ii) = weather_data%precipdt(ii) - (water_state_data%canstor(j) - canstori)

          if (weather_data%precipdt(ii) < 0.) then
            canstori = canstori + xx
            weather_data%precipdt(ii) = 0.
          else
            canstori = water_state_data%canstor(j)
          end if
        end do
      end if

    case (0)
      xx = 0.
      canmxl = 0.
      xx = weather_data%precipday
      canmxl = plant_data%canmx(j) * plant_data%laiday(j) / plant_data%blai(plant_data%idplt(j))
      weather_data%precipday = weather_data%precipday - (canmxl - water_state_data%canstor(j))
      if (weather_data%precipday < 0.) then
        water_state_data%canstor(j) = water_state_data%canstor(j) + xx
        weather_data%precipday = 0.
      else
        water_state_data%canstor(j) = canmxl
      end if
    end select

    return
  end subroutine canopyint
end module swat_canopyint_kernel
