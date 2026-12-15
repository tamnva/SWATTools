module swat_tran_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: hydrology_data, indices_data, topology_data, water_flux_data
  implicit none
  private
  public :: tran
contains

  subroutine tran

    !> @brief This subroutine computes tributary channel transmission losses
    !!
    !! @param[in] hydrology_data%ch_k(1,j)
    !!     effective hydraulic conductivity of tributary channel alluvium (units: mm/hr)
    !! @param[in] hydrology_data%ch_w(1,j)
    !!     average main channel width (units: (m))
    !! @param[in] hydrology_data%ch_l1(j)
    !!     main channel length (units: (km))
    !! @param[in] topology_data%hru_km(:)
    !!     area of HRU in square kilometers (units: km**2)
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in,out] hydrology_data%peakr
    !!     peak runoff rate (units: m^3/s)
    !! @param[in,out] water_flux_data%qday
    !!     surface runoff loading to main channel from HRU on current day (units: mm H2O)
    !! @param[out] water_state_data%shallst(:)
    !!     depth of water in shallow aquifer in HRU (units: mm H2O)
    !! @param[out] water_flux_data%tloss
    !!     amount of water removed from surface runoff via transmission losses on day in HRU (units:
    !!     mm H2O)
    !! @par Local definitions
    !! - a: regression intercept for unit channel (units: m^3)
    !! - axw: regression intercept for unit channel with a flow of duration DUR (units: m^3)
    !! - b: regression slope for unit channel
    !! - bxw: regression slope for a channel of length L and width W
    !! - dur: length of time runoff occurs if traveling at peak runoff rate (units: hr)
    !! - j: HRU number
    !! - k: decay factor for unit channel with a flow duration DUR and volume VOL (units: 1/(m-km))
    !! - pr1: peak runoff rate prior to accounting for transmission losses (units: m^3/s)
    !! - pxw: threshold volume for a channel reach of length L and width W (units: m^3)
    !! - qinit: amount of water in surface runoff loading prior to accounting for transmission
    !! - qinit: losses (units: mm H2O)
    !! - vo: volume of water in surface runoff loading to main channel on day (units: m**3 H2O)
    !! - xx: variable to hold intermediate calculation
    !! - zz: variable to hold intermediate calculation
    !! @par Called routines
    !! - Intrinsic: Log, Exp
    !!


    ! Local variables
    integer(int64) :: j
    real(real64) :: qinit, vo, dur, k, b, zz, bxw, pr1, a, xx, axw, pxw

    ! Initialize variables
    j = indices_data%ihru

    if (hydrology_data%ch_k(1, topology_data%hru_sub(j)) <= 0.) return

    ! Save runoff amount prior to transmission losses
    qinit = 0.
    pr1 = 0.
    qinit = water_flux_data%qday
    pr1 = hydrology_data%peakr

    ! Calculate incoming volume of water
    vo = 0.
    vo = water_flux_data%qday * topology_data%hru_km(j) * 1000.  ! Volume incoming: m^3

    ! Calculate flow duration
    dur = vo / (hydrology_data%peakr * 3600.)  ! Duration: hr
    if (dur > 24.) dur = 24.

    ! Flagged by pdw, should be after xx condition
    ! Zero surface runoff/peak rate
    ! Water_flux_data%qday = 0.
    ! Hydrology_data%peakr = 0.

    xx = 0.
    xx = 2.6466 * hydrology_data%ch_k(1, topology_data%hru_sub(j)) * dur / vo
    if (xx < 1.) then

      ! Moved by pdw
      ! Zero surface runoff/peak rate
      water_flux_data%qday = 0.
      hydrology_data%peakr = 0.
      ! End move pdw

      k = 0.
      k = -2.22 * log(1. - xx)
      b = 0.
      b = exp(-0.4905 * k)

      ! Bug fix by pdw
      ! Old code: if ((1. - b) > 1.e-20) then
      ! New code:
      if ((1. - b) .ge. 0.) then
        ! End fix pdw

        zz = 0.
        zz = - k * hydrology_data%ch_w(1, topology_data%hru_sub(j)) * hydrology_data%ch_l1(j)
        if (zz >= -30.) then
          bxw = 0.
          bxw = exp(zz)
          a = 0.
          a = -.2258 * hydrology_data%ch_k(1, topology_data%hru_sub(j)) * dur
          if (1. - b > 0.01) then
            axw = (a / (1. - b)) * (1. - bxw)
          else
            axw = 0.
          end if
          pxw = -axw / bxw
          if (vo > pxw) then
            water_flux_data%qday = axw + bxw * vo  ! Surface runoff: m^3
            water_flux_data%qday = water_flux_data%qday / (1000. * topology_data%hru_km(j))  ! Surface runoff: mm
            if (water_flux_data%qday < 0.) water_flux_data%qday = 0.
            if (water_flux_data%qday > 0.) then
              hydrology_data%peakr = (1. / (dur * 3600.)) * (axw - (1. - bxw) * vo) &
                + bxw * pr1  ! Peak rate: m^3/s
              if (hydrology_data%peakr < 0.) hydrology_data%peakr = 0.
            end if
          end if
        end if
      end if
    end if

    water_flux_data%tloss = qinit - water_flux_data%qday
    if (water_flux_data%tloss < 0.) then
      water_flux_data%qday = qinit
      water_flux_data%tloss = 0.
    end if

    ! Add transmission losses to shallow aquifer storage
    ! This will be done in gwmod.

    return
  end subroutine tran
end module swat_tran_kernel
