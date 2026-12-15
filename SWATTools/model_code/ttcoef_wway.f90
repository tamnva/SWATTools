module swat_ttcoef_wway_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_qman_kernel, only: qman
  use parm, only: conservation_data, hydrology_data, indices_data
  implicit none
  private
  public :: ttcoef_wway
contains

  subroutine ttcoef_wway
    !> @brief This subroutine computes travel time coefficients for routing
    !!
    !! @details
    !! Along the main channel - grassed waterways
    !! @param[in] conservation_data%grwat_d(:)
    !!     average depth of main channel (units: m)
    !! @param[in] conservation_data%grwat_l(:)
    !!     length of main channel (units: km)
    !! @param[in] conservation_data%grwat_n(:)
    !!     Manning's "n" value for the main channel
    !! @param[in] conservation_data%grwat_s(:)
    !!     average slope of main channel (units: m/m)
    !! @param[in] conservation_data%grwat_w(:)
    !!     average width of main channel (units: m)
    !! @param[out] chsslope(:)
    !!     change in horizontal distance per unit change in vertical distance on channel side
    !!     slopes; always set to 2 (slope=1/2)
    !! @param[out] hydrology_data%wat_phi(1,:)
    !!     cross-sectional area of flow at bankfull depth (units: m^2)
    !! @param[out] hydrology_data%wat_phi(2,:)
    !! @param[out] hydrology_data%wat_phi(3,:)
    !! @param[out] hydrology_data%wat_phi(4,:)
    !! @param[out] hydrology_data%wat_phi(5,:)
    !!     flow rate when reach is at bankfull depth (units: m^3/s)
    !! @param[out] hydrology_data%wat_phi(6,:)
    !!     bottom width of main channel (units: m)
    !! @param[out] hydrology_data%wat_phi(7,:)
    !!     depth of water when reach is at bankfull (units: m)
    !! @param[out] hydrology_data%wat_phi(8,:)
    !!     average velocity when reach is at bankfull depth (units: m/s)
    !! @param[out] hydrology_data%wat_phi(9,:)
    !!     wave celerity when reach is at bankfull depth (units: m/s)
    !! @param[out] hydrology_data%wat_phi(10,:)
    !!     storage time constant for reach at bankfull depth (ratio of storage to discharge) (units:
    !!     hr)
    !! @param[out] hydrology_data%wat_phi(11,:)
    !!     average velocity when reach is at 0.1 bankfull depth (low flow) (units: m/s)
    !! @param[out] hydrology_data%wat_phi(12,:)
    !!     wave celerity when reach is at 0.1 bankfull depth (low flow) (units: m/s)
    !! @param[out] hydrology_data%wat_phi(13,:)
    !!     storage time constant for reach at 0.1 bankfull depth (low flow) (ratio of storage to
    !!     discharge) (units: hr)
    !! @par Local definitions
    !! - aa: area/area=1 (used to calculate velocity with Manning's equation)
    !! - a: cross-sectional area of channel (units: m^2)
    !! - b: bottom width of channel (units: m)
    !! - d: depth of flow (units: m)
    !! - fps: change in horizontal distance per unit change in vertical distance on floodplain side
    !! - fps: slopes; always set to 4 (slope=1/4)
    !! - jj: counter
    !! - k: dummy argument (HRU number)
    !! - p: wetting perimeter (units: m)
    !! - qq1: flow rate for a specified depth (units: m^3/s)
    !! - rh: hydraulic radius of channel (units: m)
    !! - tt1: time coefficient for specified depth (units: km s/m)
    !! - tt2: time coefficient for bankfull depth (units: km s/m)
    !! @par Called routines
    !! - Intrinsic: Sqrt
    !! - SWAT: Qman
    !!
    ! Local variables
    real(real64) :: chsslope

    integer(int64) :: jj, k
    real(real64) :: fps, d, b, p, a, qq1, rh, tt1, tt2, aa

    k = indices_data%ihru

    do jj = 1, 13
      hydrology_data%wat_phi(jj, k) = 0.
    end do

    aa = 1.
    b = 0.
    d = 0.

    ! If side slope is not set in .rte file then assume this default
    ! If it is main reach default side slope to 2:1 if it is a waterway default to 8:1
    chsslope = 8.

    fps = 4.
    d = conservation_data%grwat_d(k)
    b = conservation_data%grwat_w(k) - 2. * d * chsslope

    ! Check if bottom width (b) is < 0
    if (b <= 0.) then
      b = 0.
      chsslope = 0.
      b = .5 * conservation_data%grwat_w(k)
      chsslope = (conservation_data%grwat_w(k) - b) / (2. * d)
    end if
    hydrology_data%wat_phi(6, k) = b
    hydrology_data%wat_phi(7, k) = d

    ! Compute flow and travel time at bankfull depth
    p = 0.
    a = 0.
    rh = 0.
    tt2 = 0.
    p = b + 2. * d * sqrt(chsslope * chsslope + 1.)
    a = b * d + chsslope * d * d
    rh = a / p
    hydrology_data%wat_phi(1, k) = a
    hydrology_data%wat_phi(5, k) = qman(a, rh, conservation_data%grwat_n(k), conservation_data%grwat_s(k))
    hydrology_data%wat_phi(8, k) = qman(aa, rh, conservation_data%grwat_n(k), conservation_data%grwat_s(k))
    hydrology_data%wat_phi(9, k) = hydrology_data%wat_phi(8, k) * 5. / 3.
    hydrology_data%wat_phi(10, k) = conservation_data%grwat_l(k) / hydrology_data%wat_phi(9, k) / 3.6
    tt2 = conservation_data%grwat_l(k) * a / hydrology_data%wat_phi(5, k)

    ! Compute flow and travel time at 1.2 bankfull depth
    d = 0.
    rh = 0.
    qq1 = 0.
    tt1 = 0.
    d = 1.2 * conservation_data%grwat_d(k)
    a = a + (conservation_data%grwat_w(k) * conservation_data%grwat_d(k) + fps * (d - conservation_data%grwat_d(k)) ** 2)
    p=p + 4.*conservation_data%grwat_w(k) + (0.4 * conservation_data%grwat_d(k) * sqrt(fps * fps + 1.))
    rh = a / p
    qq1 = qman(a, rh, conservation_data%grwat_n(k), conservation_data%grwat_s(k))
    tt1 = conservation_data%grwat_l(k) * a / qq1

    ! Compute flow and travel time at 0.1 bankfull depth
    a = 0.
    d = 0.
    p = 0.
    rh = 0.
    qq1 = 0.
    tt1 = 0.
    d = 0.1 * conservation_data%grwat_d(k)
    p = b + 2. * d * sqrt(chsslope * chsslope + 1.)
    a = b * d + chsslope * d * d
    rh = a / p
    qq1 = qman(a, rh, conservation_data%grwat_n(k), conservation_data%grwat_s(k))
    tt1 = conservation_data%grwat_l(k) * a / qq1
    hydrology_data%wat_phi(11, k) = qman(aa, rh, conservation_data%grwat_n(k), conservation_data%grwat_s(k))
    hydrology_data%wat_phi(12, k) = hydrology_data%wat_phi(11, k) * 5. / 3.
    hydrology_data%wat_phi(13, k) = conservation_data%grwat_l(k) / hydrology_data%wat_phi(12, k) / 3.6

    return
  end subroutine ttcoef_wway
end module swat_ttcoef_wway_kernel
