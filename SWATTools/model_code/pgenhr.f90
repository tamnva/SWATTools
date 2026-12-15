module swat_pgenhr_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_atri_kernel, only: atri
  use parm, only: control_data, hydrology_data, indices_data, topology_data, water_flux_data, &
    & weather_data
  implicit none
  private
  public :: pgenhr
contains

  subroutine pgenhr(jj)

    !> @brief This subroutine distributes daily rainfall exponentially within the day
    !!
    !! @param[in] weather_data%amp_r(:,:)
    !!     alpha factor for rain(mo max 0.5h rain)
    !! @param[in] topology_data%hru_km(:)
    !!     area of HRU in square kilometers (units: km^2)
    !! @param[in] topology_data%hru_sub(:)
    !!     subbasin in which HRU is located
    !! @param[in] topology_data%idg(:)
    !!     array location of random number seed used for a given process
    !! @param[in] control_data%idt
    !!     length of time step used to report precipitation data for sub-daily modeling (units:
    !!     minutes)
    !! @param[in] jj
    !!     HRU number
    !! @param[in] indices_data%i_mo
    !!     month being simulated
    !! @param[in] control_data%rndseed(:,:)
    !!     random number generator seed
    !! @param[in] water_flux_data%subp(:)
    !!     precipitation for the day in HRU (units: mm H2O)
    !! @param[in] hydrology_data%tconc(:)
    !!     time of concentration for HRU (units: hr)
    !! @param[out] weather_data%rainsub(:)
    !!     rainfall during time step (units: mm H2O)
    !! @par Local definitions
    !! - ab: lowest value al5 can have (units: mm H2O)
    !! - ajp: highest value al5 can have (units: mm H2O)
    !! - weather_data%al5: fraction of total rainfall on day that occurs during 0.5h highest
    !! - weather_data%al5: intensity rainfall
    !! - altc: equation coefficient
    !! - blm: lowest random number value allowed
    !! - dur: duration of storm during day (units: hours)
    !! - ihour: counter
    !! - itime: time step during day
    !! - j: HRU number
    !! - k: random number seed, counter
    !! - nhour: number of time steps per hour
    !! - pkrain: volume of rain at time of peak rainfall (units: mm H2O)
    !! - pkrr: peak rainfall rate (units: mm/hr)
    !! - pt: time during day (units: min)
    !! - qmn: mean random number value
    !! - rtp: time of peak rainfall rate (units: min)
    !! - rx: total rainfall at end of time step (units: mm H2O)
    !! - sumrain: total amount of daily rainfall prior to time step (units: mm H2O)
    !! - uplm: highest random number value
    !! - vv: random number between 0.0 and 1.0 that represents time to peak rainfall rate expressed
    !! - vv: as a fraction of storm duration
    !! - xk1: 1st constant in dimensionless exponential rainfall distribution
    !! - xk2: 2nd constant in dimensionless exponential rainfall distribution
    !! - xkp1: 1st constant in exponential rainfall distribution (units: hr)
    !! - xkp2: 2nd constant in exponential rainfall distribution (units: hr)
    !! @par Called routines
    !! - Intrinsic: Log
    !! - SWAT: Atri, Exp
    !!

    ! Input variables
    integer(int64), intent (in) :: jj

    ! Local variables
    real(real64) :: xx

    integer(int64) :: itime, pt, k
    real(real64) :: vv, blm, qmn, uplm, dur, ab, ajp, altc, pkrain, rtp
    real(real64) :: xk1, xk2, xkp1, xkp2, rx, pkrr, sumrain

    ! Calculate maximum half-hour rainfall
    ab = 0.02083
    ajp = 0.
    weather_data%al5 = 0.
    xx = (-125. / (water_flux_data%subp(jj) + 5.))
    ajp = 1. - exp(xx)
    weather_data%al5 = atri(ab, weather_data%amp_r(indices_data%i_mo, topology_data%hru_sub(jj)), ajp, control_data%rndseed(10, jj))

    ! Need peak rainfall rate
    ! Calculate peak rate using same method as that for peak runoff
    altc = 0.
    pkrr = 0.
    xx = (2. * hydrology_data%tconc(jj) * log(1. - weather_data%al5))
    altc = 1. - exp(xx)
    pkrr = altc * water_flux_data%subp(jj) / hydrology_data%tconc(jj)  ! Mm/h

    ! Generate random number between 0.0 and 1.0
    ! Because all input set to constant value, vv always the same
    ! Vv => time to peak expressed as fraction of total storm duration
    vv = 0.
    blm = 0.05
    qmn = 0.25
    uplm = 0.95
    k = 8
    vv = atri(blm, qmn, uplm, k)

    ! Calculate storm duration
    xk1 = 0.
    xk2 = 0.
    dur = 0.
    xk1 = vv / 4.605
    xk2 = (1.- vv) / 4.605
    dur = water_flux_data%subp(jj) / (pkrr * (xk1 + xk2))
    if (dur > 24.0) then
      dur = 24.0
      pkrr = water_flux_data%subp(jj) / (dur * (xk1 + xk2))
    end if

    ! Calculate amount of total rainfall fallen at time of peak
    ! Rainfall and time of peak rainfall in units of minutes
    pkrain = 0.
    rtp = 0.
    pkrain = vv * water_flux_data%subp(jj)
    rtp = vv * dur * 60

    ! Calculate constants for exponential rainfall distribution
    ! Equation
    xkp1 = 0.
    xkp2 = 0.
    xkp1 = dur * xk1
    xkp2 = dur * xk2

    pt = control_data%idt
    itime = 1
    sumrain = 0.

    do
      if (pt >= int(rtp)) exit
      rx = 0.
      rx = pkrain - pkrr * xkp1 * &
        (1. - exp((dfloat(pt) - rtp) / (60. * xkp1)))
      weather_data%rainsub(jj, itime) = rx - sumrain
      pt = pt + control_data%idt
      itime = itime + 1
      if (itime > control_data%nstep) exit
      sumrain = rx
    end do

    ! After peak rainfall and before end of storm
    do
      if (pt >= int(dur * 60.)) exit
      rx = 0.
      rx = pkrain + pkrr * xkp2 * &
        (1. - exp((rtp - dfloat(pt)) / (60. * xkp2)))
      weather_data%rainsub(jj, itime) = rx - sumrain
      pt = pt + control_data%idt
      itime = itime + 1
      if (itime > control_data%nstep) exit
      sumrain = rx
    end do

    ! At end of storm
    if (water_flux_data%subp(jj) > sumrain .and. itime <= control_data%nstep) then
      weather_data%rainsub(jj, itime) = water_flux_data%subp(jj) - sumrain
    end if

    return
  end subroutine pgenhr
end module swat_pgenhr_kernel
