module swat_readwgn_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_aunif_kernel, only: aunif
  use swat_dstn1_kernel, only: dstn1
  use parm, only: control_data, hydrology_data, indices_data, plant_data, soil_data, topology_data, &
    & water_flux_data, weather_data
  implicit none
  private
  public :: readwgn
contains

  subroutine readwgn

    !> @brief This subroutine reads the HRU weather generator parameters from the .wgn file
    !!
    !! @param[in] hydrology_data%adj_pkr
    !!     peak rate adjustment factor in the subbasin Used in the MUSLE equation to account for
    !!     impact of peak flow on erosion
    !! @param[in] soil_data%ffcb
    !!     initial soil water content expressed as a fraction of field capacity
    !! @param[in] indices_data%i
    !!     HRU number
    !! @param[in] control_data%idaf
    !!     beginning day of simulation (units: julian date)
    !! @param[in] topology_data%idist
    !!     rainfall distribution code 0 for skewed normal dist 1 for mixed exponential distribution
    !! @param[in] control_data%ndays(:)
    !!     julian date for last day of preceding month (where the array location is the number of
    !!     the month) The dates are for leap years (units: julian date)
    !! @param[in] control_data%rndseed(:,:)
    !!     random number generator seeds
    !! @param[in] rnmd1
    !!     random number between 0.0 and 1.0
    !! @param[in] water_flux_data%sub_lat(:)
    !!     latitude of HRU/subbasin (units: degrees)
    !! @param[out] weather_data%amp_r(:,:)
    !!     average fraction of total daily rainfall occuring in maximum half-hour period for month
    !! @param[out] weather_data%daylmn(:)
    !!     shortest daylength occurring during the year (units: hr)
    !! @param[out] weather_data%dewpt(:,:)
    !!     average dew point temperature for the month (units: deg C)
    !! @param[out] plant_data%dormhr(:)
    !!     time threshold used to define dormant period for plant (when daylength is within the time
    !!     specified by dl from the minimum daylength for the area, the plant will go dormant)
    !!     (units: hour)
    !! @param[out] soil_data%ffc(:)
    !!     initial HRU soil water content expressed as fraction of field capacity
    !! @param[out] topology_data%ireg(:)
    !!     precipitation category: 1 precipitation <= 508 mm/yr 2 precipitation > 508 and <= 1016
    !!     mm/yr 3 precipitation > 1016 mm/yr
    !! @param[out] weather_data%latcos(:)
    !!     Cos(Latitude)
    !! @param[out] weather_data%latsin(:)
    !!     Sin(Latitude)
    !! @param[out] weather_data%pcf(:,:)
    !!     normalization coefficient for precipitation generator
    !! @param[out] weather_data%pcp_stat(:,1,:)
    !!     average amount of precipitation falling in one day for the month (units: mm/day)
    !! @param[out] weather_data%pcp_stat(:,2,:)
    !!     standard deviation for the average daily precipitation (units: mm/day)
    !! @param[out] weather_data%pcp_stat(:,3,:)
    !!     skew coefficient for the average daily precipitation
    !! @param[out] plant_data%phutot(:)
    !!     total potential heat units for year (used when no crop is growing) (units: heat unit)
    !! @param[out] weather_data%pr_w(1,:,:)
    !!     probability of wet day after dry day in month
    !! @param[out] weather_data%pr_w(2,:,:)
    !!     probability of wet day after wet day in month
    !! @param[out] weather_data%pr_w(3,:,:)
    !!     proportion of wet days in the month
    !! @param[out] weather_data%solarav(:,:)
    !!     average daily solar radiation for the month (units: MJ/m^2/day)
    !! @param[out] weather_data%tmp_an(:)
    !!     average annual air temperature (units: deg C)
    !! @param[out] weather_data%tmpmn(:,:)
    !!     avg monthly minimum air temperature (units: deg C)
    !! @param[out] weather_data%tmpmx(:,:)
    !!     avg monthly maximum air temperature (units: deg C)
    !! @param[out] weather_data%tmpstdmn(:,:)
    !!     standard deviation for avg monthly minimum air temperature (units: deg C)
    !! @param[out] weather_data%tmpstdmx(:,:)
    !!     standard deviation for avg monthly maximum air temperature (units: deg C)
    !! @param[out] weather_data%welev(:)
    !!     elevation of weather station used to compile data (units: m)
    !! @param[out] weather_data%wlat(:)
    !!     latitude of weather station used to compile data (units: degrees)
    !! @param[out] weather_data%wndav(:,:)
    !!     average wind speed for the month (units: m/s)
    !! @par Local definitions
    !! - dl: time threshold used to define dormant period for plant (when daylength is within the
    !! - dl: time specified by dl from the minimum daylength for the area, the plant will go
    !! - dl: dormant) (units: hour)
    !! - j: counter
    !! - weather_data%irelh: irelh = 0 (dewpoint) = 1 (relative humidity) note: inputs > 1.0
    !! - weather_data%irelh: (dewpoint) inputs < 1.0 (relative hum)
    !! - lattan: Tan(Latitude)
    !! - m1: array location (see definition of ndays)
    !! - mdays: number of days in the month
    !! - mon: monthly counter
    !! - nda: julian date of last day in the month (units: julian date)
    !! - pcp: generated precipitation (units: mm H2O)
    !! - weather_data%pcpmm(:): amount of precipitation in month (units: mm)
    !! - pcpd(:): average number of days of precipitation in the month (units: days)
    !! - r6: variable to hold calculation result
    !! - rainhhmx(:): maximum 0.5 hour rainfall in month for entire period of record (units: mm)
    !! - rain_hhsm(:): smoothed values for maximum 0.5 hour rainfall (units: mm)
    !! - rain_yrs: number of years of recorded maximum 0.5h rainfall used to calculate values for
    !! - rain_yrs: rainhhmx(:)
    !! - rndm1: random number between 0.0 and 1.0
    !! - rnm2: random number between 0.0 and 1.0
    !! - sum: variable to hold summation results
    !! - summm_p: sum of precipitation over year (units: mm)
    !! - summn_t: sum of mimimum temp values over year (units: deg C)
    !! - summx_t: sum of maximum temp values over year (units: deg C)
    !! - tav: average monthly temperature (units: deg C)
    !! - titldum: title line of .wgn file (not used elsewhere) (units: NA)
    !! - tmpsoil: initial temperature of soil layers (units: deg C)
    !! - x1: variable to hold calculation results
    !! - x2: variable to hold calculation results
    !! - x3: variable to hold calculation results
    !! - xlv: variable to hold calculation results
    !! - xx: variable to hold calculation results (units: varies)
    !! @par Called routines
    !! - Intrinsic: Sin, Cos, Tan, abs, Acos, Log, Exp, MaxVal
    !! - SWAT: Aunif, Dstn1
    !!

    ! Local variables
    integer(int64) :: k
    real(real64) :: alb, aph, d, gma, ho, pet_dec, tk

    character (len=80) :: titldum
    real(real64) :: xx, lattan, x1, x2, x3, tav, rain_yrs
    real(real64) :: summx_t, summn_t, summm_p, sum, rnm2, r6, xlv, pcp
    real(real64), dimension (12) :: rainhhmx, rain_hhsm, pcpd
    real(real64) :: tmpsoil, sffc, rndm1, dl
    integer(int64) :: mon, mdays, j, m1, nda, xrnd

    pcpd = 0.
    rainhhmx = 0.
    weather_data%pcpmm = 0.

    read (114, 5000) titldum
    read (114, 5100) weather_data%wlat(indices_data%i)
    read (114, 5100) weather_data%welev(indices_data%i)
    read (114, 5100) rain_yrs
    read (114, 5200) (weather_data%tmpmx(mon, indices_data%i), mon = 1, 12)
    read (114, 5200) (weather_data%tmpmn(mon, indices_data%i), mon = 1, 12)
    read (114, 5200) (weather_data%tmpstdmx(mon, indices_data%i), mon = 1, 12)
    read (114, 5200) (weather_data%tmpstdmn(mon, indices_data%i), mon = 1, 12)
    read (114, 5201) (weather_data%pcpmm(mon), mon = 1, 12)
    read (114, 5200) (weather_data%pcp_stat(mon, 2, indices_data%i), mon = 1, 12)  ! Pcpstd
    read (114, 5200) (weather_data%pcp_stat(mon, 3, indices_data%i), mon = 1, 12)  ! Pcpskw
    read (114, 5200) (weather_data%pr_w(1, mon, indices_data%i), mon = 1, 12)
    read (114, 5200) (weather_data%pr_w(2, mon, indices_data%i), mon = 1, 12)
    read (114, 5200) (pcpd(mon), mon = 1, 12)
    read (114, 5200) (rainhhmx(mon), mon = 1, 12)
    read (114, 5200) (weather_data%solarav(mon, indices_data%i), mon = 1, 12)
    read (114, 5200) (weather_data%dewpt(mon, indices_data%i), mon = 1, 12)
    read (114, 5200) (weather_data%wndav(mon, indices_data%i), mon = 1, 12)

    ! Determine if input for dewpt is relative humidity
    do mon = 1, 12
      if (weather_data%dewpt(mon, indices_data%i) > 1.0  .or. weather_data%dewpt(mon, indices_data%i) < 0.0) then
        weather_data%irelh(indices_data%i) = 0
      end if
    end do

    ! Variables needed for radiation calcs.
    xx = 0.0
    lattan = 0.0
    x1 = 0.0
    x2 = 0.0
    if (water_flux_data%sub_lat(indices_data%i) < 1.e-4) water_flux_data%sub_lat(indices_data%i) = weather_data%wlat(indices_data%i)
    xx = water_flux_data%sub_lat(indices_data%i) / 57.296
    ! Convert degrees to radians (2pi/360=1/57.296)
    weather_data%latsin(indices_data%i) = sin(xx)
    weather_data%latcos(indices_data%i) = cos(xx)
    lattan = tan(xx)
    ! Calculate minimum daylength
    ! Daylength=2*acos(-tan(sd)*tan(lat))/omega
    ! Where solar declination, sd, = -23.5 degrees for minimum daylength in
    ! Northern hemisphere and -tan(sd) = .4348
    ! Dabsolute value is taken of tan(lat) to convert southern hemisphere
    ! Values to northern hemisphere
    ! The angular velocity of the earth's rotation, omega, = 15 deg/hr or
    ! 0.2618 rad/hr and 2/0.2618 = 7.6394
    x1 = .4348 * abs(lattan)
    if (x1 < 1.) x2 = acos(x1)
    ! X1 will be >= 1. if sub_lat > 66.5 or < -66.5
    weather_data%daylmn(indices_data%i) = 7.6394 * x2

    ! Calculate day length threshold for dormancy
    if (plant_data%dorm_hr < -1.e-6) then
      dl = 0.
      if (abs(water_flux_data%sub_lat(indices_data%i)) > 40.) then
        dl = 1.
      else if (abs(water_flux_data%sub_lat(indices_data%i)) < 20.) then
        dl = -1.
      else
        dl = (abs(water_flux_data%sub_lat(indices_data%i)) - 20.) / 20.
      end if
    else
      dl = plant_data%dorm_hr
    end if

    ! Calculate smoothed maximum 0.5hr rainfall amounts
    rain_hhsm = 0.
    rain_hhsm(1) = (rainhhmx(12) + rainhhmx(1) + rainhhmx(2)) / 3.
    do mon = 2, 11
      rain_hhsm(mon) = (rainhhmx(mon-1) + rainhhmx(mon) + &
        rainhhmx(mon+1)) / 3.
    end do
    rain_hhsm(12) = (rainhhmx(11) + rainhhmx(12) + rainhhmx(1)) / 3.

    ! Calculate missing values and additional parameters
    summx_t = 0.
    summn_t = 0.
    summm_p = 0.
    weather_data%pcpdays(indices_data%i) = 0.
    do mon = 1, 12
      mdays = 0
      tav = 0.
      mdays = control_data%ndays(mon+1) - control_data%ndays(mon)
      tav = (weather_data%tmpmx(mon, indices_data%i) + weather_data%tmpmn(mon, indices_data%i)) / 2.
      summx_t = summx_t + weather_data%tmpmx(mon, indices_data%i)
      summn_t = summn_t + weather_data%tmpmn(mon, indices_data%i)

      ! Calculate total potential heat units
      if (tav > 0.) plant_data%phutot(indices_data%i) = plant_data%phutot(indices_data%i) + tav * mdays

      ! Calculate values for pr_w if missing or bad
      if (weather_data%pr_w(2, mon, indices_data%i) <= weather_data%pr_w(1, mon, indices_data%i).or.weather_data%pr_w(1, mon, indices_data%i) <= 0.) then
        if (pcpd(mon) < .1) pcpd(mon) = 0.1
        weather_data%pr_w(1, mon, indices_data%i) = .75 * pcpd(mon) / mdays
        weather_data%pr_w(2, mon, indices_data%i) = .25 + weather_data%pr_w(1, mon, indices_data%i)
      else
        ! If pr_w values good, use calculated pcpd based on these values
        ! Using first order Markov chain
        pcpd(mon) = mdays * weather_data%pr_w(1, mon, indices_data%i) / &
          (1. - weather_data%pr_w(2, mon, indices_data%i) + weather_data%pr_w(1, mon, indices_data%i))

      end if

      ! Calculate precipitation-related values
      if (pcpd(mon) <= 0.) pcpd(mon) = .001
      weather_data%pr_w(3, mon, indices_data%i) = pcpd(mon) / mdays
      weather_data%pcp_stat(mon, 1, indices_data%i) = weather_data%pcpmm(mon) / pcpd(mon)
      if (weather_data%pcp_stat(mon, 3, indices_data%i) < 0.2) weather_data%pcp_stat(mon, 3, indices_data%i) = 0.2
      summm_p = summm_p + weather_data%pcpmm(mon)
      weather_data%pcpdays(indices_data%i) = weather_data%pcpdays(indices_data%i) + pcpd(mon)
    end do

    weather_data%tmp_an(indices_data%i) = (summx_t + summn_t) / 24.

    ! Calculate initial temperature of soil layers
    if (control_data%idaf > control_data%ndays(2)) then
      do mon = 2, 12
        m1 = 0
        nda = 0
        m1 = mon + 1
        nda = control_data%ndays(m1) - 1
        if (control_data%idaf <= nda) exit
      end do
    else
      mon = 1
    end if
    tmpsoil = 0.
    tmpsoil = (weather_data%tmpmx(mon, indices_data%i) + weather_data%tmpmn(mon, indices_data%i)) / 2.

    xrnd = 0
    xrnd = control_data%rndseed(topology_data%idg(3), indices_data%i)
    rndm1 = aunif(xrnd)
    do mon = 1, 12
      ! Calculate precipitation correction factor for pcp generator
      if (topology_data%idist == 0) then
        r6 = 0.
        rnm2 = 0.
        xlv = 0.
        pcp = 0.
        sum = 0.
        r6 = weather_data%pcp_stat(mon, 3, indices_data%i) / 6.
        do j = 1, 1000
          rnm2 = aunif(xrnd)
          xlv = (dstn1(rndm1, rnm2) -r6) * r6 + 1
          rndm1 = rnm2
          xlv = (xlv**3 - 1.) * 2 / weather_data%pcp_stat(mon, 3, indices_data%i)
          pcp = xlv * weather_data%pcp_stat(mon, 2, indices_data%i) + weather_data%pcp_stat(mon, 1, indices_data%i)
          if (pcp < 0.01) pcp = 0.01
          sum = sum + pcp
        end do
        if (sum > 0.) then
          weather_data%pcf(mon, indices_data%i) = 1000. * weather_data%pcp_stat(mon, 1, indices_data%i) / sum
        else
          weather_data%pcf(mon, indices_data%i) = 1.
        end if
      end if

      ! Calculate or estimate amp_r values
      x1 = 0.
      x2 = 0.
      x3 = 0.
      if (rain_yrs < 1.0) rain_yrs = 10.
      x1 = .5 / rain_yrs
      x2 = x1 / pcpd(mon)
      x3 = rain_hhsm(mon) / log(x2)
      if (weather_data%pcp_stat(mon, 1, indices_data%i) > 1.e-4) then
        weather_data%amp_r(mon, indices_data%i) = hydrology_data%adj_pkr * (1. - exp(x3 / weather_data%pcp_stat(mon, 1, indices_data%i)))
      else
        weather_data%amp_r(mon, indices_data%i) = 0.95
      end if
      if (weather_data%amp_r(mon, indices_data%i) < .1) weather_data%amp_r(mon, indices_data%i) = .1
      if (weather_data%amp_r(mon, indices_data%i) > .95) weather_data%amp_r(mon, indices_data%i) = .95
    end do

    ! Determine precipitation category (ireg initialized to category 1)
    if (summm_p > 508.) topology_data%ireg(indices_data%i) = 2
    if (summm_p > 1016.) topology_data%ireg(indices_data%i) = 3

    ! Set fraction of field capacity in soil
    sffc = 0.
    if (soil_data%ffcb <= 0.) then
      sffc = summm_p / (summm_p + exp(9.043 - 0.002135*summm_p))
      ! S-curve equation Jeff made up.
    else
      sffc = soil_data%ffcb
    end if

    ! Assign HRU values
    do j = 1, topology_data%hrutot(indices_data%i)
      indices_data%ihru = 0
      indices_data%ihru = topology_data%nhru + j
      do k = 1, soil_data%sol_nly(indices_data%ihru)
        soil_data%sol_tmp(k, indices_data%ihru) = tmpsoil
      end do
      soil_data%ffc(indices_data%ihru) = sffc
      plant_data%dormhr(indices_data%ihru) = dl
      ! Set initial precip/pet values for tropical plant growth
      ! Compute potential et with Preistley-Taylor Method
      mdays = control_data%ndays(13) - control_data%ndays(12)
      tav = (weather_data%tmpmx(12, indices_data%i) + weather_data%tmpmn(12, indices_data%i)) / 2.
      tk = tav  + 273.
      alb = .15  ! Tropical rainforests (0.05-0.15)
      d = exp(21.255 - 5304. / tk) * 5304. / tk ** 2
      gma = d / (d +.68)
      ho = 23.9 * weather_data%solarav(12, indices_data%i) * (1. - alb) / 58.3
      aph = 1.28
      pet_dec = aph * ho * gma * 30.
      plant_data%ppet(j)%precip = weather_data%pcpmm(12) / mdays
      plant_data%ppet(j)%pet = pet_dec / mdays
      plant_data%ppet(j)%precip_sum = weather_data%pcpmm(12)
      plant_data%ppet(j)%pet_sum = pet_dec
      plant_data%ppet(j)%rto = plant_data%ppet(j)%precip_sum / plant_data%ppet(j)%pet_sum

    end do

    close (114)
    return
    5000 format (a)
    5100 format (12x, f7.2)
    5200 format (12f6.2)
    5201 format (12f6.1)
  end subroutine readwgn
end module swat_readwgn_kernel
