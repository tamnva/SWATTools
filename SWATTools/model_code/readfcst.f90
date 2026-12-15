module swat_readfcst_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, indices_data, weather_data
  implicit none
  private
  public :: readfcst
contains

  subroutine readfcst

    !> @brief This subroutine reads the HRU forecast weather generator parameters
    !!
    !! @details
    !! From the .cst file
    !! @param[in] control_data%ndays(:)
    !!     julian date for last day of preceding month (where the array location is the number of
    !!     the month) The dates are for leap years (units: julian date)
    !! @param[out] weather_data%fpcp_stat(:,1,:)
    !!     average amount of precipitation falling in one day for the month (units: mm/day)
    !! @param[out] weather_data%fpcp_stat(:,2,:)
    !!     standard deviation for the average daily precipitation (units: mm/day)
    !! @param[out] weather_data%fpcp_stat(:,3,:)
    !!     skew coefficient for the average daily precipitation
    !! @param[out] weather_data%fpr_w(1,:,:)
    !!     probability of wet day after dry day in month
    !! @param[out] weather_data%fpr_w(2,:,:)
    !!     probability of wet day after wet day in month
    !! @param[out] weather_data%fpr_w(3,:,:)
    !!     proportion of wet days in the month
    !! @param[out] weather_data%ftmpmn(:,:)
    !!     avg monthly minimum air temperature (units: deg C)
    !! @param[out] weather_data%ftmpmx(:,:)
    !!     avg monthly maximum air temperature (units: deg C)
    !! @param[out] weather_data%ftmpstdmn(:,:)
    !!     standard deviation for avg monthly minimum air temperature (units: deg C)
    !! @param[out] weather_data%ftmpstdmx(:,:)
    !!     standard deviation for avg monthly maximum air temperature (units: deg C)
    !! @par Local definitions
    !! - fcstregtot: total number of forecast regions defined in watershed
    !! - i: forecast region number
    !! - j: counter
    !! - mdays: number of days in the month
    !! - mon: monthly counter
    !! - weather_data%pcpmm(:): amount of precipitation in month (units: mm)
    !! - pcpd(:): average number of days of precipitation in the month (units: days)
    !! - titldum: title line of .wgn file (not used elsewhere) (units: NA)
    !! @par Called routines
    !! - Intrinsic: Sin, Cos, Tan, abs, Acos, Log, Exp, MaxVal
    !! - SWAT: Aunif, Dstn1
    !!


    ! Local variables
    character (len=80) :: titldum
    real(real64), dimension (12) :: pcpd
    integer(int64) :: mon, mdays, j, fcstregtot

    fcstregtot = 0
    indices_data%i = 0
    pcpd = 0.
    weather_data%pcpmm = 0.

    read (109, 5000) titldum
    read (109, 5100) fcstregtot

    do j = 1, fcstregtot
      read (109, 5000) titldum
      read (109, 5100) indices_data%i  ! Forecast region number
      if (indices_data%i <= 0 ) indices_data%i = 1
      read (109, 5200) (weather_data%ftmpmx(mon, indices_data%i), mon = 1, 12)
      read (109, 5200) (weather_data%ftmpmn(mon, indices_data%i), mon = 1, 12)
      read (109, 5200) (weather_data%ftmpstdmx(mon, indices_data%i), mon = 1, 12)
      read (109, 5200) (weather_data%ftmpstdmn(mon, indices_data%i), mon = 1, 12)
      read (109, 5200) (weather_data%pcpmm(mon), mon = 1, 12)
      read (109, 5200) (weather_data%fpcp_stat(mon, 2, indices_data%i), mon = 1, 12)  ! Pcpstd
      read (109, 5200) (weather_data%fpcp_stat(mon, 3, indices_data%i), mon = 1, 12)  ! Pcpskw
      read (109, 5200) (weather_data%fpr_w(1, mon, indices_data%i), mon = 1, 12)
      read (109, 5200) (weather_data%fpr_w(2, mon, indices_data%i), mon = 1, 12)
      read (109, 5200) (pcpd(mon), mon = 1, 12)

      ! Calculate missing values and additional parameters
      do mon = 1, 12
        mdays = 0
        mdays = control_data%ndays(mon+1) - control_data%ndays(mon)

        ! Calculate values for fpr_w if missing or bad
        if (weather_data%fpr_w(2, mon, indices_data%i) <= weather_data%fpr_w(1, mon, indices_data%i).or.weather_data%fpr_w(1, mon, indices_data%i) <= 0.) &
          then
          if (pcpd(mon) < .1) pcpd(mon) = 0.1
          weather_data%fpr_w(1, mon, indices_data%i) = .75 * pcpd(mon) / mdays
          weather_data%fpr_w(2, mon, indices_data%i) = .25 + weather_data%fpr_w(1, mon, indices_data%i)
        else
          ! If fpr_w values good, use calculated pcpd based on these values
          ! Using first order Markov chain
          pcpd(mon) = mdays * weather_data%fpr_w(1, mon, indices_data%i) / &
            (1. - weather_data%fpr_w(2, mon, indices_data%i) + weather_data%fpr_w(1, mon, indices_data%i))

        end if

        ! Calculate precipitation-related values
        if (pcpd(mon) <= 0.) pcpd(mon) = .001
        weather_data%fpr_w(3, mon, indices_data%i) = pcpd(mon) / mdays
        weather_data%fpcp_stat(mon, 1, indices_data%i) = weather_data%pcpmm(mon) / pcpd(mon)
        if (weather_data%fpcp_stat(mon, 3, indices_data%i) < 0.2) weather_data%fpcp_stat(mon, 3, indices_data%i) = 0.2
      end do

    end do

    close (109)
    return
    5000 format (a)
    5100 format (i6)
    5200 format (12f6.2)
  end subroutine readfcst
end module swat_readfcst_kernel
