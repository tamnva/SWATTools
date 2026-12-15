module swat_openwth_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use parm, only: control_data, input_data, weather_data
  implicit none
  private
  public :: openwth
contains

  subroutine openwth

    !> @brief This subroutine opens the precipitation, temperature, solar radiation,
    !!
    !! @details
    !! Relative humidity and wind speed files for simulations using measured
    !! Weather data
    !! @param[in] weather_data%nrgage
    !!     number of raingage files
    !! @param[in] weather_data%nrgfil
    !!     number of rain gage per file
    !! @param[in] weather_data%nrtot
    !!     total number of rain gages
    !! @param[in] weather_data%ntgage
    !!     number of temperature gage files
    !! @param[in] weather_data%ntgfil
    !!     number of temperature gages per file
    !! @param[in] weather_data%nttot
    !!     total number of temperature gages
    !! @param[in] input_data%petfile
    !!     potential ET file name (.pet) (units: NA)
    !! @param[in] input_data%rfile(:)
    !!     rainfall file name (.pcp) (units: NA)
    !! @param[in] weather_data%rhfile
    !!     relative humidity file name (.hmd) (units: NA)
    !! @param[in] input_data%slrfile
    !!     solar radiation file name (.slr) (units: NA)
    !! @param[in] input_data%tfile(:)
    !!     temperature file name (.tmp) (units: NA)
    !! @param[in] weather_data%wndfile
    !!     wind speed file name (.wnd) (units: NA)
    !! @param[out] weather_data%elevp(:)
    !!     elevation of precipitation gage station (units: m)
    !! @param[out] weather_data%elevt(:)
    !!     elevation of temperature gage station (units: m)
    !! @par Local definitions
    !! - j: counter
    !! - k: counter
    !! - kk1: gage code for first dataset in weather file
    !! - kk2: gage code for last dataset in weather file
    !!


    ! Local variables
    integer(int64) :: j, kk1, kk2, k
    character (len=80) :: titldum

    ! Open precip files and read elevation
    do j = 1, weather_data%nrgage
      ! Calculate gage id codes for first and last dataset in file
      kk1 = 0
      kk2 = 0
      kk1 = weather_data%nrgfil * (j - 1) + 1
      if (j == weather_data%nrgage) then
        kk2 = weather_data%nrtot
      else

        kk2 = kk1 + (weather_data%nrgfil - 1)
      end if
      if (input_data%rfile(j) /= '             ') then
        open (100+j, file=input_data%rfile(j), recl=1850)  ! SWAT2012 main code
        read (100+j, 5000) titldum
        read (100+j, 5000) titldum
        read (100+j, 5000) titldum
        if (control_data%ievent == 0) then  ! Daily records
          read (100+j, 5001) (weather_data%elevp(k), k = kk1, kk2)
        else  ! Subdaily records
          read (100+j, 5003) (weather_data%elevp(k), k = kk1, kk2)
        end if
      end if
    end do

    do j = 1, weather_data%ntgage
      ! Calculate gage id codes for first and last dataset in file
      kk1 = 0
      kk2 = 0
      kk1 = weather_data%ntgfil * (j - 1) + 1
      if (j == weather_data%ntgage) then
        kk2 = weather_data%nttot
      else
        kk2 = kk1 + (weather_data%ntgfil - 1)
      end if
      if (input_data%tfile(j) /= '             ') then
        open (118+j, file=input_data%tfile(j), recl=20000)  ! SWAT2012 CODE
        read (118+j, 5000) titldum
        read (118+j, 5000) titldum
        read (118+j, 5000) titldum
        read (118+j, 5002) (weather_data%elevt(k), k = kk1, kk2)
      end if
    end do

    if (input_data%slrfile /= '             ') then
      ! Open (137,file=slrfile,recl=800)
      open (137, file=input_data%slrfile, recl=16000)
      read (137, 5000) titldum
    end if

    if (weather_data%rhfile /= '             ') then
      ! Open (138,file=rhfile,recl=800)
      open (138, file=weather_data%rhfile, recl=16000)
      read (138, 5000) titldum
    end if

    if (weather_data%wndfile /= '             ') then
      ! Open (139,file=wndfile,recl=800)
      open (139, file=weather_data%wndfile, recl=16000)
      read (139, 5000) titldum
    end if

    if (input_data%petfile /= '             ') then
      open (140, file=input_data%petfile)
      read (140, 5000) titldum
    end if

    return
    5000 format (a80)
    5001 format (7x, 1800i5)
    5002 format (7x, 1800i10)
    5003 format (13x, 1800i5)
  end subroutine openwth
end module swat_openwth_kernel
