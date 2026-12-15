module swat_pgen_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_aunif_kernel, only: aunif
  use swat_dstn1_kernel, only: dstn1
  use swat_pgenhr_kernel, only: pgenhr
  use parm, only: control_data, indices_data, input_data, topology_data, water_flux_data, &
    & watershed_data, weather_data
  implicit none
  private
  public :: pgen
contains

  subroutine pgen(j)

    !> @brief This subroutine generates precipitation data when the user chooses to Simulate or when data is missing for particular days in the weather file
    !!
    !! @param[in] topology_data%idist
    !!     rainfall distribution code 0 for skewed distribution 1 for mixed exponential distribution
    !! @param[in] j
    !!     HRU number
    !! @param[in] indices_data%i_mo
    !!     month being simulated
    !! @param[in] input_data%npcp(:)
    !!     prior day category 1 dry day 2 wet day
    !! @param[in] weather_data%pcf(:,:)
    !!     normalization factor for precipitation generated from skewed distribution
    !! @param[in] weather_data%pcp_stat(:,1,:)
    !!     average amount of precipitation falling in one day for the month (units: mm/day)
    !! @param[in] weather_data%pcp_stat(:,2,:)
    !!     standard deviation for the average daily precipitation (units: mm/day)
    !! @param[in] weather_data%pcp_stat(:,3,:)
    !!     skew coefficient for the average daily precipitation
    !! @param[in] weather_data%pr_w(1,:,:)
    !!     probability of wet day after dry day in month
    !! @param[in] weather_data%pr_w(2,:,:)
    !!     probability of wet day after wet day in month
    !! @param[in] watershed_data%rcor
    !!     correction coefficient for generated rainfall to ensure that the annual means for
    !!     generated and observed values are comparable. (needed only if IDIST=1)
    !! @param[in] watershed_data%rexp
    !!     value of exponent for mixed exponential rainfall distribution (needed only if IDIST=1)
    !! @param[in,out] control_data%rnd3(:)
    !!     random number between 0.0 and 1.0
    !! @param[in] control_data%rndseed(:,:)
    !!     random number seeds
    !! @param[out] water_flux_data%subp(:)
    !!     precipitation for the day in HRU (units: mm H2O)
    !! @par Local definitions
    !! - pcpgen: generated precipitation value for the day (units: mm H2O)
    !! - r6: variable to hold intermediate calculation
    !! - v8: random number between 0.0 and 1.0
    !! - vv: random number between 0.0 and 1.0
    !! - xlv: variable to hold intermediate calculation
    !! @par Called routines
    !! - Intrinsic: Log
    !! - SWAT: Aunif, Dstn1
    !!


    ! Input variables
    integer(int64), intent (in) :: j

    ! Local variables
    real(real64) :: vv, pcpgen, v8, r6, xlv

    pcpgen = 0.
    vv = 0.
    vv = aunif(control_data%rndseed(topology_data%idg(1), j))
    if (vv > weather_data%pr_w(input_data%npcp(j), indices_data%i_mo, topology_data%hru_sub(j))) then
      pcpgen = 0.
    else
      v8 = 0.
      v8 = aunif(control_data%rndseed(topology_data%idg(3), j))
      if (topology_data%idist == 0) then
        ! Skewed rainfall distribution
        r6 = 0.
        xlv = 0.
        r6 = weather_data%pcp_stat(indices_data%i_mo, 3, topology_data%hru_sub(j)) / 6.
        xlv = (dstn1(control_data%rnd3(j), v8) - r6) * r6 + 1.
        xlv = (xlv**3 - 1.) * 2. / weather_data%pcp_stat(indices_data%i_mo, 3, topology_data%hru_sub(j))
        control_data%rnd3(j) = v8
        pcpgen = xlv * weather_data%pcp_stat(indices_data%i_mo, 2, topology_data%hru_sub(j)) + &
          weather_data%pcp_stat(indices_data%i_mo, 1, topology_data%hru_sub(j))
        pcpgen = pcpgen * weather_data%pcf(indices_data%i_mo, topology_data%hru_sub(j))
      else
        ! Mixed exponential rainfall distribution
        pcpgen = ((-log(v8))**watershed_data%rexp) * weather_data%pcp_stat(indices_data%i_mo, 1, topology_data%hru_sub(j)) * &
          watershed_data%rcor
      end if
      if (pcpgen < .1) pcpgen = .1
    end if

    water_flux_data%subp(j) = pcpgen

    if (control_data%ievent > 0 .and. water_flux_data%subp(j) >= 0.01 .and. weather_data%pcpsim == 2) then
      call pgenhr(j)
    end if

    return
  end subroutine pgen
end module swat_pgen_kernel
