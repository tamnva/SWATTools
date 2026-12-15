module swat_readgw_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: hydrology_data, indices_data, nitrogen_data, phosphorus_data, water_flux_data, &
    & water_state_data
  implicit none
  private
  public :: readgw
contains

  subroutine readgw

    !> @brief This subroutine reads the parameters from the HRU/subbasin groundwater
    !!
    !! @details
    !! Input file (.gw)
    !! @param[in] indices_data%i
    !!     subbasin number
    !! @param[out] hydrology_data%alpha_bf(:)
    !!     alpha factor for groundwater recession curve (units: 1/days)
    !! @param[out] hydrology_data%alpha_bf_d(:)
    !!     alpha factor for groudwater recession curve of the deep aquifer (units: 1/days)
    !! @param[out] hydrology_data%alpha_bfe(:)
    !!     Exp(-alpha_bf(:))
    !! @param[out] hydrology_data%alpha_bfe_d (:)
    !!     Exp(-alpha_bf_d(:)) for deep aquifer (units: 1/days)
    !! @param[out] hydrology_data%ch_revap(:)
    !!     revap coeff: this variable controls the amount of water moving from bank storage to the
    !!     root zone as a result of soil moisture depletion
    !! @param[out] water_state_data%deepst(i)
    !!     depth of water in deep aquifer (units: mm H2O)
    !! @param[out] hydrology_data%delay(:)
    !!     groundwater delay: time required for water leaving the bottom of the root zone to reach
    !!     the shallow aquifer (units: days)
    !! @param[out] water_flux_data%gw_delaye(:)
    !!     Exp(-1./(delay(:))
    !! @param[out] hydrology_data%gw_revap(:)
    !!     revap coeff: this variable controls the amount of water moving from the shallow aquifer
    !!     to the root zone as a result of soil moisture depletion
    !! @param[out] hydrology_data%gw_spyld(:)
    !!     specific yield for shallow aquifer (units: m**3/m**3)
    !! @param[out] water_state_data%gwht(:)
    !!     groundwater height (units: m)
    !! @param[out] phosphorus_data%gwminp(:)
    !!     soluble P concentration in groundwater loading to reach (units: mg P/L)
    !! @param[out] nitrogen_data%gwno3(:)
    !!     nitrate-N concentration in groundwater loading to reach (units: mg N/L)
    !! @param[out] hydrology_data%gwqmn(:)
    !!     threshold depth of water in shallow aquifer required before groundwater flow will occur
    !!     (units: mm H2O)
    !! @param[out] water_flux_data%rchrg_dp(:)
    !!     recharge to deep aquifer: the fraction of root zone percolation that reaches the deep
    !!     aquifer
    !! @param[out] hydrology_data%revapmn(:)
    !!     threshold depth of water in shallow aquifer required to allow revap to occur (units: mm
    !!     H2O)
    !! @param[out] water_state_data%shallst(:)
    !!     depth of water in shallow aquifer (units: mm H2O)
    !! @param[out] nitrogen_data%shallst_n(:)
    !!     nitrate concentration in shallow aquifer converted to kg/ha (units: ppm NO3-N)
    !! @par Local definitions
    !! - eof: end of file flag
    !! - titldum: title line for .gw file (units: NA)
    !! @par Called routines
    !! - Intrinsic: Exp
    !!


    ! Local variables
    character (len=80) :: titldum
    integer(int64) :: eof
    real(real64) :: hlife_ngw

    eof = 0
    hlife_ngw = 0.0

    do
      read (110, 5000) titldum
      read (110, *) water_state_data%shallst(indices_data%ihru)
      read (110, *) water_state_data%deepst(indices_data%ihru)
      read (110, *) hydrology_data%delay(indices_data%ihru)
      read (110, *) hydrology_data%alpha_bf(indices_data%ihru)
      read (110, *) hydrology_data%gwqmn(indices_data%ihru)
      read (110, *) hydrology_data%gw_revap(indices_data%ihru)
      read (110, *) hydrology_data%revapmn(indices_data%ihru)
      read (110, *) water_flux_data%rchrg_dp(indices_data%ihru)
      read (110, *, iostat=eof) water_state_data%gwht(indices_data%ihru)
      if (eof < 0) exit
      read (110, *, iostat=eof) hydrology_data%gw_spyld(indices_data%ihru)
      if (eof < 0) exit
      read (110, *, iostat=eof) nitrogen_data%shallst_n(indices_data%ihru)
      if (eof < 0) exit
      read (110, *, iostat=eof) phosphorus_data%gwminp(indices_data%ihru)
      if (eof < 0) exit
      read (110, *, iostat=eof) hlife_ngw
      if (eof < 0) exit
      ! Organic n and p in the lateral flow     - by J.Jeong BREC 2011
      read (110, *, iostat=eof) nitrogen_data%lat_orgn(indices_data%ihru)
      if (eof < 0) exit
      read (110, *, iostat=eof) phosphorus_data%lat_orgp(indices_data%ihru)
      if (eof < 0) exit
      read (110, *, iostat=eof) hydrology_data%alpha_bf_d(indices_data%ihru)
      exit
    end do

    ! Set default values for mike van liew
    if (hlife_ngw <= 0.) hlife_ngw = nitrogen_data%hlife_ngw_bsn
    ! Set default values for mike van liew

    ! Set default values
    if (water_state_data%deepst(indices_data%ihru) <= 0.) water_state_data%deepst(indices_data%ihru) = 1000.
    if (hlife_ngw <= 0.) hlife_ngw = 365.
    if (nitrogen_data%lat_orgn(indices_data%ihru) <= 1.e-6) nitrogen_data%lat_orgn(indices_data%ihru) = 0.
    if (phosphorus_data%lat_orgp(indices_data%ihru) <= 1.e-6) phosphorus_data%lat_orgp(indices_data%ihru) = 0.

    ! Perform additional calculations
    hydrology_data%alpha_bfe(indices_data%ihru) = exp(-hydrology_data%alpha_bf(indices_data%ihru))
    if (hydrology_data%delay(indices_data%ihru) < .1) hydrology_data%delay(indices_data%ihru) = .1
    water_flux_data%gw_delaye(indices_data%ihru) = exp(-1./(hydrology_data%delay(indices_data%ihru) + 1.e-6))
    nitrogen_data%shallst_n(indices_data%ihru) = nitrogen_data%shallst_n(indices_data%ihru) * water_state_data%shallst(indices_data%ihru) / 100.
    nitrogen_data%gw_nloss(indices_data%ihru) = exp(-.693 / hlife_ngw)

    ! Alpha baseflow factor for deep aquifer according to Yi Luo
    hydrology_data%alpha_bfe_d(indices_data%ihru) = exp(-hydrology_data%alpha_bf_d(indices_data%ihru))

    ! Assign values to channels
    hydrology_data%ch_revap(indices_data%i) = hydrology_data%gw_revap(indices_data%ihru)

    ! Assign values to channels
    hydrology_data%ch_revap(indices_data%i) = hydrology_data%gw_revap(indices_data%ihru)

    close (110)
    return
    5000 format (a)
  end subroutine readgw
end module swat_readgw_kernel
