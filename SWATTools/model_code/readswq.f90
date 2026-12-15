module swat_readswq_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use parm, only: control_data, pesticide_data, topology_data, water_quality_data
  implicit none
  private
  public :: readswq
contains

  subroutine readswq

    !> @brief This subroutine reads parameters from the subbasin instream water
    !!
    !! @details
    !! Quality file (.swq) and initializes the QUAL2E variables which apply to
    !! The individual subbasins
    !! @param[in] i
    !!     reach number
    !! @param[out] water_quality_data%bc1(:)
    !!     rate constant for biological oxidation of NH3 to NO2 in reach at 20 deg C (units: 1/day
    !!     or 1/hr)
    !! @param[out] water_quality_data%bc2(:)
    !!     rate constant for biological oxidation of NO2 to NO3 in reach at 20 deg C (units: 1/day
    !!     or 1/hr)
    !! @param[out] water_quality_data%bc3(:)
    !!     rate constant for hydrolysis of organic N to ammonia in reach at 20 deg C (units: 1/day
    !!     or 1/hr)
    !! @param[out] water_quality_data%bc4(:)
    !!     rate constant for the decay of organic P to dissolved P in reach at 20 deg C (units:
    !!     1/day or 1/hr)
    !! @param[out] pesticide_data%chpst_koc(:)
    !!     pesticide partition coefficient between water and sediment in reach (units: m**3/g)
    !! @param[out] pesticide_data%chpst_mix(:)
    !!     mixing velocity (diffusion/dispersion) for pesticide in reach (units: m/day)
    !! @param[out] pesticide_data%chpst_rea(:)
    !!     pesticide reaction coefficient in reach (units: 1/day)
    !! @param[out] pesticide_data%chpst_rsp(:)
    !!     resuspension velocity in reach for pesticide sorbed to sediment (units: m/day)
    !! @param[out] pesticide_data%chpst_stl(:)
    !!     settling velocity in reach for pesticide sorbed to sediment (units: m/day)
    !! @param[out] pesticide_data%chpst_vol(:)
    !!     pesticide volatilization coefficient in reach (units: m/day)
    !! @param[out] water_quality_data%rk1(:)
    !!     CBOD deoxygenation rate coefficient in reach at 20 deg C (units: 1/day or 1/hr)
    !! @param[out] water_quality_data%rk2(:)
    !!     reaeration rate in accordance with Fickian diffusion in reach at 20 deg C (units: 1/day
    !!     or 1/hr)
    !! @param[out] water_quality_data%rk3(:)
    !!     rate of loss of CBOD due to settling in reach at 20 deg C (units: 1/day or 1/hr)
    !! @param[out] water_quality_data%rk4(:)
    !!     sediment oxygen demand rate in reach ((m**2)*day)|at 20 deg C or mg O2/((m**2)*hr)
    !!     (units: mg O2/)
    !! @param[out] water_quality_data%rk5(:)
    !!     coliform die-off rate in reach (units: 1/day)
    !! @param[out] water_quality_data%rk6(:)
    !!     decay rate for arbitrary non-conservative constituent in reach (units: 1/day)
    !! @param[out] water_quality_data%rs1(:)
    !!     local algal settling rate in reach at 20 deg C (units: m/day or m/hr)
    !! @param[out] water_quality_data%rs2(:)
    !!     benthos source rate for dissolved phosphorus ((m**2)*day)|in reach at 20 deg C or (mg
    !!     disP-P)/((m**2)*hr)| (units: (mg disP-P)/)
    !! @param[out] water_quality_data%rs3(:)
    !!     benthos source rate for ammonia nitrogen in ((m**2)*day)|reach at 20 deg C or (mg
    !!     NH4-N)/((m**2)*hr)| (units: (mg NH4-N)/)
    !! @param[out] water_quality_data%rs4(:)
    !!     rate coefficient for organic nitrogen settling in reach at 20 deg C (units: 1/day or
    !!     1/hr)
    !! @param[out] water_quality_data%rs5(:)
    !!     organic phosphorus settling rate in reach at 20 deg C (units: 1/day or 1/hr)
    !! @param[out] water_quality_data%rs6(:)
    !!     rate coefficient for settling of arbitrary non-conservative constituent in reach (units:
    !!     1/day)
    !! @param[out] water_quality_data%rs7(:)
    !!     benthal source rate for arbitrary ((m**2)*day)|non-conservative constituent in reach
    !!     (units: (mg ANC)/)
    !! @param[out] pesticide_data%sedpst_act(:)
    !!     depth of active sediment layer in reach for pesticide (units: m)
    !! @param[out] pesticide_data%sedpst_bry(:)
    !!     pesticide burial velocity in river bed sediment (units: m/day)
    !! @param[out] pesticide_data%sedpst_conc(:)
    !!     inital pesticide concentration in river bed sediment (units: mg/(m**3))
    !! @param[out] pesticide_data%sedpst_rea(:)
    !!     pesticide reaction coefficient in river bed sediment (units: 1/day)
    !! @par Local definitions
    !! - eof: end of file flag
    !! - titldum: title line in .wq file (not used) (units: NA)
    !!


    ! Local variables
    character (len=80) :: titldum
    integer(int64) :: eof

    eof = 0

    do
      read (104, 5100, iostat=eof) titldum
      if (eof < 0) exit
      read (104, 5100, iostat=eof) titldum
      if (eof < 0) exit
      read (104, *, iostat=eof) water_quality_data%rs1(topology_data%irch)
      if (eof < 0) exit
      read (104, *, iostat=eof) water_quality_data%rs2(topology_data%irch)
      if (eof < 0) exit
      read (104, *, iostat=eof) water_quality_data%rs3(topology_data%irch)
      if (eof < 0) exit
      read (104, *, iostat=eof) water_quality_data%rs4(topology_data%irch)
      if (eof < 0) exit
      read (104, *, iostat=eof) water_quality_data%rs5(topology_data%irch)
      if (eof < 0) exit
      read (104, *, iostat=eof) water_quality_data%rs6(topology_data%irch)
      if (eof < 0) exit
      read (104, *, iostat=eof) water_quality_data%rs7(topology_data%irch)
      if (eof < 0) exit
      read (104, *, iostat=eof) water_quality_data%rk1(topology_data%irch)
      if (eof < 0) exit
      read (104, *, iostat=eof) water_quality_data%rk2(topology_data%irch)
      if (eof < 0) exit
      read (104, *, iostat=eof) water_quality_data%rk3(topology_data%irch)
      if (eof < 0) exit
      read (104, *, iostat=eof) water_quality_data%rk4(topology_data%irch)
      if (eof < 0) exit
      read (104, *, iostat=eof) water_quality_data%rk5(topology_data%irch)
      if (eof < 0) exit
      read (104, *, iostat=eof) water_quality_data%rk6(topology_data%irch)
      if (eof < 0) exit
      read (104, *, iostat=eof) water_quality_data%bc1(topology_data%irch)
      if (eof < 0) exit
      read (104, *, iostat=eof) water_quality_data%bc2(topology_data%irch)
      if (eof < 0) exit
      read (104, *, iostat=eof) water_quality_data%bc3(topology_data%irch)
      if (eof < 0) exit
      read (104, *, iostat=eof) water_quality_data%bc4(topology_data%irch)
      if (eof < 0) exit
      read (104, 5100, iostat=eof) titldum
      if (eof < 0) exit
      read (104, *, iostat=eof) pesticide_data%chpst_rea(topology_data%irch)
      if (eof < 0) exit
      read (104, *, iostat=eof) pesticide_data%chpst_vol(topology_data%irch)
      if (eof < 0) exit
      read (104, *, iostat=eof) pesticide_data%chpst_koc(topology_data%irch)
      if (eof < 0) exit
      read (104, *, iostat=eof) pesticide_data%chpst_stl(topology_data%irch)
      if (eof < 0) exit
      read (104, *, iostat=eof) pesticide_data%chpst_rsp(topology_data%irch)
      if (eof < 0) exit
      read (104, *, iostat=eof) pesticide_data%chpst_mix(topology_data%irch)
      if (eof < 0) exit
      read (104, *, iostat=eof) pesticide_data%sedpst_conc(topology_data%irch)
      if (eof < 0) exit
      read (104, *, iostat=eof) pesticide_data%sedpst_rea(topology_data%irch)
      if (eof < 0) exit
      read (104, *, iostat=eof) pesticide_data%sedpst_bry(topology_data%irch)
      if (eof < 0) exit
      read (104, *, iostat=eof) pesticide_data%sedpst_act(topology_data%irch)
      if (eof < 0) exit
      exit
    end do

    ! Set default values for undefined parameters
    if (water_quality_data%rs1(topology_data%irch) <= 0.) water_quality_data%rs1(topology_data%irch) = 1.0
    if (water_quality_data%rs2(topology_data%irch) <= 0.) water_quality_data%rs2(topology_data%irch) = 0.05
    if (water_quality_data%rs3(topology_data%irch) <= 0.) water_quality_data%rs3(topology_data%irch) = 0.5
    if (water_quality_data%rs4(topology_data%irch) <= 0.) water_quality_data%rs4(topology_data%irch) = 0.05
    if (water_quality_data%rs5(topology_data%irch) <= 0.) water_quality_data%rs5(topology_data%irch) = 0.05
    if (water_quality_data%rs6(topology_data%irch) <= 0.) water_quality_data%rs6(topology_data%irch) = 2.5
    if (water_quality_data%rs7(topology_data%irch) <= 0.) water_quality_data%rs7(topology_data%irch) = 2.5
    if (water_quality_data%rk1(topology_data%irch) <= 0.) water_quality_data%rk1(topology_data%irch) = 1.71
    if (water_quality_data%rk2(topology_data%irch) <= 0.) water_quality_data%rk2(topology_data%irch) = 1.0  ! Previous 50.0
    if (water_quality_data%rk4(topology_data%irch) <= 0.) water_quality_data%rk4(topology_data%irch) = 2.0
    if (water_quality_data%rk5(topology_data%irch) <= 0.) water_quality_data%rk5(topology_data%irch) = 2.0
    if (water_quality_data%rk6(topology_data%irch) <= 0.) water_quality_data%rk6(topology_data%irch) = 1.71
    if (water_quality_data%bc1(topology_data%irch) <= 0.) water_quality_data%bc1(topology_data%irch) = 0.55
    if (water_quality_data%bc2(topology_data%irch) <= 0.) water_quality_data%bc2(topology_data%irch) = 1.1
    if (water_quality_data%bc3(topology_data%irch) <= 0.) water_quality_data%bc3(topology_data%irch) = 0.21
    if (water_quality_data%bc4(topology_data%irch) <= 0.) water_quality_data%bc4(topology_data%irch) = 0.35
    if (pesticide_data%chpst_rea(topology_data%irch) <= 1.e-6) pesticide_data%chpst_rea(topology_data%irch) = 0.007
    if (pesticide_data%chpst_vol(topology_data%irch) <= 1.e-6) pesticide_data%chpst_vol(topology_data%irch) = 0.01
    if (pesticide_data%chpst_koc(topology_data%irch) <= 1.e-6) pesticide_data%chpst_koc(topology_data%irch) = 0.
    if (pesticide_data%chpst_stl(topology_data%irch) <= 1.e-6) pesticide_data%chpst_stl(topology_data%irch) = 1.
    if (pesticide_data%chpst_rsp(topology_data%irch) <= 1.e-6) pesticide_data%chpst_rsp(topology_data%irch) = 0.002
    if (pesticide_data%chpst_mix(topology_data%irch) <= 1.e-6) pesticide_data%chpst_mix(topology_data%irch) = 0.001
    if (pesticide_data%sedpst_conc(topology_data%irch) <= 1.e-6) pesticide_data%sedpst_conc(topology_data%irch) = 0.
    if (pesticide_data%sedpst_rea(topology_data%irch) <= 1.e-6) pesticide_data%sedpst_rea(topology_data%irch) = 0.05
    if (pesticide_data%sedpst_bry(topology_data%irch) <= 1.e-6) pesticide_data%sedpst_bry(topology_data%irch) = 0.002
    if (pesticide_data%sedpst_act(topology_data%irch) <= 1.e-6) pesticide_data%sedpst_act(topology_data%irch) = 0.030

    ! Set default values for mike van liew
    if (water_quality_data%bc1(topology_data%irch) <= 0.) water_quality_data%bc1(topology_data%irch) = water_quality_data%bc1_bsn
    if (water_quality_data%bc2(topology_data%irch) <= 0.) water_quality_data%bc2(topology_data%irch) = water_quality_data%bc2_bsn
    if (water_quality_data%bc3(topology_data%irch) <= 0.) water_quality_data%bc3(topology_data%irch) = water_quality_data%bc3_bsn
    if (water_quality_data%bc4(topology_data%irch) <= 0.) water_quality_data%bc4(topology_data%irch) = water_quality_data%bc4_bsn
    ! Set default values for mike van liew

    ! Change units from day to hour if hourly routing is performed
    if (control_data%ievent > 0) then
      water_quality_data%rs1(topology_data%irch) = water_quality_data%rs1(topology_data%irch) / 24.
      water_quality_data%rs2(topology_data%irch) = water_quality_data%rs2(topology_data%irch) / 24.
      water_quality_data%rs3(topology_data%irch) = water_quality_data%rs3(topology_data%irch) / 24.
      water_quality_data%rs4(topology_data%irch) = water_quality_data%rs4(topology_data%irch) / 24.
      water_quality_data%rs5(topology_data%irch) = water_quality_data%rs5(topology_data%irch) / 24.
      water_quality_data%rk1(topology_data%irch) = water_quality_data%rk1(topology_data%irch) / 24.
      water_quality_data%rk2(topology_data%irch) = water_quality_data%rk2(topology_data%irch) / 24.
      water_quality_data%rk3(topology_data%irch) = water_quality_data%rk3(topology_data%irch) / 24.
      water_quality_data%rk4(topology_data%irch) = water_quality_data%rk4(topology_data%irch) / 24.
      water_quality_data%bc1(topology_data%irch) = water_quality_data%bc1(topology_data%irch) / 24.
      water_quality_data%bc2(topology_data%irch) = water_quality_data%bc2(topology_data%irch) / 24.
      water_quality_data%bc3(topology_data%irch) = water_quality_data%bc3(topology_data%irch) / 24.
      water_quality_data%bc4(topology_data%irch) = water_quality_data%bc4(topology_data%irch) / 24.
    end if

    close (104)
    return
    5100 format (a)
  end subroutine readswq
end module swat_readswq_kernel
