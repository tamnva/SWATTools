module swat_readlwq_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: hydrology_data, indices_data, nitrogen_data, pesticide_data, phosphorus_data, &
    & topology_data, water_quality_data, water_state_data
  implicit none
  private
  public :: readlwq
contains

  subroutine readlwq

    !> @brief This subroutine reads data from the lake water quality input file (.lwq).
    !!
    !! @details
    !! This file contains data related to initial pesticide and nutrient levels
    !! In the lake/reservoir and transformation processes occuring within the
    !! Lake/reservoir. Data in the lake water quality input file is assumed to
    !! Apply to all reservoirs in the watershed.
    !! @param[in] indices_data%i
    !!     reservoir number
    !! @param[in] water_state_data%res_vol(:)
    !!     reservoir volume (units: m**3)
    !! @param[out] water_quality_data%chlar(:)
    !!     chlorophyll-a production coefficient for reservoir
    !! @param[out] topology_data%ires1(:)
    !!     beginning of mid-year nutrient settling "season"
    !! @param[out] topology_data%ires2(:)
    !!     end of mid-year nutrient settling "season"
    !! @param[out] pesticide_data%lkpst_conc(:)
    !!     pesticide concentration in lake water (units: mg/m**3)
    !! @param[out] pesticide_data%lkpst_koc(:)
    !!     pesticide partition coefficient between water and sediment in lake water (units: m**3/g)
    !! @param[out] pesticide_data%lkpst_mix(:)
    !!     mixing velocity (diffusion/dispersion) in lake water for pesticide (units: m/day)
    !! @param[out] pesticide_data%lkpst_rea(:)
    !!     pesticide reaction coefficient in lake water (units: 1/day)
    !! @param[out] pesticide_data%lkpst_rsp(:)
    !!     resuspension velocity in lake water for pesticide sorbed to sediment (units: m/day)
    !! @param[out] pesticide_data%lkpst_stl(:)
    !!     settling velocity in lake water for pesticide sorbed to sediment (units: m/day)
    !! @param[out] pesticide_data%lkpst_vol(:)
    !!     pesticide volatilization coefficient in lake water (units: m/day)
    !! @param[out] pesticide_data%lkspst_act(:)
    !!     depth of active sediment layer in lake for for pesticide (units: m)
    !! @param[out] pesticide_data%lkspst_bry(:)
    !!     pesticide burial velocity in lake bed sediment (units: m/day)
    !! @param[out] pesticide_data%lkspst_conc(:)
    !!     pesticide concentration in lake bed sediment (units: mg/m**3)
    !! @param[out] pesticide_data%lkspst_rea(:)
    !!     pesticide reaction coefficient in lake bed sediment (units: 1/day)
    !! @param[out] nitrogen_data%nsetlr(1,:)
    !!     nitrogen settling rate for mid-year period (read in as m/year and converted to m/day)
    !!     (units: m/day)
    !! @param[out] nitrogen_data%nsetlr(2,:)
    !!     nitrogen settling rate for remainder of year (read in as m/year and converted to m/day)
    !!     (units: m/day)
    !! @param[out] phosphorus_data%psetlr(1,:)
    !!     phosphorus settling rate for mid-year period (read in as m/year and converted to m/day)
    !!     (units: m/day)
    !! @param[out] phosphorus_data%psetlr(2,:)
    !!     phosphorus settling rate for remainder of year (read in as m/year and converted to m/day)
    !!     (units: m/day)
    !! @param[out] nitrogen_data%res_nh3(:)
    !!     amount of ammonia in reservoir (units: kg N)
    !! @param[out] nitrogen_data%res_no2(:)
    !!     amount of nitrite in reservoir (units: kg N)
    !! @param[out] nitrogen_data%res_no3(:)
    !!     amount of nitrate in reservoir (units: kg N)
    !! @param[out] nitrogen_data%res_orgn(:)
    !!     amount of organic N in reservoir (units: kg N)
    !! @param[out] phosphorus_data%res_orgp(:)
    !!     amount of organic P in reservoir (units: kg P)
    !! @param[out] phosphorus_data%res_solp(:)
    !!     amount of soluble P in reservoir (units: kg P)
    !! @param[out] water_quality_data%seccir(:)
    !!     water clarity coefficient for reservoir
    !! @par Local definitions
    !! - eof: end of file flag
    !! - nh3i: initial concentration of ammonia in reservoir (units: mg N/L)
    !! - no2i: initial concentration of nitrite in reservoir (units: mg N/L)
    !! - no3i: initial concentration of nitrate in reservoir (units: mg N/L)
    !! - orgni: initial concentration of organic N in reservoir (units: mg N/L)
    !! - orgpi: initial concentration of organic P in reservoir (units: mg P/L)
    !! - solpi: initial concentration of soluble P in reservoir (units: mg P/L)
    !! - titldum: title line of .lwq file (units: NA)
    !!


    ! Local variables
    integer(int64) :: eof
    character (len=80) :: titldum
    real(real64) :: orgpi, solpi, orgni, no3i, nh3i, no2i
    real(real64) :: lkarea

    eof = 0
    titldum = ""
    orgpi = 0.
    solpi = 0.
    orgni = 0.
    no3i = 0.
    nh3i = 0.
    no2i = 0.

    ! Read lake water quality data
    do
      read (106, 1000, iostat=eof) titldum
      if (eof < 0) exit
      read (106, 1000, iostat=eof) titldum
      if (eof < 0) exit
      read (106, *, iostat=eof) topology_data%ires1(indices_data%i)
      if (eof < 0) exit
      read (106, *, iostat=eof) topology_data%ires2(indices_data%i)
      if (eof < 0) exit
      read (106, *, iostat=eof) phosphorus_data%psetlr(1, indices_data%i)
      if (eof < 0) exit
      read (106, *, iostat=eof) phosphorus_data%psetlr(2, indices_data%i)
      if (eof < 0) exit
      read (106, *, iostat=eof) nitrogen_data%nsetlr(1, indices_data%i)
      if (eof < 0) exit
      read (106, *, iostat=eof) nitrogen_data%nsetlr(2, indices_data%i)
      if (eof < 0) exit
      read (106, *, iostat=eof) water_quality_data%chlar(indices_data%i)
      if (eof < 0) exit
      read (106, *, iostat=eof) water_quality_data%seccir(indices_data%i)
      if (eof < 0) exit
      read (106, *, iostat=eof) orgpi
      if (eof < 0) exit
      read (106, *, iostat=eof) solpi
      if (eof < 0) exit
      read (106, *, iostat=eof) orgni
      if (eof < 0) exit
      read (106, *, iostat=eof) no3i
      if (eof < 0) exit
      read (106, *, iostat=eof) nh3i
      if (eof < 0) exit
      read (106, *, iostat=eof) no2i
      if (eof < 0) exit
      read (106, 1000, iostat=eof) titldum
      if (eof < 0) exit
      read (106, *, iostat=eof) pesticide_data%lkpst_conc(indices_data%i)
      if (eof < 0) exit
      read (106, *, iostat=eof) pesticide_data%lkpst_rea(indices_data%i)
      if (eof < 0) exit
      read (106, *, iostat=eof) pesticide_data%lkpst_vol(indices_data%i)
      if (eof < 0) exit
      read (106, *, iostat=eof) pesticide_data%lkpst_koc(indices_data%i)
      if (eof < 0) exit
      read (106, *, iostat=eof) pesticide_data%lkpst_stl(indices_data%i)
      if (eof < 0) exit
      read (106, *, iostat=eof) pesticide_data%lkpst_rsp(indices_data%i)
      if (eof < 0) exit
      read (106, *, iostat=eof) pesticide_data%lkpst_mix(indices_data%i)
      if (eof < 0) exit
      read (106, *, iostat=eof) pesticide_data%lkspst_conc(indices_data%i)
      if (eof < 0) exit
      read (106, *, iostat=eof) pesticide_data%lkspst_rea(indices_data%i)
      if (eof < 0) exit
      read (106, *, iostat=eof) pesticide_data%lkspst_bry(indices_data%i)
      if (eof < 0) exit
      read (106, *, iostat=eof) pesticide_data%lkspst_act(indices_data%i)
      if (eof < 0) exit
      read (106, *, iostat=eof) nitrogen_data%theta_n(indices_data%i)
      if (eof < 0) exit
      read (106, *, iostat=eof) phosphorus_data%theta_p(indices_data%i)
      if (eof < 0) exit
      read (106, *, iostat=eof) nitrogen_data%con_nirr(indices_data%i)
      if (eof < 0) exit
      read (106, *, iostat=eof) phosphorus_data%con_pirr(indices_data%i)
      if (eof < 0) exit
      exit
    end do

    ! Convert units
    phosphorus_data%psetlr(1, indices_data%i) = phosphorus_data%psetlr(1, indices_data%i) / 365.  ! M/yr -> m/day
    phosphorus_data%psetlr(2, indices_data%i) = phosphorus_data%psetlr(2, indices_data%i) / 365.
    nitrogen_data%nsetlr(1, indices_data%i) = nitrogen_data%nsetlr(1, indices_data%i) / 365.
    nitrogen_data%nsetlr(2, indices_data%i) = nitrogen_data%nsetlr(2, indices_data%i) / 365.
    ! Set initial n and p concentrations --> (ppm) * (m^3) / 1000 = kg
    phosphorus_data%res_solp(indices_data%i) = solpi * water_state_data%res_vol(indices_data%i) / 1000.
    phosphorus_data%res_orgp(indices_data%i) = orgpi * water_state_data%res_vol(indices_data%i) / 1000.
    nitrogen_data%res_no3(indices_data%i) = no3i  * water_state_data%res_vol(indices_data%i) / 1000.
    nitrogen_data%res_no2(indices_data%i) = no2i  * water_state_data%res_vol(indices_data%i) / 1000.
    nitrogen_data%res_nh3(indices_data%i) = nh3i  * water_state_data%res_vol(indices_data%i) / 1000.
    nitrogen_data%res_orgn(indices_data%i) = orgni * water_state_data%res_vol(indices_data%i) / 1000.

    ! Lake pesticide mass
    pesticide_data%lkpst_mass(indices_data%i) = pesticide_data%lkpst_conc(indices_data%i) * water_state_data%res_vol(indices_data%i)
    lkarea = hydrology_data%br1(indices_data%i) * water_state_data%res_vol(indices_data%i) ** hydrology_data%br2(indices_data%i)
    pesticide_data%lkspst_mass(indices_data%i) = pesticide_data%lkspst_conc(indices_data%i) * pesticide_data%lkspst_act(indices_data%i) * lkarea * 10000.

    close (106)

    return
    1000 format (a80)
  end subroutine readlwq
end module swat_readlwq_kernel
