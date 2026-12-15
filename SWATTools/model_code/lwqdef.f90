module swat_lwqdef_kernel
  use parm, only: indices_data, nitrogen_data, pesticide_data, phosphorus_data, water_quality_data
  implicit none
  private
  public :: lwqdef
contains

  subroutine lwqdef

    !> @brief This subroutine assigns default values for the lake water quality
    !!
    !! @details
    !! (.lwq) when the lake water quality file does not exists
    !! @param[in] indices_data%i
    !!     reservoir number
    !! @param[out] water_quality_data%chlar(:)
    !!     chlorophyll-a production coefficient for reservoir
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
    !! @param[out] water_quality_data%seccir(:)
    !!     water clarity coefficient for reservoir
    !!


    ! Set default values for parameters
    if (water_quality_data%chlar(indices_data%i) <= 1.e-6) water_quality_data%chlar(indices_data%i) = 1.
    if (water_quality_data%seccir(indices_data%i) <= 1.e-6) water_quality_data%seccir(indices_data%i) = 1.
    if (pesticide_data%lkpst_conc(indices_data%i) <= 1.e-6) pesticide_data%lkpst_conc(indices_data%i) = 0.
    if (pesticide_data%lkpst_rea(indices_data%i) <= 1.e-6) pesticide_data%lkpst_rea(indices_data%i) = 0.007
    if (pesticide_data%lkpst_vol(indices_data%i) <= 1.e-6) pesticide_data%lkpst_vol(indices_data%i) = 0.01
    if (pesticide_data%lkpst_koc(indices_data%i) <= 1.e-6) pesticide_data%lkpst_koc(indices_data%i) = 0.
    if (pesticide_data%lkpst_stl(indices_data%i) <= 1.e-6) pesticide_data%lkpst_stl(indices_data%i) = 1.
    if (pesticide_data%lkpst_rsp(indices_data%i) <= 1.e-6) pesticide_data%lkpst_rsp(indices_data%i) = 0.002
    if (pesticide_data%lkpst_mix(indices_data%i) <= 1.e-6) pesticide_data%lkpst_mix(indices_data%i) = 0.001
    if (pesticide_data%lkspst_conc(indices_data%i) <= 1.e-6) pesticide_data%lkspst_conc(indices_data%i) = 0.
    if (pesticide_data%lkspst_rea(indices_data%i) <= 1.e-6) pesticide_data%lkspst_rea(indices_data%i) = 0.05
    if (pesticide_data%lkspst_bry(indices_data%i) <= 1.e-6) pesticide_data%lkspst_bry(indices_data%i) = 0.002
    if (pesticide_data%lkspst_act(indices_data%i) <= 1.e-6) pesticide_data%lkspst_act(indices_data%i) = 0.030
    if (nitrogen_data%theta_n(indices_data%i) <= 0.) nitrogen_data%theta_n(indices_data%i) = 1.08
    if (phosphorus_data%theta_p(indices_data%i) <= 0.) phosphorus_data%theta_p(indices_data%i) = 1.08
    if (nitrogen_data%con_nirr(indices_data%i) <= 0.) nitrogen_data%con_nirr(indices_data%i) = 0.0
    if (phosphorus_data%con_pirr(indices_data%i) <= 0.) phosphorus_data%con_pirr(indices_data%i) = 0.0

    return
  end subroutine lwqdef
end module swat_lwqdef_kernel
