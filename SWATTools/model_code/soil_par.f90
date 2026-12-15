module swat_soil_par_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: carbon_data, indices_data, nitrogen_data, phosphorus_data, plant_data, soil_data
  implicit none
  private
  public :: soil_par
contains

  subroutine soil_par

    !> @brief This subroutine reads data from the HRU/subbasin soil properties file
    !!
    !! @details
    !! (.sol). This file contains data related to soil physical properties and
    !! General chemical properties.
    !! @param[in] indices_data%i
    !!     HRU number
    !! @param[in] topology_data%mlyr
    !!     maximum number of soil layers
    !! @param[in] plant_data%idplt(:)
    !!     land cover/crop identification code for first crop grown in HRU (the only crop if there
    !!     is no rotation)
    !! @param[in] plant_data%rdmx(:)
    !!     maximum root depth of plant (units: m)
    !! @param[in] plant_data%rsdin(:)
    !!     initial residue cover (units: kg/ha)
    !! @param[in,out] nitrogen_data%sol_no3(:,:)
    !!     concentration of nitrate in soil layer (units: mg N/kg)
    !! @param[in,out] nitrogen_data%sol_orgn(1,:)
    !!     organic N concentration in top soil layer (units: mg N/kg soil)
    !! @param[in,out] phosphorus_data%sol_orgp(1,:)
    !!     organic P concentration in top soil layer (units: mg P/kg soil)
    !! @param[in,out] phosphorus_data%sol_solp(1,:)
    !!     soluble P concentration in top soil layer (units: mg P/kg soil)
    !! @param[out] nitrogen_data%anion_excl(:)
    !!     fraction of porosity from which anions are excluded
    !! @param[out] soil_data%sol_clay(:,:)
    !!     percent clay content in soil material (units: %)
    !! @param[out] input_data%snam(:)
    !!     soil series name (units: NA)
    !! @param[out] soil_data%sol_alb(:)
    !!     albedo when soil is moist
    !! @param[out] soil_data%sol_awc(:,:)
    !!     available water capacity of soil layer (units: mm H20/mm soil)
    !! @param[out] soil_data%sol_bd(:,:)
    !!     bulk density of the soil (units: Mg/m**3)
    !! @param[out] carbon_data%sol_cbn(:,:)
    !!     percent organic carbon in soil layer (units: %)
    !! @param[out] soil_data%sol_crk(:)
    !!     crack volume potential of soil
    !! @param[out] soil_data%sol_k(:,:)
    !!     saturated hydraulic conductivity of soil layer (units: mm/hr)
    !! @param[out] soil_data%sol_nly(:)
    !!     number of soil layers
    !! @param[out] plant_data%sol_rsd(:,:)
    !!     amount of organic matter in the soil layer classified as residue (units: kg/ha)
    !! @param[out] phosphorus_data%sol_stap(:,:)
    !!     amount of phosphorus in the soil layer stored in the stable mineral phosphorus pool
    !!     (units: kg P/ha)
    !! @param[out] soil_data%sol_z(:,:)
    !!     depth to bottom of soil layer (units: mm)
    !! @param[out] soil_data%sol_zmx(:)
    !!     maximum rooting depth (units: mm)
    !! @param[out] sediment_data%usle_k(:)
    !!     USLE equation soil erodibility (K) factor
    !! @par Local definitions
    !! - flag: flag to exit do loop
    !! - j: counter
    !! - jj: dummy variable to hold value
    !! - n: counter
    !! - nly: number of soil layers
    !! - plt_zmx: rooting depth of plant (units: mm)
    !! - sand: percent sand content of soil material (units: %)
    !! - titldum: title line/skipped line in .sol file (units: NA)
    !! - xx: variable to hold value
    !! - yy: variable to hold value
    !! @par Called routines
    !! - Exp, abs
    !!


    ! Local variables
    integer(int64) :: j, nly, n, jj, flag
    real(real64) :: xx, plt_zmx, yy

    nly=soil_data%sol_nly(indices_data%i)
    ! Add 10mm layer at surface of soil
    if (soil_data%sol_z(1, indices_data%i) > 10.1) then
      soil_data%sol_nly(indices_data%i) = soil_data%sol_nly(indices_data%i) + 1
      nly = nly + 1
      do j = nly, 2, -1
        soil_data%sol_z(j, indices_data%i) = soil_data%sol_z(j-1, indices_data%i)
        soil_data%sol_bd(j, indices_data%i) = soil_data%sol_bd(j-1, indices_data%i)
        soil_data%sol_awc(j, indices_data%i) = soil_data%sol_awc(j-1, indices_data%i)
        soil_data%sol_k(j, indices_data%i) = soil_data%sol_k(j-1, indices_data%i)
        carbon_data%sol_cbn(j, indices_data%i) = carbon_data%sol_cbn(j-1, indices_data%i)
        soil_data%sol_clay(j, indices_data%i) = soil_data%sol_clay(j-1, indices_data%i)
        nitrogen_data%sol_no3(j, indices_data%i) = nitrogen_data%sol_no3(j-1, indices_data%i)
        nitrogen_data%sol_orgn(j, indices_data%i) = nitrogen_data%sol_orgn(j-1, indices_data%i)
        phosphorus_data%sol_orgp(j, indices_data%i) = phosphorus_data%sol_orgp(j-1, indices_data%i)
        phosphorus_data%sol_solp(j, indices_data%i) = phosphorus_data%sol_solp(j-1, indices_data%i)
      end do
      soil_data%sol_z(1, indices_data%i) = 10.
    end if

    ! Compare maximum rooting depth in soil to maximum rooting depth of
    ! Plant
    if (soil_data%sol_zmx(indices_data%i) <= 0.001) soil_data%sol_zmx(indices_data%i) = soil_data%sol_z(nly, indices_data%i)
    plt_zmx = 1000. * plant_data%rdmx(plant_data%idplt(indices_data%i))
    if (soil_data%sol_zmx(indices_data%i) > 1. .and. plt_zmx > 1.) then
      soil_data%sol_zmx(indices_data%i) = min(soil_data%sol_zmx(indices_data%i), plt_zmx)
    else
      ! If one value is missing it will set to the one available
      soil_data%sol_zmx(indices_data%i) = max(soil_data%sol_zmx(indices_data%i), plt_zmx)
    end if

    ! Create a layer boundary at maximum rooting depth (sol_zmx)
    if (soil_data%sol_zmx(indices_data%i) > 0.001) then
      flag = 0
      do j = 1, nly - 1
        xx = 0.
        yy = 0.
        xx = abs(soil_data%sol_zmx(indices_data%i)-soil_data%sol_z(j, indices_data%i))
        yy = abs(soil_data%sol_zmx(indices_data%i)-soil_data%sol_z(j+1, indices_data%i))
        ! If values are within 51 mm of one another, reset boundary
        if (xx < 51. .and. yy > 51.) then
          soil_data%sol_z(j, indices_data%i) = soil_data%sol_zmx(indices_data%i)
          exit
        end if

        ! Set a soil layer at sol_zmx and adjust all lower layers
        if (soil_data%sol_z(j, indices_data%i) > soil_data%sol_zmx(indices_data%i)) then
          flag = 1
          soil_data%sol_nly(indices_data%i) = soil_data%sol_nly(indices_data%i) + 1
          nly = nly + 1
          jj = j + 1
          do n = nly, jj, -1
            soil_data%sol_z(n, indices_data%i) = soil_data%sol_z(n-1, indices_data%i)
            soil_data%sol_bd(n, indices_data%i) = soil_data%sol_bd(n-1, indices_data%i)
            soil_data%sol_awc(n, indices_data%i) = soil_data%sol_awc(n-1, indices_data%i)
            soil_data%sol_k(n, indices_data%i) = soil_data%sol_k(n-1, indices_data%i)
            carbon_data%sol_cbn(n, indices_data%i) = carbon_data%sol_cbn(n-1, indices_data%i)
            soil_data%sol_clay(n, indices_data%i) = soil_data%sol_clay(n-1, indices_data%i)
            nitrogen_data%sol_no3(n, indices_data%i) = nitrogen_data%sol_no3(n-1, indices_data%i)
            nitrogen_data%sol_orgn(n, indices_data%i) = nitrogen_data%sol_orgn(n-1, indices_data%i)
            phosphorus_data%sol_orgp(n, indices_data%i) = phosphorus_data%sol_orgp(n-1, indices_data%i)
            phosphorus_data%sol_solp(n, indices_data%i) = phosphorus_data%sol_solp(n-1, indices_data%i)
          end do
          soil_data%sol_z(j, indices_data%i) = soil_data%sol_zmx(indices_data%i)
        end if
        if (flag == 1) exit
      end do
    end if

    ! Set default values/initialize variables
    if (soil_data%sol_alb(indices_data%i) < 0.1) soil_data%sol_alb(indices_data%i) = 0.1
    if (nitrogen_data%anion_excl(indices_data%i) <= 0.) nitrogen_data%anion_excl(indices_data%i) = 0.5
    if (nitrogen_data%anion_excl(indices_data%i) >= 1.) nitrogen_data%anion_excl(indices_data%i) = 0.99
    if (plant_data%rsdin(indices_data%i) > 0.) plant_data%sol_rsd(1, indices_data%i) = plant_data%rsdin(indices_data%i)
    do j = 1, nly
      if (soil_data%sol_bd(j, indices_data%i) <= 1.e-6) soil_data%sol_bd(j, indices_data%i) = 1.3
      if (soil_data%sol_bd(j, indices_data%i) > 2.) soil_data%sol_bd(j, indices_data%i) = 2.0
      if (soil_data%sol_awc(j, indices_data%i) <= 0.) soil_data%sol_awc(j, indices_data%i) = .005
    end do

    return
    5000 format (27x, 10f12.2)
    5100 format (12x, a16)
    5200 format (24x, a1)
    5300 format (28x, f12.2)
    5400 format (51x, f5.3)
    5500 format (a80)
    5600 format (33x, f5.3)
  end subroutine soil_par
end module swat_soil_par_kernel
