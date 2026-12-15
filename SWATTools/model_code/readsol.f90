module swat_readsol_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_estimate_ksat_kernel, only: estimate_ksat
  use swat_layersplit_kernel, only: layersplit
  use parm, only: carbon_data, control_data, indices_data, input_data, nitrogen_data, &
    & phosphorus_data, plant_data, salinity_data, sediment_data, septic_data, soil_data, &
    & topology_data
  implicit none
  private
  public :: readsol
contains

  subroutine readsol

    !> @brief This subroutine reads data from the HRU/subbasin soil properties file
    !!
    !! @details
    !! (.sol). This file contains data related to soil physical properties and
    !! General chemical properties.
    !! @param[in] indices_data%ihru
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
    !! @param[out] soil_data%sol_rock(:,:)
    !!     percent of rock fragments in soil layer (units: %)
    !! @param[out] soil_data%sol_silt(:,:)
    !!     percent silt content in soil material (units: %)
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
    !! - soil_data%sol_sand(:,:): percent sand content of soil material (units: %)
    !! - salinity_data%sol_ec(:): electrical conductivity of soil layer (units: dS/m)
    !! - titldum: title line/skipped line in .sol file (units: NA)
    !! - xx: variable to hold value
    !! - yy: variable to hold value
    !! @par Called routines
    !! - Exp, abs
    !!

    ! Local variables
    integer(int64) :: nota
    real(real64) :: a, b, c, d, dep_prev

    character (len=80) :: titldum
    integer(int64) :: j, nly, eof  ! Claire: jj, n, and flag are not used 12/02/09
    real(real64) :: plt_zmx  ! Claire, xx and yy are not used 12/2/09
    real(real64) :: dep_new

    ! Initialize local variables
    nly = 0
    plt_zmx = 0.

    read (107, 5500) titldum
    read (107, 5100) input_data%snam(indices_data%ihru)
    read (107, 5200) soil_data%hydgrp(indices_data%ihru)
    read (107, 5300) soil_data%sol_zmx(indices_data%ihru)
    read (107, 5400) nitrogen_data%anion_excl(indices_data%ihru)
    read (107, 5600) soil_data%sol_crk(indices_data%ihru)
    read (107, 5500) titldum
    read (107, 5000) (soil_data%sol_z(j, indices_data%ihru), j = 1, topology_data%mlyr)

    ! Calculate number of soil layers in HRU soil series
    dep_prev = 0.
    do j = 1, topology_data%mlyr
      if (soil_data%sol_z(j, indices_data%ihru) <= dep_prev) then
        soil_data%sol_nly(indices_data%ihru) = j - 1
        exit
      else
        dep_prev = soil_data%sol_z(j, indices_data%ihru)
      end if
    end do
    if (soil_data%sol_nly(indices_data%ihru) == 0) soil_data%sol_nly(indices_data%ihru) = 10
    nly = soil_data%sol_nly(indices_data%ihru)

    eof = 0
    do
      read (107, 5000) (soil_data%sol_bd(j, indices_data%ihru), j = 1, nly)
      read (107, 5000) (soil_data%sol_awc(j, indices_data%ihru), j = 1, nly)
      read (107, 5000) (soil_data%sol_k(j, indices_data%ihru), j = 1, nly)
      read (107, 5000) (carbon_data%sol_cbn(j, indices_data%ihru), j = 1, nly)
      read (107, 5000) (soil_data%sol_clay(j, indices_data%ihru), j = 1, nly)
      read (107, 5000) (soil_data%sol_silt(j, indices_data%ihru), j = 1, nly)
      read (107, 5000) (soil_data%sol_sand(j, indices_data%ihru), j = 1, nly)

      read (107, 5000) (soil_data%sol_rock(j, indices_data%ihru), j = 1, nly)
      read (107, 5000) soil_data%sol_alb(indices_data%ihru)
      read (107, 5000) sediment_data%usle_k(indices_data%ihru)
      ! Change double subscripted sol_ec statement 1/27/09 when making septic changes
      read (107, 5000, iostat=eof) (salinity_data%sol_ec(j, indices_data%ihru), j = 1, nly)
      if (eof < 0) exit
      ! Change double subscripted sol_ec statement 1/27/09 when making septic changes

      ! MJW added rev 490
      ! PH-H20
      read (107, 5000, iostat=eof) (phosphorus_data%sol_ph(j, indices_data%ihru), j = 1, nly)
      if (eof < 0) exit

      ! CaCo3 content (%)
      read (107, 5000, iostat=eof) (phosphorus_data%sol_cal(j, indices_data%ihru), j = 1, nly)
      if (eof < 0) exit

      exit
    end do

    ! Armen January 2009
    do j=1, nly
      if (soil_data%sol_rock(j, indices_data%ihru) > 98.0) soil_data%sol_rock(j, indices_data%ihru) = 98.0
      if (soil_data%sol_awc(j, indices_data%ihru) <= .01) soil_data%sol_awc(j, indices_data%ihru) = .01
      if (soil_data%sol_awc(j, indices_data%ihru) >= .80) soil_data%sol_awc(j, indices_data%ihru) = .80
      if (carbon_data%sol_cbn(j, indices_data%ihru) < 1.e-6) carbon_data%sol_cbn(j, indices_data%ihru) = .10
      carbon_data%sol_n(j, indices_data%ihru) = carbon_data%sol_cbn(j, indices_data%ihru) / 11.0
    end do
    ! Armen January 2009 end

    ! Add 10mm layer at surface of soil
    if (soil_data%sol_z(1, indices_data%ihru) > 10.1) then
      soil_data%sol_nly(indices_data%ihru) = soil_data%sol_nly(indices_data%ihru) + 1
      nly = nly + 1
      do j = nly, 2, -1
        soil_data%sol_z(j, indices_data%ihru) = soil_data%sol_z(j-1, indices_data%ihru)
        soil_data%sol_bd(j, indices_data%ihru) = soil_data%sol_bd(j-1, indices_data%ihru)
        soil_data%sol_awc(j, indices_data%ihru) = soil_data%sol_awc(j-1, indices_data%ihru)
        soil_data%sol_k(j, indices_data%ihru) = soil_data%sol_k(j-1, indices_data%ihru)
        carbon_data%sol_cbn(j, indices_data%ihru) = carbon_data%sol_cbn(j-1, indices_data%ihru)
        ! Armen January 2009
        carbon_data%sol_n(j, indices_data%ihru) = carbon_data%sol_n(j-1, indices_data%ihru)
        soil_data%sol_rock(j, indices_data%ihru) = soil_data%sol_rock(j-1, indices_data%ihru)  ! Armen 13 Jan 2008
        soil_data%sol_clay(j, indices_data%ihru) = soil_data%sol_clay(j-1, indices_data%ihru)
        soil_data%sol_sand(j, indices_data%ihru) = soil_data%sol_sand(j-1, indices_data%ihru)  ! Claire 2 Dec 2009
        soil_data%sol_silt(j, indices_data%ihru) = soil_data%sol_silt(j-1, indices_data%ihru)  ! Claire 2 Dec 2009
        phosphorus_data%sol_ph(j, indices_data%ihru) = phosphorus_data%sol_ph(j-1, indices_data%ihru)  ! Mjw rev 490
        phosphorus_data%sol_cal(j, indices_data%ihru) = phosphorus_data%sol_cal(j-1, indices_data%ihru)  ! Mjw rev 490
        ! Armen January 2009 end
        ! Change below double subscripted sol_ec statement 1/27/09 when making septic changes
        salinity_data%sol_ec(j, indices_data%ihru) = salinity_data%sol_ec(j-1, indices_data%ihru)
        ! Change below double subscripted sol_ec statement 1/27/09 when making septic changes
        nitrogen_data%sol_no3(j, indices_data%ihru) = nitrogen_data%sol_no3(j-1, indices_data%ihru)
        nitrogen_data%sol_orgn(j, indices_data%ihru) = nitrogen_data%sol_orgn(j-1, indices_data%ihru)
        phosphorus_data%sol_orgp(j, indices_data%ihru) = phosphorus_data%sol_orgp(j-1, indices_data%ihru)
        phosphorus_data%sol_solp(j, indices_data%ihru) = phosphorus_data%sol_solp(j-1, indices_data%ihru)
      end do
      soil_data%sol_z(1, indices_data%ihru) = 10.
    end if

    if (control_data%isproj == 2) then
      call estimate_ksat(soil_data%sol_clay(j, indices_data%ihru), soil_data%sol_k(j, indices_data%ihru))  ! NK June 28, 2006
    end if

    ! Compare maximum rooting depth in soil to maximum rooting depth of
    ! Plant
    ! Soil_data%sol_zmx(ihru) = Min(sol_zmx(ihru),plt_zmx)
    ! If one value is missing it will set to the one available
    ! Soil_data%sol_zmx(ihru) = Max(sol_zmx(ihru),plt_zmx)

    ! Create a layer boundary at maximum rooting depth (sol_zmx)

    ! Create a bizone layer in septic HRUs
    if (septic_data%isep_opt(indices_data%ihru) /= 0) then
      if (septic_data%bz_z(indices_data%ihru)+septic_data%bz_thk(indices_data%ihru) > soil_data%sol_z(nly, indices_data%ihru)) then
        if (soil_data%sol_z(nly, indices_data%ihru)>septic_data%bz_thk(indices_data%ihru)+10.) then  ! Min. soil thickness for biozone layer (10mm top+biozone layer thickness)
          septic_data%bz_z(indices_data%ihru) = soil_data%sol_z(nly, indices_data%ihru) - septic_data%bz_thk(indices_data%ihru)
        else
          septic_data%bz_z(indices_data%ihru) = soil_data%sol_z(nly, indices_data%ihru)
          soil_data%sol_z(nly, indices_data%ihru) = soil_data%sol_z(nly, indices_data%ihru) + septic_data%bz_thk(indices_data%ihru)
        end if
      end if
      if (septic_data%bz_z(indices_data%ihru) > 0.) then
        call layersplit (septic_data%bz_z(indices_data%ihru))
        dep_new = septic_data%bz_z(indices_data%ihru) + septic_data%bz_thk(indices_data%ihru)
        call layersplit (dep_new)
        septic_data%i_sep(indices_data%ihru) = septic_data%iseptic
      end if
    end if

    nly = soil_data%sol_nly(indices_data%ihru)

    ! Set default values/initialize variables
    if (soil_data%sol_alb(indices_data%ihru) < 0.1) soil_data%sol_alb(indices_data%ihru) = 0.1
    if (nitrogen_data%anion_excl(indices_data%ihru) <= 1.e-6) nitrogen_data%anion_excl(indices_data%ihru) = nitrogen_data%anion_excl_bsn
    if (nitrogen_data%anion_excl(indices_data%ihru) >= 1.) nitrogen_data%anion_excl(indices_data%ihru) = 0.99
    if (plant_data%rsdin(indices_data%ihru) > 0.) plant_data%sol_rsd(1, indices_data%ihru) = plant_data%rsdin(indices_data%ihru)
    do j = 1, nly
      a = 50.0
      b = 20.0
      c = 5.0
      d = 2.0
      nota = 10
      if (soil_data%sol_k(j, indices_data%ihru) <= 0.0) then
        if (soil_data%hydgrp(indices_data%ihru) == "A") then
          soil_data%sol_k(j, indices_data%ihru) = a
        else
          if (soil_data%hydgrp(indices_data%ihru) == "B") then
            soil_data%sol_k(j, indices_data%ihru) = b
          else
            if (soil_data%hydgrp(indices_data%ihru) == "C") then
              soil_data%sol_k(j, indices_data%ihru) = c
            else
              if (soil_data%hydgrp(indices_data%ihru) == "D") then
                soil_data%sol_k(j, indices_data%ihru) = d  ! Claire 12/2/09
              else
                soil_data%sol_k(j, indices_data%ihru) = nota
              end if
            end if
          end if
        end if
      end if
      if (soil_data%sol_bd(j, indices_data%ihru) <= 1.e-6) soil_data%sol_bd(j, indices_data%ihru) = 1.3
      if (soil_data%sol_bd(j, indices_data%ihru) > 2.) soil_data%sol_bd(j, indices_data%ihru) = 2.0
      if (soil_data%sol_awc(j, indices_data%ihru) <= 0.) soil_data%sol_awc(j, indices_data%ihru) = .005
      ! Defaults for ph and calcium mjw average of 20,000 SSURGO soils mjw rev 490
      if (phosphorus_data%sol_cal(j, indices_data%ihru)<= 1.e-6) phosphorus_data%sol_cal(j, indices_data%ihru) = 2.8
      if (phosphorus_data%sol_ph(j, indices_data%ihru)<= 1.e-6) phosphorus_data%sol_ph(j, indices_data%ihru) = 6.5
    end do

    close (107)
    return
    5000 format (27x, 15f12.2)
    5100 format (12x, a16)
    5200 format (24x, a1)
    5300 format (28x, f12.2)
    5400 format (51x, f5.3)
    5500 format (a80)
    5600 format (33x, f5.3)
  end subroutine readsol
end module swat_readsol_kernel
