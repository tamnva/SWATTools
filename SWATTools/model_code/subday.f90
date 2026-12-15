module swat_subday_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_icl_kernel, only: icl
  use parm, only: control_data, indices_data, nitrogen_data, output_data, phosphorus_data, &
    & sediment_data, topology_data, water_flux_data, water_quality_data, water_state_data, &
    & weather_data
  implicit none
  private
  public :: subday
contains

  subroutine subday

    !> @brief This subroutine writes daily subbasin output to the output.sub file
    !!
    !! @param[in] topology_data%da_ha
    !!     area of watershed in hectares (units: ha)
    !! @param[in] control_data%iida
    !!     current day of simulation (units: julian date)
    !! @param[in] output_data%ipdvab(:)
    !!     output variable codes for output.sub file
    !! @param[in] output_data%itotb
    !!     number of output variables printed (output.sub)
    !! @param[in] topology_data%msubo
    !!     max number of variables in output.sub file
    !! @param[in] water_flux_data%sub_etday(:)
    !!     actual evapotranspiration on day in subbasin (units: mm H2O)
    !! @param[in] topology_data%sub_fr(:)
    !!     fraction of watershed area in subbasin
    !! @param[in] water_flux_data%sub_gwq(:)
    !!     groundwater flow on day in subbasin (units: mm H2O)
    !! @param[in] topology_data%sub_km(:)
    !!     area of subbasin in square kilometers (units: km^2)
    !! @param[in] nitrogen_data%sub_no3(:)
    !!     NO3-N in surface runoff on day in subbasin (units: kg N/ha)
    !! @param[in] weather_data%sub_pet(:)
    !!     potential evapotranspiration for day in subbasin (units: mm H2O)
    !! @param[in] water_flux_data%sub_qd(:)
    !!     surface runoff loading to main channel on day in subbasin (units: mm H2O)
    !! @param[in] sediment_data%sub_sedpa(:)
    !!     amount of active mineral P attached to sediment removed in surface runoff on day in
    !!     subbasin (units: kg P/ha)
    !! @param[in] sediment_data%sub_sedps(:)
    !!     amount of stable mineral P attached to sediment removed in surface runoff on day in
    !!     subbasin (units: kg P/ha)
    !! @param[in] sediment_data%sub_sedy(:)
    !!     sediment yield for the day in subbasin (units: metric tons)
    !! @param[in] water_flux_data%sub_sep(:)
    !!     seepage from bottom of soil profile on day in subbasin (units: mm H2O)
    !! @param[in] water_state_data%sub_snom(:)
    !!     snow melt on day in subbasin (units: mm H2O)
    !! @param[in] phosphorus_data%sub_solp(:)
    !!     soluble P in surface runoff on day in subbasin (units: kg P/ha)
    !! @param[in] water_flux_data%sub_subp(:)
    !!     precipitation for day in subbasin (units: mm H2O)
    !! @param[in] water_state_data%sub_sw(:)
    !!     water in soil profile in subbasin (units: mm H2O)
    !! @param[in] water_flux_data%sub_wyld(:)
    !!     water yield on day in subbasin (units: mm H2O)
    !! @param[in] nitrogen_data%sub_yorgn(:)
    !!     organic N in surface runoff on day in subbasin (units: kg N/ha)
    !! @param[in] phosphorus_data%sub_yorgp(:)
    !!     organic P in surface runoff on day in subbasin (units: kg P/ha)
    !! @param[in] topology_data%subgis(:)
    !!     GIS code printed to output files(output.sub)
    !! @par Local definitions
    !! - ii: counter
    !! - pdvab(:): array to hold subbasin output values (units: varies)
    !! - pdvb(:): array of user selected subbasin output values (units: varies)
    !! - sb: subbasin number
    !! - sub_ha: area of subbasin in hectares (units: ha)
    !!


    ! Local variables
    integer(int64) :: sb, ii
    real(real64) :: sub_ha
    real(real64), dimension (topology_data%msubo) :: pdvab, pdvb

    sb = 0
    sb = topology_data%hru_sub(indices_data%ihru)

    sub_ha = 0.
    sub_ha = topology_data%da_ha * topology_data%sub_fr(sb)

    pdvab = 0.
    pdvb = 0.

    pdvab(1) = water_flux_data%sub_subp(sb)
    pdvab(2) = water_state_data%sub_snom(sb)
    pdvab(3) = weather_data%sub_pet(sb)
    pdvab(4) = water_flux_data%sub_etday(sb)
    pdvab(5) = water_state_data%sub_sw(sb)
    pdvab(6) = water_flux_data%sub_sep(sb)
    pdvab(7) = water_flux_data%sub_qd(sb)
    pdvab(8) = water_flux_data%sub_gwq(sb)
    pdvab(9) = water_flux_data%sub_wyld(sb)
    pdvab(10) = sediment_data%sub_sedy(sb)/ sub_ha
    pdvab(11) = nitrogen_data%sub_yorgn(sb)
    pdvab(12) = phosphorus_data%sub_yorgp(sb)
    pdvab(13) = nitrogen_data%sub_no3(sb)
    pdvab(14) = phosphorus_data%sub_solp(sb)
    pdvab(15) = sediment_data%sub_sedpa(sb) + sediment_data%sub_sedps(sb)
    pdvab(16) = water_flux_data%sub_latq(sb)
    pdvab(17) = nitrogen_data%sub_latno3(sb)
    pdvab(18) = nitrogen_data%sub_gwno3(sb)
    pdvab(19) = water_quality_data%sub_chl(sb) / sub_ha
    pdvab(20) = water_quality_data%sub_cbod(sb) / sub_ha
    pdvab(21) = water_quality_data%sub_dox(sb) / sub_ha
    pdvab(22) = nitrogen_data%sub_tileno3(sb)  ! Tileno3
    pdvab(23) = water_flux_data%sub_tileq(sb)  ! Tile flow  jane f.
    pdvab(24) = water_flux_data%sub_vaptile(sb)  ! Phos due to crack flow

    if (output_data%ipdvab(1) > 0) then
      do ii = 1, output_data%itotb
        pdvb(ii) = pdvab(output_data%ipdvab(ii))
      end do
      if (control_data%icalen == 0) write(31, 1000)sb, topology_data%subgis(sb), control_data%iida, topology_data%sub_km(sb), &
        (pdvb(ii), ii = 1, output_data%itotb)
      if (control_data%icalen == 1) write(31, 1001)sb, topology_data%subgis(sb), indices_data%i_mo, icl(control_data%iida), &
        control_data%iyr, topology_data%sub_km(sb), (pdvb(ii), ii = 1, output_data%itotb)

      ! Added for binary files 3/25/09 gsm line below and write (66666
      if (output_data%ia_b == 1) then
        write (66666) sb, topology_data%subgis(sb), control_data%iida, topology_data%sub_km(sb), &
          (pdvb(ii), ii = 1, output_data%itotb)
      end if
    else
      if (control_data%icalen == 0)write(31, 1000) sb, topology_data%subgis(sb), control_data%iida, topology_data%sub_km(sb), &
        (pdvab(ii), ii = 1, topology_data%msubo)
      if (control_data%icalen == 1)write(31, 1001) sb, topology_data%subgis(sb), indices_data%i_mo, icl(control_data%iida), &
        control_data%iyr, topology_data%sub_km(sb), (pdvab(ii), ii = 1, topology_data%msubo)
      ! Added for binary files 3/25/09 gsm line below and write (6666
      if (output_data%ia_b == 1) then
        write(66666) sb, topology_data%subgis(sb), control_data%iida, topology_data%sub_km(sb), &
          (pdvab(ii), ii = 1, topology_data%msubo)
      end if

    end if

    ! Output solar, windspeed, relative humidity to new output file (daily only)
    if (control_data%iprp == 2) then
      write (2222, 2000) sb, topology_data%subgis(sb), control_data%iida, control_data%iyr, topology_data%sub_km(sb), weather_data%hru_ra(sb), weather_data%u10(sb), weather_data%rhd(sb)
    end if

    return

    1000 format ('BIGSUB', i5, 1x, i8, 1x, i4, e10.5, 18e10.3, 1x, e10.5, 5e10.3)
    1001 format('BIGSUB', i5, 1x, i8, 1x, i2, 1x, i2, 1x, i4, 1x, e10.5, 18e10.3, 1x, &
      e10.5, 5e10.3)
    2000 format (i5, 1x, i8, 1x, i4, 5x, i4, 5x, e10.5, 5x, 3f8.2)
  end subroutine subday
end module swat_subday_kernel
