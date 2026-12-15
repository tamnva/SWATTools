module swat_subaa_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: output_data, topology_data, water_state_data
  implicit none
  private
  public :: subaa
contains

  subroutine subaa(years)

    !> @brief This subroutine writes average annual subbasin output to the output.sub file
    !!
    !! @param[in] output_data%ipdvab(:)
    !!     output variable codes for output.sub file
    !! @param[in] output_data%itotb
    !!     number of output variables printed (output.sub)
    !! @param[in] topology_data%msubo
    !!     max number of variables in output.sub file
    !! @param[in] topology_data%sub_km(:)
    !!     area of subbasin in square kilometers (units: km^2)
    !! @param[in] water_state_data%sub_sw(:)
    !!     water in soil profile in subbasin (units: mm H2O)
    !! @param[in] output_data%subaao(1,:)
    !!     precipitation in subbasin for simulation (units: mm H2O)
    !! @param[in] output_data%subaao(2,:)
    !!     snow melt in subbasin for simulation (units: mm H2O)
    !! @param[in] output_data%subaao(3,:)
    !!     surface runoff loading in subbasin for simulation (units: mm H2O)
    !! @param[in] output_data%subaao(4,:)
    !!     water yield from subbasin for simulation (units: mm H2O)
    !! @param[in] output_data%subaao(5,:)
    !!     potential evapotranspiration in subbasin for simulation (units: mm H2O)
    !! @param[in] output_data%subaao(6,:)
    !!     actual evapotranspiration in subbasin for simulation (units: mm H2O)
    !! @param[in] output_data%subaao(7,:)
    !!     sediment yield from subbasin for simulation (units: metric tons/ha)
    !! @param[in] output_data%subaao(8,:)
    !!     organic N loading from subbasin for simulation (units: kg N/ha)
    !! @param[in] output_data%subaao(9,:)
    !!     organic P loading from subbasin for simulation (units: kg P/ha)
    !! @param[in] output_data%subaao(10,:)
    !!     NO3 loading from surface runoff in subbasin for simulation (units: kg N/ha)
    !! @param[in] output_data%subaao(11,:)
    !!     soluble P loading from subbasin for simulation (units: kg P/ha)
    !! @param[in] output_data%subaao(12,:)
    !!     groundwater loading from subbasin for simulation (units: mm H2O)
    !! @param[in] output_data%subaao(13,:)
    !!     percolation out of soil profile in subbasin for simulation (units: mm H2O)
    !! @param[in] output_data%subaao(14,:)
    !!     loading to reach of mineral P attached to sediment from subbasin for simulation (units:
    !!     kg P/ha)
    !! @param[in] output_data%subaao(18,i)
    !!     groundwater***?
    !! @param[in] topology_data%subgis(:)
    !!     GIS code printed to output files(output.sub)
    !! @param[in] topology_data%subtot
    !!     number of subbasins in watershed
    !! @par Local definitions
    !! - ii: counter
    !! - pdvab(:): array to hold subbasin output values (units: varies)
    !! - pdvb(:): array of user selected subbasin output values (units: varies)
    !! - sb: subbasin number
    !! - years: length of simulation (units: years)
    !!


    ! Input variables
    real(real64), intent (in) :: years

    ! Local variables
    integer(int64) :: sb, ii
    real(real64), dimension (topology_data%msubo) :: pdvab, pdvb

    do sb = 1, topology_data%subtot

      pdvab = 0.
      pdvb = 0.

      pdvab(1) = output_data%subaao(1, sb)
      pdvab(2) = output_data%subaao(2, sb)
      pdvab(3) = output_data%subaao(5, sb)
      pdvab(4) = output_data%subaao(6, sb)
      pdvab(5) = water_state_data%sub_sw(sb)
      pdvab(6) = output_data%subaao(13, sb)
      pdvab(7) = output_data%subaao(3, sb)
      pdvab(8) = output_data%subaao(12, sb)
      pdvab(9) = output_data%subaao(4, sb)
      pdvab(10) = output_data%subaao(7, sb)
      pdvab(11) = output_data%subaao(8, sb)
      pdvab(12) = output_data%subaao(9, sb)
      pdvab(13) = output_data%subaao(10, sb)
      pdvab(14) = output_data%subaao(11, sb)
      pdvab(15) = output_data%subaao(14, sb)
      pdvab(16) = output_data%subaao(15, sb)
      pdvab(17) = output_data%subaao(16, sb)
      pdvab(18) = output_data%subaao(17, sb)
      ! Chl_a, cbodu and doxq were all written out in daily
      ! Output code.  not set up for monthly/yearly
      ! All values will be zero for all codes except daily
      ! Added for jennifer b.
      pdvab(19) = 0.0
      pdvab(20) = 0.0
      pdvab(21) = 0.0
      pdvab(22) = output_data%subaao(19, sb)  ! Tile_no3
      pdvab(23) = output_data%subaao(18, sb)  ! Qtile jane f.
      pdvab(24) = output_data%subaao(20, sb)  ! Phos due to crack flow jane f. (tvap)

      if (output_data%ipdvab(1) > 0) then
        do ii = 1, output_data%itotb
          pdvb(ii) = pdvab(output_data%ipdvab(ii))
        end do
        write (31, 1000) sb, topology_data%subgis(sb), years, topology_data%sub_km(sb), &
          (pdvb(ii), ii = 1, output_data%itotb)
      else
        write (31, 1000) sb, topology_data%subgis(sb), years, topology_data%sub_km(sb), &
          (pdvab(ii), ii = 1, topology_data%msubo)
      end if
    end do

    return
    1000 format('BIGSUB', i5, 1x, i8, 1x, f4.1, e10.5, 18f10.3, 1x, e10.5, 5e10.3)
  end subroutine subaa
end module swat_subaa_kernel
