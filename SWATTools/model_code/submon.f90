module swat_submon_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, output_data, topology_data, water_state_data
  implicit none
  private
  public :: submon
contains

  subroutine submon

    !> @brief This subroutine writes monthly subbasin output to the output.sub file
    !!
    !! @param[in] output_data%ipdvab(:)
    !!     output variable codes for output.sub file
    !! @param[in] output_data%itotb
    !!     number of output variables printed (output.sub)
    !! @param[in] topology_data%msubo
    !!     max number of variables in output.sub file
    !! @param[in] control_data%mo_chk
    !!     current month of simulation
    !! @param[in] topology_data%sub_km(:)
    !!     area of subbasin in square kilometers (units: km^2)
    !! @param[in] water_state_data%sub_sw(:)
    !!     water in soil profile in subbasin (units: mm H2O)
    !! @param[in] topology_data%subgis(:)
    !!     GIS code printed to output files(output.sub)
    !! @param[in] output_data%submono(1,:)
    !!     precipitation in subbasin for month (units: mm H2O)
    !! @param[in] output_data%submono(2,:)
    !!     snow melt in subbasin for month (units: mm H2O)
    !! @param[in] output_data%submono(3,:)
    !!     surface runoff loading in subbasin for month (units: mm H2O)
    !! @param[in] output_data%submono(4,:)
    !!     water yield from subbasin for month (units: mm H2O)
    !! @param[in] output_data%submono(5,:)
    !!     potential evapotranspiration in subbasin for month (units: mm H2O)
    !! @param[in] output_data%submono(6,:)
    !!     actual evapotranspiration in subbasin for month (units: mm H2O)
    !! @param[in] output_data%submono(7,:)
    !!     sediment yield from subbasin for month (units: metric tons/ha)
    !! @param[in] output_data%submono(8,:)
    !!     organic N loading from subbasin for month (units: kg N/ha)
    !! @param[in] output_data%submono(9,:)
    !!     organic P loading from subbasin for month (units: kg P/ha)
    !! @param[in] output_data%submono(10,:)
    !!     NO3 loading from surface runoff in subbasin for month (units: kg N/ha)
    !! @param[in] output_data%submono(11,:)
    !!     soluble P loading from subbasin for month (units: kg P/ha)
    !! @param[in] output_data%submono(12,:)
    !!     groundwater loading from subbasin for month (units: mm H2O)
    !! @param[in] output_data%submono(13,:)
    !!     percolation out of soil profile in subbasin for month (units: mm H2O)
    !! @param[in] output_data%submono(14,:)
    !!     loading to reach of mineral P attached to sediment from subbasin for month (units: kg
    !!     P/ha)
    !! @param[in] topology_data%subtot
    !!     number of subbasins in watershed
    !! @par Local definitions
    !! - ii: counter
    !! - pdvab(:): array to hold subbasin output values (units: varies)
    !! - pdvb(:): array of user selected subbasin output values (units: varies)
    !! - sb: subbasin number
    !!


    ! Local variables
    integer(int64) :: sb, ii
    real(real64), dimension (topology_data%msubo) :: pdvab, pdvb

    do sb = 1, topology_data%subtot

      pdvab = 0.
      pdvb = 0.

      pdvab(1) = output_data%submono(1, sb)
      pdvab(2) = output_data%submono(2, sb)
      pdvab(3) = output_data%submono(5, sb)
      pdvab(4) = output_data%submono(6, sb)
      pdvab(5) = water_state_data%sub_sw(sb)
      pdvab(6) = output_data%submono(13, sb)
      pdvab(7) = output_data%submono(3, sb)
      pdvab(8) = output_data%submono(12, sb)
      pdvab(9) = output_data%submono(4, sb)
      pdvab(10) = output_data%submono(7, sb)
      pdvab(11) = output_data%submono(8, sb)
      pdvab(12) = output_data%submono(9, sb)
      pdvab(13) = output_data%submono(10, sb)
      pdvab(14) = output_data%submono(11, sb)
      pdvab(15) = output_data%submono(14, sb)
      pdvab(16) = output_data%submono(15, sb)
      pdvab(17) = output_data%submono(16, sb)
      pdvab(18) = output_data%submono(17, sb)
      ! Chl_a, cbodu and doxq were all written out in daily
      ! Output code.  not set up for monthly/yearly
      ! All values will be zero for all codes except daily
      ! Added for jennifer b.
      pdvab(19) = 0.0
      pdvab(20) = 0.0
      pdvab(21) = 0.0
      pdvab(22) = output_data%submono(19, sb)  ! Tile_no3
      pdvab(23) = output_data%submono(18, sb)  ! Qtile   jane f.
      pdvab(24) = output_data%submono(20, sb)  ! Phos due to crack flow

      if (output_data%ipdvab(1) > 0) then
        do ii = 1, output_data%itotb
          pdvb(ii) = pdvab(output_data%ipdvab(ii))
        end do
        write (31, 1000) sb, topology_data%subgis(sb), control_data%mo_chk, topology_data%sub_km(sb), &
          (pdvb(ii), ii = 1, output_data%itotb)
      else
        write (31, 1000) sb, topology_data%subgis(sb), control_data%mo_chk, topology_data%sub_km(sb), &
          (pdvab(ii), ii = 1, topology_data%msubo)
      end if
    end do

    return
    1000 format ('BIGSUB', i5, 1x, i8, 1x, i4, e10.5, 18f10.3, 1x, e10.5, 5e10.3)
  end subroutine submon
end module swat_submon_kernel
