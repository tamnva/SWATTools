module swat_headout_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use swat_header_kernel, only: header
  use parm, only: control_data, input_data, output_data, pesticide_data, topology_data
  implicit none
  private
  public :: headout
contains

  subroutine headout

    !> @brief this subroutine writes the headings to the major output files
    !!
    !! @param[in] output_data%hedb(:)
    !!     column titles in subbasin output files (units: NA)
    !! @param[in] output_data%hedr(:)
    !!     column titles in reach output files (units: NA)
    !! @param[in] output_data%hedrsv(:)
    !!     column titles in reservoir output files (units: NA)
    !! @param[in] output_data%heds(:)
    !!     column titles in HRU output files (units: NA)
    !! @param[in] output_data%hedwtr(:)
    !!     column titles in HRU impoundment output file (units: NA)
    !! @param[in] output_data%icolb(:)
    !!     space number for beginning of column in subbasin output file
    !! @param[in] output_data%icolr(:)
    !!     space number for beginning of column in reach output file
    !! @param[in] output_data%icolrsv(:)
    !!     space number for beginning of column in reservoir output file
    !! @param[in] output_data%icols(:)
    !!     space number for beginning of column in HRU output file
    !! @param[in] output_data%ipdvab(:)
    !!     output variable codes for output.sub file
    !! @param[in] output_data%ipdvar(:)
    !!     output variable codes for .rch file
    !! @param[in] output_data%ipdvas(:)
    !!     output variable codes for output.hru file
    !! @param[in] control_data%isproj
    !!     special project code: 1 test rewind (run simulation twice)
    !! @param[in] output_data%itotb
    !!     number of output variables printed (output.sub)
    !! @param[in] control_data%itotr
    !!     number of output variables printed (.rch)
    !! @param[in] output_data%itots
    !!     number of output variables printed (output.hru)
    !! @param[in] topology_data%msubo
    !!     maximum number of variables written to subbasin output file (output.sub)
    !! @param[in] topology_data%mhruo
    !!     maximum number of variables written to HRU output file (output.hru)
    !! @param[in] topology_data%mrcho
    !!     maximum number of variables written to reach output file (.rch)
    !! @param[in] output_data%prog
    !!     program name and version (units: NA)
    !! @param[in] output_data%title
    !!     title lines from file.cio (units: NA)
    !! @par Local definitions
    !! - ilen: width of data columns in output file
    !! - j: counter
    !! @par Called routines
    !! - Header
    !!


    ! Local variables
    integer(int64) :: j

    call header()

    ! Write headings to HRU output file (output.hru)
    write (28, 1000) output_data%prog, input_data%values(2), input_data%values(3), input_data%values(1), input_data%values(5), &
      input_data%values(6), input_data%values(7)
    write (28, 1010) output_data%title

    if (output_data%ipdvas(1) > 0) then
      if (control_data%icalen == 0) write (28, 1020) (output_data%heds(output_data%ipdvas(j)), j = 1, output_data%itots)  ! Custom printout
      if (control_data%icalen == 1) write (28, 1021) (output_data%heds(output_data%ipdvas(j)), j = 1, output_data%itots)  ! Custom printout
    else
      if (control_data%icalen == 0) write (28, 1020) (output_data%heds(j), j = 1, topology_data%mhruo)  ! Default printout
      if (control_data%icalen == 1) write (28, 1021) (output_data%heds(j), j = 1, topology_data%mhruo)  ! Default printout
    end if

    ! Write headings to HRU output file (output2.hru)
    if (control_data%isproj == 1) then
      write (21, 1000)output_data%prog, input_data%values(2), input_data%values(3), input_data%values(1), input_data%values(5), &
        input_data%values(6), input_data%values(7)
      write (21, 1010) output_data%title
      if (output_data%ipdvas(1) > 0) then
        write (21, 1020) (output_data%heds(output_data%ipdvas(j)), j = 1, output_data%itots)  ! Custom printout
      else
        write (21, 1020) (output_data%heds(j), j = 1, topology_data%mhruo)  ! Default printout
      end if
    end if

    ! Write headings to subbasin output file (output.sub)
    write (31, 1000) output_data%prog, input_data%values(2), input_data%values(3), input_data%values(1), input_data%values(5), &
      input_data%values(6), input_data%values(7)
    write (31, 1010) output_data%title

    if (output_data%ipdvab(1) > 0) then
      if (control_data%icalen == 0) write (31, 1030) (output_data%hedb(output_data%ipdvab(j)), j = 1, output_data%itotb)  ! Custom printout
      if (control_data%icalen == 1) write (31, 1031) (output_data%hedb(output_data%ipdvab(j)), j = 1, output_data%itotb)  ! Month/day/yr print
    else
      if (control_data%icalen == 0) write (31, 1030) (output_data%hedb(j), j = 1, topology_data%msubo)  ! Default printout
      if (control_data%icalen == 1) write (31, 1031) (output_data%hedb(j), j = 1, topology_data%msubo)  ! Month/day/yr print
      1031 format (//6x,' SUB      GIS  MO DA  YR   AREAkm2', 24(a10))
    end if

    ! Write headings to reach output file (output.rch)
    write (7, 1000) output_data%prog, input_data%values(2), input_data%values(3), input_data%values(1), input_data%values(5), &
      input_data%values(6), input_data%values(7)
    write (7, 1010) output_data%title

    if (output_data%ipdvar(1) > 0) then
      if (output_data%iprint /= 3) then
        if (control_data%icalen == 0) write (7, 1040) (output_data%hedr(output_data%ipdvar(j)), j = 1, control_data%itotr)  ! Daily/monthly output - julian day
        if (control_data%icalen == 1) write (7, 1042) (output_data%hedr(output_data%ipdvar(j)), j = 1, control_data%itotr)  ! Daily output - calendar day
        1042 format (//7x,'RCH      GIS  MO DA   YR     AREAkm2', 58a12)

      else
        write (7, 1041) (output_data%hedr(output_data%ipdvar(j)), j = 1, control_data%itotr)  ! Subdaily output
      end if
    else  ! Default printout
      if (output_data%iprint /= 3) then
        if (control_data%icalen == 0) write (7, 1040) (output_data%hedr(j), j = 1, topology_data%mrcho)  ! Daily/monthly output - julian day
        if (control_data%icalen == 1) write (7, 1042) (output_data%hedr(j), j = 1, topology_data%mrcho)  ! Daily output - calendar day
      else
        write (7, 1041) (output_data%hedr(j), j = 1, topology_data%mrcho)  ! Subdaily output
      end if
    end if

    ! Write headings to reach output file (output2.rch)
    if (control_data%isproj == 1) then
      write (20, 1000)output_data%prog, input_data%values(2), input_data%values(3), input_data%values(1), input_data%values(5), &
        input_data%values(6), input_data%values(7)
      write (20, 1010) output_data%title
      if (output_data%ipdvar(1) > 0) then
        write (20, 1040) (output_data%hedr(output_data%ipdvar(j)), j = 1, control_data%itotr)  ! Custom printout
      else
        write (20, 1040) (output_data%hedr(j), j = 1, topology_data%mrcho)  ! Default printout
      end if
    end if

    ! Write headings to reservoir output file (output.rsv)
    write (8, 1000) output_data%prog, input_data%values(2), input_data%values(3), input_data%values(1), input_data%values(5), &
      input_data%values(6), input_data%values(7)
    write (8, 1010) output_data%title
    write (8, 1050) (output_data%hedrsv(j), j = 1, 41)
    ! Write headings to reservoir output file (output2.rsv)
    if (control_data%isproj == 1) then
      write (22, 1000) output_data%prog, input_data%values(2), input_data%values(3), input_data%values(1), input_data%values(5), &
        input_data%values(6), input_data%values(7)
      write (22, 1010) output_data%title
      write (22, 1050) (output_data%hedrsv(j), j = 1, 41)
    end if

    ! Write headings to HRU impoundment output file (output.wtr)
    if (input_data%iwtr == 1) then
      write (29, 1000)output_data%prog, input_data%values(2), input_data%values(3), input_data%values(1), input_data%values(5), &
        input_data%values(6), input_data%values(7)
      write (29, 1010) output_data%title
      write (29, 1020) (output_data%hedwtr(j), j = 1, 40)
    end if

    ! Write headings to pesticide output file (output.pes)
    if (control_data%iprp /= 0) then
      write (30, 1000)output_data%prog, input_data%values(2), input_data%values(3), input_data%values(1), input_data%values(5), &
        input_data%values(6), input_data%values(7)
      write (30, 1010) output_data%title
      write (30, 3000)
      write (30, 3001) (topology_data%npno(j), topology_data%npno(j), j = 1, topology_data%npmx)
      write (30, 3002) (pesticide_data%pname(topology_data%npno(j)), pesticide_data%pname(topology_data%npno(j)), j = 1, topology_data%npmx)
      write (30, 3003) (("SOLUBLE mg       SORBED mg"), j = 1, topology_data%npmx)
    end if
    ! Jaehak subdaily bmp output header
    ! Bmp-sedfil.out
    write(77778,'(a21)') 'SED-FIL Basins output'
    write(77778,'(a200)') '------------------------------   ----------                                                            &
      &---------------- Sedimentation Pond ------------------------------                                                            &
      &-----   ----------------------------------- Sand Filter ----------                                                            &
      &-----------------------'
    write(77778,'(5a6,30a12)') 'year', 'day','sub','SFnum', &
      'inflw(m3)','outflw(m3)','bypass(m3)','recharg(m3)','sedin(kg)', &
      'sedout(kg)','sbypass(kg)','inflw(m3)','outflw(m3)','bypass(m3)', &
      'recharg(m3)','sedin(kg)','sedout(kg)','sbypass(kg)'

    ! Bmp-ri.out
    write(77779,'(a21)') 'Retention-Irrigation output'
    write(77779,'(5a6,30a12)') 'year', 'day','sub','RInum', &
      'inflw(m3)','qbypass(m3)','pmpflw(m3)','pmpflw(m3)','sedin(kg)', &
      'sbypass(kg)','pmpsed(kg)'

    if (control_data%iprp == 2) then
      open (2222, file='weather_day.out', recl=800)
      write (2222, 2222)
    end if

    return

    2222 format (2x,'SUB', 5x,'SUBGIS', 1x,' DAY', 3x,' YEAR', 6x,'SUB_KM', 11x,' SLR', 5x,'WND', 4x,'RELH')

    1000 format ('1', /t5, a80, t105, 2(i2,'/'), i4, 5x, 2(i2,':'), i2)
    1010 format (/(t5, 20a4))
    1020 format (//'LULC  HRU       GIS  SUB  MGT  MON','   AREAkm2', &
      79(a10))
    1021 format (//'LULC  HRU       GIS  SUB  MGT MO DA   YR', &
      '   AREAkm2', 79(a10))
    1030 format (//6x,' SUB      GIS  MON   AREAkm2', 24(a10))
    1040 format (//7x,'RCH      GIS   MON     AREAkm2', 58a12)
    1041 format (//7x,'RCH      GIS   DAY   DET     AREAkm2', 56a12)
    1050 format (//6x,'     RES  MON', 41a12)
    1060 format (//6x,'RCH GIS  MON', 26a12)
    2000 format (a12, 12x, i4, 4x, i4)
    3000 format ("Pesticide loadings to main channel by HRU", /)
    3001 format ("Pesticide #", 250(18x, i3, 1x))
    3002 format ("Pesticide name:      ", 250(a16, 1x))
    3003 format (4x,'GISnum YEAR MON', 7x, 125(a26, 8x))
  end subroutine headout
end module swat_headout_kernel
