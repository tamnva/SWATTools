module swat_network
use, intrinsic :: iso_fortran_env, only: int64
  use swat_addh_kernel, only: addh
  use swat_apex_day_kernel, only: apex_day
  use swat_bmp_det_pond_kernel, only: bmp_det_pond
  use swat_bmp_wet_pond_kernel, only: bmp_wet_pond
  use swat_print_hyd_kernel, only: print_hyd
  use swat_reccnst_kernel, only: reccnst
  use swat_recday_kernel, only: recday
  use swat_rechour_kernel, only: rechour
  use swat_recmon_kernel, only: recmon
  use swat_recyear_kernel, only: recyear
  use swat_routels_kernel, only: routels
  use swat_routeunit_kernel, only: routeunit
  use swat_routres_kernel, only: routres
  use swat_save_kernel, only: save
  use swat_saveconc_kernel, only: saveconc
  use swat_structure_kernel, only: structure
  use swat_sumhyd_kernel, only: sumhyd
  use swat_transfer_kernel, only: transfer
  use swat_reach_processes, only: reach_processes
  use swat_reach_routing, only: route
  use swat_land, only: subbasin
  use parm, only: conservation_data, control_data, hydrology_data, indices_data, topology_data
  implicit none
  private
  public :: watershed_network

  type :: watershed_network
    private
    type(reach_processes) :: reaches
  contains
    procedure :: configure
    procedure :: advance
  end type watershed_network

contains

  subroutine configure(self, water_method, nutrient_mode, reactions_enabled)
    ! Input variables
    integer(int64), intent(in) :: water_method
    logical, intent(in) :: reactions_enabled

    ! In out variables
    class(watershed_network), intent(inout) :: self
    integer(int64), intent(inout) :: nutrient_mode

    call self%reaches%configure(water_method, nutrient_mode, reactions_enabled)
  end subroutine configure

  subroutine advance(self)

    !> @brief For every day of simulation, this subroutine steps through the command
    !!
    !! @details
    !! Lines in the watershed configuration (.fig) file. Depending on the
    !! Command code on the .fig file line, a command loop is accessed
    !! @param[in] topology_data%icodes(:)
    !!     routing command code: 0 = finish 9 = save 1 = subbasin 10 = recday 2 = route 11 = reccnst
    !!     3 = routres 12 = structure 4 = transfer 13 = 5 = add 14 = saveconc 6 = rechour 15 = 7 =
    !!     recmon 8 = recyear
    !! @param[in] topology_data%ihouts(:)
    !!     For ICODES equal to 0: not used 1,2,3,5,7,8,10,11: hydrograph storage location number 4:
    !!     water source type (1=reach) (2=reservoir) 9: hydrograph storage location of data to be
    !!     printed to event file 14:hydrograph storage location of data to be printed to saveconc
    !!     file
    !! @param[in] topology_data%inum1s(:)
    !!     For ICODES equal to 0: not used 1: subbasin number 2: reach number 3: reservoir number 4:
    !!     reach or res # flow is diverted from 5: hydrograph storage location of 1st dataset to be
    !!     added 7,8,9,10,11,14: file number
    !! @param[in] topology_data%inum2s(:)
    !!     For ICODES equal to 0,1,7,8,10,11: not used 2,3: inflow hydrograph storage location 4:
    !!     destination type (1=reach) (2=reservoir) 5: hydrograph storage location of 2nd dataset to
    !!     be added 9,14:print frequency (0=daily) (1=hourly)
    !! @param[in] topology_data%inum3s(:)
    !!     For ICODES equal to 0,1,5,7,8,10,11: not used 2,3: subbasin number 4: destination number.
    !!     Reach or reservoir receiving water 9: print format (0=normal, fixed format) (1=txt format
    !!     for AV interface,recday)
    !! @param[in] topology_data%inum4s(:)
    !!     For ICODES equal to 0,2,3,5,7,8,9,10,11: not used 1: GIS code printed to output file
    !!     (optional) 4: rule code governing transfer of water (1=fraction transferred out) (2=min
    !!     volume or flow left) (3=exact amount transferred)
    !! @param[in] topology_data%mhyd
    !!     maximum number of hydrographs
    !! @param[in] hydrology_data%rnum1s(:)
    !!     For ICODES equal to 0,1,3,5,9: not used 2: fraction of overland flow 4: amount of water
    !!     transferred (as defined by INUM4S) 7,8,10,11: drainage area in square kilometers
    !!     associated with the record file 12: rearation coefficient
    !! @param[out] topology_data%icode
    !!     variable to hold value for icodes(:)
    !! @param[out] topology_data%ihout
    !!     variable to hold value for ihouts(:)
    !! @param[out] topology_data%inum1
    !!     variable to hold value for inum1s(:)
    !! @param[out] topology_data%inum2
    !!     variable to hold value for inum2s(:)
    !! @param[out] topology_data%inum3
    !!     variable to hold value for inum3s(:)
    !! @param[out] topology_data%inum4
    !!     variable to hold value for inum4s(:)
    !! @param[out] hydrology_data%rnum1
    !!     variable to hold value for rnum1s(:)
    !! @par Local definitions
    !! - idum: counter
    !! @par Called routines
    !! - SWAT: subbasin, route, routres, transfer, addh, recmon
    !! - SWAT: recepic, save, recday, recyear
    !!


    ! Input variables
    class(watershed_network), intent(in) :: self

    ! Local variables
    integer(int64) :: ii, iru_sub

    indices_data%idum = 0
    do ii = 1, hydrology_data%mhyd_bsn
      indices_data%idum = ii
      topology_data%icode = topology_data%icodes(indices_data%idum)
      topology_data%ihout = topology_data%ihouts(indices_data%idum)
      topology_data%inum1 = topology_data%inum1s(indices_data%idum)
      topology_data%inum2 = topology_data%inum2s(indices_data%idum)
      topology_data%inum3 = topology_data%inum3s(indices_data%idum)
      hydrology_data%rnum1 = hydrology_data%rnum1s(indices_data%idum)
      topology_data%inum4 = topology_data%inum4s(indices_data%idum)
      topology_data%inum5 = topology_data%inum5s(indices_data%idum)
      topology_data%inum6 = topology_data%inum6s(indices_data%idum)
      topology_data%inum7 = topology_data%inum7s(indices_data%idum)
      topology_data%inum8 = topology_data%inum8s(indices_data%idum)

      select case (topology_data%icode)
      case (0)
        return
      case (1)
        if (topology_data%isub_sav == 0) then
          call subbasin()
          call print_hyd()
        end if
      case (2)
        call route(self%reaches)
        if (conservation_data%dtp_onoff(topology_data%inum1)==1) call bmp_det_pond()  ! Route detention pond J.Jeong feb 2010
        if (conservation_data%wtp_onoff(topology_data%inum1)==1) call bmp_wet_pond()  ! Route wetention pond J.Jeong june 2010
        call sumhyd()
        call print_hyd()
      case (3)
        call routres()
        call sumhyd()
      case (4)
        call transfer()
      case (5)
        call addh()
        call sumhyd()
        call print_hyd()
      case (6)
        call rechour()
        call sumhyd()
        call print_hyd()
      case (7)
        call recmon()
        call sumhyd()
      case (8)
        call recyear()
        call sumhyd()
      case (9)
        call save()
      case (10)
        call recday()
        call sumhyd()
      case (11)
        call reccnst()
        call sumhyd()
      case (12)
        call structure()
      case (13)
        call apex_day()
      case (14)
        if (indices_data%curyr > control_data%nyskip) call saveconc()
      case (17)
        call routeunit()
        call sumhyd()
      case (18)
        iru_sub = topology_data%inum1  ! Routing unit number
        topology_data%inum8 = 1
        call routels(iru_sub)
        call sumhyd()
      end select

    end do

    return
  end subroutine advance
end module swat_network
