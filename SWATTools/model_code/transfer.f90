module swat_transfer_kernel
use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: hydrology_data, indices_data, input_data, nitrogen_data, output_data, &
    & pesticide_data, phosphorus_data, sediment_data, topology_data, water_quality_data, &
    & water_state_data
  implicit none
  private
  public :: transfer
contains

  subroutine transfer

    !> @brief This subroutine transfers water
    !!
    !! @param[in] topology_data%icodes(:)
    !!     routing command code: 0 = finish 9 = save 1 = subbasin 10 = recday 2 = route 11 = reccnst
    !!     3 = routres 12 = structure 4 = transfer 13 = 5 = add 14 = saveconc 6 = rechour 15 = 7 =
    !!     recmon 16 = autocal 8 = recyear
    !! @param[in] topology_data%ihout
    !!     water source type: 1 reach 2 reservoir
    !! @param[in] topology_data%ihouts(:)
    !!     For ICODES equal to 0: not used 1,2,3,5,6,7,8,10,11: hydrograph storage location number
    !!     4: water source type (1=reach) (2=reservoir) 9: hydrograph storage location of data to be
    !!     printed to event file 14:hydrograph storage location of data to be printed to saveconc
    !!     file
    !! @param[in] topology_data%inum1
    !!     reach or reservoir # from which water is removed
    !! @param[in] topology_data%inum1s(:)
    !!     For ICODES equal to 0: not used 1: subbasin number 2: reach number 3: reservoir number 4:
    !!     reach or res # flow is diverted from 5: hydrograph storage location of 1st dataset to be
    !!     added 6,7,8,9,10,11,14: file number
    !! @param[in] topology_data%inum2
    !!     water destination type: 1 reach 2 reservoir
    !! @param[in] topology_data%inum3
    !!     reach or reservoir # to which water is added
    !! @param[in] topology_data%inum4
    !!     rule governing transfer of water 1 fraction of water in source transferred 2 minimum
    !!     volume (res) or flow (rch) left 3 exact amount transferred
    !! @param[in] topology_data%mhyd
    !!     maximum number of hydrographs
    !! @param[in] topology_data%mvaro
    !!     max number of variables routed through the reach
    !! @param[in,out] output_data%rchdy(2,:)
    !!     flow out of reach on day (units: m^3/s)
    !! @param[in,out] output_data%rchdy(6,:)
    !!     sediment transported out of reach on day (units: metric tons)
    !! @param[in,out] output_data%rchdy(9,:)
    !!     organic N transported out of reach on day (units: kg N)
    !! @param[in,out] output_data%rchdy(11,:)
    !!     organic P transported out of reach on day (units: kg P)
    !! @param[in,out] output_data%rchdy(13,:)
    !!     nitrate transported out of reach on day (units: kg N)
    !! @param[in,out] output_data%rchdy(15,:)
    !!     ammonia transported out of reach on day (units: kg N)
    !! @param[in,out] output_data%rchdy(17,:)
    !!     nitrite transported out of reach on day (units: kg N)
    !! @param[in,out] output_data%rchdy(19,:)
    !!     soluble P transported out of reach on day (units: kg P)
    !! @param[in,out] output_data%rchdy(21,:)
    !!     chlorophyll-a transported out of reach on day (units: kg chla)
    !! @param[in,out] output_data%rchdy(23,:)
    !!     CBOD transported out of reach on day (units: kg O2)
    !! @param[in,out] output_data%rchdy(25,:)
    !!     dissolved oxygen transported out of reach on day (units: kg O2)
    !! @param[in,out] output_data%rchdy(27,:)
    !!     soluble pesticide transported out of reach on day (units: mg pst)
    !! @param[in,out] output_data%rchdy(29,:)
    !!     sorbed pesticide transported out of reach on day (units: mg pst)
    !! @param[in,out] output_data%rchdy(38,:)
    !!     persistent bacteria transported out of reach on day (units: kg bact)
    !! @param[in,out] output_data%rchdy(39,:)
    !!     less persistent bacteria transported out of reach on day (units: kg bact)
    !! @param[in,out] water_state_data%rchstor(:)
    !!     water stored in reach (units: m^3 H2O)
    !! @param[in,out] water_state_data%res_vol(:)
    !!     reservoir volume (units: m^3 H2O)
    !! @param[in] hydrology_data%rnum1
    !!     amount of water transferred (units: m^3 H2O)
    !! @param[in,out] hydrology_data%varoute(:,:)
    !!     routing storage array (units: varies)
    !! @par Local definitions
    !! - ii: counter
    !! - k: counter
    !! - ratio: fraction of reach outflow diverted
    !! - tranmx: maximum amount of water to be transferred (units: m^3 H2O)
    !! - volum: volume of water in source (units: m^3 H2O)
    !!
    ! Local variables
    integer(int64) :: nhyd_tr
    real(real64) :: ratio1, xx

    integer(int64) :: ii
    real(real64) :: volum, tranmx, ratio

    nhyd_tr = input_data%ih_tran(topology_data%inum5)
    hydrology_data%vartran(:, topology_data%inum3) = 0.

    ! Check beg/end months summer or winter
    if (input_data%mo_transb(topology_data%inum5) < input_data%mo_transe(topology_data%inum5)) then
      if (indices_data%i_mo < input_data%mo_transb(topology_data%inum5) .or. indices_data%i_mo > input_data%mo_transe(topology_data%inum5)) return
    else
      if (indices_data%i_mo > input_data%mo_transe(topology_data%inum5) .and. indices_data%i_mo < input_data%mo_transb(topology_data%inum5))return
    end if
    ! Compute volume of water in source
    volum = 0.
    if (topology_data%ihout == 2) then
      volum = water_state_data%res_vol(topology_data%inum1) + hydrology_data%varoute(2, nhyd_tr)
    else
      volum = output_data%rchdy(2, topology_data%inum1) * 86400.
    end if
    if (volum <= 0.) return

    ! Compute maximum amount of water allowed to be transferred
    tranmx = 0.
    select case (topology_data%inum4)
    case (1)  ! Transfer fraction of water in source
      tranmx = volum * hydrology_data%rnum1
    case (2)  ! Leave minimum volume or flow
      tranmx = volum - hydrology_data%rnum1 * 86400.
      if (tranmx < 0.) tranmx = 0.
    case (3)  ! Transfer volume specified
      tranmx = hydrology_data%rnum1 * 86400.
      if (tranmx > volum) tranmx = volum
    end select

    if (tranmx > 0.) then

      ! Source is a reservoir
      if (topology_data%ihout == 2) then
        ratio = 1. - tranmx / volum
        ratio1 = 1.- ratio
        water_state_data%res_vol(topology_data%inum1) = water_state_data%res_vol(topology_data%inum1) * ratio  ! |m^3 H2O      |water
        nitrogen_data%res_nh3(topology_data%inum1) = nitrogen_data%res_nh3(topology_data%inum1) * ratio  ! |kg N          |amount of ammonia in reservoir
        nitrogen_data%res_no2(topology_data%inum1) = nitrogen_data%res_no2(topology_data%inum1) * ratio  ! |kg N          |amount of nitrite in reservoir
        nitrogen_data%res_no3(topology_data%inum1) = nitrogen_data%res_no3(topology_data%inum1) * ratio  ! |kg N          |amount of nitrate in reservoir
        nitrogen_data%res_orgn(topology_data%inum1)= nitrogen_data%res_orgn(topology_data%inum1)* ratio  ! |kg N          |amount of organic N in reservoir
        phosphorus_data%res_orgp(topology_data%inum1)= phosphorus_data%res_orgp(topology_data%inum1)* ratio  ! |kg P          |amount of organic P in reservoir
        phosphorus_data%res_solp(topology_data%inum1)= phosphorus_data%res_solp(topology_data%inum1)* ratio  ! |kg P          |amount of soluble P in reservior
        water_quality_data%res_chla(topology_data%inum1)= water_quality_data%res_chla(topology_data%inum1)* ratio  ! |kg chl-a      |amount of chlorophyll-a leaving reaservoir
        do ii = 2, topology_data%mvaro
          hydrology_data%varoute(ii, nhyd_tr) = hydrology_data%varoute(ii, nhyd_tr) * ratio
        end do

        ! Save vartran to add in rchinit/resinit
        hydrology_data%vartran(2, topology_data%inum3) = tranmx
        hydrology_data%vartran(3, topology_data%inum3) = sediment_data%res_sed(topology_data%inum1) * tranmx
        hydrology_data%vartran(4, topology_data%inum3) = (nitrogen_data%res_orgn(topology_data%inum1) + hydrology_data%varoute(4, nhyd_tr)) &
          / ratio * ratio1
        hydrology_data%vartran(5, topology_data%inum3) = (phosphorus_data%res_orgp(topology_data%inum1) + hydrology_data%varoute(5, nhyd_tr)) &
          / ratio * ratio1
        hydrology_data%vartran(6, topology_data%inum3) = (nitrogen_data%res_no3(topology_data%inum1) + hydrology_data%varoute(6, nhyd_tr)) &
          / ratio * ratio1
        hydrology_data%vartran(7, topology_data%inum3) = (phosphorus_data%res_solp(topology_data%inum1) + hydrology_data%varoute(7, nhyd_tr)) &
          / ratio * ratio1

        hydrology_data%vartran(11, topology_data%inum3) = pesticide_data%lkpst_conc(topology_data%inum1) * tranmx  ! Mg pesticide
        hydrology_data%vartran(13, topology_data%inum3) = (water_quality_data%res_chla(topology_data%inum1) + hydrology_data%varoute(13, nhyd_tr)) &
          / ratio * ratio1

      else
        ! Source is a reach
        xx = tranmx

        if (xx > hydrology_data%varoute(2, nhyd_tr)) then
          xx = tranmx - hydrology_data%varoute(2, nhyd_tr)
          hydrology_data%varoute(2, nhyd_tr) = 0.
        else
          hydrology_data%varoute(2, nhyd_tr) = hydrology_data%varoute(2, nhyd_tr) - xx
          xx = 0.
        end if

        ratio = 0.
        if (output_data%rchdy(2, topology_data%inum1) > 1.e-6) then
          xx = tranmx - xx
          ratio = 1. - xx / (output_data%rchdy(2, topology_data%inum1) * 86400.)
        end if

        ratio1 = 1. - ratio
        output_data%rchmono(2, topology_data%inum1) = output_data%rchmono(2, topology_data%inum1) - output_data%rchdy(2, topology_data%inum1) * ratio1  ! Flow out
        output_data%rchmono(6, topology_data%inum1) = output_data%rchmono(6, topology_data%inum1) - output_data%rchdy(8, topology_data%inum1) * ratio1  ! Org N out
        output_data%rchmono(9, topology_data%inum1) = output_data%rchmono(9, topology_data%inum1) - output_data%rchdy(11, topology_data%inum1) * ratio1  ! Org P out
        output_data%rchmono(11, topology_data%inum1)=output_data%rchmono(11, topology_data%inum1) - output_data%rchdy(4, topology_data%inum1) * ratio1  ! Transmission losses from reach
        output_data%rchmono(13, topology_data%inum1)=output_data%rchmono(13, topology_data%inum1) - output_data%rchdy(41, topology_data%inum1) * ratio1  ! Conservative metal #2 out
        output_data%rchmono(15, topology_data%inum1)=output_data%rchmono(15, topology_data%inum1) - output_data%rchdy(12, topology_data%inum1) * ratio1  ! Nitrate transported into reach
        output_data%rchmono(17, topology_data%inum1)=output_data%rchmono(17, topology_data%inum1) - output_data%rchdy(18, topology_data%inum1) * ratio1  ! Soluble P transported into reach
        output_data%rchmono(19, topology_data%inum1)=output_data%rchmono(19, topology_data%inum1) - output_data%rchdy(26, topology_data%inum1) * ratio1  ! Soluble pesticide transported into reach
        output_data%rchmono(21, topology_data%inum1)=output_data%rchmono(21, topology_data%inum1) - output_data%rchdy(28, topology_data%inum1) * ratio1  ! Sorbed pesticide transported into reach
        output_data%rchmono(23, topology_data%inum1)=output_data%rchmono(23, topology_data%inum1) - output_data%rchdy(30, topology_data%inum1) * ratio1  ! Amount of pesticide lost through reactions
        output_data%rchmono(25, topology_data%inum1)=output_data%rchmono(25, topology_data%inum1) - output_data%rchdy(32, topology_data%inum1) * ratio1  ! Amount of pesticide settling out of reach
        output_data%rchmono(27, topology_data%inum1)=output_data%rchmono(27, topology_data%inum1) - output_data%rchdy(34, topology_data%inum1) * ratio1  ! Amount of pesticide diffusing from reach
        output_data%rchmono(29, topology_data%inum1)=output_data%rchmono(29, topology_data%inum1) - output_data%rchdy(36, topology_data%inum1) * ratio1  ! Amount of pesticide in sediment layer
        output_data%rchmono(38, topology_data%inum1)=output_data%rchmono(38, topology_data%inum1) - output_data%rchdy(24, topology_data%inum1) * ratio1  ! Dissolved oxygen transported into reach
        output_data%rchmono(39, topology_data%inum1)=output_data%rchmono(39, topology_data%inum1) - output_data%rchdy(25, topology_data%inum1) * ratio1  ! Dissolved osygen transported out of reach
        output_data%rchmono(40, topology_data%inum1)=output_data%rchmono(40, topology_data%inum1) - output_data%rchdy(38, topology_data%inum1) * ratio1  ! Persistent bacteria transported out of reach
        output_data%rchmono(41, topology_data%inum1)=output_data%rchmono(41, topology_data%inum1) - output_data%rchdy(39, topology_data%inum1) * ratio1  ! Less persistent bacteria transported out of reach

        output_data%rchdy(2, topology_data%inum1) = output_data%rchdy(2, topology_data%inum1) * ratio
        output_data%rchdy(8, topology_data%inum1) = output_data%rchdy(8, topology_data%inum1) * ratio
        output_data%rchdy(11, topology_data%inum1) = output_data%rchdy(11, topology_data%inum1) * ratio
        output_data%rchdy(4, topology_data%inum1) = output_data%rchdy(4, topology_data%inum1) * ratio
        output_data%rchdy(41, topology_data%inum1) = output_data%rchdy(41, topology_data%inum1) * ratio
        output_data%rchdy(12, topology_data%inum1) = output_data%rchdy(12, topology_data%inum1) * ratio
        output_data%rchdy(18, topology_data%inum1) = output_data%rchdy(18, topology_data%inum1) * ratio
        output_data%rchdy(26, topology_data%inum1) = output_data%rchdy(26, topology_data%inum1) * ratio
        output_data%rchdy(28, topology_data%inum1) = output_data%rchdy(28, topology_data%inum1) * ratio
        output_data%rchdy(30, topology_data%inum1) = output_data%rchdy(30, topology_data%inum1) * ratio
        output_data%rchdy(32, topology_data%inum1) = output_data%rchdy(32, topology_data%inum1) * ratio
        output_data%rchdy(34, topology_data%inum1) = output_data%rchdy(34, topology_data%inum1) * ratio
        output_data%rchdy(36, topology_data%inum1) = output_data%rchdy(36, topology_data%inum1) * ratio
        output_data%rchdy(24, topology_data%inum1) = output_data%rchdy(24, topology_data%inum1) * ratio
        output_data%rchdy(25, topology_data%inum1) = output_data%rchdy(25, topology_data%inum1) * ratio
        output_data%rchdy(38, topology_data%inum1) = output_data%rchdy(38, topology_data%inum1) * ratio
        output_data%rchdy(39, topology_data%inum1) = output_data%rchdy(39, topology_data%inum1) * ratio

        ! Subract from source
        do ii = 3, topology_data%mvaro
          hydrology_data%varoute(ii, nhyd_tr) = hydrology_data%varoute(ii, nhyd_tr) * ratio
        end do
        ! Save vartran to add in rchinit
        if (ratio < 0.01) then
          hydrology_data%vartran(2, topology_data%inum3) = 0.
          ratio1 = 0.
        else
          hydrology_data%vartran(2, topology_data%inum3) = hydrology_data%varoute(2, nhyd_tr) / ratio * ratio1
        end if
        do ii = 3, topology_data%mvaro
          hydrology_data%vartran(ii, topology_data%inum3) = hydrology_data%varoute(ii, nhyd_tr) * ratio1
        end do
      end if
    end if

    return
  end subroutine transfer
end module swat_transfer_kernel
