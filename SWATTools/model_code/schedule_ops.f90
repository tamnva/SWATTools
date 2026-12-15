module swat_schedule_ops_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_curno_kernel, only: curno
  use swat_ttcoef_wway_kernel, only: ttcoef_wway
  use parm, only: conservation_data, control_data, hydrology_data, indices_data, management_data, &
    & plant_data, sediment_data, soil_data, topology_data
  implicit none
  private
  public :: schedule_ops
contains

  subroutine schedule_ops

    !> @brief This subroutine controls the simulation of the land phase of the Hydrologic cycle
    !!
    !! @param[in] control_data%iida
    !!     day being simulated (current julian date) (units: julian date)
    !! @param[in] topology_data%inum1
    !!     subbasin number
    !! @param[out] indices_data%ihru
    !!     HRU number
    !! @par Local definitions
    !! - j: HRU number
    !!

    ! Local variables
    integer(int64) :: jj, k
    real(real64) :: sin_sl, tch, tover, xm

    integer(int64) :: j, plant_no
    real(real64) :: b
    j = 0
    j = indices_data%ihru

    management_data%iops = management_data%ioper(indices_data%ihru)

    do while (control_data%iida == management_data%iopday(management_data%iops, indices_data%ihru).and.control_data%iyr == management_data%iopyr(management_data%iops, indices_data%ihru))

      select case (management_data%mgt_ops(management_data%iops, indices_data%ihru))

      case (0)

      case (1)
        xm = 0.6 * (1. - exp(-35.835 * hydrology_data%hru_slp(indices_data%ihru)))
        sin_sl = sin(atan(hydrology_data%hru_slp(indices_data%ihru)))
        sediment_data%usle_ls(indices_data%ihru) = (conservation_data%terr_sl(management_data%iops, indices_data%ihru)/22.128) ** xm * (65.41 * &
          sin_sl * sin_sl + 4.56 * sin_sl + .065)
        sediment_data%usle_mult(indices_data%ihru) = soil_data%sol_rock(1, indices_data%ihru) * sediment_data%usle_k(indices_data%ihru) * &
          conservation_data%terr_p(management_data%iops, indices_data%ihru) * sediment_data%usle_ls(indices_data%ihru) * 11.8
        if (conservation_data%terr_cn(management_data%iops, indices_data%ihru) > 1.e-6) then
          call curno(conservation_data%terr_cn(management_data%iops, indices_data%ihru), indices_data%ihru)
        end if

      case (2)
        hydrology_data%ddrain(indices_data%ihru) = hydrology_data%drain_d(management_data%iops, indices_data%ihru)
        hydrology_data%gdrain(indices_data%ihru) = hydrology_data%drain_g(management_data%iops, indices_data%ihru)
        hydrology_data%tdrain(indices_data%ihru) = hydrology_data%drain_t(management_data%iops, indices_data%ihru)
        hydrology_data%dep_imp(indices_data%ihru) = hydrology_data%drain_idep(management_data%iops, indices_data%ihru)

        ! Define soil layer that the drainage tile is in
        if (hydrology_data%ddrain(indices_data%ihru) > 0) then
          do jj = 1, soil_data%sol_nly(indices_data%ihru)
            if (hydrology_data%ddrain(indices_data%ihru) < soil_data%sol_z(jj, indices_data%ihru)) hydrology_data%ldrain(indices_data%ihru) = jj
            if (hydrology_data%ddrain(indices_data%ihru) < soil_data%sol_z(jj, indices_data%ihru)) exit
          end do
        else
          hydrology_data%ldrain(indices_data%ihru) = 0
        end if
        ! Setting tile lage time
        if (hydrology_data%ldrain(j) > 0 .and. hydrology_data%gdrain(j) > 0.01) then
          hydrology_data%tile_ttime(j) = 1. - exp(-24. / hydrology_data%gdrain(j))
        else
          hydrology_data%tile_ttime(j) = 0.
        end if

      case (3)
        sediment_data%usle_mult(indices_data%ihru) = sediment_data%usle_mult(indices_data%ihru) * conservation_data%cont_p(management_data%iops, indices_data%ihru) / &
          sediment_data%usle_p(indices_data%ihru)
        call curno(conservation_data%cont_cn(management_data%iops, indices_data%ihru), indices_data%ihru)

      case (4)  ! Filter strip
        conservation_data%vfsi(indices_data%ihru) = conservation_data%filter_i(management_data%iops, indices_data%ihru)  ! On off flag
        conservation_data%vfsratio(indices_data%ihru) = conservation_data%filter_ratio(management_data%iops, indices_data%ihru)
        conservation_data%vfscon(indices_data%ihru) = conservation_data%filter_con(management_data%iops, indices_data%ihru)
        conservation_data%vfsch(indices_data%ihru) = conservation_data%filter_ch(management_data%iops, indices_data%ihru)

        ! Set some defaults if needed
        if (conservation_data%vfsratio(indices_data%ihru) <= 0.) conservation_data%vfsratio(indices_data%ihru) = 0.
        ! Minimum value for vfsratio is 0 max is 300
        if (conservation_data%vfsratio(indices_data%ihru) <= 0.) conservation_data%vfsratio(indices_data%ihru) = 0.
        if (conservation_data%vfsratio(indices_data%ihru) > 300) conservation_data%vfsratio(indices_data%ihru) = 300
        ! Minimum value for vfscon is 0.1 default is 0.5 max is 0.95
        if (conservation_data%vfscon(indices_data%ihru) <= 0) conservation_data%vfscon(indices_data%ihru) = 0.5
        if (conservation_data%vfscon(indices_data%ihru) <= 0.1) conservation_data%vfscon(indices_data%ihru) = 0.1
        if (conservation_data%vfscon(indices_data%ihru) > 0.95) conservation_data%vfscon(indices_data%ihru) = 0.95
        ! Minimum value for vfsch is 0 max is .95
        if (conservation_data%vfsch(indices_data%ihru) <= 0.) conservation_data%vfsch(indices_data%ihru) = 0.
        if (conservation_data%vfsch(indices_data%ihru) > .95) conservation_data%vfsch(indices_data%ihru) = .95

      case (5)
        call curno(conservation_data%strip_cn(management_data%iops, indices_data%ihru), indices_data%ihru)
        sediment_data%usle_mult(indices_data%ihru) = sediment_data%usle_mult(indices_data%ihru) * conservation_data%strip_p(management_data%iops, indices_data%ihru) / &
          sediment_data%usle_p(indices_data%ihru)
        tover = .0556 * (hydrology_data%slsubbsn(j) * conservation_data%strip_n(management_data%iops, indices_data%ihru)) ** .6 / &
          hydrology_data%hru_slp(j) ** .3

        hydrology_data%tconc(indices_data%ihru) = hydrology_data%tconc(indices_data%ihru) + tover - hydrology_data%t_ov(indices_data%ihru)


      case (6)
        call curno (management_data%fire_cn(management_data%iops, indices_data%ihru), indices_data%ihru)

      case (7)
        if (conservation_data%ngrwat(indices_data%ihru) < 0)  conservation_data%ngrwat(indices_data%ihru) = 0
        conservation_data%ngrwat(indices_data%ihru) = conservation_data%ngrwat(indices_data%ihru) + 1
        conservation_data%grwat_n(indices_data%ihru) = conservation_data%gwatn(management_data%iops, indices_data%ihru)
        conservation_data%grwat_i(indices_data%ihru) = conservation_data%gwati(management_data%iops, indices_data%ihru)
        conservation_data%grwat_l(indices_data%ihru) = conservation_data%gwatl(management_data%iops, indices_data%ihru)
        conservation_data%grwat_w(indices_data%ihru) = conservation_data%gwatw(management_data%iops, indices_data%ihru)
        conservation_data%grwat_d(indices_data%ihru) = conservation_data%gwatd(management_data%iops, indices_data%ihru)
        conservation_data%grwat_s(indices_data%ihru) = conservation_data%gwats(management_data%iops, indices_data%ihru)
        conservation_data%grwat_spcon(indices_data%ihru) = conservation_data%gwatspcon(management_data%iops, indices_data%ihru)
        ! Calculate time of concentration for waterway similar to hydroinit.f
        tch = .62 * conservation_data%grwat_l(indices_data%ihru) * conservation_data%grwat_n(indices_data%ihru) ** .6 / &
          (topology_data%hru_km(indices_data%ihru) ** .125 * conservation_data%grwat_s(indices_data%ihru) ** .375)
        conservation_data%tc_gwat(indices_data%ihru) = tch + hydrology_data%t_ov(indices_data%ihru)
        ! Set counter
        k = topology_data%mhru + conservation_data%ngrwat(indices_data%ihru)
        ! Check the channel to make sure the enter width and depth will work with 8:1 trap channel, assume width is correct
        b = (conservation_data%grwat_w(indices_data%ihru) - 2.) * conservation_data%grwat_d(indices_data%ihru) * 8
        ! Depth and Width not possible with 8:1 sideslope and trapazoidal channel assume b =.25*width
        if (b <= 0.) conservation_data%grwat_d(indices_data%ihru) = 3. / 64. * conservation_data%grwat_w(indices_data%ihru)
        call ttcoef_wway()

      case (8)
        plant_no = plant_data%cropno_upd(management_data%iops, indices_data%ihru)
        plant_data%blai(plant_no) = plant_data%laimx_upd(management_data%iops, indices_data%ihru)
        plant_data%hvsti(plant_no) = plant_data%hi_upd(management_data%iops, indices_data%ihru)

      case (9)
        ! Implement Residue Management MJW
        if (conservation_data%so_res_flag(management_data%iops, indices_data%ihru) == 1) then
          management_data%min_res(indices_data%ihru) = conservation_data%so_res(management_data%iops, indices_data%ihru)
        else
          management_data%min_res(indices_data%ihru) = 0.
        end if

      case (10)  ! User defined Upland CP removal MJW
        if (conservation_data%ro_bmp_flag (management_data%iops, indices_data%ihru) == 1) then
          conservation_data%bmp_flag(indices_data%ihru) = 1
          ! Surface
          conservation_data%bmp_flo(indices_data%ihru) = (1. - conservation_data%ro_bmp_flo(management_data%iops, indices_data%ihru) / 100.)  ! Surface Flow
          conservation_data%bmp_sed(indices_data%ihru) = (1. - conservation_data%ro_bmp_sed(management_data%iops, indices_data%ihru) / 100.)  ! Sediment
          conservation_data%bmp_pp(indices_data%ihru) = (1. - conservation_data%ro_bmp_pp(management_data%iops, indices_data%ihru) / 100.)  ! Particulate P
          conservation_data%bmp_sp(indices_data%ihru) = (1. - conservation_data%ro_bmp_sp(management_data%iops, indices_data%ihru) / 100.)  ! Soluble P
          conservation_data%bmp_pn(indices_data%ihru) =  (1. - conservation_data%ro_bmp_pn(management_data%iops, indices_data%ihru) / 100.)  ! Particulate N
          conservation_data%bmp_sn(indices_data%ihru) = (1. - conservation_data%ro_bmp_sn(management_data%iops, indices_data%ihru) / 100.)  ! Soluble N
          conservation_data%bmp_bac(indices_data%ihru) = (1. - conservation_data%ro_bmp_bac(management_data%iops, indices_data%ihru) / 100.)  ! Bacteria
          ! Subsurface
          conservation_data%bmp_flos(indices_data%ihru) = (1. - conservation_data%ro_bmp_flos(management_data%iops, indices_data%ihru) / 100.)  ! Subsurface Flow
          conservation_data%bmp_seds(indices_data%ihru) = (1. - conservation_data%ro_bmp_seds(management_data%iops, indices_data%ihru) / 100.)  ! Sediment
          conservation_data%bmp_pps(indices_data%ihru) = (1. - conservation_data%ro_bmp_pps(management_data%iops, indices_data%ihru) / 100.)  ! Particulate P
          conservation_data%bmp_sps(indices_data%ihru) = (1. - conservation_data%ro_bmp_sps(management_data%iops, indices_data%ihru) / 100.)  ! Soluble P
          conservation_data%bmp_pns(indices_data%ihru) =  (1. - conservation_data%ro_bmp_pns(management_data%iops, indices_data%ihru) / 100.)  ! Particulate N
          conservation_data%bmp_sns(indices_data%ihru) = (1. - conservation_data%ro_bmp_sns(management_data%iops, indices_data%ihru) / 100.)  ! Soluble N
          conservation_data%bmp_bacs(indices_data%ihru) = (1. - conservation_data%ro_bmp_bacs(management_data%iops, indices_data%ihru) / 100.)  ! Bacteria
          ! Tile
          conservation_data%bmp_flot(indices_data%ihru) = (1. - conservation_data%ro_bmp_flot(management_data%iops, indices_data%ihru) / 100.)  ! Tile Flow
          conservation_data%bmp_sedt(indices_data%ihru) = (1. - conservation_data%ro_bmp_sedt(management_data%iops, indices_data%ihru) / 100.)  ! Sediment
          conservation_data%bmp_ppt(indices_data%ihru) = (1. - conservation_data%ro_bmp_ppt(management_data%iops, indices_data%ihru) / 100.)  ! Particulate P
          conservation_data%bmp_spt(indices_data%ihru) = (1. - conservation_data%ro_bmp_spt(management_data%iops, indices_data%ihru) / 100.)  ! Soluble P
          conservation_data%bmp_pnt(indices_data%ihru) =  (1. - conservation_data%ro_bmp_pnt(management_data%iops, indices_data%ihru) / 100.)  ! Particulate N
          conservation_data%bmp_snt(indices_data%ihru) = (1. - conservation_data%ro_bmp_snt(management_data%iops, indices_data%ihru) / 100.)  ! Soluble N
          conservation_data%bmp_bact(indices_data%ihru) = (1. - conservation_data%ro_bmp_bact(management_data%iops, indices_data%ihru) / 100.)  ! Bacteria
        else
          conservation_data%bmp_flag(indices_data%ihru) = 0
          ! Surface
          conservation_data%bmp_flo(indices_data%ihru) = 1.  ! Surface Flow
          conservation_data%bmp_sed(indices_data%ihru) = 1.  ! Sediment
          conservation_data%bmp_pp(indices_data%ihru) = 1.  ! Particulate P
          conservation_data%bmp_sp(indices_data%ihru) = 1.  ! Soluble P
          conservation_data%bmp_pn(indices_data%ihru) =  1.  ! Particulate N
          conservation_data%bmp_sn(indices_data%ihru) = 1.  ! Soluble N
          conservation_data%bmp_bac(indices_data%ihru) = 1.  ! Bacteria
          ! Subsurface
          conservation_data%bmp_flos(indices_data%ihru) = 1.  ! Subsurface Flow
          conservation_data%bmp_seds(indices_data%ihru) = 1.  ! Sediment
          conservation_data%bmp_pps(indices_data%ihru) = 1.  ! Particulate P
          conservation_data%bmp_sps(indices_data%ihru) = 1.  ! Soluble P
          conservation_data%bmp_pns(indices_data%ihru) =  1.  ! Particulate N
          conservation_data%bmp_sns(indices_data%ihru) = 1.  ! Soluble N
          conservation_data%bmp_bacs(indices_data%ihru) = 1.  ! Bacteria
          ! Tile
          conservation_data%bmp_flot(indices_data%ihru) = 1.  ! Tile Flow
          conservation_data%bmp_sedt(indices_data%ihru) = 1.  ! Sediment
          conservation_data%bmp_ppt(indices_data%ihru) = 1.  ! Particulate P
          conservation_data%bmp_spt(indices_data%ihru) = 1.  ! Soluble P
          conservation_data%bmp_pnt(indices_data%ihru) =  1.  ! Particulate N
          conservation_data%bmp_snt(indices_data%ihru) = 1.  ! Soluble N
          conservation_data%bmp_bact(indices_data%ihru) = 1.  ! Bacteria

        end if

      end select

      management_data%ioper(indices_data%ihru) = management_data%ioper(indices_data%ihru) + 1
      management_data%iops = management_data%ioper(indices_data%ihru)

    end do

    return
  end subroutine schedule_ops
end module swat_schedule_ops_kernel
