module swat_readops_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_jdt_kernel, only: jdt
  use parm, only: conservation_data, control_data, hydrology_data, indices_data, management_data, &
    & plant_data, salinity_data, topology_data
  implicit none
  private
  public :: readops
contains

  subroutine readops

    !> @brief This subroutine reads data from the HRU/subbasin management input file
    !!
    !! @details
    !! (.mgt). This file contains data related to management practices used in
    !! The HRU/subbasin.
    !! |urban.dat
    !! |daily
    !! @par Local definitions
    !! - eof: end of file flag (=-1 if eof, else = 0)
    !! - day: day operation occurs
    !! - mgt_op: operation code number 0 end of rotation year 1 plant/beginning of growing season
    !! - mgt1i: first management parameter out of .mgt file (definition changes depending on mgt_op)
    !! - mgt2i: second management parameter out of .mgt file (definition changes depending on
    !! - mgt2i: mgt_op)
    !! - mgt3i: third management parameter out of .mgt file (definition changes depending on mgt_op)
    !! - mgt4: fourth management parameter out of .mgt file (definition changes depending on mgt_op)
    !! - mgt5: fifth management parameter out of .mgt file (definition changes depending on mgt_op)
    !! - mgt6: sixth management parameter out of .mgt file (definition changes depending on mgt_op)
    !! - mgt7: seventh management parameter out of .mgt file (definition changes depending on
    !! - mgt7: mgt_op)
    !! - mgt8: eighth management parameter out of .mgt file (definition changes depending on mgt_op)
    !! - mgt9: ninth management parameter out of .mgt file (definition changes depending on mgt_op)
    !! - titldum: title line from input dataset (units: NA)
    !! - conservation_data%vfscon(:): Fraction of the total runoff from the entire field entering
    !! - conservation_data%vfscon(:): the most concentrated 10% of the VFS.
    !! - conservation_data%vfsratio(:): Field area/VFS area ratio
    !! - conservation_data%vfsch(:): Fraction of flow entering the most concentrated 10% of the VFS.
    !! - conservation_data%vfsch(:): which is fully channelized
    !! - conservation_data%grwat_n(:): Mannings's n for grassed waterway
    !! - conservation_data%grwat_i(:): Flag for the simulation of grass waterways gwat_i = 0
    !! - conservation_data%grwat_i(:): inactive = 1 active
    !! - conservation_data%grwat_l(:): Length of grass Waterway (units: km)
    !! - conservation_data%grwat_w(:): Average width of grassed waterway (units: m)
    !! - conservation_data%grwat_d(:): Depth of grassed waterway from top of bank to bottom (units:
    !! - conservation_data%grwat_d(:): m)
    !! - conservation_data%grwat_s(:): Average slope of grassed waterway channel (units: m)
    !! - conservation_data%grwat_spcon(:): Linear parameter for calculating sediment in grassed
    !! - conservation_data%grwat_spcon(:): waterways
    !! @par Called routines
    !! - SWAT: Jdt
    !!

    ! Local variables
    integer(int64) :: iyear

    character (len=80) :: titldum
    integer(int64) :: eof
    integer(int64) :: mon, day, mgt_op, mgt2i, mgt1i
    real(real64) :: mgt3, mgt4, mgt5, mgt6, mgt7, mgt8, mgt9, mgt10, mgt11, mgt12, &
      mgt13, mgt14, mgt15, mgt16, mgt17, mgt18, mgt19, mgt20, mgt21, mgt22, mgt23

    read (111, 5000, end=999) titldum

    ! Read scheduled operations

    management_data%iops = 0

    do
      mon = 0
      day = 0
      iyear = 0.
      mgt_op = 0
      mgt1i = 0
      mgt2i = 0
      mgt3 = 0.
      mgt4 = 0.
      mgt5 = 0.
      mgt6 = 0
      mgt7 = 0.
      mgt8 = 0.
      mgt9 = 0.

      read (111, 5200, iostat=eof) mon, day, iyear, mgt_op, mgt1i, &
        mgt2i, mgt3, mgt4, mgt5, mgt6, mgt7, mgt8, mgt9, mgt10, mgt11, &
        mgt12, mgt13, mgt14, mgt15, mgt16, mgt17, mgt18, mgt19, mgt20, &
        mgt21, mgt22, mgt23
      if (eof < 0) exit
      management_data%iops = management_data%iops + 1
      management_data%iopday(management_data%iops, indices_data%ihru) = jdt (control_data%ndays, day, mon)
      management_data%iopyr(management_data%iops, indices_data%ihru) = iyear
      management_data%mgt_ops(management_data%iops, indices_data%ihru) = mgt_op

      select case (mgt_op)

      case (0)  ! End of operations file

      case (1)  ! Terracing
        conservation_data%terr_p(management_data%iops, indices_data%ihru) = mgt4
        conservation_data%terr_cn(management_data%iops, indices_data%ihru) = mgt5
        conservation_data%terr_sl(management_data%iops, indices_data%ihru) = mgt6

      case (2)  ! Tile drainage
        hydrology_data%drain_d(management_data%iops, indices_data%ihru) = mgt4
        hydrology_data%drain_t(management_data%iops, indices_data%ihru) = mgt5
        hydrology_data%drain_g(management_data%iops, indices_data%ihru) = mgt6
        if (mgt7 < 1.e-6) mgt7 = 6000.0
        hydrology_data%drain_idep(management_data%iops, indices_data%ihru) = mgt7

      case (3)  ! Contouring
        conservation_data%cont_cn(management_data%iops, indices_data%ihru) = mgt4
        conservation_data%cont_p(management_data%iops, indices_data%ihru) =  mgt5

      case (4)  ! Filter
        conservation_data%filter_i(management_data%iops, indices_data%ihru) = mgt1i  ! On off flag
        conservation_data%filter_ratio(management_data%iops, indices_data%ihru) = mgt3
        conservation_data%filter_con(management_data%iops, indices_data%ihru) = mgt4
        conservation_data%filter_ch(management_data%iops, indices_data%ihru) = mgt5

      case (5)  ! Strip cropping
        conservation_data%strip_n(management_data%iops, indices_data%ihru) = mgt4
        conservation_data%strip_cn(management_data%iops, indices_data%ihru) = mgt5
        conservation_data%strip_c(management_data%iops, indices_data%ihru) = mgt6
        conservation_data%strip_p(management_data%iops, indices_data%ihru) = mgt7

      case (6)  ! Fire
        management_data%fire_cn(management_data%iops, indices_data%ihru) = mgt4

      case (7)  ! Grass waterways
        conservation_data%gwati(management_data%iops, indices_data%ihru) = mgt1i
        conservation_data%gwatn(management_data%iops, indices_data%ihru) = mgt3
        conservation_data%gwatspcon(management_data%iops, indices_data%ihru) = mgt4
        conservation_data%gwatd(management_data%iops, indices_data%ihru) = mgt5
        conservation_data%gwatw(management_data%iops, indices_data%ihru) = mgt6
        conservation_data%gwatl(management_data%iops, indices_data%ihru) = mgt7
        conservation_data%gwats(management_data%iops, indices_data%ihru) = mgt8
        ! Set defaults
        ! Mannings via Fiener, 2006
        if (conservation_data%gwatn(management_data%iops, indices_data%ihru) <=0.) conservation_data%gwatn(management_data%iops, indices_data%ihru) = 0.35
        ! Length based on one side of a square HRU
        if (conservation_data%gwatl(management_data%iops, indices_data%ihru) <=0.) conservation_data%gwatl(management_data%iops, indices_data%ihru) = topology_data%hru_km(indices_data%ihru)**.5
        ! Default to a workable depth based on with and 8:1 sideslopes
        if (conservation_data%gwatd(management_data%iops, indices_data%ihru) <= 0.) then
          conservation_data%gwatd(management_data%iops, indices_data%ihru) = 3. / 64. * conservation_data%gwatw(management_data%iops, indices_data%ihru)
        end if
        ! Default to 3/4 HRU slope
        if (conservation_data%gwats(management_data%iops, indices_data%ihru) <=0.) conservation_data%gwats(management_data%iops, indices_data%ihru) = hydrology_data%hru_slp(indices_data%ihru)*.75
        ! Default sed coeff to 0.005
        if (conservation_data%gwatspcon(management_data%iops, indices_data%ihru)<= 0.) conservation_data%gwatspcon(management_data%iops, indices_data%ihru) = 0.005

      case (8)  ! Plant parameter update
        plant_data%cropno_upd(management_data%iops, indices_data%ihru) = mgt1i
        plant_data%hi_upd(management_data%iops, indices_data%ihru) = mgt4
        plant_data%laimx_upd(management_data%iops, indices_data%ihru) = mgt5

        ! Case (9) !! Residue Managment  mjw
        ! Force residue to a minimum value regardless of tillage.		mjw
        ! Conservation_data%so_res_flag(iops,ihru) = mgt1i !!mjw
        ! Conservation_data%so_res(iops,ihru) = mgt4 !!mjw

      case (10)  ! Generic Conservation Practice  mjw
        ! Get user defined removal eff and use these		mjw
        conservation_data%ro_bmp_flag(management_data%iops, indices_data%ihru) = mgt1i  ! Flag to turn on or off user BMP

        ! Surface runoff removal efficiency
        conservation_data%ro_bmp_flo(management_data%iops, indices_data%ihru) = mgt3  ! Flow
        conservation_data%ro_bmp_sed(management_data%iops, indices_data%ihru) = mgt4  ! Sediment
        conservation_data%ro_bmp_pp(management_data%iops, indices_data%ihru) = mgt5  ! Particulate P
        conservation_data%ro_bmp_sp(management_data%iops, indices_data%ihru) = mgt6  ! Soluble P
        conservation_data%ro_bmp_pn(management_data%iops, indices_data%ihru) = mgt7  ! Particulate N
        conservation_data%ro_bmp_sn(management_data%iops, indices_data%ihru) = mgt8  ! Soluble N
        conservation_data%ro_bmp_bac(management_data%iops, indices_data%ihru) = mgt9  ! Bacteria
        ! Subsurface - lateral soil and groundwater
        conservation_data%ro_bmp_flos(management_data%iops, indices_data%ihru) = mgt10  ! Flow
        conservation_data%ro_bmp_seds(management_data%iops, indices_data%ihru) = mgt11  ! Sediment
        conservation_data%ro_bmp_pps(management_data%iops, indices_data%ihru) = mgt12  ! Particulate P
        conservation_data%ro_bmp_sps(management_data%iops, indices_data%ihru) = mgt13  ! Soluble P
        conservation_data%ro_bmp_pns(management_data%iops, indices_data%ihru) = mgt14  ! Particulate N
        conservation_data%ro_bmp_sns(management_data%iops, indices_data%ihru) = mgt15  ! Soluble N
        conservation_data%ro_bmp_bacs(management_data%iops, indices_data%ihru) = mgt16  ! Bacteria
        ! Tile flow removal efficiency
        conservation_data%ro_bmp_flot(management_data%iops, indices_data%ihru) = mgt17  ! Flow
        conservation_data%ro_bmp_sedt(management_data%iops, indices_data%ihru) = mgt18  ! Sediment
        conservation_data%ro_bmp_ppt(management_data%iops, indices_data%ihru) = mgt19  ! Particulate P
        conservation_data%ro_bmp_spt(management_data%iops, indices_data%ihru) = mgt20  ! Soluble P
        conservation_data%ro_bmp_pnt(management_data%iops, indices_data%ihru) = mgt21  ! Particulate N
        conservation_data%ro_bmp_snt(management_data%iops, indices_data%ihru) = mgt22  ! Soluble N
        conservation_data%ro_bmp_bact(management_data%iops, indices_data%ihru) = mgt23  ! Bacteria

      case (11)  ! Generic Salt concentration loading from HRU through various pathways Srini
        ! Get user defined salt loading -- Srini
        salinity_data%salt_flag(management_data%iops, indices_data%ihru) = mgt1i  ! Flag to turn on or off user Salt modeling, specify # of salt constituents
        salinity_data%bmp_salt(indices_data%ihru) = management_data%iops

        ! Surface runoff salt concentrations
        salinity_data%sro_salt(management_data%iops, indices_data%ihru, 1) = mgt3  ! Salt conc constituent 1
        salinity_data%sro_salt(management_data%iops, indices_data%ihru, 2) = mgt4  ! Salt conc constituent 2
        salinity_data%sro_salt(management_data%iops, indices_data%ihru, 3) = mgt5  ! Salt conc constituent 3
        salinity_data%sro_salt(management_data%iops, indices_data%ihru, 4) = mgt6  ! Salt conc constituent 4
        salinity_data%sro_salt(management_data%iops, indices_data%ihru, 5) = mgt7  ! Salt conc constituent 5
        salinity_data%sro_salt(management_data%iops, indices_data%ihru, 6) = mgt8  ! Salt conc constituent 6
        salinity_data%sro_salt(management_data%iops, indices_data%ihru, 7) = mgt9  ! Salt conc constituent 7
        salinity_data%sro_salt(management_data%iops, indices_data%ihru, 8) = mgt10  ! Salt conc constituent 8
        salinity_data%sro_salt(management_data%iops, indices_data%ihru, 9) = mgt11  ! Salt conc constituent 9
        salinity_data%sro_salt(management_data%iops, indices_data%ihru, 10) = mgt12  ! Salt conc constituent 10

        read (111, 5200, iostat=eof) mon, day, iyear, mgt_op, mgt1i, &
          mgt2i, mgt3, mgt4, mgt5, mgt6, mgt7, mgt8, mgt9, mgt10, mgt11, &
          mgt12, mgt13, mgt14, mgt15, mgt16, mgt17, mgt18, mgt19, mgt20, &
          mgt21, mgt22, mgt23
        if (eof < 0) exit

        ! Subsurface - lateral flow salt concentration
        salinity_data%slt_salt(management_data%iops, indices_data%ihru, 1) = mgt3  ! Salt conc constituent 1
        salinity_data%slt_salt(management_data%iops, indices_data%ihru, 2) = mgt4  ! Salt conc constituent 2
        salinity_data%slt_salt(management_data%iops, indices_data%ihru, 3) = mgt5  ! Salt conc constituent 3
        salinity_data%slt_salt(management_data%iops, indices_data%ihru, 4) = mgt6  ! Salt conc constituent 4
        salinity_data%slt_salt(management_data%iops, indices_data%ihru, 5) = mgt7  ! Salt conc constituent 5
        salinity_data%slt_salt(management_data%iops, indices_data%ihru, 6) = mgt8  ! Salt conc constituent 6
        salinity_data%slt_salt(management_data%iops, indices_data%ihru, 7) = mgt9  ! Salt conc constituent 7
        salinity_data%slt_salt(management_data%iops, indices_data%ihru, 8) = mgt10  ! Salt conc constituent 8
        salinity_data%slt_salt(management_data%iops, indices_data%ihru, 9) = mgt11  ! Salt conc constituent 9
        salinity_data%slt_salt(management_data%iops, indices_data%ihru, 10) = mgt12  ! Salt conc constituent 10

        read (111, 5200, iostat=eof) mon, day, iyear, mgt_op, mgt1i, &
          mgt2i, mgt3, mgt4, mgt5, mgt6, mgt7, mgt8, mgt9, mgt10, mgt11, &
          mgt12, mgt13, mgt14, mgt15, mgt16, mgt17, mgt18, mgt19, mgt20, &
          mgt21, mgt22, mgt23
        if (eof < 0) exit

        ! Gw - groundwater flow salt concentration
        salinity_data%gw_salt(management_data%iops, indices_data%ihru, 1) = mgt3  ! Salt conc constituent 1
        salinity_data%gw_salt(management_data%iops, indices_data%ihru, 2) = mgt4  ! Salt conc constituent 2
        salinity_data%gw_salt(management_data%iops, indices_data%ihru, 3) = mgt5  ! Salt conc constituent 3
        salinity_data%gw_salt(management_data%iops, indices_data%ihru, 4) = mgt6  ! Salt conc constituent 4
        salinity_data%gw_salt(management_data%iops, indices_data%ihru, 5) = mgt7  ! Salt conc constituent 5
        salinity_data%gw_salt(management_data%iops, indices_data%ihru, 6) = mgt8  ! Salt conc constituent 6
        salinity_data%gw_salt(management_data%iops, indices_data%ihru, 7) = mgt9  ! Salt conc constituent 7
        salinity_data%gw_salt(management_data%iops, indices_data%ihru, 8) = mgt10  ! Salt conc constituent 8
        salinity_data%gw_salt(management_data%iops, indices_data%ihru, 9) = mgt11  ! Salt conc constituent 9
        salinity_data%gw_salt(management_data%iops, indices_data%ihru, 10) = mgt12  ! Salt conc constituent 10

        read (111, 5200, iostat=eof) mon, day, iyear, mgt_op, mgt1i, &
          mgt2i, mgt3, mgt4, mgt5, mgt6, mgt7, mgt8, mgt9, mgt10, mgt11, &
          mgt12, mgt13, mgt14, mgt15, mgt16, mgt17, mgt18, mgt19, mgt20, &
          mgt21, mgt22, mgt23
        if (eof < 0) exit

        ! Tile flow salt concentration
        salinity_data%tile_salt(management_data%iops, indices_data%ihru, 1) = mgt3  ! Salt conc constituent 1
        salinity_data%tile_salt(management_data%iops, indices_data%ihru, 2) = mgt4  ! Salt conc constituent 2
        salinity_data%tile_salt(management_data%iops, indices_data%ihru, 3) = mgt5  ! Salt conc constituent 3
        salinity_data%tile_salt(management_data%iops, indices_data%ihru, 4) = mgt6  ! Salt conc constituent 4
        salinity_data%tile_salt(management_data%iops, indices_data%ihru, 5) = mgt7  ! Salt conc constituent 5
        salinity_data%tile_salt(management_data%iops, indices_data%ihru, 6) = mgt8  ! Salt conc constituent 6
        salinity_data%tile_salt(management_data%iops, indices_data%ihru, 7) = mgt9  ! Salt conc constituent 7
        salinity_data%tile_salt(management_data%iops, indices_data%ihru, 8) = mgt10  ! Salt conc constituent 8
        salinity_data%tile_salt(management_data%iops, indices_data%ihru, 9) = mgt11  ! Salt conc constituent 9
        salinity_data%tile_salt(management_data%iops, indices_data%ihru, 10) = mgt12  ! Salt conc constituent 10

      end select
    end do

    close (111)

    999 return
    5000 format (a)
    5200 format (1x, i2, 1x, i2, 5x, i4, 1x, i2, 1x, i4, 1x, i3, 1x, f6.2, 1x, f12.5, 1x, &
      f6.2, 1x, f11.5, 1x, f8.2, 1x, f6.2, 1x, 16f5.2)
  end subroutine readops
end module swat_readops_kernel
