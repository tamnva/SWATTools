module swat_readsepticbz_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use parm, only: control_data, indices_data, septic_data
  implicit none
  private
  public :: readsepticbz
contains

  subroutine readsepticbz

    !> @brief This subroutine reads data from the septic input file (.sep).  This file
    !!
    !! @details
    !! Contains information related to septic tanks modeled or defined at the
    !! Watershed level
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[out] septic_data%bz_z(:)
    !!     Depth of biozone layer (units: mm)
    !! @param[out] septic_data%bz_thk(:)
    !!     thickness of biozone (units: mm)
    !! @param[out] septic_data%bio_bd(:)
    !!     density of biomass (units: kg/m^3)
    !! @param[out] septic_data%coeff_bod_dc(:)
    !!     BOD decay rate coefficient (units: m^3/day)
    !! @param[out] septic_data%coeff_bod_conv(:)
    !!     BOD to live bacteria biomass conversion factor
    !! @param[out] septic_data%coeff_denitr(:)
    !!     Denitrification rate coefficient
    !! @param[out] septic_data%coeff_fc1(:)
    !!     field capacity calibration parameter 1
    !! @param[out] septic_data%coeff_fc2(:)
    !!     field capacity calibration parameter 2
    !! @param[out] septic_data%coeff_fecal(:)
    !!     Fecal coliform bacteria decay rate coefficient (units: m^3/day)
    !! @param[out] septic_data%coeff_mrt(:)
    !!     mortality rate coefficient
    !! @param[out] septic_data%coeff_nitr(:)
    !!     Nitrification rate coefficient
    !! @param[out] septic_data%coeff_plq(:)
    !!     Conversion factor for plaque from TDS
    !! @param[out] septic_data%coeff_rsp(:)
    !!     respiration rate coefficient
    !! @param[out] septic_data%coeff_slg1(:)
    !!     slough-off calibration parameter
    !! @param[out] septic_data%coeff_slg2(:)
    !!     slough-off calibration parameter
    !! @param[out] septic_data%sep_cap(:)
    !!     Number of permanent residents in the hourse
    !! @param[out] septic_data%isep_typ(:)
    !!     Septic system type
    !! @param[out] septic_data%isep_opt(:)
    !!     Septic system operation flag (1=active,2=failing,3=not operated)
    !! @par Local definitions
    !! - eof: end of file flag (=-1 if eof, else =0)
    !!


    ! Local variables
    character (len=80) :: titldum
    integer(int64) :: eof

    ! Initialize variables
    eof = 0

    ! Read septic parameters
    do
      read (172, 1000) titldum
      read (172, *, iostat=eof) septic_data%isep_typ(indices_data%ihru)
      if (eof < 0) exit
      if (septic_data%isep_typ(indices_data%ihru) <= 0) return
      read (172, *, iostat=eof) septic_data%isep_iyr(indices_data%ihru)
      if (eof < 0) exit
      read (172, *, iostat=eof) septic_data%isep_opt(indices_data%ihru)
      if (eof < 0) exit
      read (172, *, iostat=eof) septic_data%sep_cap(indices_data%ihru)
      if (eof < 0) exit
      read (172, *, iostat=eof) septic_data%bz_area(indices_data%ihru)
      if (eof < 0) exit
      read (172, *, iostat=eof) septic_data%isep_tfail(indices_data%ihru)
      if (eof < 0) exit
      read (172, *, iostat=eof) septic_data%bz_z(indices_data%ihru)
      if (eof < 0) exit
      read (172, *, iostat=eof) septic_data%bz_thk(indices_data%ihru)
      if (eof < 0) exit
      read (172, *, iostat=eof) septic_data%sep_strm_dist(indices_data%ihru)
      if (eof < 0) exit
      read (172, *, iostat=eof) septic_data%sep_den(indices_data%ihru)
      if (eof < 0) exit
      read (172, *, iostat=eof) septic_data%bio_bd(indices_data%ihru)
      if (eof < 0) exit
      read (172, *, iostat=eof) septic_data%coeff_bod_dc(indices_data%ihru)
      if (eof < 0) exit
      read (172, *, iostat=eof) septic_data%coeff_bod_conv(indices_data%ihru)
      if (eof < 0) exit
      read (172, *, iostat=eof) septic_data%coeff_fc1(indices_data%ihru)
      if (eof < 0) exit
      read (172, *, iostat=eof) septic_data%coeff_fc2(indices_data%ihru)
      if (eof < 0) exit
      read (172, *, iostat=eof) septic_data%coeff_fecal(indices_data%ihru)
      if (eof < 0) exit
      read (172, *, iostat=eof) septic_data%coeff_plq(indices_data%ihru)
      if (eof < 0) exit
      read (172, *, iostat=eof) septic_data%coeff_mrt(indices_data%ihru)
      if (eof < 0) exit
      read (172, *, iostat=eof) septic_data%coeff_rsp(indices_data%ihru)
      if (eof < 0) exit
      read (172, *, iostat=eof) septic_data%coeff_slg1(indices_data%ihru)
      if (eof < 0) exit
      read (172, *, iostat=eof) septic_data%coeff_slg2(indices_data%ihru)
      if (eof < 0) exit
      read (172, *, iostat=eof) septic_data%coeff_nitr(indices_data%ihru)
      if (eof < 0) exit
      read (172, *, iostat=eof) septic_data%coeff_denitr(indices_data%ihru)
      if (eof < 0) exit
      read (172, *, iostat=eof) septic_data%coeff_pdistrb(indices_data%ihru)
      if (eof < 0) exit
      read (172, *, iostat=eof) septic_data%coeff_psorpmax(indices_data%ihru)
      if (eof < 0) exit
      read (172, *, iostat=eof) septic_data%coeff_solpslp(indices_data%ihru)
      if (eof < 0) exit
      read (172, *, iostat=eof) septic_data%coeff_solpintc(indices_data%ihru)
      exit
    end do

    septic_data%coeff_mrt(indices_data%ihru) = 0.01 * septic_data%coeff_mrt(indices_data%ihru)
    septic_data%coeff_rsp(indices_data%ihru) = 0.01 * septic_data%coeff_rsp(indices_data%ihru)
    septic_data%coeff_slg1(indices_data%ihru) = 0.001 * septic_data%coeff_slg1(indices_data%ihru)
    septic_data%coeff_nitr(indices_data%ihru) = 0.01 * septic_data%coeff_nitr(indices_data%ihru)
    septic_data%coeff_denitr(indices_data%ihru) = 0.01 * septic_data%coeff_denitr(indices_data%ihru)

    ! Convert QSTE from volume to depth unit, mm
    septic_data%qstemm(indices_data%ihru) = septic_data%sptqs(septic_data%isep_typ(indices_data%ihru)) * septic_data%sep_cap(indices_data%ihru) / &
      septic_data%bz_area(indices_data%ihru) * 1000.

    ! Set default values for undefined parameters
    if (septic_data%isep_iyr(indices_data%ihru)==0) septic_data%isep_iyr(indices_data%ihru) = control_data%iyr
    if (septic_data%bz_z(indices_data%ihru) <= 1.e-6) septic_data%bz_z(indices_data%ihru) = 500.
    if (septic_data%bz_thk(indices_data%ihru) <= 1.e-6) septic_data%bz_thk(indices_data%ihru) = 20.
    if (septic_data%bio_bd(indices_data%ihru) <= 1.e-6) septic_data%bio_bd(indices_data%ihru) = 1000.
    if (septic_data%coeff_bod_dc(indices_data%ihru) <= 1.e-6) septic_data%coeff_bod_dc(indices_data%ihru) = 9.33
    if (septic_data%coeff_bod_conv(indices_data%ihru) <= 1.e-6) septic_data%coeff_bod_conv(indices_data%ihru) = 0.42
    if (septic_data%coeff_fc1(indices_data%ihru) <= 1.e-6) septic_data%coeff_fc1(indices_data%ihru) = 30.0
    if (septic_data%coeff_fc2(indices_data%ihru) <= 1.e-6) septic_data%coeff_fc2(indices_data%ihru) = 0.7
    if (septic_data%coeff_fecal(indices_data%ihru) <= 1.e-6) septic_data%coeff_fecal(indices_data%ihru) = 0.11
    if (septic_data%coeff_plq(indices_data%ihru) <= 1.e-6) septic_data%coeff_plq(indices_data%ihru) = 0.10
    if (septic_data%coeff_mrt(indices_data%ihru) <= 1.e-6) septic_data%coeff_mrt(indices_data%ihru) = 0.025
    if (septic_data%coeff_rsp(indices_data%ihru) <= 1.e-6) septic_data%coeff_rsp(indices_data%ihru) = 0.0156
    if (septic_data%coeff_slg1(indices_data%ihru) <= 1.e-6) septic_data%coeff_slg1(indices_data%ihru) = 4.e-8
    if (septic_data%coeff_slg2(indices_data%ihru) <= 1.e-6) septic_data%coeff_slg2(indices_data%ihru) = 1.5
    if (septic_data%coeff_nitr(indices_data%ihru) <= 1.e-6) septic_data%coeff_nitr(indices_data%ihru) = 0.086
    if (septic_data%coeff_denitr(indices_data%ihru) <= 1.e-6) septic_data%coeff_denitr(indices_data%ihru) = 0.00432

    close (172)
    1000 format (a)
    return
  end subroutine readsepticbz
end module swat_readsepticbz_kernel
