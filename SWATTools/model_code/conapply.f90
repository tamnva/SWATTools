module swat_conapply_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, indices_data, management_data, nitrogen_data, pesticide_data, &
    & phosphorus_data, plant_data, topology_data, water_state_data
  implicit none
  private
  public :: conapply
contains

  subroutine conapply

    !> @brief This subroutine applies continuous pesticide
    !!
    !! @param[in] pesticide_data%ap_ef(:)
    !!     application efficiency (0-1)
    !! @param[in] indices_data%curyr
    !!     current year of simulation
    !! @param[in,out] pesticide_data%drift(:)
    !!     amount of pesticide drifting onto main channel in subbasin (units: kg)
    !! @param[in] pesticide_data%driftco(:)
    !!     coefficient for pesticide drift directly onto stream
    !! @param[in] topology_data%hru_dafr(:)
    !!     fraction of watershed area in HRU (units: km**2/km**2)
    !! @param[in] topology_data%hru_km(:)
    !!     area of HRU in square kilometers (units: km**2)
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] pesticide_data%ipest(:,:,:)
    !!     pesticide identification number from pest.dat
    !! @param[in] pesticide_data%irtpest
    !!     the sequence number of the pesticide type in NPNO(:) which is to be routed through the
    !!     watershed
    !! @param[in] plant_data%laiday(:)
    !!     leaf area index
    !! @param[in] pesticide_data%nope(:)
    !!     sequence number of pesticide in NPNO(:)
    !! @param[in] management_data%nro(:)
    !!     sequence number of year in rotation
    !! @param[in] control_data%nyskip
    !!     number of years to skip output summarization/printing
    !! @param[in,out] pesticide_data%plt_pst(:,:)
    !!     pesticide on plant foliage (units: kg/ha)
    !! @param[in] pesticide_data%pst_kg
    !!     amount of pesticide applied to HRU (units: kg/ha)
    !! @param[in,out] pesticide_data%sol_pst(:,:,1)
    !!     pesticide in first layer of soil (units: kg/ha)
    !! @param[in,out] pesticide_data%wshd_pstap(:)
    !!     total amount of pesticide type applied in watershed during simulation (units: kg/ha)
    !! @par Local definitions
    !! - gc: fraction of ground covered by plant foliage
    !! - j: HRU number
    !! - jj: subbasin number
    !! - k: sequence number of pesticide in NPNO(:)
    !! - kk: pesticide identification number from pest.dat
    !! - xx: amount of pesticide applied to HRU (units: kg/ha)
    !! @par Called routines
    !! - SWAT: Erfc
    !!


    ! Local variables
    integer(int64) :: j, kk, k, jj
    real(real64) :: xx, gc

    j = indices_data%ihru

    ! If continuous pesticide not currently on, check to see if it is time
    ! To initialize continuous pesticide

    if (pesticide_data%iday_pest(j) == pesticide_data%ipst_freq(j)) then
      ! Apply pesticide
      ! Reset frequency counter
      pesticide_data%iday_pest(j) = 1

      ! Initialize local variables
      kk = 0
      k = 0
      jj = 0
      xx = 0.

      kk = pesticide_data%cpst_id(j)
      k = pesticide_data%nope(kk)
      xx = pesticide_data%cpst_kg(j)
      jj = topology_data%inum1

      ! Calculate amount of pesticide drifting onto main channel in subbasin
      xx = xx * pesticide_data%ap_ef(kk)

      ! Calculate ground cover
      gc = 0.
      gc = (1.99532 - erfc(1.333 * plant_data%laiday(j) - 2.)) / 2.1
      if (gc < 0.) gc = 0.

      ! Update pesticide levels on ground and foliage
      pesticide_data%plt_pst(k, j) = pesticide_data%plt_pst(k, j) + gc * xx
      pesticide_data%sol_pst(k, j, 1) = pesticide_data%sol_pst(k, j, 1) + (1. - gc) * xx

      if (management_data%imgt == 1) then
        write (143, 1000) topology_data%subnum(j), topology_data%hruno(j), control_data%iyr, indices_data%i_mo, control_data%iida, &
          topology_data%hru_km(j), "         ", &
          "CONT PEST", plant_data%phubase(j), plant_data%phuacc(j), water_state_data%sol_sw(j), plant_data%bio_ms(j), &
          plant_data%sol_rsd(1, j), nitrogen_data%sol_sumno3(j), phosphorus_data%sol_sumsolp(j), pesticide_data%cpst_kg(j)
      end if

    else
      pesticide_data%iday_pest(j) = pesticide_data%iday_pest(j) + 1
    end if

    ! Summary calculations
    if (indices_data%curyr > control_data%nyskip) then
      pesticide_data%wshd_pstap(k) = pesticide_data%wshd_pstap(k) + pesticide_data%pst_kg                     * &
        pesticide_data%ap_ef(kk) * topology_data%hru_dafr(j)
    end if

    ! Check to set if continuous pesticide period is over
    if (pesticide_data%ndcpst(j) == pesticide_data%pest_days(j)) then
      pesticide_data%icpst(j) = 0
      pesticide_data%ndcpst(j) = 0
      pesticide_data%iday_pest(j) = 0
      pesticide_data%ncpest(j) = pesticide_data%ncpest(j) + 1
    end if

    1000 format (a5, 1x, a7, 3i6, 1x, e10.5, 1x, 2a15, 7f10.2, 20x, f10.2)
    return
  end subroutine conapply
end module swat_conapply_kernel
