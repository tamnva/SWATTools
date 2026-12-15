module swat_apply_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, indices_data, pesticide_data, plant_data, soil_data, topology_data
  implicit none
  private
  public :: apply
contains

  subroutine apply

    !> @brief This subroutine applies pesticide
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
    !! @param[in] pesticide_data%ipest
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
    !! @param[in] pesticide_data%pst_dep
    !!     depth of pesticide in soil (units: kg/ha)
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
    integer(int64) :: nly

    integer(int64) :: j, kk, k, jj
    real(real64) :: xx, gc

    j = indices_data%ihru

    ! Initialize local variables
    kk = 0
    k = 0
    jj = 0
    xx = 0.

    kk = pesticide_data%ipest

    k = pesticide_data%nope(kk)

    xx = pesticide_data%pst_kg

    jj = topology_data%inum1

    ! Calculate amount of pesticide drifting onto main channel in subbasin
    xx = xx * pesticide_data%ap_ef(kk)

    ! Added for pesticide incorporation 3/31/08 gsm
    if (pesticide_data%pst_dep > 1.e-6) then
      do nly = 1, soil_data%sol_nly(j)
        if (nly == 1) then
          if (pesticide_data%pst_dep < soil_data%sol_z(nly, j)) then
            pesticide_data%sol_pst(k, j, 1) = pesticide_data%sol_pst(k, j, 1) + xx
            exit
          end if
        else
          if (pesticide_data%pst_dep > soil_data%sol_z((nly-1), j) .and. &
            pesticide_data%pst_dep < soil_data%sol_z(nly, j)) then
            pesticide_data%sol_pst(k, j, nly) = pesticide_data%sol_pst(k, j, nly) + xx
            exit
          end if
        end if
      end do
    else
      ! Added above for pesticide incorporation 3/31/08 gsm

      ! Calculate ground cover
      gc = 0.
      gc = (1.99532 - erfc(1.333 * plant_data%laiday(j) - 2.)) / 2.1
      if (gc < 0.) gc = 0.

      ! Update pesticide levels on ground and foliage
      pesticide_data%plt_pst(k, j) = pesticide_data%plt_pst(k, j) + gc * xx
      pesticide_data%sol_pst(k, j, 1) = pesticide_data%sol_pst(k, j, 1) + (1. - gc) * xx
      ! Added endif for pesticide incorporation 3/31/08 gsm
    end if

    ! Summary calculations
    if (indices_data%curyr > control_data%nyskip) then
      pesticide_data%wshd_pstap(k) = pesticide_data%wshd_pstap(k) + pesticide_data%pst_kg                    * &
        pesticide_data%ap_ef(kk) * topology_data%hru_dafr(j)
    end if

    return
  end subroutine apply
end module swat_apply_kernel
