module swat_decay_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: indices_data, pesticide_data, soil_data, topology_data
  implicit none
  private
  public :: decay
contains

  subroutine decay

    !> @brief This subroutine calculates degradation of pesticide in the soil and on
    !!
    !! @details
    !! The plants
    !! @param[in] pesticide_data%decay_f(:)
    !!     exponential of the rate constant for degradation of the pesticide on foliage
    !! @param[in] pesticide_data%decay_s(:)
    !!     exponential of the rate constant for degradation of the pesticide in soil
    !! @param[in] topology_data%hru_dafr(:)
    !!     fraction of watershed area in HRU
    !! @param[in] pesticide_data%hrupest(:)
    !!     pesticide use flag: 0: no pesticides used in HRU 1: pesticides used in HRU
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] topology_data%npmx
    !!     number of different pesticides used in the simulation
    !! @param[in] topology_data%npno(:)
    !!     array of unique pesticides used in watershed
    !! @param[in,out] pesticide_data%plt_pst(:,:)
    !!     pesticide on plant foliage (units: kg/ha)
    !! @param[in] soil_data%sol_nly(:)
    !!     number of layers in soil profile
    !! @param[in,out] pesticide_data%sol_pst(:,:,:)
    !!     pesticide in soil layer (units: kg/ha)
    !! @param[in,out] pesticide_data%wshd_pstdg(:)
    !!     amount of pesticide lost through degradation in watershed (units: kg pst/ha)
    !! @par Local definitions
    !! - j: HRU number
    !! - k: counter
    !! - kk: pesticide number from pest.dat
    !! - l: counter (soil layers)
    !! - x1: amount of pesticide present at beginning of day (units: kg/ha)
    !! - xx: amount of pesticide present at end of day (units: kg/ha)
    !!


    ! Local variables
    integer(int64) :: j, k, kk, l
    real(real64) :: x1, xx

    j = indices_data%ihru

    if (pesticide_data%hrupest(j) == 0) return

    do k = 1, topology_data%npmx
      kk = 0
      kk = topology_data%npno(k)
      if (kk > 0) then

        ! Calculate degradation in soil
        do l = 1, soil_data%sol_nly(j)
          x1 = 0.
          x1 = pesticide_data%sol_pst(k, j, l)
          if (x1 >= 0.0001) then
            xx = 0.
            xx = x1 * pesticide_data%decay_s(kk)
            pesticide_data%wshd_pstdg(k) = pesticide_data%wshd_pstdg(k) + (x1 - xx) * topology_data%hru_dafr(j)
            pesticide_data%sol_pst(k, j, l) = xx
          end if
        end do

        ! Calculate degradation off plant foliage
        x1 = 0.
        x1 = pesticide_data%plt_pst(k, j)
        if (x1 >= 0.0001) then
          xx = 0.
          xx = x1 * pesticide_data%decay_f(kk)
          pesticide_data%wshd_pstdg(k) = pesticide_data%wshd_pstdg(k) + (x1 - xx) * topology_data%hru_dafr(j)
          pesticide_data%plt_pst(k, j) = xx
        end if
      end if
    end do

    return
  end subroutine decay
end module swat_decay_kernel
