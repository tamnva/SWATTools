module swat_washp_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: indices_data, pesticide_data, topology_data
  implicit none
  private
  public :: washp
contains

  subroutine washp

    !> @brief This subroutine calculates the amount of pesticide washed off the plant
    !!
    !! @details
    !! Foliage and onto the soil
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
    !! @param[in] pesticide_data%pst_wof(:)
    !!     fraction of pesticide on foliage which is washed-off by a rainfall event
    !! @param[in,out] pesticide_data%sol_pst(:,:,1)
    !!     pesticide in first layer of soil (units: kg/ha)
    !! @par Local definitions
    !! - j: HRU number
    !! - k: counter
    !! - kk: pesticide number from pest.dat
    !! - xx: amount of pesticide washed off foliage (units: kg/ha)
    !!


    ! Local variables
    integer(int64) :: j, k, kk
    real(real64) :: xx

    j = indices_data%ihru

    if (pesticide_data%hrupest(j) == 0) return

    do k = 1, topology_data%npmx
      kk = 0
      kk = topology_data%npno(k)
      if (pesticide_data%plt_pst(k, j) >= 0.0001) then
        if (kk > 0) then
          xx = 0.
          xx = pesticide_data%pst_wof(kk) * pesticide_data%plt_pst(k, j)
          if (xx > pesticide_data%plt_pst(k, j)) xx = pesticide_data%plt_pst(k, j)

          pesticide_data%sol_pst(k, j, 1) = pesticide_data%sol_pst(k, j, 1) + xx
          pesticide_data%plt_pst(k, j) = pesticide_data%plt_pst(k, j) - xx
        end if
      end if
    end do

    return
  end subroutine washp
end module swat_washp_kernel
