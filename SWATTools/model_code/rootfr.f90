module swat_rootfr_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: indices_data, plant_data, soil_data
  implicit none
  private
  public :: rootfr
contains

  subroutine rootfr
    ! This subroutine distributes dead root mass through the soil profile
    ! Code developed by Armen R. Kemanian in 2008
    ! March, 2009 further adjustments expected

    ! Local variables
    real(real64) :: a, b, c, d, xx, xx1, xx2

    real(real64) :: sol_thick(soil_data%sol_nly(indices_data%ihru))
    real(real64) :: cum_rd, cum_d, cum_rf, x1, x2
    integer(int64) :: k, l, jj

    jj = indices_data%ihru

    if (soil_data%stsol_rd(jj) < 1.e-6) then
      plant_data%rtfr(1) = 1
      return
    end if

    ! Normalized Root Density = 1.15*exp[-11.7*NRD] + 0.022, where NRD = normalized rooting depth
    ! Parameters of Normalized Root Density Function from Dwyer et al 19xx
    a = 1.15
    b = 11.7
    c = 0.022
    d = 0.12029  ! Integral of Normalized Root Distribution Function
    ! From 0 to 1 (normalized depth) = 0.12029

    l = 0
    k = 0
    cum_d = 0.
    cum_rf = 0.
    sol_thick(:) = 0.
    plant_data%rtfr = 0.

    do l=1, soil_data%sol_nly(jj)
      if (l == 1) then
        sol_thick(l) = soil_data%sol_z(l, jj)
      else
        sol_thick(l) = soil_data%sol_z(l, jj) - soil_data%sol_z(l-1, jj)
      end if

      cum_d = cum_d + sol_thick(l)
      if (cum_d >= soil_data%stsol_rd(jj)) cum_rd = soil_data%stsol_rd(jj)
      if (cum_d < soil_data%stsol_rd(jj)) cum_rd = cum_d
      x1 = (cum_rd - sol_thick(l)) / soil_data%stsol_rd(jj)
      x2 = cum_rd / soil_data%stsol_rd(jj)
      xx1 = -b * x1
      if (xx1 > 20.) xx1 = 20.
      xx2 = -b * x2
      if (xx2 > 20.) xx2 = 20.
      plant_data%rtfr(l)=(a/b*(exp(xx1) - exp(xx2)) + c *(x2 - x1)) / d
      xx = cum_rf
      cum_rf = cum_rf + plant_data%rtfr(l)
      if (cum_rf > 1.) then
        plant_data%rtfr(l) = 1. - xx
        cum_rf = 1.0
      end if
      k = l
      if (cum_rd >= soil_data%stsol_rd(jj)) exit

    end do

    ! Ensures that cumulative fractional root distribution = 1
    do l=1, soil_data%sol_nly(jj)
      plant_data%rtfr(l) = plant_data%rtfr(l) / cum_rf
      if (l == k) exit  ! Exits loop on the same layer as the previous loop
    end do

  end subroutine rootfr
end module swat_rootfr_kernel
