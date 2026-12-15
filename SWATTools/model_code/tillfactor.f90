module swat_tillfactor_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: management_data, soil_data
  implicit none
  private
  public :: tillfactor
contains

  subroutine tillfactor(jj, bmix, emix, dtil, sol_thick)
    !
    ! Armen 16 January 2008
    ! This procedure increases tillage factor (tillagef(l,jj) per layer for each operation
    ! The tillage factor settling will depend of soil moisture (tentatively) and must be called every day
    ! For simplicity the settling is calculated now at the soil carbon sub because soil water content is available

    ! The tillage factor depends on the cumulative soil disturbance rating = csdr
    ! For simplicity, csdr is a function of emix
    ! First step is to calculate "current" csdr by inverting tillage factor function
    ! The effect of texture on tillage factor (ZZ) is removed first (and recovered at the end of the procedure)
    ! Since the tillage factor function is non linear, iterations are needed
    ! XX = 0.5 is the initial value that works OK for the range of values observed
    ! If a layer is only partially tilled then emix is corrected accordingly
    ! Input variables
    integer(int64), intent (in) :: jj
    real(real64), intent (in) :: bmix
    real(real64), intent(in) :: dtil
    real(real64), intent(in) :: sol_thick(soil_data%sol_nly(jj))

    ! In out variables
    real(real64), intent(inout) :: emix

    ! Local variables
    real(real64) :: csdr, xx, xx1, xx2, yy, zz

    integer(int64) :: l, m1, m2

    emix = emix - bmix  ! This is to avoid affecting tillage factor with biological mixing

    if (emix > 0.) then

      do l=1, soil_data%sol_nly(jj)

        if (soil_data%sol_z(l, jj) <= dtil) then
          emix = emix
        ! Codex change (2026-12-05): avoid referencing layer 0 for the top soil layer.
        else if (l > 1) then
          if (soil_data%sol_z(l, jj) > dtil .and. soil_data%sol_z(l-1, jj) < dtil) then
            emix = emix * (dtil - soil_data%sol_z(l-1, jj)) / sol_thick(l)
          else
            emix = 0.
          end if
        else
          emix = 0.
        end if

        ! To save computation time if emix = 0 here then the other layers can be avoided
        ! Tillage always proceeds from top to bottom
        if (emix == 0.) exit

        xx = 0.
        zz = 3. + (8. - 3.) * exp(-5.5 * soil_data%sol_clay(l, jj)/100.)
        yy = management_data%tillagef(l, jj) / zz
        m1 = 1
        m2 = 2

        ! Empirical solution for x when y is known and y=x/(x+exp(m1-m2*x))
        if (yy > 0.01) then
          xx1 = yy ** exp(-0.13 + 1.06 * yy)
          xx2 = exp(0.64 + 0.64 * yy ** 100.)
          xx = xx1 * xx2
        end if

        csdr = xx + emix
        management_data%tillagef(l, jj) = zz * (csdr / (csdr + exp(m1 - m2 * csdr)))

      end do

    end if

    return
  end subroutine tillfactor
end module swat_tillfactor_kernel
