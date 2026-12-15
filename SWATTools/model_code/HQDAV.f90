module swat_hqdav_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: hydrology_data
  implicit none
  private
  public :: hqdav
contains

  subroutine hqdav(a, cbw, qq, sss, zch, zx, chw, fpw, jrch)
    ! Adopted from APEX1501 by Jaehak Jeong 2017
    ! THIS SUBPROGRAM COMPUTES FLOW AREA AND DEPTH GIVEN RATE in a reach

    ! Input variables
    real(real64), intent (in) :: cbw, qq, sss, zch
    integer(int64), intent (in) :: jrch

    ! In out variables
    real(real64), intent (in out) :: a, zx, chw, fpw

    ! Local variables
    integer(int64) :: it, nbcf, nbcx
    real(real64) :: ach, afp, dfdz, dfq, fu, fu1, p, q, qch, qfp, r, x1, x6, zx1, zz


    real(real64) :: rfpw, rfpx
    zx=.5*zch
    rfpw = hydrology_data%ch_w(2, jrch) * 4.  ! Width of floodplain
    rfpx = sqrt(hydrology_data%ch_s(2, jrch)) * rfpw / hydrology_data%ch_n(1, jrch)

    do it=1, 10
      if (qq>hydrology_data%qcap(jrch)) then
        zx=max(zx, zch)
        zz=zx-zch
        ! COMPUTE CH FLOW ABOVE QCAP
        ach=hydrology_data%chxa(jrch)+zz*hydrology_data%ch_w(2, jrch)
        r=ach/hydrology_data%chxp(jrch)
        qch=ach*r**.66667*hydrology_data%rchx(jrch)
        chw=hydrology_data%ch_w(2, jrch)
        ! COMPUTE FP FLOW
        afp=zz*(rfpw-hydrology_data%ch_w(2, jrch))
        qfp=afp*zz**.66667*rfpx/rfpw
        q=qch+qfp
        a=ach+afp
        fpw=rfpw
        nbcf=1
      else
        x1=zx*hydrology_data%rcss(jrch)
        a=zx*(cbw+x1)
        p=cbw+2.*sss*zx
        q=a**1.66667*hydrology_data%rchx(jrch)/p**.66667
        chw=cbw+2.*x1
        fpw=0.
        nbcx=1
      end if
      fu=q-qq
      x6=max(1., qq)
      if (abs(fu/x6)<.001)exit
      if (it==1) then
        dfq=-.1*zx
      else
        dfdz=(fu-fu1)/(zx-zx1)
        dfq=fu/dfdz
      end if
      fu1=fu
      zx1=zx
      zx=zx-dfq
    end do
    return
  end subroutine hqdav
end module swat_hqdav_kernel
