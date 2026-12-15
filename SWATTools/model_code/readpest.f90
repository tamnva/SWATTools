module swat_readpest_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: pesticide_data
  implicit none
  private
  public :: readpest
contains

  subroutine readpest

    !> @brief This subroutine reads parameters from the toxin/pesticide database
    !!
    !! @details
    !! (pest.dat)
    !! @param[in] pesticide_data%mpdb
    !!     maximum number of toxins/pesticides in database
    !! @param[out] pesticide_data%ap_ef(:)
    !!     application efficiency (0-1)
    !! @param[out] pesticide_data%decay_f(:)
    !!     exponential of the rate constant for degradation of the pesticide on foliage
    !! @param[out] pesticide_data%decay_s(:)
    !!     exponential of the rate constant for degradation of the pesticide in soil
    !! @param[out] pesticide_data%hlife_f(:)
    !!     half-life of pesticide on foliage (units: days)
    !! @param[out] pesticide_data%hlife_s(:)
    !!     half-life of pesticide in soil (units: days)
    !! @param[out] pesticide_data%pname(:)
    !!     name of pesticide/toxin (units: NA)
    !! @param[out] pesticide_data%pst_wof(:)
    !!     fraction of pesticide on foliage which is washed-off by a rainfall event
    !! @param[out] pesticide_data%pst_wsol(:)
    !!     solubility of chemical in water (units: mg/L (ppm))
    !! @param[out] pesticide_data%skoc(:)
    !!     soil adsorption coefficient normalized for soil organic carbon content (units:
    !!     (mg/kg)/(mg/L))
    !! @par Local definitions
    !! - eof: end of file flag
    !! - ip: counter which represents the array storage number of the pesticide data the array
    !! - ip: storage number is used by the model to access data for a specific pesticide
    !! - ipnum: number of pesticide/toxin
    !!


    ! Local variables
    integer(int64) :: ip, eof
    character (len=17) :: pstnm
    real(real64) :: skocp, wofp, hlff, hlfs, apefp, pwsol
    eof = 0

    do
      ! Initialize local variables
      apefp = 0.0
      hlff = 0.0
      hlfs = 0.0
      pstnm = ""
      pwsol = 0.0
      skocp = 0.0
      wofp = 0.0

      read (106, 5000, iostat=eof) ip, pstnm, skocp, wofp, hlff, hlfs, &
        apefp, pwsol
      if (eof < 0) exit

      if (ip == 0) exit

      pesticide_data%pname(ip) = pstnm
      pesticide_data%skoc(ip) = skocp
      pesticide_data%pst_wof(ip) = wofp
      pesticide_data%hlife_f(ip) = hlff
      pesticide_data%hlife_s(ip) = hlfs
      pesticide_data%ap_ef(ip) = apefp
      pesticide_data%pst_wsol(ip) = pwsol

      ! Calculations: the first-order rate law for the decay of pesticides
      ! Is dP/dt = -kP where P is the amount of pesticide,
      ! T is the time and k is the rate constant for degradation. To calculate
      ! The amount of pesticide at any time after application the equation
      ! P(t) = P_o*Exp(-kt) is used where P_o is the original amount of
      ! Pesticide. k can be calculate with the equation k = 0.693/hlife.
      ! Decay_f or decay_s = Exp(-k)
      if (pesticide_data%hlife_f(ip) > 0.) then
        pesticide_data%decay_f(ip) = exp(-.693/pesticide_data%hlife_f(ip))
      else
        pesticide_data%decay_f(ip) = 0.
      end if
      if (pesticide_data%hlife_s(ip) > 0.) then
        pesticide_data%decay_s(ip) = exp(-.693/pesticide_data%hlife_s(ip))
      else
        pesticide_data%decay_s(ip) = 0.
      end if

      ! Set values for pesticide routed through main channel network
      if (ip == pesticide_data%irtpest) then
        pesticide_data%pest_sol = pesticide_data%pst_wsol(ip) * 1000.
      end if

    end do

    close (106)

    return
    5000 format (i3, a17, f10.1, f5.2, 2f8.1, f5.2, f11.3)
  end subroutine readpest
end module swat_readpest_kernel
