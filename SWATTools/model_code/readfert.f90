module swat_readfert_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: bacteria_data, management_data, nitrogen_data, phosphorus_data
  implicit none
  private
  public :: readfert
contains

  subroutine readfert

    !> @brief this subroutine reads input parameters from the fertilizer/manure
    !!
    !! @details
    !! (i.e. nutrient) database (fert.dat)
    !! @param[in] topology_data%mfdb
    !!     maximum number of fertilizers in database
    !! @param[out] bacteria_data%bactkddb(:)
    !!     bacteria partition coefficient: 1: all bacteria in solution 0: all bacteria sorbed to
    !!     soil particles
    !! @param[out] bacteria_data%bactlpdb(:)
    !!     concentration of less persistent bacteria in manure(fertilizer) (units: # cfu/g manure)
    !! @param[out] bacteria_data%bactpdb(:)
    !!     concentration of persistent bacteria in manure(fertilizer) (units: # cfu/g manure)
    !! @param[out] management_data%fertnm(:)
    !!     name of fertilizer (units: NA)
    !! @param[out] nitrogen_data%fminn(:)
    !!     fraction of mineral N (NO3 + NH3) (units: kg minN/kg fert)
    !! @param[out] phosphorus_data%fminp(:)
    !!     fraction of mineral P (units: kg minP/kg fert)
    !! @param[out] nitrogen_data%fnh3n(:)
    !!     fraction of NH3-N in mineral N (units: kg NH3-N/kg minN)
    !! @param[out] nitrogen_data%forgn(:)
    !!     fraction of organic N (units: kg orgN/kg fert)
    !! @param[out] phosphorus_data%forgp(:)
    !!     fraction of organic P (units: kg orgP/kg fert)
    !! @par Local definitions
    !! - eof: end of file flag
    !! - it: counter which represents the array storage number of the pesticide data the array
    !! - it: storage number is used by the model to access data for a specific fertilizer
    !! - ifnum: number of fertilizer/manure. reference only
    !!


    ! Local variables
    integer(int64) :: it, ifnum, eof
    real(real64) :: ffminn, ffminp, fforgn, fforgp, ffnh3n, bctpdb, bctlpdb
    real(real64) :: bctkddb
    character (len=8) :: fnm

    ifnum = 0
    eof = 0

    do
      ! Initialize local variables
      bctkddb = 0.
      bctlpdb = 0.
      bctpdb = 0.
      ffminn = 0.
      ffminp = 0.
      ffnh3n = 0.
      fforgn = 0.
      fforgp = 0.
      fnm = ""

      read (107, 5000, iostat=eof) it, fnm, ffminn, ffminp, fforgn, &
        fforgp, ffnh3n, bctpdb, bctlpdb, bctkddb

      if (eof < 0) exit

      if (it == 0) exit

      management_data%fertnm(it) = fnm
      nitrogen_data%fminn(it) = ffminn
      phosphorus_data%fminp(it) = ffminp
      nitrogen_data%forgn(it) = fforgn
      phosphorus_data%forgp(it) = fforgp
      nitrogen_data%fnh3n(it) = ffnh3n
      bacteria_data%bactpdb(it) = bctpdb
      bacteria_data%bactlpdb(it) = bctlpdb
      bacteria_data%bactkddb(it) = bctkddb
    end do

    close (107)
    return
    ! Format changed for prem - last two bacteria inputs ok for all
    5000 format (i4, 1x, a8, 6f8.3, 2f11.0)
  end subroutine readfert
end module swat_readfert_kernel
