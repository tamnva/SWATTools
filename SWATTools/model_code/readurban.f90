module swat_readurban_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: conservation_data, input_data, nitrogen_data, phosphorus_data
  implicit none
  private
  public :: readurban
contains

  subroutine readurban

    !> @brief this subroutine reads input parameters from the urban database
    !!
    !! @details
    !! (urban.dat). Information from this database is used only if the
    !! urban buildup/washoff routines are selected for the modeling of
    !! urban areas.
    !! @param[in] topology_data%mudb
    !!     maximum number of urban landuses in database
    !! @param[out] conservation_data%curbden(:)
    !!     curb length density in HRU (units: km/ha)
    !! @param[out] conservation_data%dirtmx(:)
    !!     maximum amount of solids allowed to build up on impervious surfaces (units: kg/curb km)
    !! @param[out] conservation_data%fcimp(:)
    !!     fraction of HRU area that is classified as directly connected impervious (units:
    !!     fraction)
    !! @param[out] conservation_data%fimp(:)
    !!     fraction of HRU area that is impervious (both directly and indirectly connected) (units:
    !!     fraction)
    !! @param[out] conservation_data%thalf(:)
    !!     time for the amount of solids on impervious areas to build up to 1/2 the maximum level
    !!     (units: days)
    !! @param[out] nitrogen_data%tnconc(:)
    !!     concentration of total nitrogen in suspended solid load from impervious areas (units: mg
    !!     N/kg sed)
    !! @param[out] nitrogen_data%tno3conc(:)
    !!     concentration of NO3-N in suspended solid load from impervious areas (units: mg NO3-N/kg
    !!     sed)
    !! @param[out] phosphorus_data%tpconc(:)
    !!     concentration of total phosphorus in suspended solid load from impervious areas (units:
    !!     mg P/kg sed)
    !! @param[out] conservation_data%urbcn2(:)
    !!     SCS curve number for moisture condition II in impervious areas
    !! @param[out] conservation_data%urbcoef(:)
    !!     wash-off coefficient for removal of constituents from an impervious surface (units: 1/mm)
    !! @param[out] input_data%urbname(:)
    !!     name of urban land use (units: NA)
    !! @par Local definitions
    !! - eof: end of file flag
    !! - iu: counter which represents the array storage number of the urban data the array storage
    !! - iu: number is used by the model to access data for a specific urban land type
    !! - iunum: number of urban land type (reference only)
    !!

    ! Local variables
    real(real64) :: urbcn

    integer(int64) :: iu, iunum, eof
    character (len=4) :: unam
    real(real64) :: fimpu, fcimpu, crbdn, ucoef, dtmx, thlf, tncnc, tpcnc
    real(real64) :: tno3cnc

    iunum = 0
    eof = 0

    do
      crbdn = 0.
      dtmx = 0.
      fcimpu = 0.
      fimpu = 0.
      thlf = 0.
      tncnc = 0.
      tno3cnc = 0.
      tpcnc = 0.
      ucoef = 0.
      unam = ""

      read (108, 5000, iostat=eof) iu, unam, fimpu, fcimpu, crbdn, &
        ucoef, dtmx, thlf, tncnc, tpcnc, tno3cnc, urbcn
      if (eof < 0) exit

      if (iu == 0) exit

      input_data%urbname(iu) = unam
      conservation_data%fimp(iu) = fimpu
      conservation_data%fcimp(iu) = fcimpu
      conservation_data%curbden(iu) = crbdn
      conservation_data%urbcoef(iu) = ucoef
      conservation_data%dirtmx(iu) = dtmx
      conservation_data%thalf(iu) = thlf
      nitrogen_data%tnconc(iu) = tncnc
      phosphorus_data%tpconc(iu) = tpcnc
      nitrogen_data%tno3conc(iu) = tno3cnc
      conservation_data%urbcn2(iu) = urbcn

      ! Check values
      if (conservation_data%fimp(iu) <= 0.) conservation_data%fimp(iu) = 0.05
      if (conservation_data%fimp(iu) >= 1.) conservation_data%fimp(iu) = 0.99
      if (conservation_data%fcimp(iu) <= 0.) conservation_data%fcimp(iu) = 0.05
      if (conservation_data%fcimp(iu) >= 1.) conservation_data%fcimp(iu) = 0.99
      if (conservation_data%thalf(iu) <= 0.) conservation_data%thalf(iu) = 1.
      if (conservation_data%dirtmx(iu) <= 0.) conservation_data%dirtmx(iu) = 1000.
      if (conservation_data%urbcn2(iu) <= 0.) conservation_data%urbcn2(iu) = 98.
    end do

    close (108)
    return
    5000 format (i3, 1x, a4, 56x, 2f8.3/4x, 7f8.3, f6.1)
  end subroutine readurban
end module swat_readurban_kernel
