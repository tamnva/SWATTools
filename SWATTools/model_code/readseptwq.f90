module swat_readseptwq_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: septic_data
  implicit none
  private
  public :: readseptwq
contains

  subroutine readseptwq

    !> @brief this subroutine reads input parameters from the sept wq database
    !!
    !! @details
    !! (septwq.dat). Information is used when a hru has septic tank.
    !! @param[in] septic_data%msdb
    !!     maximum number of sept wq data database
    !! @param[out] septic_data%sptqs(:)
    !!     Flow rate of the septic tank effluent |per capita (units: m3/d)
    !! @param[out] septic_data%sptbodconcs(:)
    !!     Biological Oxygen Demand of the septic |tank effluent (units: mg/l)
    !! @param[out] sptnames(:)
    !!     name of septic system
    !! @param[out] septic_data%spttssconcs(:)
    !!     Concentration of total suspended solid in the |septic tank effluent (units: mg/l)
    !! @param[out] septic_data%spttnconcs(:)
    !!     Concentration of total nitrogen |in the septic tank effluent (units: mg/l)
    !! @param[out] septic_data%sptnh4concs(:)
    !!     Concentration of total phosphorus |of the septic tank effluent (units: mg/l)
    !! @param[out] septic_data%sptno3concs(:)
    !!     Concentration of nitrate |in the septic tank effluent (units: mg/l)
    !! @param[out] septic_data%sptno2concs(:)
    !!     Concentration of nitrite |in the septic tank effluent (units: mg/l)
    !! @param[out] septic_data%sptorgnconcs(:)
    !!     Concentration of organic nitrogen in |the septic tank effluent (units: mg/l)
    !! @param[out] septic_data%spttpconcs(:)
    !!     Concentration of total phosphorus in |the septic tank effluent (units: mg/l)
    !! @param[out] septic_data%sptminps(:)
    !!     Concentration of mineral phosphorus in |the septic tank effluent (units: mg/l)
    !! @param[out] septic_data%sptorgps(:)
    !!     concentration of organic phosphorus in the |septic tank effluent (units: mg/l)
    !! @param[out] septic_data%sptfcolis(:)
    !!     concentration of the facel caliform in the |septic tank effluent (units: cfu/100ml)
    !! @par Local definitions
    !! - eof: end of file flag
    !! - ist: counter which represents the array storage number of the septic data the array storage
    !! - ist: number is used by the model to access data for a specific sept type
    !! - isnum: number of septic system database (reference only)
    !! - sptfulname (:): septic tank full name description
    !!

    ! This routine was developed by C. Santhi. Inputs for this routine is provided in septwq.dat
    ! Of septic documentation. Data were compiled from Siegrist et al, 2005 and McCray et al,2007.

    ! Local variables
    integer(int64) :: idspttype, ii

    character* 4 sptnames(50)
    character*4 sptname
    character*80 titlesep
    character*70 sptfullname

    integer(int64) :: ist, isnum, eof

    real(real64) :: sptq, sptbodin, spttssconc, spttnconc, sptnh4conc, sptno3conc
    real(real64) :: sptno2conc, sptorgnconc, spttpconc, sptminp, sptorgp, sptfcoli

    isnum = 0
    eof = 0

    ! Septic database filename present in file.cio
    if (septic_data%septdb /= '             ') then
      open (171, file=septic_data%septdb)

      ! Read title lines
      do ii = 1, 4
        read (171, 5999) titlesep
      end do

      do

        sptname = ""
        idspttype = 0
        sptq = 0.
        sptbodin = 0.
        spttssconc = 0.
        spttnconc = 0.
        sptnh4conc = 0.
        sptno3conc = 0.
        sptno2conc = 0.
        sptorgnconc = 0.
        spttpconc = 0.
        sptminp = 0.
        sptorgp = 0.
        sptfcoli = 0.

        read (171, 6000, iostat=eof)ist, sptname, sptfullname, idspttype, &
          sptq, sptbodin, spttssconc, spttnconc, sptnh4conc, sptno3conc, &
          sptno2conc, sptorgnconc, spttpconc, sptminp, sptorgp, sptfcoli

        if (eof < 0) exit
        if (ist == 0) exit

        ! Assign default values for missing data
        if (sptnh4conc==0.and.sptno3conc==0) then
          sptnh4conc = spttnconc * 0.8
          sptno3conc = spttnconc * 0.2
        end if
        if (spttpconc==0.and.sptminp==0.and.sptorgp==0) then
          sptminp = 5.1
          sptorgp = 0.9
        end if

        ! Assign a flag to identify which septic system (1-26) should be selected

        sptnames(ist) = sptname
        septic_data%sptqs(ist) = sptq
        septic_data%sptbodconcs(ist) = sptbodin
        septic_data%spttssconcs(ist) = spttssconc
        septic_data%spttnconcs(ist) = spttnconc
        septic_data%sptnh4concs(ist) = sptnh4conc
        septic_data%sptno3concs(ist) = sptno3conc
        septic_data%sptno2concs(ist) = sptno2conc
        septic_data%sptorgnconcs(ist) = sptorgnconc
        septic_data%spttpconcs(ist) = spttpconc
        septic_data%sptminps(ist) = sptminp
        septic_data%sptorgps(ist) = sptorgp
        septic_data%sptfcolis(ist) = sptfcoli

      end do
    else
      return
    end if

    close (171)
    return
    5999 format (a)
    6000 format (i3, 1x, a4, 1x, a70, i4/4x, 10f8.3/4x, f8.3, f11.1)

  end subroutine readseptwq
end module swat_readseptwq_kernel
