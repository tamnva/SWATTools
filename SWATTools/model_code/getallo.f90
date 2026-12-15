module swat_getallo_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use swat_caps_kernel, only: caps
  use swat_hruallo_kernel, only: hruallo
  use parm, only: control_data, hydrology_data, input_data, management_data, output_data, &
    & pesticide_data, septic_data, topology_data, weather_data
  implicit none
  private
  public :: getallo
contains

  subroutine getallo

    !> @brief This subroutine calculates the number of HRUs, subbasins, etc. in the simulation. These values are used to allocate array sizes.
    !!
    !! @param[out] management_data%mapp
    !!     maximum number of applications
    !! @param[out] topology_data%mch
    !!     maximum number of channels
    !! @param[out] topology_data%mcr
    !!     maximum number of crops grown per year
    !! @param[out] topology_data%mcrdb
    !!     max number of lu/lc defined in crop.dat
    !! @param[out] management_data%mcut
    !!     maximum number of cuttings per year
    !! @param[out] weather_data%mfcst
    !!     maximum number of forecast stations
    !! @param[out] topology_data%mfdb
    !!     max number of fertilizers in fert.dat
    !! @param[out] management_data%mgr
    !!     maximum number of grazings per year
    !! @param[out] topology_data%mhru
    !!     maximum number of HRUs in watershed
    !! @param[out] topology_data%mhyd
    !!     maximum number of hydrograph nodes
    !! @param[out] topology_data%mlyr
    !!     maximum number of soil layers
    !! @param[out] management_data%mnr
    !!     max number of years of rotation
    !! @param[out] pesticide_data%mpst
    !!     max number of pesticides used in wshed
    !! @param[out] pesticide_data%mpdb
    !!     max number of pesticides in pest.dat
    !! @param[out] topology_data%mrecc
    !!     maximum number of reccnst files
    !! @param[out] topology_data%mrecd
    !!     maximum number of recday files
    !! @param[out] topology_data%mrech
    !!     maximum number of rechour files
    !! @param[out] topology_data%mrecm
    !!     maximum number of recmon files
    !! @param[out] topology_data%mrecy
    !!     maximum number of recyear files
    !! @param[out] topology_data%mres
    !!     maximum number of reservoirs
    !! @param[out] topology_data%mrg
    !!     max number of rainfall/temp gages
    !! @param[out] control_data%nstep
    !!     max number of time steps per day
    !! @param[out] topology_data%msub
    !!     maximum number of subbasins
    !! @param[out] topology_data%mtil
    !!     max number of tillage types in till.dat
    !! @param[out] topology_data%mudb
    !!     maximum number of urban land types in urban.dat
    !! @param[out] control_data%myr
    !!     max number of years of simulation
    !! @param[out] pesticide_data%pstflg(:)
    !!     flag for types of pesticide used in watershed array location is pesticide ID number 0:
    !!     pesticide not used 1: pesticide used
    !! @param[out] hydrology_data%dthy
    !!     time interval for subdaily routing (units: hr)
    !! @param[out] a
    !!     comment flag (units: NA)
    !! @param[out] plantdb
    !!     name of LU/LC database input file (crop.dat) (units: NA)
    !! @param[out] eof
    !!     end of file flag
    !! @param[out] fcstfile
    !!     name of weather forecast input file (.cst) (units: NA)
    !! @param[out] fcsttot
    !!     total number of forecast regions in database
    !! @param[out] fertdb
    !!     name of fertilizer database file (fert.dat) (units: NA)
    !! @param[out] figfile
    !!     name of watershed configuration file (.fig) (units: NA)
    !! @param[out] i
    !!     counter
    !! @param[out] ic
    !!     number of land cover in crop database
    !! @param[out] icd
    !!     routing command code (.fig)
    !! @param[out] ifcst
    !!     number of forecast region in database file
    !! @param[out] ifnum
    !!     number of fertilizer type in database file
    !! @param[out] iht
    !!     hydrograph storage location number (.fig)
    !! @param[out] inm1
    !!     1st routing command variable (.fig)
    !! @param[out] inm2
    !!     2nd routing command variable (.fig)
    !! @param[out] inm3
    !!     3rd routing command variable (.fig) if icd=1, inm3=subbasin #
    !! @param[out] ipnum
    !!     number of pesticide type in database file
    !! @param[out] itnum
    !!     number of tillage implement in database file
    !! @param[out] iunum
    !!     number of urban land type in database file
    !! @param[out] j
    !!     counter
    !! @param[out] weather_data%nhtot
    !!     number of relative humidity records in file
    !! @param[out] weather_data%nrgage
    !!     number of raingage files
    !! @param[out] weather_data%nrgfil
    !!     number of rain gages per file
    !! @param[out] weather_data%nrtot
    !!     total number of rain gages
    !! @param[out] output_data%nsave
    !!     number of save commands in .fig file
    !! @param[out] weather_data%nstot
    !!     number of solar radiation records in file
    !! @param[out] weather_data%ntgage
    !!     number of temperature gage files
    !! @param[out] weather_data%ntgfil
    !!     number of temperature gages per file
    !! @param[out] weather_data%nttot
    !!     total number of temperature gages
    !! @param[out] numhru
    !!     number of HRUs listed in subbasin file
    !! @param[out] weather_data%nwtot
    !!     number of wind speed records in file
    !! @param[out] pestdb
    !!     name of pesticide database input file(pest.dat) (units: NA)
    !! @param[out] subfile
    !!     name of subbasin input file (.sub) (units: NA)
    !! @param[out] tilldb
    !!     name of tillage database input file(till.dat) (units: NA)
    !! @param[out] output_data%title
    !!     description lines in file.cio(1st 3 lines) (units: NA)
    !! @param[out] titldum
    !!     variable to read in data line (units: NA)
    !! @param[out] urbandb
    !!     name of urban land type database file (urban.dat) Septdb ! NA ! name of septic tank
    !!     database file (septwq1.dat) !! (units: NA)
    !! @par Called routines
    !! - Intrinsic: Max
    !! - SWAT: caps
    !!

    ! Local variables
    integer(int64) :: jj, nlines, nlsu

    character (len=13) :: urbandb, plantdb, tilldb, pestdb, figfile, &
      fertdb, subfile, fcstfile, bsnfile
    character (len=1) :: a
    character (len=80) :: titldum
    integer(int64) :: icd, inm1, inm2, inm3, iht, eof, numhru, ic
    integer(int64) :: ipnum, ifnum, iunum, itnum, j, ifcst, fcsttot, k
    ! Septic database
    integer(int64) :: isnum  ! CS

    ! Initialize variables
    output_data%title = ""
    plantdb = ""
    tilldb = ""
    pestdb = ""
    fertdb = ""
    urbandb = ""
    figfile = ""
    bsnfile = ""
    ! Septic database file
    septic_data%septdb = ""
    weather_data%nrgage = 0
    weather_data%ntgage = 0
    weather_data%nrtot = 0
    weather_data%nttot = 0
    weather_data%nrgfil = 0
    weather_data%ntgfil = 0
    weather_data%nstot = 0
    weather_data%nhtot = 0
    weather_data%nwtot = 0
    control_data%nstep = 0
    control_data%myr = 0

    open (23, file="file.cio")
    read (23, 6000) titldum
    read (23, 6000) titldum
    read (23, 5100) output_data%title
    read (23, 6000) titldum
    read (23, 5000) figfile
    read (23, *) control_data%myr
    read (23, 6000) titldum
    read (23, 6000) titldum
    read (23, 6000) titldum
    read (23, 6000) titldum
    read (23, 6000) titldum
    read (23, 6000) titldum
    read (23, *) hydrology_data%dthy  ! Jaehak 2017 flood routing
    read (23, 6000) titldum
    read (23, 6000) titldum
    read (23, *) weather_data%nrgage
    read (23, *) weather_data%nrtot
    read (23, *) weather_data%nrgfil
    read (23, 6000) titldum
    read (23, *) weather_data%ntgage
    read (23, *) weather_data%nttot
    read (23, *) weather_data%ntgfil
    read (23, 6000) titldum
    read (23, *) weather_data%nstot
    read (23, 6000) titldum
    read (23, *) weather_data%nhtot
    read (23, 6000) titldum
    read (23, *) weather_data%nwtot
    read (23, 6000) titldum
    read (23, 6000) titldum
    read (23, 6000) titldum
    read (23, 6000) titldum
    read (23, 6000) titldum
    read (23, 6000) titldum
    read (23, 6000) titldum
    read (23, 6000) titldum
    read (23, 6000) titldum
    read (23, 6000) titldum
    read (23, 6000) titldum
    read (23, 6000) titldum
    read (23, 6000) titldum
    read (23, 6000) titldum
    read (23, 5000) fcstfile
    read (23, 6000) titldum
    read (23, 5000) bsnfile
    read (23, 6000) titldum
    read (23, 5000) plantdb
    read (23, 5000) tilldb
    read (23, 5000) pestdb
    read (23, 5000) fertdb
    read (23, 5000) urbandb

    ! Septic database file
    do nlines = 1, 24
      read (23, 6000, iostat=eof) titldum
      if (eof < 0) exit
    end do

    read (23, 5000, iostat=eof) septic_data%septdb  ! CS

    ! Added for binary files 3/25/09 gsm
    ! Ia_b  print ascii or binary files
    ! 0 for ascii file
    ! 1 for binary file!!    added for
    read (23, *, iostat=eof) output_data%ia_b

    close (23)
    ! Calculate max number of years simulated, daily time increment
    control_data%myr = control_data%myr + 2
    hydrology_data%dthy = hydrology_data%dthy / 60.  ! Time interval, hr, Jaehak 2017 flood routing
    if (hydrology_data%dthy <= 0) then
      control_data%nstep = 1
    else
      control_data%nstep = 24 / hydrology_data%dthy
    end if
    control_data%nstep = control_data%nstep + 1

    call caps(plantdb)
    call caps(fertdb)
    call caps(pestdb)
    call caps(figfile)
    call caps(tilldb)
    call caps(urbandb)
    ! Septic database
    call caps(septic_data%septdb)  ! CS

    ! Open .bsn file to get ievent input
    open (103, file=bsnfile)
    call caps (bsnfile)
    do nlines = 1, 17
      read (103, 6000, iostat=eof) titldum
      if (eof < 0) exit
    end do
    read (103, *, iostat=eof) control_data%ievent
    close (103)

    ! Open routing file

    ! Initialize variables
    a = ""
    icd = 1
    iht = 0
    inm1 = 0
    inm2 = 0
    inm3 = 0
    topology_data%mhru = 0
    topology_data%mch = 1
    hydrology_data%mru = 1
    topology_data%msub = 0
    topology_data%mhyd = 1
    topology_data%mres = 0
    topology_data%mlyr = 0
    pesticide_data%mpst = 0
    topology_data%mcr = 0
    management_data%mapp = 0
    management_data%mgr = 0
    management_data%mcut = 0
    management_data%mnr = 0
    input_data%mapex = 0
    topology_data%mrecc = 0
    topology_data%mrecd = 0
    topology_data%mrech = 0
    topology_data%mrecm = 0
    topology_data%mrecy = 0
    topology_data%mtran = 0
    output_data%nsave = 0
    nlsu = 0

    ! Calculate number of records in plant growth database
    eof = 0
    topology_data%mcrdb = 0
    open (29, file=plantdb)
    do
      ic = 0
      read (29, *, iostat=eof) ic
      if (eof < 0) exit
      read (29, 6000, iostat=eof) titldum
      if (eof < 0) exit
      read (29, 6000, iostat=eof) titldum
      if (eof < 0) exit
      read (29, 6000, iostat=eof) titldum
      if (eof < 0) exit
      read (29, 6000, iostat=eof) titldum
      if (eof < 0) exit
      topology_data%mcrdb = max(topology_data%mcrdb, ic)
    end do
    close (29)
    if (topology_data%mcrdb <= 0) topology_data%mcrdb = 1

    ! Calculate number of records in urban database
    eof = 0
    topology_data%mudb = 0
    open (8, file=urbandb)
    do
      iunum = 0
      read (8, 6200, iostat=eof) iunum
      if (eof < 0) exit
      read (8, 6000, iostat=eof) titldum
      if (eof < 0) exit
      topology_data%mudb = max(topology_data%mudb, iunum)
    end do
    close (8)
    if (topology_data%mudb <= 0) topology_data%mudb = 1

    ! Calculate number of records in septic tank database !! CS

    eof = 0
    septic_data%msdb = 0
    ! Read title lines from septic database file
    ! Septic database
    if (septic_data%septdb /= '             ') then
      open (171, file=septic_data%septdb)  ! CS
      do jj = 1, 4
        read (171, 6000) titldum
      end do
      do
        isnum = 0
        read (171, 6200, iostat=eof) isnum  !
        if (eof < 0) exit
        read (171, 6000, iostat=eof) titldum  !
        read (171, 6000, iostat=eof) titldum  !
        if (eof < 0) exit
        septic_data%msdb = max(septic_data%msdb, isnum)
      end do
      if (septic_data%msdb <= 0) septic_data%msdb = 1
      close (171)
    end if

    ! Calculate number of records in fertilizer database
    eof = 0
    topology_data%mfdb = 0
    open (7, file=fertdb)
    do
      ifnum = 0
      read (7, 6300, iostat=eof) ifnum
      if (eof < 0) exit
      topology_data%mfdb = max(topology_data%mfdb, ifnum)
    end do
    if (topology_data%mfdb <= 0) topology_data%mfdb = 1
    close (7)

    ! Calculate number of records in pesticide database
    eof = 0
    pesticide_data%mpdb = 0
    open (31, file=pestdb)
    do
      ipnum = 0
      read (31, 6200, iostat=eof) ipnum
      if (eof < 0) exit
      pesticide_data%mpdb = max(pesticide_data%mpdb, ipnum)
    end do
    close (31)
    if (pesticide_data%mpdb <= 0) pesticide_data%mpdb = 1

    ! Calculate number of records in tillage database
    eof = 0
    topology_data%mtil = 0
    open (30, file=tilldb)
    do
      itnum = 0
      read (30, 6300, iostat=eof) itnum
      if (eof < 0) exit
      topology_data%mtil = max(topology_data%mtil, itnum)
    end do
    if (topology_data%mtil <= 0) topology_data%mtil = 1
    close (30)

    ! Process .fig file
    allocate (pesticide_data%pstflg(pesticide_data%mpdb))
    pesticide_data%pstflg = 0
    topology_data%mhru1 = 1
    open (27, file=figfile)
    do while (icd > 0)
      read (27, 5002) a
      if (a /= "*") then
        backspace 27

        read (27, 5001) a, icd, iht, inm1, inm2, inm3

        select case (icd)
        case (1)  ! Icd = 1  SUBBASIN command
          topology_data%msub = topology_data%msub + 1  ! # subbasins
          ! Calculate total number of HRUs in watershed
          subfile = ""
          numhru = 0
          read (27, 6100) subfile
          call caps(subfile)
          open (25, file=subfile)
          do j = 1, 52
            read (25, 6000) titldum
          end do
          read (25, *) numhru
          topology_data%mhru = topology_data%mhru + numhru
          do j = 1, 8
            read (25, 6000) titldum
          end do
          call hruallo()
          topology_data%mhru1 = topology_data%mhru + 1
          close (25)
        case (2)  ! Icd = 2  ROUTE command
          topology_data%mch = topology_data%mch + 1  ! # channels
          read (27, 5002) a
        case (3)  ! Icd = 3  ROUTE RESERVOIR command
          topology_data%mres = topology_data%mres + 1
          read (27, 5002) a
        case (4)
          read (27, 5002) a  ! Icd = 4  TRANSFER command
          topology_data%mtran = topology_data%mtran + 1
        case (6)  ! Icd = 6  RECALL HOUR command
          read (27, 5002) a
          topology_data%mrech = topology_data%mrech + 1
          topology_data%mrech = max(topology_data%mrech, inm1)
        case (7)  ! Icd = 7  RECALL MONTH command
          read (27, 5002) a
          topology_data%mrecm = topology_data%mrecm + 1
          topology_data%mrecm = max(topology_data%mrecm, inm1)
        case (8)  ! Icd = 8  RECALL YEAR command
          read (27, 5002) a
          topology_data%mrecy = topology_data%mrecy + 1
          topology_data%mrecy = max(topology_data%mrecy, inm1)
        case (9)  ! Icd = 9  SAVE command
          read (27, 5002) a
          output_data%nsave = output_data%nsave + 1
        case (10)  ! Icd = 10 RECALL DAY command
          read (27, 5002) a
          topology_data%mrecd = topology_data%mrecd + 1
          topology_data%mrecd = max(topology_data%mrecd, inm1)
        case (11)  ! Icd = 11 RECALL CONSTANT command
          read (27, 5002) a
          topology_data%mrecc = topology_data%mrecc + 1
          topology_data%mrecc = max(topology_data%mrecc, inm1)
        case (13)  ! Icd = 13 APEX command
          read (27, 5002) a
          input_data%mapex = input_data%mapex + 1
          input_data%mapex = max(input_data%mapex, inm1)
        case (14)  ! Icd = 14 SAVECONC command
          read (27, 5002) a
          output_data%nsave = output_data%nsave + 1
        case (17)  ! Icd = 17 ROUTING UNIT command
          read (27, 5002) a
          hydrology_data%mru = hydrology_data%mru + 1
        end select

        topology_data%mhyd = max(topology_data%mhyd, iht)

      end if
    end do
    close (27)

    if (hydrology_data%ils_nofig == 1) then
      hydrology_data%mru = max(hydrology_data%mru, 2*topology_data%msub)
    end if

    if (topology_data%mhru <= 0) topology_data%mhru = 1
    if (topology_data%msub <= 0) topology_data%msub = 1
    if (topology_data%mch <= 0) topology_data%mch = 1
    if (topology_data%mrecc <= 0) topology_data%mrecc = 1
    if (topology_data%mrecd <= 0) topology_data%mrecd = 1
    if (topology_data%mrech <= 0) topology_data%mrech = 1
    if (topology_data%mrecm <= 0) topology_data%mrecm = 1
    if (topology_data%mrecy <= 0) topology_data%mrecy = 1
    if (topology_data%mres <= 0) topology_data%mres = 1

    topology_data%mhyd = topology_data%mhyd + output_data%nsave + topology_data%mtran + 1

    if (hydrology_data%ils_nofig == 1) then
      topology_data%mhyd = topology_data%mhyd + 6 * topology_data%msub
    end if

    ! Septic change 1-28-09 gsm
    topology_data%mlyr = topology_data%mlyr + 4
    ! Septic change 1-28-09 gsm

    topology_data%mcr = topology_data%mcr + 1
    topology_data%mcr = max(2, topology_data%mcr)
    management_data%mapp = management_data%mapp + 1
    management_data%mgr = management_data%mgr + 1
    management_data%mcut = management_data%mcut + 1
    management_data%mnr = management_data%mnr + 1
    pesticide_data%mpst = sum(pesticide_data%pstflg) + 1

    ! Calculate max number of climate gages
    topology_data%mrg = 0
    topology_data%mrg = max(weather_data%nrtot, weather_data%nttot, weather_data%nstot, weather_data%nhtot, weather_data%nwtot)
    if (topology_data%mrg <= 0) topology_data%mrg = 1

    ! Calculate max number of forecast stations
    weather_data%mfcst = 0
    call caps(fcstfile)
    if (fcstfile /= '             ') then
      fcsttot = 0
      open (12, file=fcstfile)
      read (12, 5002, end=99) titldum

      read (12, 6400) fcsttot
      do j = 1, fcsttot
        read (12, 5002) titldum
        read (12, 6400) ifcst
        do k = 1, 10
          read (12, 5002) titldum
        end do
        weather_data%mfcst = max(weather_data%mfcst, ifcst)
      end do
      weather_data%mfcst = weather_data%mfcst + 1
      99 close (12)
    else
      weather_data%mfcst = 1
    end if

    return
    5000 format (6a)
    5001 format (a1, 9x, 5i6)
    5002 format(a)
    5100 format (20a4)
    !$$$$$$  5200 format (10i4)
    6000 format (a80)
    6100 format (10x, a13)
    6200 format (i3)
    6300 format (i4)
    6400 format (i6)
  end subroutine getallo
end module swat_getallo_kernel
