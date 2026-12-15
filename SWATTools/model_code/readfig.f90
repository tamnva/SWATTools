module swat_readfig_kernel
use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_caps_kernel, only: caps
  use swat_lwqdef_kernel, only: lwqdef
  use swat_readcnst_kernel, only: readcnst
  use swat_readlwq_kernel, only: readlwq
  use swat_readmon_kernel, only: readmon
  use swat_readres_kernel, only: readres
  use swat_readrte_kernel, only: readrte
  use swat_readru_kernel, only: readru
  use swat_readsub_kernel, only: readsub
  use swat_readswq_kernel, only: readswq
  use swat_readyr_kernel, only: readyr
  use swat_xmon_kernel, only: xmon
  use parm, only: conservation_data, control_data, hydrology_data, indices_data, input_data, &
    & output_data, pesticide_data, salinity_data, topology_data
  implicit none
  private
  public :: readfig
contains

  subroutine readfig

    !> @brief reads in the routing information from the watershed configuration
    !!
    !! @details
    !! input file (.fig) and calculates the number of subbasins, reaches,
    !! and reservoirs
    !! @param[out] topology_data%hru_sub(:)
    !!     subbasin in which HRU is located
    !! @param[out] topology_data%icodes(:)
    !!     routing command code: 0 = finish 9 = save 1 = subbasin 10 = recday 2 = route 11 = reccnst
    !!     3 = routres 12 = structure 4 = transfer 13 = apex 5 = add 14 = saveconc 6 = rechour 15 =
    !!     7 = recmon 8 = recyear
    !! @param[out] topology_data%ihouts(:)
    !!     For ICODES equal to 0: not used 1,2,3,5,7,8,10,11: hydrograph storage location number 4:
    !!     departure type (1=reach) (2=reservoir) 9: hydrograph storage location of data to be
    !!     printed to event file 14:hydrograph storage location of data to be printed to saveconc
    !!     file
    !! @param[out] topology_data%inum1s(:)
    !!     For ICODES equal to 0: not used 1: subbasin number 2: reach number 3: reservoir number 4:
    !!     reach or res # flow is diverted from 5: hydrograph storage location of 1st dataset to be
    !!     added 7,8,9,10,11,14: file number
    !! @param[out] topology_data%inum2s(:)
    !!     For ICODES equal to 0,1,7,8,10,11: not used 2,3: inflow hydrograph storage location 4:
    !!     destination type (1=reach) (2=reservoir) 5: hydrograph storage location of 2nd dataset to
    !!     be added 9,14:print frequency (0=daily) (1=hourly)
    !! @param[out] topology_data%inum3s(:)
    !!     For ICODES equal to 0,1,2,3,5,7,8,10,11: not used 4: destination number. Reach or
    !!     reservoir receiving water 9: print format (0=normal, fixed format) (1=txt format for AV
    !!     interface,recday)
    !! @param[out] topology_data%inum4s(:)
    !!     For ICODES equal to 0,2,3,5,7,8,9,10,11: not used 1: GIS code printed to output file
    !!     (optional) 4: rule code governing transfer of water (1=fraction transferred out) (2=min
    !!     volume or flow left) (3=exact amount transferred)
    !! @param[out] topology_data%nrch
    !!     number of reaches in watershed
    !! @param[out] topology_data%nres
    !!     number of reservoirs in watershed
    !! @param[out] hydrology_data%rnum1s(:)
    !!     For ICODES equal to 0,1,3,5,9: not used 2: Fraction of flow in channel 4: amount of water
    !!     transferred (as defined by INUM4S) 7,8,10,11: drainage area in square kilometers
    !!     associated with the record file
    !! @param[out] topology_data%subgis(:)
    !!     GIS code printed to output files(output.sub)
    !! @param[out] topology_data%subtot
    !!     number of subbasins in watershed
    !! @par Local definitions
    !! - a: comment flag in .fig file(*=comment) (units: NA)
    !! - annual_in: name of file containing average annual loadings to reach (fig command 11)
    !! - annual_in: (units: NA)
    !! - day_in: name of file containing daily loadings to reach (fig command 10) (units: NA)
    !! - eof: end of file flag (=-1 at end of file)
    !! - hour_in: name of file containing hourly loadings to reach (fig command 6) (units: NA)
    !! - idum: counter
    !! - ii: counter
    !! - lwqfile: reservoir water quality file names (.lwq) (units: NA)
    !! - month_in: name of file containing monthly loadings to reach (fig command 7) (units: NA)
    !! - resfile: reservoir file names (.res) (units: NA)
    !! - rtefile: reach input file (.rte) (units: NA)
    !! - swqfile: stream water quality file (.swq) (units: NA)
    !! - titldum: description line (units: NA)
    !! - year_in: name of file containing annual loadings to reach (fig command 8) (units: NA)
    !! @par Called routines
    !! - Intrinsic: Max
    !! - SWAT: caps
    !!

    ! Local variables
    integer(int64) :: iijj, jjii
    real(real64) :: xyz

    character (len=80) :: titldum
    character (len=1) :: a
    character (len=13) :: month_in, annual_in, year_in
    character (len=200) :: day_in  ! Chris G. 3-21-23
    character (len=13) :: apex_in
    character (len=13) :: hour_in, resfile, lwqfile, rtefile, swqfile
    character (len=13) :: subfile, rufile
    integer(int64) :: ii, eof

    character (len=3), dimension (topology_data%mhyd) :: char6, char7, char8
    char6 = "   "
    char7 = "   "
    char8 = "   "

    ! Initialize variables
    hydrology_data%mhyd_bsn = 0
    indices_data%idum = 0
    eof = 0

    do
      a = ""
      read (102, 5002, iostat=eof) a
      if (eof < 0) exit
      if (a /= "*") then
        backspace 102
        indices_data%idum = indices_data%idum + 1

        ! CEAP project
        if (control_data%isproj == 2) then
          read (102, 5003) a, topology_data%icodes(indices_data%idum), topology_data%ihouts(indices_data%idum), topology_data%inum1s(indices_data%idum), &
            topology_data%inum2s(indices_data%idum), topology_data%inum3s(indices_data%idum), hydrology_data%rnum1s(indices_data%idum), topology_data%inum4s(indices_data%idum)
        else
          read (102, 5000) a, topology_data%icodes(indices_data%idum), topology_data%ihouts(indices_data%idum), topology_data%inum1s(indices_data%idum), &
            topology_data%inum2s(indices_data%idum), topology_data%inum3s(indices_data%idum), hydrology_data%rnum1s(indices_data%idum), topology_data%inum4s(indices_data%idum), &
            topology_data%inum5s(indices_data%idum), char6(indices_data%idum), char7(indices_data%idum), char8(indices_data%idum)
        end if
        hydrology_data%mhyd_bsn = hydrology_data%mhyd_bsn + 1

        ! Inum6s, inum7s and inum8s (integer) read in as char6, char7, char8 (character) and
        ! Converted back to integer due to "Subbasin:" included in the .fig file by ArcSWAT
        jjii = 1  ! Inum6s/inum7s
        iijj = 0  ! Inum8s


        if (char6(indices_data%idum) == "  1") then
          xyz = 0.
          write (char6(indices_data%idum), fmt=' (i3)') jjii
          topology_data%inum6s(indices_data%idum) = jjii
        else
          topology_data%inum6s(indices_data%idum) = 0
        end if

        if (char7(indices_data%idum) == "  1") then
          xyz = 0.
          write (char7(indices_data%idum), fmt=' (i3)') jjii
          topology_data%inum7s(indices_data%idum) = jjii
        else
          topology_data%inum7s(indices_data%idum) = 0
        end if

        if (char8(indices_data%idum) == "  0") then
          xyz = 0.
          write (char8(indices_data%idum), fmt=' (i3)') iijj
          topology_data%inum8s(indices_data%idum) = iijj
        else
          topology_data%inum8s(indices_data%idum) = 1
        end if
        ! End convert code

        select case (topology_data%icodes(indices_data%idum))

        case (0)  ! Icode = 0  FINISH command
          exit

        case (1)  ! Icode = 1  SUBBASIN command
          topology_data%subtot = topology_data%subtot + 1
          topology_data%subgis(topology_data%inum1s(indices_data%idum)) = topology_data%inum4s(indices_data%idum)
          subfile = ""
          read (102, 5100) subfile
          call caps(subfile)
          indices_data%i = 0
          indices_data%i = topology_data%inum1s(indices_data%idum)
          topology_data%subed(topology_data%ihouts(indices_data%idum)) = topology_data%inum4s(indices_data%idum)
          open (101, file=subfile)
          call readsub()
          topology_data%nhru = topology_data%nhru + topology_data%hrutot(indices_data%i)

        case (2)  ! Icode = 2  ROUTE CHANNEL command
          topology_data%nrch = topology_data%nrch + 1
          ! Assume subbasin is the same number as the reach (if zero)
          if (topology_data%inum3s(indices_data%idum) == 0) then
            topology_data%inum3s(indices_data%idum) = topology_data%inum1s(indices_data%idum)
          end if
          rtefile = ""
          swqfile = ""
          read (102, 5100) rtefile, swqfile
          call caps(rtefile)
          call caps(swqfile)
          topology_data%irch = 0
          topology_data%irch = topology_data%inum1s(indices_data%idum)
          open (103, file=rtefile)
          open (104, file=swqfile)
          call readrte()
          call readswq()

        case (3)  ! Icode = 3  ROUTE RESERVOIR command
          topology_data%nres = topology_data%nres + 1
          resfile = ""
          lwqfile = ""
          read (102, 5100) resfile, lwqfile
          call caps(resfile)
          call caps(lwqfile)
          indices_data%i = 0
          indices_data%i = topology_data%inum1s(indices_data%idum)
          open (105, file=resfile)
          call readres()
          if (lwqfile /= '             ') then
            open (106, file=lwqfile)
            call readlwq()
          end if
          ! Lake water quality default values
          call lwqdef()

        case (4)  ! Icode = 4  TRANSFER command: read in beg/end month
          read (102, 5004) input_data%mo_transb(topology_data%inum5s(indices_data%idum)), &
            input_data%mo_transe(topology_data%inum5s(indices_data%idum)), input_data%ih_tran(topology_data%inum5s(indices_data%idum))

        case (6)  ! Icode = 6  RECHOUR command: read in hourly values
          ! With water in m^3 and rest in tons/kgs
          hour_in = ""
          read (102, 5100) hour_in
          call caps(hour_in)
          open (200+topology_data%inum1s(indices_data%idum), file=hour_in, recl=350)
          do ii = 1, 6
            read (200+topology_data%inum1s(indices_data%idum), 5200) titldum
          end do

        case (7)  ! Icode = 7  RECMON command:
          ! Read in monthly values
          month_in = ""
          read (102, 5100) month_in
          pesticide_data%recmonps(topology_data%ihouts(indices_data%idum)) = month_in(1:index(month_in,'.')-1)
          call caps(month_in)
          indices_data%i = 0
          indices_data%i = topology_data%inum1s(indices_data%idum)
          open (107, file=month_in, recl=350)
          call readmon()

        case (8)  ! Icode = 8  RECYEAR command:
          ! Read in average daily loadings for each year
          year_in = ""
          read (102, 5100) year_in

          call caps(year_in)
          indices_data%i = 0
          indices_data%i = topology_data%inum1s(indices_data%idum)
          open (108, file=year_in, recl=350)
          call readyr()

          close (108)

        case (9)  ! Icode = 9  SAVE command: saves daily reach
          ! Constituent masses from a hydrograph node on
          ! The channel network to an output file
          day_in = ""
          read (102, 5100) day_in
          call caps(day_in)
          open (30000+topology_data%inum1s(indices_data%idum), file=day_in, recl=350)
          if (topology_data%inum3s(indices_data%idum) == 0) then
            write (30000+topology_data%inum1s(indices_data%idum), 5400) output_data%title
            write (30000+topology_data%inum1s(indices_data%idum), 5500)
          else
            control_data%iida = 0
            control_data%iida = control_data%idaf
            call xmon()
            write (30000+topology_data%inum1s(indices_data%idum), 5501) control_data%iyr, indices_data%i_mo, &
              (control_data%iida - control_data%ndays(indices_data%i_mo))
          end if

        case (10)  ! Icode = 10  RECDAY command: read in daily values
          ! With water in cms and rest in tons
          day_in = ""
          read (102, 5101) day_in
          call caps(day_in)
          open (555+topology_data%inum1s(indices_data%idum), file=day_in, recl=350)
          do ii = 1, 4
            read (555+topology_data%inum1s(indices_data%idum), 5200) titldum
          end do
          read (555+topology_data%inum1s(indices_data%idum), 5201) salinity_data%isalt
          5201 format (i4)
          read (555+topology_data%inum1s(indices_data%idum), 5200) titldum

        case (11)  ! Icode = 11  RECCNST command: read in average
          ! Annual values with water in m^3, sed in t, and
          ! The nutrients in kg
          annual_in = ""
          read (102, 5100) annual_in
          pesticide_data%reccnstps(topology_data%ihouts(indices_data%idum))=annual_in(1:index(annual_in,'.')-1)
          call caps(annual_in)
          indices_data%i = 0
          indices_data%i = topology_data%inum1s(indices_data%idum)
          open (109, file=annual_in, recl=350)
          call readcnst()

          ! Code to read from apex output file
        case (13)
          apex_in = ""
          read (102, 5100) apex_in
          call caps(apex_in)
          open (400+topology_data%inum1s(indices_data%idum), file=apex_in, recl=350)
          do ii = 1, 9
            read (400+topology_data%inum1s(indices_data%idum), 5200) titldum
          end do
          ! Code to read from apex output file

        case (14)  ! Icode = 14 SAVECONC command: saves hourly or
          ! Daily reach constituent concentrations to an
          ! Output file from a hydrograph node on the
          ! Channel network
          day_in = ""
          read (102, 5100) day_in
          call caps(day_in)
          if (topology_data%inum1s(indices_data%idum) <= 50 .and. topology_data%inum1s(indices_data%idum) > 0) then
            open (50+topology_data%inum1s(indices_data%idum), file=day_in, recl=350)
            write (50+topology_data%inum1s(indices_data%idum), 5400) output_data%title
            write (50+topology_data%inum1s(indices_data%idum), 5600)
          end if

        case (17)  ! Icode = 17  ROUTING UNIT command
          rufile = ""
          read (102, 5100) rufile
          call caps(rufile)
          hydrology_data%iru = topology_data%inum1s(indices_data%idum)
          indices_data%isub = topology_data%inum2s(indices_data%idum)
          hydrology_data%daru_km(indices_data%isub, hydrology_data%iru) = hydrology_data%rnum1s(indices_data%idum)
          open (113, file=rufile)
          call readru()
          close(113)

        case (18)  ! Icode = 18  LANDSCAPE ROUTING command

        end select

        ! Calculate upstream drainage area (km2) and impervious cover (km2)
        ! In the drainage arae at each subbasin outlet
        if (topology_data%icodes(indices_data%idum)==1) then  ! Subbasin
          conservation_data%subdr_km(topology_data%ihouts(indices_data%idum)) = topology_data%sub_km(topology_data%inum1s(indices_data%idum))
        else if (topology_data%icodes(indices_data%idum)==17) then  ! Routing unit
          conservation_data%subdr_km(topology_data%ihouts(indices_data%idum)) = hydrology_data%daru_km(topology_data%inum2s(indices_data%idum), topology_data%inum1s(indices_data%idum))
        else if (topology_data%icodes(indices_data%idum)==5) then  ! Add
          conservation_data%subdr_km(topology_data%ihouts(indices_data%idum)) = conservation_data%subdr_km(topology_data%inum1s(indices_data%idum)) &
            + conservation_data%subdr_km(topology_data%inum2s(indices_data%idum))
          conservation_data%subdr_ickm(topology_data%ihouts(indices_data%idum)) = conservation_data%subdr_ickm(topology_data%inum1s(indices_data%idum)) &
            + conservation_data%subdr_ickm(topology_data%inum2s(indices_data%idum))
        else if (topology_data%icodes(indices_data%idum)==2) then  ! Route
          if (topology_data%inum1s(indices_data%idum)==topology_data%inum2s(indices_data%idum)) then
            conservation_data%subdr_km(topology_data%ihouts(indices_data%idum)) = conservation_data%subdr_km(topology_data%inum1s(indices_data%idum))
            conservation_data%subdr_ickm(topology_data%ihouts(indices_data%idum)) = conservation_data%subdr_ickm(topology_data%inum1s(indices_data%idum))
          else
            conservation_data%subdr_km(topology_data%ihouts(indices_data%idum)) = conservation_data%subdr_km(topology_data%inum1s(indices_data%idum)) &
              + conservation_data%subdr_km(topology_data%inum2s(indices_data%idum))
            conservation_data%subdr_ickm(topology_data%ihouts(indices_data%idum)) = conservation_data%subdr_ickm(topology_data%inum1s(indices_data%idum)) &
              + conservation_data%subdr_ickm(topology_data%inum2s(indices_data%idum))
          end if
        else if (topology_data%icodes(indices_data%idum)==18) then  ! Routels
          conservation_data%subdr_km(topology_data%ihouts(indices_data%idum)) = conservation_data%subdr_km(topology_data%inum2s(indices_data%idum))
          hydrology_data%ru_a(topology_data%inum3s(indices_data%idum), topology_data%inum1s(indices_data%idum)) = conservation_data%subdr_km(topology_data%ihouts(indices_data%idum)) * &
            100. / hydrology_data%ru_ovsl(topology_data%inum3s(indices_data%idum), topology_data%inum1s(indices_data%idum))
        end if

      end if
    end do

    ! Close .fig file
    close (102)

    return
    ! Control_data%isproj = 0
    ! 5000 format (a1,9x,5i6,f6.3,i9,4i3)
    5000 format (a1, 9x, 5i6, f6.3, i9, i3, 3a3)
    5001 format (7x, i3, 4x, 6f12.3)
    5002 format(a)
    5004 format (10x, 3i4)
    ! Control_data%isproj = 2 (CEAP)
    5003 format (a1, 9x, 4i6, i5, f8.0, i8)
    5100 format (10x, 2a13)
    5101 format (10x, a200)
    5200 format (a80)
    5300 format (2i6)
    5400 format (20a4)
    5500 format (//," DAY YEAR HR ","  WATER m^3 ","   SED tons ", &
      "    ORGN kg ","    ORGP kg ","   NO3-N kg ", &
      "   NH3-N kg ","   NO2-N kg ","    MINP kg ", &
      "    CBOD kg ","   DISOX kg ","    CHLA kg ", &
      "  SOLPST mg ","  SORPST mg ","    BACTP # ", &
      "   BACTLP # ","CMETAL#1 kg ","CMETAL#2 kg ", &
      "CMETAL#3 kg ","  TEMP degC ")
    5501 format (i4, 2i2,", Point Discharge File created with Save Comand")
    5600 format (//," Year  Day Step  FLOWm^3/s    SEDmg/L   ORGNmg/L", &
      "   ORGPmg/L    NO3mg/L    NH3mg/L    NO2mg/L", &
      "   MINPmg/L   CBODmg/L  DISOXmg/L   CHLAug/L", &
      " SOLPSTmg/L SORPSTmg/L  BACTPct/L BACTLPct/L", &
      "CMETAL1mg/LCMETAL2mg/LCMETAL3mg/L   TEMPdegC")
  end subroutine readfig
end module swat_readfig_kernel
