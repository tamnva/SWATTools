module swat_readmgt_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_jdt_kernel, only: jdt
  use parm, only: bacteria_data, conservation_data, control_data, hydrology_data, indices_data, &
    & management_data, pesticide_data, plant_data, sediment_data, soil_data, topology_data
  implicit none
  private
  public :: readmgt
contains

  subroutine readmgt

    !> @brief This subroutine reads data from the HRU/subbasin management input file
    !!
    !! @details
    !! (.mgt). This file contains data related to management practices used in
    !! The HRU/subbasin.
    !! @param[in] bacteria_data%bactkddb(:)
    !!     bacteria partition coefficient: 1: all bacteria in solution 0: all bacteria sorbed to
    !!     soil particles
    !! @param[in] bacteria_data%bactlpdb(:)
    !!     concentration of less persistent bacteria in manure(fertilizer) (units: # bact/kg manure)
    !! @param[in] bacteria_data%bactpdb(:)
    !!     concentration of persistent bacteria in manure(fertilizer) (units: # bact/kg manure)
    !! @param[in] plant_data%bio_e(:)
    !!     biomass-energy ratio The potential (unstressed) growth rate per unit of intercepted
    !!     photosynthetically active radiation. (units: (kg/ha)/(MJ/m**2))
    !! @param[in] soil_data%biomix(:)
    !!     biological mixing efficiency. Mixing of soil due to activity of earthworms and other soil
    !!     biota. Mixing is performed at the end of every calendar year.
    !! @param[in] plant_data%cnyld(:)
    !!     fraction of nitrogen in yield (units: kg N/kg yield)
    !! @param[in] management_data%deptil(:)
    !!     depth of mixing caused by operation (units: mm)
    !! @param[in] management_data%effmix(:)
    !!     mixing efficiency of operation
    !! @param[in] conservation_data%fcimp(:)
    !!     fraction of HRU area that is classified as directly connected impervious (units:
    !!     fraction)
    !! @param[in] conservation_data%fimp(:)
    !!     fraction of HRU area that is impervious (both directly and indirectly connected) (units:
    !!     fraction)
    !! @param[in] nitrogen_data%fminn(:)
    !!     fraction of mineral N (NO3 + NH3) (units: kg minN/kg fert)
    !! @param[in] phosphorus_data%fminp(:)
    !!     fraction of mineral P (units: kg minP/kg fert)
    !! @param[in] nitrogen_data%fnh3n(:)
    !!     fraction of NH3-N in mineral N (units: kg NH3-N/kg minN)
    !! @param[in] nitrogen_data%forgn(:)
    !!     fraction of organic N (units: kg orgN/kg fert)
    !! @param[in] phosphorus_data%forgp(:)
    !!     fraction of organic P (units: kg orgP/kg fert)
    !! @param[in] plant_data%hvsti(:)
    !!     harvest index: crop yield/aboveground biomass (units: (kg/ha)/(kg/ha))
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] management_data%irr_asq
    !!     surface runoff ratio
    !! @param[in] management_data%irr_mx
    !!     maximum irrigation amount per auto application (units: mm)
    !! @param[in] irr_sq
    !!     surface runoff ratio (0-1) .1 is 10% surface runoff (units: frac)
    !! @param[in,out] conservation_data%iurban(:)
    !!     urban simulation code: 0 no urban sections in HRU 1 urban sections in HRU, simulate using
    !!     USGS regression equations 2 urban sections in HRU, simulate using build up/wash off
    !!     algorithm
    !! @param[in] mp
    !!     maximum number of pesticides used in watershed
    !! @param[in] control_data%ndays(:)
    !!     julian date for last day of preceding month (where the array location is the number of
    !!     the month) The dates are for leap years drainmod tile equations 06/2006 (units: julian
    !!     date)
    !! @param[in] management_data%ranrns(:)
    !!     random roughness of operation drainmod tile equations 06/2006 (units: mm)
    !! @param[in] conservation_data%urbcn2(:)
    !!     Moisture condition II curve number for impervious areas
    !! @param[in,out] conservation_data%urblu(:)
    !!     urban land type identification number from urban.dat
    !! @param[out] management_data%afrt_surface(:)
    !!     fraction of fertilizer which is applied to top 10 mm of soil (the remaining fraction is
    !!     applied to first soil layer)
    !! @param[out] plant_data%lai_init
    !!     initial leaf area index of transplants
    !! @param[out] management_data%auto_eff(:)
    !!     fertilizer application efficiency calculated as the amount of N applied divided by the
    !!     amount of N removed at harvest
    !! @param[out] management_data%auto_nyr(:)
    !!     maximum NO3-N content allowed to be applied in one year (units: kg NO3-N/ha)
    !! @param[out] management_data%auto_napp(:)
    !!     maximum NO3-N content allowed in one fertilizer application (units: kg NO3-N/ha)
    !! @param[out] management_data%auto_nstrs(:)
    !!     nitrogen stress factor which triggers auto fertilization
    !! @param[out] management_data%auto_wstr(:,:,:)
    !!     water stress factor which triggers auto irrigation (units: none or mm)
    !! @param[out] fr_curb(:,:,:)
    !!     availability factor, the fraction of the curb length that is sweepable
    !! @param[out] plant_data%bio_init
    !!     initial biomass of transplants (units: kg/ha)
    !! @param[out] plant_data%bio_min(:)
    !!     minimum plant biomass for grazing (units: kg/ha)
    !! @param[out] plant_data%bio_ms(:)
    !!     cover/crop biomass (units: kg/ha)
    !! @param[out] plant_data%bio_targ(:,:,:)
    !!     biomass target (units: kg/ha)
    !! @param[out] plant_data%bio_eat(:,:,:)
    !!     dry weight of biomass removed by grazing daily (units: (kg/ha)/day)
    !! @param[out] plant_data%bio_trmp(:,:,:)
    !!     dry weight of biomass removed by trampling daily (units: (kg/ha)/day)
    !! @param[out] management_data%cfrt_id(:,:,:)
    !!     fertilizer/manure id number from database
    !! @param[out] management_data%cfrt_kg(:,:,:)
    !!     amount of fertilzier applied to HRU on a given day (units: kg/ha)
    !! @param[out] hydrology_data%cn2(:)
    !!     SCS runoff curve number for moisture condition II
    !! @param[out] plant_data%cnop
    !!     SCS runoff curve number for moisture condition II
    !! @param[out] hydrology_data%ddrain(:)
    !!     depth to the sub-surface drain (units: mm)
    !! @param[out] management_data%divmax(:)
    !!     maximum daily irrigation diversion from 10^4 m^3 H2O|the reach (when IRRSC=1): when value
    !!     is positive the units are mm H2O; when the value is negative, the units are (10**4 m^3
    !!     H2O (units: mm H2O or)
    !! @param[out] conservation_data%filterw(:)
    !!     filter strip width for bacteria transport (units: m)
    !! @param[out] hydrology_data%flowfr(:)
    !!     fraction of available flow in reach that is allowed to be applied to the HRU
    !! @param[out] management_data%flowmin(:)
    !!     minimum instream flow for irrigation diversions when IRRSC=1, irrigation water will be
    !!     diverted only when streamflow is at or above FLOWMIN. (units: m**3/s)
    !! @param[out] management_data%frt_kg(:,:,:)
    !!     amount of fertilizer applied to HRU (units: kg/ha)
    !! @param[out] management_data%frt_surface
    !!     fraction of fertilizer which is applied to the top 10 mm of soil (the remaining fraction
    !!     is applied to the first soil layer)
    !! @param[out] bacteria_data%fsred(:)
    !!     reduction in bacteria loading from filter strip
    !! @param[out] hydrology_data%gdrain(:)
    !!     drain tile lag time: the amount of time between the transfer of water from the soil to
    !!     the drain tile and the release of the water from the drain tile to the reach. (units:
    !!     hrs)
    !! @param[out] plant_data%harveff
    !!     harvest efficiency: fraction of harvested yield that is removed from HRU; the remainder
    !!     becomes residue on the soil surface
    !! @param[out] plant_data%hi_ovr
    !!     harvest index target specified at harvest (units: (kg/ha)/(kg/ha))
    !! @param[out] plant_data%hi_targ(:,:,:)
    !!     harvest index target of cover defined at planting (units: (kg/ha)/(kg/ha))
    !! @param[out] pesticide_data%hrupest(:)
    !!     pesticide use flag: 0: no pesticides used in HRU 1: pesticides used in HRU initialization
    !! @param[out] plant_data%idplt(:)
    !!     land cover code from crop.dat
    !! @param[out] management_data%manure_id(:)
    !!     manure (fertilizer) identification number from fert.dat
    !! @param[out] plant_data%igro(:)
    !!     land cover status code. This code informs the model whether or not a land cover is
    !!     growing at the beginning of the simulation 0 no land cover growing 1 land cover growing
    !! @param[out] iop(:,:,:)
    !!     date of tillage operation (units: julian date)
    !! @param[out] pesticide_data%ipest(:,:,:)
    !!     pesticide identification number from pest.dat
    !! @param[out] management_data%imp_trig
    !!     release/impound action code: 0 begin impounding water 1 release impounded water
    !! @param[out] irr_salt(:)
    !!     concentration of salt in irrigation water (units: mg/kg)
    !! @param[out] management_data%irrno(:)
    !!     irrigation source location if IRRSC=1, IRRNO is the number of the reach if IRRSC=2, IRRNO
    !!     is the number of the reservoir if IRRSC=3, IRRNO is the number of the subbasin if
    !!     IRRSC=4, IRRNO is the number of the subbasin if IRRSC=5, not used
    !! @param[out] management_data%irrsc(:)
    !!     irrigation source code: 1 divert water from reach 2 divert water from reservoir 3 divert
    !!     water from shallow aquifer 4 divert water from deep aquifer 5 divert water from source
    !!     outside watershed
    !! @param[out] management_data%kirr(:)
    !!     irrigation in HRU (units: NA)
    !! @param[out] plant_data%laiday(:)
    !!     leaf area index (units: m**2/m**2)
    !! @param[out] management_data%nmgt(:)
    !!     management code (for GIS output only)
    !! @param[out] pesticide_data%nope(:)
    !!     sequence number of pesticide in NPNO(:)
    !! @param[out] topology_data%npmx
    !!     number of different pesticides used in the simulation
    !! @param[out] topology_data%npno(:)
    !!     array of unique pesticides used in watershed
    !! @param[out] management_data%nrot(:)
    !!     number of years of rotation
    !! @param[out] plant_data%phu_plt(:)
    !!     total number of heat units to bring plant to maturity (units: heat units)
    !! @param[out] plant_data%phuacc(:)
    !!     fraction of plant heat units accumulated continuous fertilization is initialized
    !! @param[out] plant_data%phug(:,:,:)
    !!     fraction of plant heat units at which grazing begins
    !! @param[out] phut(:,:,:)
    !!     fraction of heat units (base zero or plant) at which tillage occurs
    !! @param[out] pesticide_data%pst_kg(:,:,:)
    !!     amount of pesticide applied to HRU added for pesticide in incorporation in soil 3/31/08
    !!     gsm (units: kg/ha)
    !! @param[out] pesticide_data%pst_dep
    !!     depth of pesticide in the soil (units: mm)
    !! @param[out] soil_data%sumix(:)
    !!     sum of all tillage mixing efficiencies for HRU operation
    !! @param[out] hydrology_data%tdrain(:)
    !!     time to drain soil to field capacity yield used in autofertilization (units: hrs)
    !! @param[out] sediment_data%trapeff(:)
    !!     filter strip trapping efficiency (used for everything but bacteria)
    !! @param[out] sediment_data%usle_p(:)
    !!     USLE equation support practice (P) factor daily
    !! @par Local definitions
    !! - day: day operation occurs
    !! - husc: heat unit scheduling for operation expressed as fraction of total heat units of crop
    !! - husc: at maturity
    !! - icf: number of continuous fertilizer operation in year
    !! - ifn: number of fertilizer application in year
    !! - igr: number of grazing operation in year
    !! - inop: number of tillage operation in year
    !! - iro: counter for years of rotation
    !! - j: counter
    !! - lcr: crop id number
    !! - mgt_op: operation code number 0 end of rotation year 1 plant/beginning of growing season 2
    !! - mgt_op: irrigation operation 3 fertilizer application 4 pesticide application 5 harvest and
    !! - mgt_op: kill operation 6 tillage operation 7 harvest only operation 8 kill/end of growing
    !! - mgt_op: season 9 grazing operation 10 auto irrigation initialization 11 auto fertilizer
    !! - mgt_op: initialization 12 street sweeping operation 13 release/impound operation 14
    !! - mgt_op: continuous fertilization operation
    !! - mgt1i: first management parameter out of .mgt file (definition changes depending on mgt_op)
    !! - mgt2i: second management parameter out of .mgt file (definition changes depending on
    !! - mgt2i: mgt_op)
    !! - mgt3i: third management parameter out of .mgt file (definition changes depending on mgt_op)
    !! - mgt4: fourth management parameter out of .mgt file (definition changes depending on mgt_op)
    !! - mgt5: fifth management parameter out of .mgt file (definition changes depending on mgt_op)
    !! - mgt6: sixth management parameter out of .mgt file (definition changes depending on mgt_op)
    !! - mgt7: seventh management parameter out of .mgt file (definition changes depending on
    !! - mgt7: mgt_op)
    !! - mgt8: eighth management parameter out of .mgt file (definition changes depending on mgt_op)
    !! - mgt9: ninth management parameter out of .mgt file (definition changes depending on mgt_op)
    !! - mon: month operation occurs
    !! - nafer: number of auto fertilization operation in year
    !! - nairr: number of auto irrigation operation in year
    !! - ncrp: land cover identification number (from crop.dat). Need only if IGRO=1.
    !! - newpest: pesticide flag
    !! - nhv: number of harvest and kill operation in year
    !! - nhvo: number of harvest operation in year
    !! - nir: number of irrigation operation in year
    !! - nkill: number of kill operation in year
    !! - npl: number of planting operation in year
    !! - npst: number of pesticide application in year
    !! - nrel: number of release/impound operations in year
    !! - nsw: number of street sweeping operation in year
    !! - titldum: title line from input dataset (units: NA)
    !! @par Called routines
    !! - SWAT: Jdt
    !!

    ! Local variables
    integer(int64) :: igrow, iop, mgt10i, mgt_opprev

    character (len=80) :: titldum
    integer(int64) :: eof
    integer(int64) :: ncrp, mon, day, mgt_op, mgt2i, mgt1i
    integer(int64) :: j, newpest
    integer(int64) :: mgt3i
    real(real64) :: husc, mgt6, mgt9, mgt4, mgt5, mgt7, mgt8
    real(real64) :: disc

    eof = 0
    iop = 0
    ncrp = 0

    ! Read general management parameters
    read (109, 5000) titldum
    read (109, *) management_data%nmgt(indices_data%ihru)
    read (109, 5000) titldum
    read (109, *) plant_data%igro(indices_data%ihru)
    read (109, *) ncrp
    plant_data%idplt(indices_data%ihru) = ncrp
    read (109, *) plant_data%laiday(indices_data%ihru)
    read (109, *) plant_data%bio_ms(indices_data%ihru)
    read (109, *) plant_data%phu_plt(indices_data%ihru)
    read (109, 5000) titldum
    read (109, *) soil_data%biomix(indices_data%ihru)
    read (109, *) hydrology_data%cn2(indices_data%ihru)
    read (109, *) sediment_data%usle_p(indices_data%ihru)
    read (109, *) plant_data%bio_min(indices_data%ihru)
    read (109, *) conservation_data%filterw(indices_data%ihru)
    read (109, 5000) titldum
    read (109, *) conservation_data%iurban(indices_data%ihru)
    read (109, *) conservation_data%urblu(indices_data%ihru)
    read (109, 5000) titldum
    read (109, *) management_data%irrsc(indices_data%ihru)
    read (109, *) management_data%irrno(indices_data%ihru)
    read (109, *) management_data%flowmin(indices_data%ihru)
    read (109, *) management_data%divmax(indices_data%ihru)
    read (109, *) hydrology_data%flowfr(indices_data%ihru)
    read (109, 5000) titldum
    read (109, *) hydrology_data%ddrain(indices_data%ihru)
    read (109, *) hydrology_data%tdrain(indices_data%ihru)
    read (109, *) hydrology_data%gdrain(indices_data%ihru)
    read (109, 5000) titldum
    read (109, 5000) titldum
    read (109, 5000) titldum

    ! Set pothole trigger
    management_data%imp_trig(indices_data%ihru) = 0

    ! Set default values
    if (hydrology_data%cn2(indices_data%ihru) <= 35.0) hydrology_data%cn2(indices_data%ihru) = 35.0
    if (hydrology_data%cn2(indices_data%ihru) >= 98.0) hydrology_data%cn2(indices_data%ihru) = 98.0
    if (sediment_data%usle_p(indices_data%ihru) <= 0.0) sediment_data%usle_p(indices_data%ihru) = 0.0
    if (sediment_data%usle_p(indices_data%ihru) >= 1.0) sediment_data%usle_p(indices_data%ihru) = 1.0
    if (soil_data%biomix(indices_data%ihru) <= 0.) soil_data%biomix(indices_data%ihru) = .2
    if (conservation_data%urblu(indices_data%ihru) == 0 .and. conservation_data%urblu(indices_data%ihru) >= 0) conservation_data%iurban(indices_data%ihru) = 0  ! Urban jaehak
    if (management_data%irrsc(indices_data%ihru) <= 0) management_data%irrsc(indices_data%ihru) = 5
    if (management_data%irrno(indices_data%ihru) <= 0) management_data%irrno(indices_data%ihru) = indices_data%ihru
    if (hydrology_data%flowfr(indices_data%ihru) <= 0.) hydrology_data%flowfr(indices_data%ihru) = 1.0
    if (hydrology_data%ddrain(indices_data%ihru) < 1.e-6) hydrology_data%ddrain(indices_data%ihru) = hydrology_data%ddrain_bsn
    if (hydrology_data%ddrain(indices_data%ihru) > .001) then
      if (hydrology_data%tdrain(indices_data%ihru) <= .001) hydrology_data%tdrain(indices_data%ihru) = 24.
      if (hydrology_data%gdrain(indices_data%ihru) <= .001) hydrology_data%gdrain(indices_data%ihru) = 96.
    end if

    ! Set values for cover/crop already growing
    plant_data%idplt(indices_data%ihru) = ncrp
    if (plant_data%igro(indices_data%ihru) == 1) then
      igrow = 1
      plant_data%idplt(indices_data%ihru) = ncrp
      plant_data%phuacc(indices_data%ihru) = .1
      management_data%icr(indices_data%ihru) = 1
      management_data%icrmx(indices_data%ihru) = management_data%icrmx(indices_data%ihru) + 1
      management_data%idplrot(management_data%icrmx(indices_data%ihru), indices_data%ihru) = ncrp
      topology_data%mcrhru(indices_data%ihru) = topology_data%mcrhru(indices_data%ihru) + 1
      management_data%curyr_mat(indices_data%ihru) = plant_data%mat_yrs(ncrp)
      ! Calculate tnylda for autofertilization
      if (plant_data%hvsti(ncrp) < 1.) then
        plant_data%tnylda(indices_data%ihru) = 350. * plant_data%cnyld(ncrp) * plant_data%bio_e(ncrp)
      else
        plant_data%tnylda(indices_data%ihru) = 1000. * plant_data%cnyld(ncrp) * plant_data%bio_e(ncrp)
      end if
    end if

    ! Set curve number for urban disconnected impervious areas and pervious
    ! Areas. This assumes CN2 given in mgt file is for pervious area only
    if (conservation_data%iurban(indices_data%ihru) > 0) then
      disc = 0.
      disc = conservation_data%fimp(conservation_data%urblu(indices_data%ihru)) - conservation_data%fcimp(conservation_data%urblu(indices_data%ihru))
      if (conservation_data%fimp(conservation_data%urblu(indices_data%ihru)) < 0.30) then
        hydrology_data%cn2(indices_data%ihru) = hydrology_data%cn2(indices_data%ihru) + conservation_data%fimp(conservation_data%urblu(indices_data%ihru)) * &
          (conservation_data%urbcn2(conservation_data%urblu(indices_data%ihru)) - hydrology_data%cn2(indices_data%ihru)) * &
          (1. - disc/(2.* conservation_data%fimp(conservation_data%urblu(indices_data%ihru))))
      else
        hydrology_data%cn2(indices_data%ihru) = hydrology_data%cn2(indices_data%ihru) + conservation_data%fimp(conservation_data%urblu(indices_data%ihru)) * &
          (conservation_data%urbcn2(conservation_data%urblu(indices_data%ihru)) - hydrology_data%cn2(indices_data%ihru))
      end if
    end if

    ! Filter strip calculations
    if (conservation_data%filterw(indices_data%ihru) > 0.) then
      bacteria_data%fsred(indices_data%ihru) = 1. - ((12. + 4.5 * conservation_data%filterw(indices_data%ihru)) / 100.)
      sediment_data%trapeff(indices_data%ihru) = 0.367 * conservation_data%filterw(indices_data%ihru)**0.2967
    else
      bacteria_data%fsred(indices_data%ihru) = 1.
      sediment_data%trapeff(indices_data%ihru) = 0.
    end if
    bacteria_data%fsred(indices_data%ihru) = min(bacteria_data%fsred(indices_data%ihru), 1.)
    bacteria_data%fsred(indices_data%ihru) = max(bacteria_data%fsred(indices_data%ihru), 0.)
    sediment_data%trapeff(indices_data%ihru) = min(sediment_data%trapeff(indices_data%ihru), 1.)
    sediment_data%trapeff(indices_data%ihru) = max(sediment_data%trapeff(indices_data%ihru), 0.)

    ! If years of rotation are set to zero, assume continuous fallow. For
    ! Continuous fallow, no management practices allowed.
    mgt_opprev = 0
    ! Read scheduled management practices
    do  ! Operation loop
      mon = 0
      day = 0
      husc = 0.
      mgt_op = 0
      mgt1i = 0
      mgt2i = 0
      mgt3i = 0
      mgt4 = 0.

      mgt5 = 0.
      mgt6 = 0
      mgt7 = 0.
      mgt8 = 0.
      mgt9 = 0.
      read (109, 5200, iostat=eof) mon, day, husc, mgt_op, mgt1i, &
        mgt2i, mgt3i, mgt4, mgt5, mgt6, mgt7, mgt8, mgt9, mgt10i
      if (eof < 0) then
        if (mgt_opprev /= 17 .and. mgt_opprev /= 0) then
          iop = iop + 1
          management_data%mgtop(iop, indices_data%ihru) = 17
          management_data%idop(iop, indices_data%ihru) = management_data%idop(iop-1, indices_data%ihru)
          plant_data%phu_op(iop, indices_data%ihru) = plant_data%phu_op(iop-1, indices_data%ihru)
          management_data%nopmx(indices_data%ihru) = management_data%nopmx(indices_data%ihru) + 1
          exit
        end if
      end if
      if (mgt_opprev + mgt_op == 0) then
        close (109)
        return
      end if
      if (mgt_opprev == 17 .and. mgt_op == 0) then
        close (109)
        return
      end if
      mgt_opprev = mgt_op

      ! 1/12/2012 in operations if mgt2i and mgt10i are 0 default to irrsc and irrno per jga
      ! For manual & auto irrigaton
      if (mgt_op == 2) then
        if (mgt2i <= 0) then
          mgt2i = management_data%irrsc(indices_data%ihru)
        end if
        if (mgt10i <= 0) then
          mgt10i = management_data%irrno(indices_data%ihru)
        end if
      end if

      if (mgt_op == 10) then
        if (mgt2i <= 0) then
          mgt2i = management_data%irrsc(indices_data%ihru)
        end if
        if (mgt10i <= 0) then
          mgt10i = management_data%irrno(indices_data%ihru)
        end if
      end if
      ! Above added

      if (mgt_op == 0) then  ! Mgt_op if
        iop = iop + 1
        management_data%mgtop(iop, indices_data%ihru) = 17
        management_data%idop(iop, indices_data%ihru) = management_data%idop(iop-1, indices_data%ihru)
        plant_data%phu_op(iop, indices_data%ihru) = plant_data%phu_op(iop-1, indices_data%ihru)
      else
        iop = iop + 1
        management_data%idop(iop, indices_data%ihru) = jdt(control_data%ndays, day, mon)
        plant_data%phu_op(iop, indices_data%ihru) = husc
        management_data%mgtop(iop, indices_data%ihru) = mgt_op
        management_data%mgt1iop(iop, indices_data%ihru) = mgt1i
        management_data%mgt2iop(iop, indices_data%ihru) = mgt2i
        management_data%mgt3iop(iop, indices_data%ihru) = mgt3i
        management_data%mgt4op(iop, indices_data%ihru) = mgt4
        management_data%mgt5op(iop, indices_data%ihru) = mgt5
        management_data%mgt6op(iop, indices_data%ihru) = mgt6
        management_data%mgt7op(iop, indices_data%ihru) = mgt7
        management_data%mgt8op(iop, indices_data%ihru) = mgt8
        management_data%mgt9op(iop, indices_data%ihru) = mgt9
        management_data%mgt10iop(iop, indices_data%ihru) = mgt10i
        if (mgt_op == 1) then
          plant_data%idplt(indices_data%ihru) = mgt1i
          management_data%icrmx(indices_data%ihru) = management_data%icrmx(indices_data%ihru) + 1
          management_data%idplrot(management_data%icrmx(indices_data%ihru), indices_data%ihru) = mgt1i
          topology_data%mcrhru(indices_data%ihru) = topology_data%mcrhru(indices_data%ihru) + 1
        end if
        if (mgt_op == 4 .or. mgt_op == 15) then
          newpest = 0
          pesticide_data%hrupest(indices_data%ihru) = 1
          do j = 1, topology_data%npmx
            if (mgt1i == topology_data%npno(j)) then
              newpest = 1
              exit
            end if
          end do
          if (newpest == 0) then
            topology_data%npno(topology_data%npmx) = mgt1i
            pesticide_data%nope(mgt1i) = topology_data%npmx
            topology_data%npmx = topology_data%npmx + 1
          end if
        end if
      end if  ! Mgt_op if
      management_data%nopmx(indices_data%ihru) = management_data%nopmx(indices_data%ihru) + 1
    end do  ! Operation loop
    ! Add a skip command to the end of every rotation
    ! Iop = iop + 1
    ! Management_data%mgtop(iop,ihru) = 17
    ! Management_data%idop(iop,ihru) = idop(iop - 1, ihru)
    ! Plant_data%phu_op(iop,ihru) = phu_op(iop-1,ihru)
    close (109)

    return
    5000 format (a)
    5200 format (1x, i2, 1x, i2, 1x, f8.3, 1x, i2, 1x, i4, 1x, i3, 1x, i2, 1x, f12.5, 1x, &
      f6.2, 1x, f11.5, 1x, f4.2, 1x, f6.2, 1x, f5.2, i12)

  end subroutine readmgt
end module swat_readmgt_kernel
