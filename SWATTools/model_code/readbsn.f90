module swat_readbsn_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_ascrv_kernel, only: ascrv
  use swat_caps_kernel, only: caps
  use parm, only: bacteria_data, carbon_data, conservation_data, control_data, hydrology_data, &
    & input_data, management_data, nitrogen_data, pesticide_data, phosphorus_data, plant_data, &
    & salinity_data, sediment_data, soil_data, topology_data, water_flux_data, water_quality_data, &
    & watershed_data, weather_data
  implicit none
  private
  public :: readbsn
contains

  subroutine readbsn

    !> @brief This subroutine reads data from the basin input file (.bsn). This file
    !!
    !! @details
    !! Contains information related to processes modeled or defined at the
    !! Watershed level
    !! @param[out] hydrology_data%adj_pkr
    !!     peak rate adjustment factor in the subbasin. Used in the MUSLE equation to account for
    !!     impact of peak flow on erosion.
    !! @param[out] nitrogen_data%anion_excl(:)
    !!     fraction of porosity from which anions are excluded
    !! @param[out] bacteria_data%bact_swf
    !!     fraction of manure containing active colony forming units (cfu)
    !! @param[out] bacteria_data%bactkdq
    !!     Bacteria soil partitioning coefficient. Ratio of solution bacteria in surface layer to
    !!     solution bacteria in runoff soluble and sorbed phase in surface runoff.
    !! @param[out] bacteria_data%bactminlp
    !!     Threshold detection level for less persistent bacteria when bacteria levels drop to this
    !!     amount the model considers bacteria in the soil to be insignificant and sets the levels
    !!     to zero (units: # cfu/m^2)
    !! @param[out] bacteria_data%bactminp
    !!     Threshold detection level for persistent bacteria when bacteria levels drop to this
    !!     amount the model considers bacteria in the soil to be insignificant and sets the levels
    !!     to zero (units: # cfu/m^2)
    !! @param[out] bacteria_data%bactmx
    !!     bacteria percolation coefficient Ratio of solution bacteria in surface layer to solution
    !!     bacteria in percolate
    !! @param[out] water_quality_data%bc1(:)
    !!     rate constant for biological oxidation of NH3 to NO2 in reach at 20 deg C (units: 1/hr)
    !! @param[out] water_quality_data%bc2(:)
    !!     rate constant for biological oxidation of NO2 to NO3 in reach at 20 deg C (units: 1/hr)
    !! @param[out] water_quality_data%bc3(:)
    !!     rate constant for hydrolysis of organic N to ammonia in reach at 20 deg C (units: 1/hr)
    !! @param[out] water_quality_data%bc4(:)
    !!     rate constant for the decay of organic P to dissolved P in reach at 20 deg C bf_flag |
    !!     (units: 1/hr)
    !! @param[out] nitrogen_data%cdn
    !!     denitrification exponential rate coefficient
    !! @param[out] cfactor
    !!     scaling parameter for cover and mgt factor in ANSWERS erosion model
    !! @param[out] sediment_data%ch_d50
    !!     median particle diameter of channel bed (units: mm)
    !! @param[out] nitrogen_data%ch_onco(:)
    !!     channel organic n concentration (units: ppm)
    !! @param[out] phosphorus_data%ch_opco(:)
    !!     channel organic p concentration (units: ppm)
    !! @param[out] nitrogen_data%cmn
    !!     rate factor for humus mineralization on active organic N
    !! @param[out] hydrology_data%cncoef
    !!     plant ET curve number coefficient
    !! @param[out] cnfroz
    !!     Drainge coefficient (mm day -1) carbon_data%cswat | = 0 Static soil carbon (old
    !!     mineralization routines) = 1 C-FARM one carbon pool model = 2 Century model
    !! @param[out] plant_data%decr_min
    !!     Minimum daily residue decay
    !! @param[out] hydrology_data%depimp_bsn
    !!     depth to impervious layer. Used to model perched water tables in all HRUs in watershed
    !!     (units: mm)
    !! @param[out] hydrology_data%drain_co_bsn
    !!     Drainage coeffcient (range 10.0 - 51.0) (units: mm-day-1)
    !! @param[out] hydrology_data%ddrain_bsn
    !!     depth to the sub-surface drain (units: mm)
    !! @param[out] plant_data%dorm_hr
    !!     time threshold used to define dormant (units: hours)
    !! @param[out] plant_data%epco(:)
    !!     plant water uptake compensation factor (0-1)
    !! @param[out] sediment_data%eros_expo
    !!     an expoenet in the overland flow erosion equ ranges 1.5-3.0
    !! @param[out] sediment_data%eros_spl
    !!     coefficient of splash erosion varing 0.9-3.1
    !! @param[out] hydrology_data%esco(:)
    !!     soil evaporation compensation factor (0-1)
    !! @param[out] water_flux_data%evlai
    !!     leaf area index at which no evaporation occurs. This variable is used in ponded HRUs
    !!     where evaporation from the water surface is restricted by the plant canopy cover.
    !!     Evaporation from the water surface equals potential ET when LAI = 0 and decreased
    !!     linearly to O when LAI = EVLAI
    !! @param[out] water_flux_data%evrch
    !!     Reach evaporation adjustment factor. Evaporation from the reach is multiplied by EVRCH.
    !!     This variable was created to limit the evaporation predicted in arid regions.
    !! @param[out] soil_data%ffcb
    !!     initial soil water content expressed as a fraction of field capacity
    !! @param[out] nitrogen_data%fixco
    !!     nitrogen fixation coefficient
    !! @param[out] hydrology_data%gdrain
    !!     drain tile lag time (units: hours)
    !! @param[out] hlife_ngw
    !!     ?Half-life of nitrogen in groundwater (units: days)
    !! @param[out] control_data%icfac
    !!     icfac = 0 for C-factor calculation using Cmin (as described in manual) = 1 for new
    !!     C-factor calculation from RUSLE (no minimum needed)
    !! @param[out] control_data%icn
    !!     CN method flag: (for testing alternative method) 0 use traditional SWAT method which
    !!     bases CN on soil moisture 1 use alternative method which bases CN on plant ET
    !! @param[out] control_data%icrk
    !!     crack flow code 1: compute flow in cracks
    !! @param[out] control_data%ideg
    !!     channel degredation code 1: compute channel degredation (downcutting and widening)
    !! @param[out] control_data%ievent
    !!     rainfall/runoff code 0 daily rainfall/curve number technique 1 sub-daily
    !!     rainfall/Green&Ampt/hourly routing 3 sub-daily rainfall/Green&Ampt/hourly routing
    !! @param[out] control_data%ipet
    !!     code for potential ET method 0 Priestley-Taylor method 1 Penman/Monteith method 2
    !!     Hargreaves method 3 read in daily potential ET data
    !! @param[out] topology_data%irte
    !!     water routing method: 0 variable storage method 1 Muskingum method
    !! @param[out] pesticide_data%irtpest
    !!     number of pesticide to be routed through the watershed
    !! @param[out] sediment_data%ised_det
    !!     max half-hour rainfall fraction calc option: 0 generate max half-hour rainfall fraction
    !!     from triangular distribution 1 use monthly mean max half-hour rainfall fraction
    !! @param[out] topology_data%isubwq
    !!     subbasin water quality code 0 do not calculate algae/CBOD 1 calculate algae/CBOD drainmod
    !!     tile equations 01/2006
    !! @param[out] hydrology_data%itdrn
    !!     tile drainage equations flag/code 1 simulate tile flow using subroutine drains(wt_shall)
    !!     0 simulate tile flow using subroutine origtile(wt_shall,d)
    !! @param[out] hydrology_data%iwtdn
    !!     water table depth algorithms flag/code 1 simulate wt_shall using subroutine new water
    !!     table depth routine 0 simulate wt_shall using subroutine original water table depth
    !!     routine
    !! @param[out] hydrology_data%ismax
    !!     maximum depressional storage selection flag/code 0 = static depressional storage 1 =
    !!     dynamic storage based on tillage and cumulative rainfall
    !! @param[out] topology_data%iroutunit
    !!     not being implemented in this version drainmod tile equations 01/2006
    !! @param[out] hydrology_data%iuh
    !!     unit hydrograph method: 1=triangular UH; 2=gamma funtion UH;
    !! @param[out] control_data%iwq
    !!     stream water quality code 0 do not model stream water quality 1 model stream water
    !!     quality (QUAL2E & pesticide transformations)
    !! @param[out] hydrology_data%latksatf_bsn
    !!     Multiplication factor to determine lateral ksat from SWAT ksat input value for HRU (range
    !!     0.01 - 4.0)
    !! @param[out] watershed_data%msk_co1
    !!     calibration coefficient to control impact of the storage time constant for the reach at
    !!     bankfull depth (phi(10,:) upon the storage time constant for the reach used in the
    !!     Muskingum flow method
    !! @param[out] watershed_data%msk_co2
    !!     calibration coefficient to control impact of the storage time constant for the reach at
    !!     0.1 bankfull depth (phi(13,:) upon the storage time constant for the reach used in the
    !!     Muskingum flow method
    !! @param[out] watershed_data%msk_x
    !!     weighting factor controling relative importance of inflow rate and outflow rate in
    !!     determining storage on reach
    !! @param[out] nitrogen_data%nfixmx
    !!     maximum daily n-fixation (units: kg/ha)
    !! @param[out] nitrogen_data%n_updis
    !!     nitrogen uptake distribution parameter This parameter controls the amount of nitrogen
    !!     removed from the different soil layer layers by the plant. In particular, this parameter
    !!     allows the amount of nitrogen removed from the surface layer via plant uptake to be
    !!     controlled. While the relationship between UBN and N removed from the surface layer is
    !!     affected by the depth of the soil profile, in general, as UBN increases the amount of N
    !!     removed from the surface layer relative to the amount removed from the entire profile
    !!     increases
    !! @param[out] nitrogen_data%nactfr
    !!     nitrogen active pool fraction. The fraction of organic nitrogen in the active pool.
    !! @param[out] nitrogen_data%nperco
    !!     nitrate percolation coefficient (0-1) 0:concentration of nitrate in surface runoff is
    !!     zero 1:percolate has same concentration of nitrate as surface runoff
    !! @param[out] hydrology_data%pc_bsn
    !!     Pump capacity (def val = 1.042 mm h-1 or 25 mm day-1) (units: mm h-1)
    !! @param[out] phosphorus_data%p_updis
    !!     phosphorus uptake distribution parameter This parameter controls the amount of phosphorus
    !!     removed from the different soil layers by the plant. In particular, this parameter allows
    !!     the amount of phosphorus removed from the surface layer via plant uptake to be
    !!     controlled. While the relationship between UBP and P uptake from the surface layer is
    !!     affected by the depth of the soil profile, in general, as UBP increases the amount of P
    !!     removed from the surface layer relative to the amount removed from the entire profile
    !!     increases
    !! @param[out] phosphorus_data%percop
    !!     pesticide percolation coefficient (0-1) 0: concentration of pesticide in surface runoff
    !!     is zero 1: percolate has same concentration of pesticide as surface runoff
    !! @param[out] input_data%petfile
    !!     potential ET file name (.pet) (units: NA)
    !! @param[out] phosphorus_data%phoskd
    !!     Phosphorus soil partitioning coefficient Ratio of soluble phosphorus in surface layer to
    !!     soluble phosphorus in runoff
    !! @param[out] pperco
    !!     phosphorus percolation coefficient ratio of soluble phosphorus in surface to soluble
    !!     phosphorus in percolate
    !! @param[out] hydrology_data%prf_bsn
    !!     Basinwide peak rate adjustment factor for sediment routing in the channel. Allows impact
    !!     of peak flow rate on sediment routing and channel reshaping to be taken into account.
    !! @param[out] phosphorus_data%psp
    !!     Phosphorus availibility index. The fraction of fertilizer P remaining in labile pool
    !!     after initial rapid phase of P sorption.
    !! @param[out] nitrogen_data%rcn_sub_bsn
    !!     Concentration of nitrogen in the rainfall (units: mg/kg)
    !! @param[out] hydrology_data%re_bsn
    !!     Effective radius of drains (range 3.0 - 40.0) (units: mm)
    !! @param[out] sediment_data%rill_mult
    !!     Multiplier to USLE_K for soil susceptible to rill erosion, range 0.5-2.0
    !! @param[out] conservation_data%res_stlr_co
    !!     reservoir sediment settling coefficient
    !! @param[out] plant_data%rsd_covco
    !!     residue cover factor for computing frac of cover
    !! @param[out] plant_data%rsdco
    !!     residue decomposition coefficient The fraction of residue which will decompose in a day
    !!     assuming optimal moisture, temperature, C:N ratio, and C:P ratio
    !! @param[out] nitrogen_data%sdnco
    !!     denitrification threshold: fraction of field capacity triggering denitrification
    !! @param[out] sediment_data%sed_ch
    !!     channel routing for HOURLY; 0=Bagnold;2=Brownlie;3=Yang;
    !! @param[out] weather_data%sftmp
    !!     Snowfall temperature (units: deg C)
    !! @param[out] sediment_data%sig_g
    !!     geometric standard deviation of particle sizes for the main channel Mean air temperature
    !!     at which precipitation is equally likely to be rain as snow/freezing rain.
    !! @param[out] hydrology_data%sdrain_bsn
    !!     Distance bewtween two drain or tile tubes (range 7600.0 - 30000.0) (units: mm)
    !! @param[out] hydrology_data%sstmaxd(:)
    !!     static maximum depressional storage; read from .sdr
    !!     !----------------------------retention parameter adjustment factor D. Moriasi 4/8/2014
    !!     (units: mm)
    !! @param[out] sediment_data%r2adj_bsn
    !!     basinwide retention parameter adjustment factor (greater than 1)! D. Moriasi 4/8/2014
    !! @param[out] weather_data%smfmn
    !!     Minimum melt rate for snow during year (Dec. (units: mm/deg C/day)
    !! @param[out] weather_data%smfmn
    !!     Minimum melt rate for snow during year (Dec. 21) where deg C refers to the air
    !!     temperature. (units: mm/deg C/day)
    !! @param[out] weather_data%smfmx
    !!     Maximum melt rate for snow during year (June 21) where deg C refers to the air
    !!     temperature. SMFMX and SMFMN allow the rate of snow melt to vary through the year. These
    !!     parameters are accounting for the impact of soil temperature on snow melt. (units: mm/deg
    !!     C/day)
    !! @param[out] weather_data%smtmp
    !!     Snow melt base temperature Mean air temperature at which snow melt will occur. (units:
    !!     deg C)
    !! @param[out] soil_data%smxco
    !!     adjustment factor for max curve number s factor (0-1)
    !! @param[out] weather_data%sno50cov
    !!     Fraction of SNOCOVMX that corresponds to 50% snow cover. SWAT assumes a nonlinear
    !!     relationship between snow water and snow cover.
    !! @param[out] weather_data%snocov1
    !!     1st shape parameter for snow cover equation This parameter is determined by solving the
    !!     equation for 50% snow cover
    !! @param[out] weather_data%snocov2
    !!     2nd shape parameter for snow cover equation This parameter is determined by solving the
    !!     equation for 95% snow cover
    !! @param[out] weather_data%snocovmx
    !!     Minimum snow water content that corresponds to 100% snow cover. If the snow water content
    !!     is less than SNOCOVMX, then a certain percentage of the ground will be bare. (units: mm
    !!     H2O)
    !! @param[out] sediment_data%spcon
    !!     linear parameter for calculating sediment reentrained in channel sediment routing
    !! @param[out] sediment_data%spexp
    !!     exponent parameter for calculating sediment reentrained in channel sediment routing
    !! @param[out] hydrology_data%surlag
    !!     Surface runoff lag time. This parameter is needed in subbasins where the time of
    !!     concentration is greater than 1 day. SURLAG is used to create a "storage" for surface
    !!     runoff to allow the runoff to take longer than 1 day to reach the subbasin outlet (units:
    !!     days)
    !! @param[out] hydrology_data%tb_adj
    !!     adjustment factor for subdaily unit hydrograph basetime
    !! @param[out] hydrology_data%tdrain_bsn
    !!     time to drain soil to field capacity (units: hours)
    !! @param[out] bacteria_data%thbact
    !!     temperature adjustment factor for bacteria die-off/growth
    !! @param[out] weather_data%timp
    !!     Snow pack temperature lag factor (0-1) 1 = no lag (snow pack temp=current day air temp)
    !!     as the lag factor goes to zero, the snow pack's temperature will be less influenced by
    !!     the current day's air temperature
    !! @param[out] water_flux_data%trnsrch
    !!     fraction of transmission losses from main channel that enter deep aquifer
    !! @param[out] watershed_data%ubw
    !!     water uptake distribution parameter This parameter controls the amount of water removed
    !!     from the different soil layers by the plant. In particular, this parameter allows the
    !!     amount of water removed from the surface layer via plant uptake to be controlled. While
    !!     the relationship between UBW and H2O removed from the surface layer is affected by the
    !!     depth of the soil profile, in general, as UBW increases the amount of water removed from
    !!     the surface layer relative to the amount removed from the entire profile increases
    !! @param[out] hydrology_data%uhalpha
    !!     alpha coefficient for estimating unit hydrograph using a gamma function (*.bsn)
    !! @param[out] watershed_data%uobn
    !!     nitrogen uptake normalization parameter This variable normalizes the nitrogen uptake so
    !!     that the model can easily verify that upake from the different soil layers sums to 1.0
    !! @param[out] watershed_data%uobp
    !!     phosphorus uptake normalization parameter This variable normalizes the phosphorus uptake
    !!     so that the model can easily verify that uptake from the different soil layers sums to
    !!     1.0
    !! @param[out] watershed_data%uobw
    !!     water uptake normalization parameter This variable normalizes the water uptake so that
    !!     the model can easily verify that uptake from the different soil layers sums to 1.0
    !! @param[out] conservation_data%vcrit
    !!     Critical velocity
    !! @param[out] bacteria_data%wdlpf
    !!     Die-off factor for less persistent bacteria on foliage. (units: 1/day)
    !! @param[out] bacteria_data%wdlpq
    !!     Die-off factor for less persistent bacteria in soil solution. (units: 1/day)
    !! @param[out] bacteria_data%wdlprch
    !!     Die-off factor for less persistent bacteria in streams (units: 1/day)
    !! @param[out] bacteria_data%wdlpres
    !!     Die-off factor for less persistent bacteria in reservoirs (units: 1/day)
    !! @param[out] bacteria_data%wdlps
    !!     Die-off factor for less persistent bacteria absorbed to soil particles. (units: 1/day)
    !! @param[out] bacteria_data%wdpf
    !!     Die-off factor for persistent bacteria on foliage. (units: 1/day)
    !! @param[out] bacteria_data%wdpq
    !!     Die-off factor for persistent bacteria in soil solution. (units: 1/day)
    !! @param[out] bacteria_data%wdprch
    !!     Die-off factor for persistent bacteria in streams (units: 1/day)
    !! @param[out] bacteria_data%wdpres
    !!     Die-off factor for persistent bacteria in reservoirs (units: 1/day)
    !! @param[out] bacteria_data%wdps
    !!     Die-off factor for persistent bacteria adsorbed to soil particles. (units: 1/day)
    !! @param[out] bacteria_data%wglpf
    !!     Growth factor for less persistent bacteria on foliage (units: 1/day)
    !! @param[out] bacteria_data%wglpq
    !!     Growth factor for less persistent bacteria in soil solution. (units: 1/day)
    !! @param[out] bacteria_data%wglps
    !!     Growth factor for less persistent bacteria adsorbed to soil particles. (units: 1/day)
    !! @param[out] bacteria_data%wgpf
    !!     Growth factor for persistent bacteria on foliage. (units: 1/day)
    !! @param[out] bacteria_data%wgpq
    !!     Growth factor for persistent bacteria in soil solution. (units: 1/day)
    !! @param[out] bacteria_data%wgps
    !!     Growth factor for persistent bacteria adsorbed to soil particles. (units: 1/day)
    !! @param[out] bacteria_data%wof_lp
    !!     Wash off fraction for less persistent bacteria on foliage during a rainfall event
    !! @param[out] bacteria_data%wof_p
    !!     Wash off fraction for persistent bacteria on foliage during a rainfall event
    !! @param[out] bacteria_data%wlpq20
    !!     Overall rate change for less persistent bacteria in soil solution. (units: 1/day)
    !! @param[out] bacteria_data%wlps20
    !!     Overall rate change for less persistent bacteria adsorbed to soil particles. (units:
    !!     1/day)
    !! @param[out] bacteria_data%wp20lp_plt
    !!     Overall rate change for less persistent bacteria on foliage (units: 1/day)
    !! @param[out] bacteria_data%wp20p_plt
    !!     Overall rate change for persistent bacteria on foliage (units: 1/day)
    !! @param[out] bacteria_data%wpq20
    !!     Overall rate change for persistent bacteria in soil solution. (units: 1/day)
    !! @param[out] bacteria_data%wps20
    !!     Overall rate change for persistent bacteria adsorbed to soil particles. (units: 1/day)
    !! @par Local definitions
    !! - eof: end of file flag (=-1 if eof, else =0)
    !! - epcobsn: plant water uptake compensation factor (0-1)
    !! - escobsn: soil evaporation compensation factor (0-1)
    !! - titldum: title line for .bsn file, not used (units: NA)
    !! - !    wwqfile: name of watershed water quality file (.wwq) (units: NA)
    !! @par Called routines
    !! - SWAT: ascrv
    !!

    ! Local variables
    integer(int64) :: ii, kk
    real(real64) :: pos

    character (len=80) :: titldum
    character (len=130) :: tlu
    character (len=13) :: wwqfile
    integer(int64) :: eof, numlu
    real(real64) :: escobsn, epcobsn
    ! Real*8 :: r2adj_bsn  !D. Moriasi 4/8/2014

    ! Initialize variables
    eof = 0
    escobsn = 0.
    epcobsn = 0.
    topology_data%isub_sav = 0
    sediment_data%r2adj_bsn = 0.  ! D. Moriasi 4/8/2014
    wwqfile = ""
    numlu=1

    ! Read basin parameters
    do
      read (103, 1000) titldum
      read (103, 1000) titldum
      read (103, 1000) titldum
      read (103, *) weather_data%sftmp
      read (103, *) weather_data%smtmp
      read (103, *) weather_data%smfmx
      read (103, *) weather_data%smfmn
      read (103, *) weather_data%timp
      read (103, *) weather_data%snocovmx
      read (103, *) weather_data%sno50cov
      read (103, *) control_data%ipet
      read (103, 1000) input_data%petfile
      read (103, *) escobsn
      read (103, *) epcobsn
      read (103, *) water_flux_data%evlai
      read (103, *) soil_data%ffcb
      read (103, 1000) titldum
      read (103, *) control_data%ievent
      read (103, *) control_data%icrk
      read (103, *) hydrology_data%surlag_bsn
      read (103, *) hydrology_data%adj_pkr
      read (103, *) hydrology_data%prf_bsn
      read (103, *) sediment_data%spcon_bsn
      read (103, *) sediment_data%spexp_bsn
      read (103, 1000) titldum
      read (103, *) nitrogen_data%rcn_sub_bsn
      read (103, *) nitrogen_data%cmn_bsn
      read (103, *) nitrogen_data%n_updis
      read (103, *) phosphorus_data%p_updis
      read (103, *) nitrogen_data%nperco_bsn
      read (103, *) phosphorus_data%pperco_bsn
      read (103, *) phosphorus_data%phoskd_bsn
      read (103, *) phosphorus_data%psp_bsn
      read (103, *) plant_data%rsdco
      read (103, 1000) titldum
      read (103, *) phosphorus_data%percop
      read (103, 1000) titldum
      read (103, *) topology_data%isubwq
      read (103, 1000) titldum
      read (103, *) bacteria_data%wdpq
      read (103, *) bacteria_data%wgpq
      read (103, *) bacteria_data%wdlpq
      read (103, *) bacteria_data%wglpq
      read (103, *) bacteria_data%wdps
      read (103, *) bacteria_data%wgps
      read (103, *) bacteria_data%wdlps
      read (103, *) bacteria_data%wglps
      read (103, *) bacteria_data%bactkdq
      read (103, *) bacteria_data%thbact
      read (103, *) bacteria_data%wof_p
      read (103, *) bacteria_data%wof_lp
      read (103, *) bacteria_data%wdpf
      read (103, *) bacteria_data%wgpf
      read (103, *) bacteria_data%wdlpf
      read (103, *) bacteria_data%wglpf
      read (103, 1001) sediment_data%ised_det
      read (103, 1000) titldum
      read (103, *) topology_data%irte
      read (103, *) watershed_data%msk_co1
      read (103, *) watershed_data%msk_co2
      read (103, *) watershed_data%msk_x
      read (103, *) control_data%ideg
      read (103, *) control_data%iwq
      read (103, 1000) wwqfile
      read (103, *) water_flux_data%trnsrch
      read (103, *) water_flux_data%evrch
      read (103, *) pesticide_data%irtpest
      read (103, *) control_data%icn
      read (103, *) hydrology_data%cncoef
      read (103, *) nitrogen_data%cdn_bsn
      read (103, *) nitrogen_data%sdnco_bsn
      read (103, *) bacteria_data%bact_swf
      read (103, *, iostat=eof) bacteria_data%bactmx
      if (eof < 0) exit
      read (103, *, iostat=eof) bacteria_data%bactminlp
      if (eof < 0) exit
      read (103, *, iostat=eof) bacteria_data%bactminp
      if (eof < 0) exit
      read (103, *, iostat=eof) bacteria_data%wdlprch
      if (eof < 0) exit
      read (103, *, iostat=eof) bacteria_data%wdprch
      if (eof < 0) exit
      read (103, *, iostat=eof) bacteria_data%wdlpres
      if (eof < 0) exit
      read (103, *, iostat=eof) bacteria_data%wdpres
      if (eof < 0) exit
      read (103, *, iostat=eof) hydrology_data%tb_adj
      if (eof < 0) exit
      read (103, *, iostat=eof) hydrology_data%depimp_bsn
      if (eof < 0) exit
      read (103, *, iostat=eof) hydrology_data%ddrain_bsn
      if (eof < 0) exit
      read (103, *, iostat=eof) hydrology_data%tdrain_bsn
      if (eof < 0) exit
      read (103, *, iostat=eof) hydrology_data%gdrain_bsn
      if (eof < 0) exit
      read (103, *, iostat=eof) hydrology_data%cn_froz
      if (eof < 0) exit
      read (103, *, iostat=eof) plant_data%dorm_hr
      if (eof < 0) exit
      read (103, *, iostat=eof) soil_data%smxco
      if (eof < 0) exit
      read (103, *, iostat=eof) nitrogen_data%fixco
      if (eof < 0) exit
      read (103, *, iostat=eof) nitrogen_data%nfixmx
      if (eof < 0) exit
      read (103, *, iostat=eof) nitrogen_data%anion_excl_bsn
      if (eof < 0) exit
      read (103, *, iostat=eof) nitrogen_data%ch_onco_bsn
      if (eof < 0) exit
      read (103, *, iostat=eof) phosphorus_data%ch_opco_bsn
      if (eof < 0) exit
      read (103, *, iostat=eof) nitrogen_data%hlife_ngw_bsn
      if (eof < 0) exit
      read (103, 1000, iostat=eof) titldum
      if (eof < 0) exit
      read (103, *, iostat=eof) water_quality_data%bc1_bsn
      if (eof < 0) exit
      read (103, *, iostat=eof) water_quality_data%bc2_bsn
      if (eof < 0) exit
      read (103, *, iostat=eof) water_quality_data%bc3_bsn
      if (eof < 0) exit
      read (103, *, iostat=eof) water_quality_data%bc4_bsn
      if (eof < 0) exit
      read (103, *, iostat=eof) plant_data%decr_min
      if (eof < 0) exit
      read (103, *, iostat=eof) control_data%icfac
      if (eof < 0) exit
      read (103, *, iostat=eof) plant_data%rsd_covco
      if (eof < 0) exit
      read (103, *, iostat=eof) conservation_data%vcrit
      if (eof < 0) exit
      read (103, *, iostat=eof) carbon_data%cswat
      if (eof < 0) exit
      read (103, *, iostat=eof) conservation_data%res_stlr_co
      if (eof < 0) exit
      read (103, *, iostat=eof) management_data%bf_flg
      if (eof < 0) exit
      read (103, *, iostat=eof) hydrology_data%iuh
      if (eof < 0) exit
      read (103, *, iostat=eof) hydrology_data%uhalpha
      if (eof < 0) exit
      read (103, *, iostat=eof) titldum
      read (103,'(a)') tlu
      pos = index(tlu, ",")
      if (pos>0.and.len_trim(tlu)>0) then
        numlu = 1
        do ii=pos+1, len_trim(tlu)
          if (tlu(ii:ii).eq.',') then
            numlu = numlu + 1
          end if
        end do
        if (tlu(ii-1:ii-1).ne.',') then
          numlu = numlu + 1
        end if
      end if

      if (len_trim(tlu).le.3) numlu = 0
      backspace(103)
      read (103, *) (conservation_data%lu_nodrain(kk), kk=1, numlu)

      ! Subdaily erosion modeling by Jaehak Jeong
      read (103, *, iostat=eof) titldum
      if (eof < 0) exit
      read (103, *, iostat=eof) sediment_data%eros_spl
      if (eof < 0) exit
      read (103, *, iostat=eof) sediment_data%rill_mult
      if (eof < 0) exit
      read (103, *, iostat=eof) sediment_data%eros_expo
      if (eof < 0) exit
      read (103, *, iostat=eof) sediment_data%sed_ch
      if (eof < 0) exit
      read (103, *, iostat=eof) sediment_data%c_factor
      if (eof < 0) exit
      read (103, *, iostat=eof) sediment_data%ch_d50
      if (eof < 0) exit
      read (103, *, iostat=eof) sediment_data%sig_g
      if (eof < 0) exit
      ! Drainmod input variables - 01/2006
      read (103, *, iostat=eof) hydrology_data%re_bsn
      if (eof < 0) exit
      read (103, *, iostat=eof) hydrology_data%sdrain_bsn
      if (eof < 0) exit
      read (103, *, iostat=eof) hydrology_data%drain_co_bsn
      if (eof < 0) exit
      ! Drainmod input variables - 01/2006
      read (103, *, iostat=eof) hydrology_data%pc_bsn
      if (eof < 0) exit
      read (103, *, iostat=eof) hydrology_data%latksatf_bsn
      if (eof < 0) exit
      read (103, *, iostat=eof) hydrology_data%itdrn
      if (eof < 0) exit
      read (103, *, iostat=eof) hydrology_data%iwtdn
      if (eof < 0) exit
      read (103, *, iostat=eof) phosphorus_data%sol_p_model  ! If = 1  use new soil P model
      if (eof < 0) exit
      read (103, *, iostat=eof) hydrology_data%iabstr
      if (eof < 0) exit
      read (103, *, iostat=eof) control_data%iatmodep
      if (eof < 0) exit
      read (103, *, iostat=eof) sediment_data%r2adj_bsn  ! Modified by D. Moriasi 4/8/2014
      if (eof < 0) exit
      read (103, *, iostat=eof) hydrology_data%sstmaxd_bsn
      if (eof < 0) exit
      read (103, *, iostat=eof) hydrology_data%ismax
      if (eof < 0) exit
      read (103, *, iostat=eof) topology_data%iroutunit
      ! Srin co2 (EPA)
      if (eof < 0) exit
      read (103, *, iostat=eof) carbon_data%co2_x2
      if (eof < 0) exit
      read (103, *, iostat=eof) carbon_data%co2_x
      if (eof < 0) exit
      ! Srin co2 (EPA)
      read (103, *, iostat=eof) conservation_data%sfsedmean
      if (eof < 0) exit
      read (103, *, iostat=eof) conservation_data%sfsedstdev
      if (eof < 0) exit
      read (103, *, iostat=eof) salinity_data%salt_num
      if (eof < 0) exit
      read (103, *, iostat=eof) topology_data%isub_sav
      if (eof < 0) exit
      exit
      ! Drainmod input variables - 01/2006
    end do

    ! Copy global values to local HRUs
    hydrology_data%esco = escobsn
    plant_data%epco = epcobsn

    ! Set default values for undefined parameters
    if (sediment_data%r2adj_bsn < 1.e-6) sediment_data%r2adj_bsn = 0.
    if (hydrology_data%drain_co_bsn < 1.e-6) hydrology_data%drain_co_bsn = 10.
    ! Parameter variables added D. Moriasi 4/8/2014
    if (hydrology_data%sstmaxd_bsn < 1.e-6) hydrology_data%sstmaxd_bsn = 20.
    ! ----------------------------------------------------------------
    if (conservation_data%res_stlr_co < 1.e-6) conservation_data%res_stlr_co = .184
    if (hydrology_data%depimp_bsn < 1.e-6) hydrology_data%depimp_bsn = 6000.
    if (bacteria_data%bact_swf < 1.e-6) bacteria_data%bact_swf = 0.15
    if (hydrology_data%adj_pkr <= 0.) hydrology_data%adj_pkr = 1.
    if (sediment_data%spcon_bsn <= 0.) sediment_data%spcon_bsn = .0001
    if (sediment_data%spexp_bsn <= 0.) sediment_data%spexp_bsn = 1.0
    if (hydrology_data%prf_bsn <= 0.) hydrology_data%prf_bsn = 1.0
    if (phosphorus_data%percop <= 0.) phosphorus_data%percop = .5
    if (nitrogen_data%n_updis <= 0.) nitrogen_data%n_updis = 20.
    if (phosphorus_data%p_updis <= 0.) phosphorus_data%p_updis = 20.
    if (nitrogen_data%nperco_bsn <= 0.) nitrogen_data%nperco_bsn = .20
    if (phosphorus_data%pperco_bsn <= 0.) phosphorus_data%pperco_bsn = 10.
    if (plant_data%rsdco <= 0.) plant_data%rsdco = .05
    if (phosphorus_data%phoskd_bsn <= 0.) phosphorus_data%phoskd_bsn = 175.
    if (phosphorus_data%psp_bsn <= 0.) phosphorus_data%psp_bsn = 0.4
    if (nitrogen_data%cmn_bsn <= 0.) nitrogen_data%cmn_bsn = .0003
    if (weather_data%smfmx <= 0.) weather_data%smfmx = 4.5
    if (weather_data%smfmn <= 0.) weather_data%smfmn = 4.5
    if (weather_data%timp <= 0.) weather_data%timp = 1.0
    if (weather_data%snocovmx <= 0.) weather_data%snocovmx = 1.0
    if (weather_data%sno50cov <= 0.) weather_data%sno50cov = .5
    if (hydrology_data%surlag_bsn <= 0.) hydrology_data%surlag_bsn = 4.
    if (water_flux_data%evrch <= 0.) water_flux_data%evrch = 0.6
    if (bacteria_data%bactkdq <= 0.) bacteria_data%bactkdq = 75.
    if (bacteria_data%thbact <= 0.) bacteria_data%thbact = 1.07
    if (watershed_data%msk_x <= 0.) watershed_data%msk_x = 0.2
    if (watershed_data%msk_co1 <= 0. .and. watershed_data%msk_co2 <= 0.) then
      watershed_data%msk_co1 = 0.75
      watershed_data%msk_co2 = 0.25
    end if

    if (water_flux_data%evlai <= 0.) water_flux_data%evlai = 3.0
    if (hydrology_data%cncoef <= 0.) hydrology_data%cncoef = 1.0
    if (nitrogen_data%cdn_bsn <= 0.) nitrogen_data%cdn_bsn = 1.4
    if (nitrogen_data%sdnco_bsn <= 0.) nitrogen_data%sdnco_bsn = 1.30
    if (bacteria_data%bactmx <= 0.) bacteria_data%bactmx = 10.
    if (bacteria_data%bactminlp <= 0.) bacteria_data%bactminlp = .0
    if (bacteria_data%bactminp <= 0.) bacteria_data%bactminp = 0.
    if (hydrology_data%cn_froz <= 0.) hydrology_data%cn_froz = .000862
    if (soil_data%smxco <= 0.) soil_data%smxco = 1.0
    if (nitrogen_data%fixco <= 0.) nitrogen_data%fixco = 0.5
    if (nitrogen_data%nfixmx <= 0.) nitrogen_data%nfixmx = 20.0

    ! Mike van liew additions for basins.bsn
    if (nitrogen_data%anion_excl_bsn <= 1.e-6) nitrogen_data%anion_excl_bsn = 0.2
    if (nitrogen_data%ch_onco_bsn <= 1.e-6) nitrogen_data%ch_onco_bsn = 0.0
    if (phosphorus_data%ch_opco_bsn <= 1.e-6) phosphorus_data%ch_opco_bsn = 0.0
    if (nitrogen_data%hlife_ngw_bsn <= 1.e-6) nitrogen_data%hlife_ngw_bsn = 5.0
    if (nitrogen_data%rcn_sub_bsn <= 1.e-6) nitrogen_data%rcn_sub_bsn = 1.0
    if (water_quality_data%bc1_bsn <= 1.e-6) water_quality_data%bc1_bsn = 0.1
    if (water_quality_data%bc2_bsn <= 1.e-6) water_quality_data%bc2_bsn = 0.1
    if (water_quality_data%bc3_bsn <= 1.e-6) water_quality_data%bc3_bsn = 0.02
    if (water_quality_data%bc4_bsn <= 1.e-6) water_quality_data%bc4_bsn = 0.35
    if (plant_data%decr_min <= 1.e-6) plant_data%decr_min = 0.01
    ! Mike van liew additions for basins.bsn

    ! Check parameter values for urban project jaehak 9/15/09
    if (hydrology_data%iuh/=1.and.hydrology_data%iuh/=2) then
      hydrology_data%iuh = 1
    end if
    if (management_data%bf_flg>1.or.management_data%bf_flg<0) then
      write(*, *) 'The range of BFLO_DIST in bsn file should be 0-1'
    end if
    if (sediment_data%sed_ch>2) then
      write(*, *) 'Error in choosing channel erosion model:                                                                         &
        &	0-Bagnold, 1-Brownlie, 2-Yang'
      write(*, *) 'Check *.bsn file to correct the error'
    end if
    if (control_data%icfac <= 0) control_data%icfac = 0
    if (plant_data%rsd_covco <= 1.e-6) plant_data%rsd_covco = 0.3

    call caps(input_data%petfile)
    call caps(wwqfile)
    open (101, file=wwqfile)

    ! Calculate normalization parameters for water, nitrogen, and
    ! Phosphorus uptake
    watershed_data%uobn = 0.0
    watershed_data%uobp = 0.0
    watershed_data%uobw = 0.0
    watershed_data%ubw = 10.0  ! The uptake distribution for water is hardwired
    ! Users are not allowed to modify the water
    ! Water uptake distribution
    watershed_data%uobw = 1. - exp(-watershed_data%ubw)
    watershed_data%uobn = 1. - exp(-nitrogen_data%n_updis)
    watershed_data%uobp = 1. - exp(-phosphorus_data%p_updis)

    ! Determine the shape parameters for the equation which describes area of
    ! Snow cover as a function of amount of snow
    call ascrv(5.0d-01, 9.5d-01, weather_data%sno50cov, 9.5d-01, weather_data%snocov1, weather_data%snocov2)

    ! Calculate additional bacteria parameters
    bacteria_data%wp20p_plt = bacteria_data%wdpf - bacteria_data%wgpf
    bacteria_data%wp20lp_plt = bacteria_data%wdlpf - bacteria_data%wglpf
    bacteria_data%wpq20 = bacteria_data%wdpq - bacteria_data%wgpq
    bacteria_data%wlpq20 = bacteria_data%wdlpq - bacteria_data%wglpq
    bacteria_data%wps20 = bacteria_data%wdps - bacteria_data%wgps
    bacteria_data%wlps20 = bacteria_data%wdlps - bacteria_data%wglps

    ! Initialize variables (may make these .bsn inputs for user adjustment
    ! At some future time)
    nitrogen_data%nactfr = 0.02
    hydrology_data%abstinit = hydrology_data%iabstr

    close (103)

    if (carbon_data%cswat == 1) then
      open (100, file="cswat_profile.txt", recl=280)
      write (100, *) 'year',';','day',';','hru',';','cmass',';','sol_rsd', &
        ';','mancmass'
    end if

    ! Add by zhang
    ! =====================
    if (carbon_data%cswat == 2) then
      open (98, file="cswat_profile.txt", recl=356)
      write (98, 5102) 'year','day','lay','hru', &
        'sol_mass','sol_cmass','sol_nmass','sol_LS', &
        'sol_LM','sol_LSC','sol_LMC','sol_HSC', &
        'sol_HPC','sol_BMC','sol_LSN','sol_LMN', &
        'sol_HPN','sol_HSN','sol_BMN','sol_no3', &
        'sol_fop','sol_orgp','sol_actp','sol_stap', &
        'sol_solp'

      open (1001, file="cswat_daily.txt", recl=786)
      write (1001, 5104) 'year','day','hru','rsdc','sedc', &
        'percc','latc','emitc','grainc','surfq_c', &
        'stoverc','NPPC','foc','rspc','tot_mass','tot_cmass','tot_nmass', &
        'tot_LSC','tot_LMC','tot_HSC','tot_HPC','tot_BMC','Biom_C','rwtf', &
        'tot_no3_nh3','wdntl', &
        'ET','Tillfactor','SW1','SW2','SW3','SW4','SW5','SW6','SW7','SW8', &
        'SW9','SW10','SW11', &
        'WFSC1','WFSC2','WFSC3','WFSC4','WFSC5','WFSC6','WFSC7','WFSC8', &
        'WFSC9','WFSC10','WFSC11'
    end if
    ! Add by zhang
    ! =====================

    ! Carbon output ends

    return
    1000 format (a)
    1001 format (i4)
    5102 format (3a5, 30a15)
    5104 format (a4, a4, a8, 48a16)
  end subroutine readbsn
end module swat_readbsn_kernel
