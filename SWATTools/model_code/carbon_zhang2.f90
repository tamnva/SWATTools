module swat_carbon_zhang2_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_carbon_new_kernel, only: fcgd
  use swat_ndenit_kernel, only: ndenit
  use parm, only: carbon_data, control_data, indices_data, nitrogen_data, phosphorus_data, &
    & plant_data, soil_data, topology_data, water_state_data
  implicit none
  private
  public :: carbon_zhang2
contains

  subroutine carbon_zhang2
    ! Local variables
    real(real64) :: bmntp, decr, deltabmc, hmn, hmp, hmp_rate, rlr, rmn1, rmp, rto, rwn, snta, xbm
    ! ============================================
    ! Input variables
    ! Soil_data%sol_bd(:,:) |Mg/m**3       |bulk density of the soil
    ! Water_state_data%sol_st(:,:)   |mm H2O        |amount of water stored in the soil layer on
    ! |current day
    ! Soil_data%sol_fc(:,:)   |mm H2O        |amount of water available to plants in soil
    ! |layer at field capacity (fc - wp),Index:(layer,HRU)
    ! Soil_data%sol_wp(:,:)   |mm H20/mm soil|water content of soil at -1.5 MPa (wilting
    ! |point)
    ! Soil_data%sol_wpmm(:,:) |mm H20        |water content of soil at -1.5 MPa (wilting
    ! |point)
    ! Sol_percc(k,j)
    ! Sol_latc(k,j)
    ! ==============================================
    ! Transput variables;
    ! Carbon_data%sol_HSC(:,:)    : mass of C present in slow humus (kg ha-1)
    ! Carbon_data%sol_HSN(:,:)    : mass of N present in slow humus (kg ha-1)
    ! Carbon_data%sol_HPC(:,:)    : mass of C present in passive humus (kg ha-1)
    ! Carbon_data%sol_HPN(:,:)    : mass of N present in passive humus (kg ha-1)
    ! Carbon_data%sol_LM(:,:)     : mass of metabolic litter (kg ha-1)
    ! Sol_LMC(:,:     : mass of C in metabolic litter (kg ha-1)
    ! Carbon_data%sol_LMN(:,:)    : mass of N in metabolic litter (kg ha-1)
    ! Carbon_data%sol_LS(:,:)     : mass of structural litter (kg ha-1)
    ! Carbon_data%sol_LSC(:,:)    : mass of C in structural litter (kg ha-1)
    ! Carbon_data%sol_LSL(:,:)    : mass of lignin in structural litter (kg ha-1)
    ! Carbon_data%sol_LSN(:,:)    : mass of N in structural litter (kg ha-1)
    ! STD(:)          : standing dead (kg ha-1)                                               (Not used)
    ! STDL(:)         : mass of lignin in standing dead (kg ha-1)                             (Not used)
    ! STDN(:)         : mass of N in standing dead (dead plants + sorbed from soil; kg ha-1)  (Not used)
    ! STDNEl(:)       : standing dead N after enrichment with sorbed N in a soil layer (kg ha-1)
    ! Nitrogen_data%sol_NO3(:,:)    : weight of NO3-N in soil layer (kg ha-1)
    ! Nitrogen_data%sol_NH3(:,:)    : weight of NH3-N in soil layer (kg ha-1)

    ! ==============================================
    ! Read in parameters
    ! HPR     : rate of transformation of passive humus under optimal conditions (subsurface
    ! Layers = 0.000012 day-1) (Parton et al.,1993, 1994)
    ! HSR     : rate of transformation of slow humus under optimal conditions (all layers
    ! = 0.0005 day-1) (Parton et al., 1993, 1994; Vitousek et al., 1993)
    ! KOC     : liquid�solid partition coefficient for microbial biomass (10^3 m^3 Mg-1)
    ! BMR     : rate of transformation of microbial biomass and associated products under optimal
    ! Conditions (surface = 0.0164 day-1; all other layers = 0.02 day-1) (Parton et al., 1993, 1994)
    ! LMR     : rate of transformation of metabolic litter under optimal conditions (surface =
    ! 0.0405 day-1; all other layers = 0.0507 day-1) (Parton et al., 1994)
    ! Sf      : fraction of mineral N sorbed to litter: 0.05 for surface litter, 0.1 for belowground litter

    ! Carbon_data%Cf      : carbon fraction of organic materials 0.42; from data of Pinck et al., 1950)
    ! LSR     : rate of potential transformation of structural litter under optimal conditions
    ! (surface = 0.0107 day-1; all other layers= 0.0132 day-1) (Parton et al., 1994)
    ! PRMT_51 !COEF ADJUSTS MICROBIAL ACTIVITY FUNCTION IN TOP SOIL LAYER (0.1_1.),
    ! PRMT_45 !COEF IN CENTURY EQ ALLOCATING SLOW TO PASSIVE HUMUS(0.001_0.05) ORIGINAL VALUE = 0.003,

    ! ==============================================
    ! Local variables
    ! ABCO2   : allocation from biomass to CO2; 0.6 (surface litter), 0.85�0.68*(CLAF + SILF) (all other layers) (Parton et al., 1993, 1994)
    ! ABL     : carbon allocation from biomass to leaching; ABL = (1-exp(-f/(0.01* SW+ 0.1*(KdBM)*DB)) (Williams, 1995)
    ! ABP     : allocation from biomass to passive humus; 0 (surface litter), 0.003 + 0.032*CLAF (all other layers) (Parton et al., 1993, 1994)
    ! ALMCO2  : allocation from metabolic litter to CO2; 0.6 (surface litter), 0.55 (all other layers) (Parton et al., 1993, 1994)
    ! ALSLCO2 : allocation from lignin of structural litter to CO2; 0.3 (Parton et al., 1993, 1994)
    ! ALSLNCO2: allocation from non-lignin of structural litter to CO2; 0.6 (surface litter), 0.55 (all other layers) (Parton et al., 1993, 1994)
    ! APCO2   : allocation from passive humus to CO2; 0.55 (Parton et al., 1993, 1994)
    ! ASCO2   : allocation from slow humus to CO2; 0.55 (Parton et al., 1993, 1994)
    ! ASP     : allocation from slow humus to passive; 0 (surface litter), 0.003-0.009*CLAF (all other layers) (Parton et al., 1993, 1994)
    ! BMC     : mass of C in soil microbial biomass and associated products (kg ha-1)
    ! BMCTP   : potential transformation of C in microbial biomass (kg ha-1 day-1)
    ! BMN     : mass of N in soil microbial biomass and associated products (kg ha-1)
    ! BMNTP   : potential transformation of N in microbial biomass (kg ha-1 day-1)

    ! CDG     : soil temperature control on biological processes
    ! CNR     : C/N ratio of standing dead
    ! CS      : combined factor controlling biological processes [CS = sqrt(CDG�SUT)* 0.8*OX*X1), CS < 10; CS = 10, CS>=10 (Williams, 1995)]
    ! DBp     : soil bulk density of plow layer (Mg m-3) (Not used)
    ! HSCTP   : potential transformation of C in slow humus (kg ha-1 day-1)
    ! HSNTP   : potential transformation of N in slow humus (kg ha-1 day-1)
    ! HPCTP   : potential transformation of C in passive humus (kg ha-1 day-1)
    ! HPNTP   : potential transformation of N in passive humus (kg ha-1 day-1)
    ! LMF     : fraction of the litter that is metabolic
    ! LMNF    : fraction of metabolic litter that is N (kg kg-1)
    ! LMCTP   : potential transformation of C in metabolic litter (kg ha-1 day-1)
    ! LMNTP   : potential transformation of N in metabolic litter (kg ha-1 day-1)
    ! LSCTP   : potential transformation of C in structural litter (kg ha-1 day-1)
    ! LSF     : fraction of the litter that is structural
    ! LSLF    : fraction of structural litter that is lignin (kg kg-1)
    ! LSNF    : fraction of structural litter that is N (kg kg-1)
    ! LSLCTP  : potential transformation of C in lignin of structural litter (kg ha-1 day-1)
    ! LSLNCTP : potential transformation of C in nonlignin structural litter (kg ha-1 day-1)
    ! LSNTP   : potential transformation of N in structural litter (kg ha-1 day-1)
    ! NCBM    : N/C ratio of biomass
    ! NCHP    : N/C ratio passive humus
    ! NCHS    : N/C ratio of the slow humus
    ! OX      : oxygen control on biological processes with soil depth
    ! SUT     : soil water control on biological processes
    ! X1      : tillage control on residue decomposition (Not used)
    ! XBMT    : control on transformation of microbial biomass by soil texture and structure.
    ! Its values: surface litter layer = 1; all other layers = 1-0.75*(SILF + CLAF) (Parton et al., 1993, 1994)
    ! XLSLF   : control on potential transformation of structural litter by lignin fraction
    ! Of structural litter [XLSLF = exp(-3* LSLF) (Parton et al., 1993, 1994)]
    integer(int64) :: j, k, kk
    real(real64) :: sol_mass, sol_min_n
    real(real64) :: fc, wc, sat, void, sut, cdg, ox, cs
    real(real64) :: x1, x3, xx
    real(real64) :: lmf, lsf, lslf, xlslf, lsr, bmr, xbmt, hsr, hpr
    real(real64) :: lscta, lslcta, lslncta, lsnta, lmcta, lmnta, bmcta, bmnta, hscta, hsnta, hpcta, hpnta
    real(real64) :: lsctp, lslctp, lslnctp, lsntp, lmr, lmctp, lmntp, bmctp, hsctp, hsntp, hpctp, hpntp
    real(real64) :: nchp, nf, ncbm, nchs, alslco2, alslnco2, almco2, abco2, a1co2, apco2, asco2, abp, asp, a1, asx, apx
    real(real64) :: prmt_51, prmt_45
    real(real64) :: df1, df2, snmn,  df3, df4, df5, df6, add, adf1, adf2, adf3, adf4, adf5
    real(real64) :: tot
    real(real64) :: pn1, pn2, pn3, pn4, pn5, pn6, pn7, pn8, pn9
    real(real64) :: sum, cpn1, cpn2, cpn3, cpn4, cpn5
    real(real64) :: wmin, dmdn, wdn, deltawn

    j = indices_data%ihru

    ! Zero new carbon variables for output.hru
    carbon_data%cmup_kgh(j) = 0.
    carbon_data%cmtot_kgh(j) = 0.
    ! Initilize local variables
    deltawn = 0.
    deltabmc = 0.
    wdn = 0.
    x1 = 0.
    x3 = 0.
    xx = 0.
    fc = 0.
    wc = 0.
    sat = 0.
    void = 0.
    sut = 0.
    cdg = 0.
    ox = 0.
    cs = 0.
    lmf = 0.
    lsf = 0.
    lslf = 0.
    xlslf = 0.
    lsr = 0.
    lsctp = 0.
    lscta = 0.
    lslcta = 0.
    lslncta = 0.
    snta = 0.
    lmcta = 0.
    lmnta = 0.
    bmcta = 0.
    bmnta = 0.
    hscta = 0.
    hsnta= 0.
    hpcta= 0.
    hpnta= 0.
    lslctp= 0.
    lslnctp= 0.
    lsntp= 0.
    lmr= 0.
    lmctp= 0.
    lmntp= 0.
    bmr= 0.
    xbmt= 0.
    bmctp= 0.
    hsr= 0.
    hsctp= 0.
    hsntp= 0.
    hpr= 0.
    hpctp= 0.
    hpntp= 0.
    nchp= 0.
    nf= 0.
    ncbm= 0.
    nchs= 0.
    alslco2= 0.
    alslnco2= 0.
    almco2= 0.
    abco2= 0.
    a1co2= 0.
    apco2= 0.
    asco2= 0.
    abp= 0.
    asp= 0.
    a1= 0.
    asx= 0.
    apx= 0.
    df1= 0.
    df2= 0.
    snmn= 0.
    df3= 0.
    df4= 0.
    df5= 0.
    df6= 0.
    add= 0.
    adf1= 0.
    adf2= 0.
    adf3= 0.
    adf4= 0.
    adf5= 0.
    pn1= 0.
    pn2= 0.
    pn3= 0.
    pn4= 0.
    pn5= 0.
    pn6= 0.
    pn7= 0.
    pn8= 0.
    pn9= 0.
    tot= 0.
    sum= 0.
    cpn1= 0.
    cpn2= 0.
    cpn3= 0.
    cpn4= 0.
    cpn5= 0.
    wmin= 0.
    dmdn= 0.

    j=indices_data%ihru

    do k = 1, soil_data%sol_nly(j)
      ! A simple equation to calculate Bulk Density from DSSAT (Not Used)
    end do

    !> @brief Routine purpose.
    !!
    !!
    if (control_data%iyr == 1941 .and. indices_data%i==134) then
    end if

    ! Calculate tillage factor using DSSAT
    if (carbon_data%tillage_switch(j) .eq. 1 .and. carbon_data%tillage_days(j) .le. 30) then
      carbon_data%tillage_factor(j) = 1.6
    else
      carbon_data%tillage_factor(j) = 1.0
    end if
    ! Calculate tillage factor using DSSAT

    ! Calculate C/N dynamics for each soil layer
    ! ===========================================
    do k = 1, soil_data%sol_nly(j)
      if (k == 1) then
        ! 10 cm / 1000 = 0.01m; 1 ha = 10000 m2; ton/m3; * 1000 --> final unit is kg/ha; rock fraction is considered
        sol_mass = (10) / 1000.* 10000. * soil_data%sol_bd(k, j)* 1000. *(1- soil_data%sol_rock(k, j) / 100.)
      else
        sol_mass = (soil_data%sol_z(k, j) - soil_data%sol_z(k-1, j)) / 1000.* 10000. * soil_data%sol_bd(k, j)* 1000. *(1- soil_data%sol_rock(k, j) / 100.)
      end if

      ! If k = 1, then using temperature, soil moisture in layer 2 to calculate decomposition factor
      ! Not
      kk =0
      if (k == 1) then
        kk = 2
      else
        kk = k
      end if
      ! Mineralization can occur only if temp above 0 deg
      ! Check sol_st soil water content in each soil ayer mm H2O
      if (soil_data%sol_tmp(k, j) > 0. .and. water_state_data%sol_st(k, j) > 0.) then
        ! From Armen
        ! Compute soil water factor - sut
        fc = soil_data%sol_fc(k, j) + soil_data%sol_wpmm(k, j)  ! Units mm
        wc = water_state_data%sol_st(k, j) + soil_data%sol_wpmm(k, j)  ! Units mm
        sat = soil_data%sol_ul(k, j) + soil_data%sol_wpmm(k, j)  ! Units mm
        void = soil_data%sol_por(k, j) * (1. - wc / sat)  ! Fraction
        ! From Armen

        sut = 0.

        x1=wc-soil_data%sol_wpmm(k, j)
        if (x1<0.) then
          sut=.1*(water_state_data%sol_st(kk, j) /soil_data%sol_wpmm(k, j))**2
        else
          sut = .1 + .9 * sqrt(water_state_data%sol_st(k, j) / soil_data%sol_fc(k, j))
        end if
        sut = min(1., sut)
        sut = max(.05, sut)
        ! Check X1, FC, S15

        ! From Armen
        ! Wf = fwf(fc,wc,sol_wpmm(kk,j))
        ! Of = fof(void,sol_por(kk,j))
        ! From Armen

        ! Compute tillage factor (X1)
        ! Use the tillfactor module from Armen
        ! X1 = ftilf(tillagef(kk,j), wc, sat)
        x1 = 1.0

        ! Calculate tillage factor using DSSAT
        if (carbon_data%tillage_switch(j) .eq. 1 .and. carbon_data%tillage_days(j) .le. 30) then
          if (k == 1) then
            x1 = 1.6
          else
            if (soil_data%sol_z(k, j) .le. carbon_data%tillage_depth(j)) then
              x1 = 1.6
            else if (soil_data%sol_z(k-1, j) .lt. carbon_data%tillage_depth(j)) then
              x1 = 1.0 + 0.6*(carbon_data%tillage_depth(j) - soil_data%sol_z(k-1, j))/(soil_data%sol_z(k, j) - soil_data%sol_z(k-1, j))
            end if
          end if
        else
          x1 = 1.0
        end if
        ! Calculate tillage factor using DSSAT

        ! Compute soil temperature factor
        ! When sol_tep is larger than 35, cdg is negative?
        cdg = 0.
        cdg = soil_data%sol_tmp(k, j) / (soil_data%sol_tmp(k, j) + exp(5.058459 - 0.2503591 * soil_data%sol_tmp(k, j)))


        ! From Armen
        cdg = fcgd(soil_data%sol_tmp(k, j))
        ! From Armen

        ! Compute oxygen (OX)
        ox = 0.
        ox=1.-0.8*((soil_data%sol_z(kk, j)+soil_data%sol_z(kk-1, j))/2)/(((soil_data%sol_z(kk, j)+soil_data%sol_z(kk-1, j))/2)+exp(18.40961-0.023683632*((soil_data%sol_z(kk, j)+soil_data%sol_z(kk-1, j))/2)))
        ! Compute combined factor
        cs = 0.
        cs=min(10., sqrt(cdg*sut)*0.9*ox*x1)
        wdn = 0.
        cdg = fcgd(soil_data%sol_tmp(k, j))
        if (cdg > 0. .and. void <= 0.1) then
          call ndenit(k, j, cdg, wdn, void)
        end if
        nitrogen_data%wshd_dnit = nitrogen_data%wshd_dnit + wdn * topology_data%hru_dafr(j)
        nitrogen_data%wdntl = nitrogen_data%wdntl + wdn

        sol_min_n = nitrogen_data%sol_no3(k, j) + nitrogen_data%sol_nh3(k, j)

        ! Lignin content in structural litter (fraction)
        rlr = 0.
        rlr = min(0.8, carbon_data%sol_lsl(k, j)/(carbon_data%sol_ls(k, j) + 1.e-5))

        hsr = 5.4799998e-04
        hpr = 1.2000000e-05

        apco2=.55
        asco2=.60
        prmt_51 =0.  ! COEF ADJUSTS MICROBIAL ACTIVITY FUNCTION IN TOP SOIL LAYER (0.1_1.),
        prmt_51 = 1.
        ! The following codes are clculating of the N:C ration in the newly formed SOM for each pool
        ! Please note that in the surface layer, no new materials enter Passive pool, therefore, no NCHP is
        ! Calculated for the first layer.
        if (k==1) then
          cs=cs*prmt_51
          abco2=.55
          a1co2=.55
          bmr=.0164
          lmr=.0405
          lsr=.0107
          nchp=.1
          xbm=1.
          ! COMPUTE N/C RATIOS
          x1 = 0.1*(carbon_data%sol_lsn(k, j)+carbon_data%sol_lmn(k, j))/(plant_data%sol_rsd(k, j)/1000+1.e-5)  ! Relative notrogen content in residue (%)
          if (x1>2.) then
            ncbm=.1
            go to 6
          end if
          if (x1>.01) then
            ncbm=1./(20.05-5.0251*x1)
          else
            ncbm=.05
          end if
          6 nchs=ncbm/(5.*ncbm+1.)
          go to 2
        end if
        abco2 = 0.17 + 0.0068 * soil_data%sol_sand(k, j)
        a1co2=.55
        bmr=.02
        lmr=.0507
        lsr=.0132
        xbm=.25+.0075*soil_data%sol_sand(k, j)
        ! WT is soil mass in tons
        x1 = 1000. * sol_min_n/(sol_mass/1000)
        if (x1>7.15) then
          ncbm=.33
          nchs=.083
          nchp=.143
        else
          ncbm=1./(15.-1.678*x1)
          nchs=1./(20.-1.119*x1)
          nchp=1./(10.-.42*x1)
        end if
        2 abp=.003+.00032*soil_data%sol_clay(k, j)
        prmt_45 = 0.  ! COEF IN CENTURY EQ ALLOCATING SLOW TO PASSIVE HUMUS(0.001_0.05) ORIGINAL VALUE = 0.003,
        prmt_45 = 5.0000001e-02
        asp=max(.001, prmt_45-.00009*soil_data%sol_clay(k, j))
        ! POTENTIAL TRANSFORMATIONS STRUCTURAL LITTER
        x1=lsr*cs*exp(-3.*rlr)
        lsctp=x1*carbon_data%sol_lsc(k, j)
        lslctp=lsctp*rlr
        lslnctp=lsctp*(1.-rlr)
        lsntp=x1*carbon_data%sol_lsn(k, j)
        ! POTENTIAL TRANSFORMATIONS METABOLIC LITTER
        x1=lmr*cs
        lmctp=carbon_data%sol_lmc(k, j)*x1
        lmntp=carbon_data%sol_lmn(k, j)*x1
        ! POTENTIAL TRANSFORMATIONS MICROBIAL BIOMASS
        x1=bmr*cs*xbm
        bmctp=carbon_data%sol_bmc(k, j)*x1
        bmntp=carbon_data%sol_bmn(k, j)*x1
        ! POTENTIAL TRANSFORMATIONS SLOW HUMUS
        x1=hsr*cs
        hsctp=carbon_data%sol_hsc(k, j)*x1
        hsntp=carbon_data%sol_hsn(k, j)*x1
        ! POTENTIAL TRANSFORMATIONS PASSIVE HUMUS
        x1=cs*hpr
        hpctp=carbon_data%sol_hpc(k, j)*x1
        hpntp=carbon_data%sol_hpn(k, j)*x1
        ! ESTIMATE N DEMAND
        a1=1.-a1co2
        asx=1.-asco2-asp
        apx=1.-apco2

        pn1=lslnctp*a1*ncbm  ! Structural Litter to Biomass
        pn2=.7*lslctp*nchs  ! Structural Litter to Slow
        pn3=lmctp*a1*ncbm  ! Metabolic Litter to Biomass
        pn5=bmctp*abp*nchp  ! Biomass to Passive
        pn6=bmctp*(1.-abp-abco2)*nchs  ! Biomass to Slow
        pn7=hsctp*asx*ncbm  ! Slow to Biomass
        pn8=hsctp*asp*nchp  ! Slow to Passive
        pn9=hpctp*apx*ncbm  ! Passive to Biomass

        ! COMPARE SUPPLY AND DEMAND FOR N
        sum=0.
        cpn1=0.
        cpn2=0.
        cpn3=0.
        cpn4=0.
        cpn5=0.
        x1=pn1+pn2
        if (lsntp<x1) then
          cpn1=x1-lsntp
        else
          sum=sum+lsntp-x1
        end if
        if (lmntp<pn3) then
          cpn2=pn3-lmntp
        else
          sum=sum+lmntp-pn3
        end if
        x1=pn5+pn6
        if (bmntp<x1) then
          cpn3=x1-bmntp
        else
          sum=sum+bmntp-x1
        end if
        x1=pn7+pn8
        if (hsntp<x1) then
          cpn4=x1-hsntp
        else
          sum=sum+hsntp-x1
        end if
        if (hpntp<pn9) then
          cpn5=pn9-hpntp
        else
          sum=sum+hpntp-pn9
        end if
        ! Total available N
        wmin=max(1.e-5, nitrogen_data%sol_no3(k, j) + nitrogen_data%sol_nh3(k, j)+sum)
        ! Total demand for potential tranformaiton of SOM
        dmdn=cpn1+cpn2+cpn3+cpn4+cpn5

        x3=1.
        ! REDUCE DEMAND IF SUPPLY LIMITS
        if (wmin<dmdn) then
          x3=wmin/dmdn
        end if
        ! ACTUAL TRANSFORMATIONS
        if (cpn1>0.) then
          lscta=lsctp*x3
          lsnta=lsntp*x3
          lslcta=lslctp*x3
          lslncta=lslnctp*x3
        else
          lscta=lsctp
          lsnta=lsntp
          lslcta=lslctp
          lslncta=lslnctp
        end if
        if (cpn2>0.) then
          lmcta=lmctp*x3
          lmnta=lmntp*x3
        else
          lmcta=lmctp
          lmnta=lmntp
        end if
        if (cpn3>0.) then
          bmcta=bmctp*x3
          bmnta=bmntp*x3
        else
          bmcta=bmctp
          bmnta=bmntp
        end if
        if (cpn4>0.) then
          hscta=hsctp*x3
          hsnta=hsntp*x3
        else
          hscta=hsctp
          hsnta=hsntp
        end if
        if (cpn5>0.) then
          hpcta=hpctp*x3
          hpnta=hpntp*x3
        else
          hpcta=hpctp
          hpnta=hpntp
        end if

        ! Recalculate demand using actural transformations
        ! Revised from EPIC code by Zhang
        pn1=lslncta*a1*ncbm  ! Structural Litter to Biomass
        pn2=.7*lslcta*nchs  ! Structural Litter to Slow
        pn3=lmcta*a1*ncbm  ! Metabolic Litter to Biomass
        pn5=bmcta*abp*nchp  ! Biomass to Passive
        pn6=bmcta*(1.-abp-abco2)*nchs  ! Biomass to Slow
        pn7=hscta*asx*ncbm  ! Slow to Biomass
        pn8=hscta*asp*nchp  ! Slow to Passive
        pn9=hpcta*apx*ncbm  ! Passive to Biomass
        ! COMPARE SUPPLY AND DEMAND FOR N
        sum=0.
        cpn1=0.
        cpn2=0.
        cpn3=0.
        cpn4=0.
        cpn5=0.
        x1=pn1+pn2
        if (lsnta<x1) then
          cpn1=x1-lsnta
        else
          sum=sum+lsnta-x1
        end if
        if (lmnta<pn3) then
          cpn2=pn3-lmnta
        else
          sum=sum+lmnta-pn3
        end if
        x1=pn5+pn6
        if (bmnta<x1) then
          cpn3=x1-bmnta
        else
          sum=sum+bmnta-x1
        end if
        x1=pn7+pn8
        if (hsnta<x1) then
          cpn4=x1-hsnta
        else
          sum=sum+hsnta-x1
        end if
        if (hpnta<pn9) then
          cpn5=pn9-hpnta
        else
          sum=sum+hpnta-pn9
        end if
        ! Total available N
        wmin=max(1.e-5, nitrogen_data%sol_no3(k, j) + nitrogen_data%sol_nh3(k, j)+sum)
        ! Total demand for potential tranformaiton of SOM
        dmdn=cpn1+cpn2+cpn3+cpn4+cpn5

        ! Supply - demand
        carbon_data%sol_rnmn(k, j)=sum-dmdn
        ! UPDATE
        if (carbon_data%sol_rnmn(k, j)>0.) then
          nitrogen_data%sol_nh3(k, j)=nitrogen_data%sol_nh3(k, j)+carbon_data%sol_rnmn(k, j)
          go to 21
        end if
        x1=nitrogen_data%sol_no3(k, j)+carbon_data%sol_rnmn(k, j)
        if (x1<0.) then
          carbon_data%sol_rnmn(k, j)=-nitrogen_data%sol_no3(k, j)
          nitrogen_data%sol_no3(k, j)=1.e-10
        else
          nitrogen_data%sol_no3(k, j)=x1
        end if
        21 df1=lsnta

        df2=lmnta
        ! DF represents Demand from

        ! Calculate P flows
        ! Compute humus mineralization on active organic p
        hmp = 0.
        hmp_rate = 0.
        hmp_rate = 1.4* (hsnta + hpnta)/(carbon_data%sol_hsn(k, j) + carbon_data%sol_hpn(k, j) + 1.e-6)
        hmp = hmp_rate*phosphorus_data%sol_orgp(k, j)
        hmp = min(hmp, phosphorus_data%sol_orgp(k, j))
        phosphorus_data%sol_orgp(k, j) = phosphorus_data%sol_orgp(k, j) - hmp
        phosphorus_data%sol_solp(k, j) = phosphorus_data%sol_solp(k, j) + hmp

        ! Compute residue decomp and mineralization of
        ! Fresh organic n and p (upper two layers only)
        rmp = 0.
        decr = 0.
        decr = (lscta + lmcta)/(carbon_data%sol_lsc(k, j) + carbon_data%sol_lmc(k, j) + 1.e-6)
        decr = min(1., decr)
        rmp = decr * phosphorus_data%sol_fop(k, j)

        phosphorus_data%sol_fop(k, j) = phosphorus_data%sol_fop(k, j) - rmp
        phosphorus_data%sol_solp(k, j) = phosphorus_data%sol_solp(k, j) + .8 * rmp
        phosphorus_data%sol_orgp(k, j) = phosphorus_data%sol_orgp(k, j) + .2 * rmp
        ! Calculate P flows

        lscta = min(carbon_data%sol_lsc(k, j), lscta)
        carbon_data%sol_lsc(k, j)=max(1.e-10, carbon_data%sol_lsc(k, j)-lscta)
        lslcta = min(carbon_data%sol_lslc(k, j), lslcta)
        carbon_data%sol_lslc(k, j)=max(1.e-10, carbon_data%sol_lslc(k, j)-lslcta)
        carbon_data%sol_lslnc(k, j)=max(1.e-10, carbon_data%sol_lslnc(k, j)-lslncta)
        lmcta=min(carbon_data%sol_lmc(k, j), lmcta)
        if (carbon_data%sol_lm(k, j) > 0.) then
          rto = max(0.42, carbon_data%sol_lmc(k, j)/carbon_data%sol_lm(k, j))
          carbon_data%sol_lm(k, j) = carbon_data%sol_lm(k, j) - lmcta/rto
          carbon_data%sol_lmc(k, j) = carbon_data%sol_lmc(k, j) - lmcta
        end if
        ! Carbon_data%sol_LMC(k,j)=MAX(1.E-10,sol_LMC(k,j)-LMCTA)
        carbon_data%sol_lsl(k, j)=max(1.e-10, carbon_data%sol_lsl(k, j)-lslcta/.42)
        carbon_data%sol_ls(k, j)=max(1.e-10, carbon_data%sol_ls(k, j)-lscta/.42)

        x3=apx*hpcta+asx*hscta+a1*(lmcta+lslncta)
        carbon_data%sol_bmc(k, j)=carbon_data%sol_bmc(k, j)-bmcta+x3
        df3=bmnta-ncbm*x3
        ! DF3 is the supply of BMNTA - demand of N to meet the Passive, Slow, Metabolic, and Non-lignin Structural
        ! C pools transformaitons into microbiomass pool
        x1=.7*lslcta+bmcta*(1.-abp-abco2)
        carbon_data%sol_hsc(k, j)=carbon_data%sol_hsc(k, j)-hscta+x1
        df4=hsnta-nchs*x1
        ! DF4 Slow pool supply of N - N demand for microbiomass C transformed into slow pool
        x1=hscta*asp+bmcta*abp
        carbon_data%sol_hpc(k, j)=carbon_data%sol_hpc(k, j)-hpcta+x1
        df5=hpnta-nchp*x1
        ! DF5 Passive pool demand of N - N demand for microbiomass C transformed into passive pool
        df6=sol_min_n-nitrogen_data%sol_no3(k, j)-nitrogen_data%sol_nh3(k, j)
        ! DF6 Supply of mineral N - available mineral N = N demanded from mineral pool
        ! SMS(10,ISL)=SMS(10,ISL)-DF6
        add=df1+df2+df3+df4+df5+df6
        adf1=abs(df1)
        adf2=abs(df2)
        adf3=abs(df3)
        adf4=abs(df4)
        adf5=abs(df5)
        tot=adf1+adf2+adf3+adf4+adf5
        xx=add/(tot+1.e-10)
        carbon_data%sol_lsn(k, j)=max(.001, carbon_data%sol_lsn(k, j)-df1+xx*adf1)
        carbon_data%sol_lmn(k, j)=max(.001, carbon_data%sol_lmn(k, j)-df2+xx*adf2)
        carbon_data%sol_bmn(k, j)=carbon_data%sol_bmn(k, j)-df3+xx*adf3
        carbon_data%sol_hsn(k, j)=carbon_data%sol_hsn(k, j)-df4+xx*adf4
        carbon_data%sol_hpn(k, j)=carbon_data%sol_hpn(k, j)-df5+xx*adf5
        carbon_data%sol_rspc(k, j)=.3*lslcta+a1co2*(lslncta+lmcta)+abco2*bmcta+asco2*hscta+apco2*hpcta
        carbon_data%rspc_d(j) = carbon_data%rspc_d(j) +  carbon_data%sol_rspc(k, j)
        plant_data%sol_rsd(k, j)= carbon_data%sol_ls(k, j)+carbon_data%sol_lm(k, j)
        nitrogen_data%sol_orgn(k, j) = carbon_data%sol_hpn(k, j)
        nitrogen_data%sol_aorgn(k, j) = carbon_data%sol_hsn(k, j)
        nitrogen_data%sol_fon(k, j) = carbon_data%sol_lmn(k, j) + carbon_data%sol_lsn(k, j)
        carbon_data%sol_cbn(k, j) = 100*(carbon_data%sol_lsc(k, j)+carbon_data%sol_lmc(k, j) +carbon_data%sol_hsc(k, j) + carbon_data%sol_hpc(k, j) + carbon_data%sol_bmc(k, j))/sol_mass

        ! Carbon outputs for .hru file
        if (k == 1) carbon_data%cmup_kgh(j) = carbon_data%sol_cbn(k, j) * sol_mass / 100.
        carbon_data%cmtot_kgh(j) = carbon_data%cmtot_kgh(j) + carbon_data%sol_cbn(k, j) * sol_mass / 100.

        ! Septic changes 1/28/09 gsm
        ! Compute denitrification while simulating septic tank
        ! Compute soil water factor
        ! Change for domain error 1/29/09 gsm check with Jeff !!!
        ! !!compute soil temperature factor

        ! Septic changes 1/28/09 gsm
        ! ~ ~ ~ OUTGOING VARIABLES ~ ~ ~
        ! Name          |units         |definition
        ! ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~
        ! Nitrogen_data%hmntl         |kg N/ha       |amount of nitrogen moving from active
        ! |organic to nitrate pool in soil profile
        ! |on current day in HRU
        ! Phosphorus_data%hmptl         |kg P/ha       |amount of phosphorus moving from the
        ! |organic to labile pool in soil profile
        ! |on current day in HRU
        ! Nitrogen_data%rmn2tl        |kg N/ha       |amount of nitrogen moving from the fresh
        ! |organic (residue) to the nitrate(80%) and
        ! |active organic(20%) pools in soil profile
        ! |on current day in HRU
        ! Phosphorus_data%rmptl         |kg P/ha       |amount of phosphorus moving from the
        ! |fresh organic (residue) to the labile(80%)
        ! |and organic(20%) pools in soil profile
        ! |on current day in HRU
        ! Nitrogen_data%rwntl         |kg N/ha       |amount of nitrogen moving from active
        ! |organic to stable organic pool in soil
        ! |profile on current day in HRU
        ! Nitrogen_data%sol_aorgn(:,:)|kg N/ha       |amount of nitrogen stored in the active
        ! |organic (humic) nitrogen pool
        ! Nitrogen_data%sol_fon(:,:)  |kg N/ha       |amount of nitrogen stored in the fresh
        ! |organic (residue) pool
        ! Phosphorus_data%sol_fop(:,:)  |kg P/ha       |amount of phosphorus stored in the fresh
        ! |organic (residue) pool
        ! Nitrogen_data%sol_no3(:,:)  |kg N/ha       |amount of nitrogen stored in the
        ! |nitrate pool in soil layer
        ! Nitrogen_data%sol_orgn(:,:) |kg N/ha       |amount of nitrogen stored in the stable
        ! |organic N pool
        ! Phosphorus_data%sol_orgp(:,:) |kg P/ha       |amount of phosphorus stored in the organic
        ! |P pool in soil layer
        ! Plant_data%sol_rsd(:,:)  |kg/ha         |amount of organic matter in the soil
        ! |classified as residue
        ! Phosphorus_data%sol_solp(:,:) |kg P/ha       |amount of phosohorus stored in solution
        ! Nitrogen_data%wdntl         |kg N/ha       |amount of nitrogen lost from nitrate pool
        ! |by denitrification in soil profile on
        ! |current day in HRU
        ! Nitrogen_data%wshd_dnit     |kg N/ha       |average annual amount of nitrogen lost from
        ! |nitrate pool due to denitrification in
        ! |watershed
        ! Nitrogen_data%wshd_hmn      |kg N/ha       |average annual amount of nitrogen moving
        ! |from active organic to nitrate pool in
        ! |watershed
        ! Phosphorus_data%wshd_hmp      |kg P/ha       |average annual amount of phosphorus moving
        ! |from organic to labile pool in watershed
        ! Nitrogen_data%wshd_rmn      |kg N/ha       |average annual amount of nitrogen moving
        ! |from fresh organic (residue) to nitrate
        ! |and active organic pools in watershed
        ! Phosphorus_data%wshd_rmp      |kg P/ha       |average annual amount of phosphorus moving
        ! |from fresh organic (residue) to labile
        ! |and organic pools in watershed
        ! Nitrogen_data%wshd_rwn      |kg N/ha       |average annual amount of nitrogen moving
        ! |from active organic to stable organic pool
        ! |in watershed

        ! Summary calculations
        ! Calculations are based on century model, and not alighned with SWAT old algorithm yet.
        if (indices_data%curyr > control_data%nyskip) then
          hmn = 0.
          hmn = carbon_data%sol_rnmn(k, j)
          nitrogen_data%wshd_hmn = nitrogen_data%wshd_hmn + hmn * topology_data%hru_dafr(j)
          rwn = 0.
          rwn = hsnta
          nitrogen_data%wshd_rwn = nitrogen_data%wshd_rwn + rwn * topology_data%hru_dafr(j)

          phosphorus_data%wshd_hmp = phosphorus_data%wshd_hmp + hmp * topology_data%hru_dafr(j)
          rmn1 = 0.
          rmn1 = (lsnta+lmnta)
          nitrogen_data%wshd_rmn = nitrogen_data%wshd_rmn + rmn1 * topology_data%hru_dafr(j)
          phosphorus_data%wshd_rmp = phosphorus_data%wshd_rmp + rmp * topology_data%hru_dafr(j)
          nitrogen_data%wshd_dnit = nitrogen_data%wshd_dnit + wdn * topology_data%hru_dafr(j)
          nitrogen_data%hmntl = nitrogen_data%hmntl + hmn
          nitrogen_data%rwntl = nitrogen_data%rwntl + rwn
          phosphorus_data%hmptl = phosphorus_data%hmptl + hmp
          nitrogen_data%rmn2tl = nitrogen_data%rmn2tl + rmn1
          phosphorus_data%rmptl = phosphorus_data%rmptl + rmp
          nitrogen_data%wdntl = nitrogen_data%wdntl + wdn
        end if

      end if

    end do

    return
  end subroutine carbon_zhang2
end module swat_carbon_zhang2_kernel
