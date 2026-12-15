module swat_biozone_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: bacteria_data, control_data, indices_data, nitrogen_data, phosphorus_data, &
    & septic_data, soil_data, topology_data, water_state_data, weather_data
  implicit none
  private
  public :: biozone
contains

  subroutine biozone()

    !> @brief This subroutine conducts biophysical processes occuring
    !!
    !! @details
    !! In the biozone layer of a septic HRU.
    !! |none |
    !! @param[in] septic_data%bio_bd(:)
    !!     density of biomass (units: kg/m^3)
    !! @param[in] septic_data%bio_bod(:)
    !!     BOD concentration in biozone (units: kg/ha)
    !! @param[in] septic_data%biom(:)
    !!     biomass of live bacteria in biozone (units: kg/ha)
    !! @param[in] septic_data%bz_thk(:)
    !!     thickness of biozone (units: mm)
    !! @param[in] septic_data%coeff_bod_dc(:)
    !!     BOD decay rate coefficient (units: m^3/day)
    !! @param[in] septic_data%coeff_bod_conv(:)
    !!     BOD to live bacteria biomass conversion factor
    !! @param[in] septic_data%coeff_denitr(:)
    !!     Denitrification rate coefficient
    !! @param[in] septic_data%coeff_fc1(:)
    !!     field capacity calibration parameter 1
    !! @param[in] septic_data%coeff_fc2(:)
    !!     field capacity calibration parameter 2
    !! @param[in] septic_data%coeff_fecal(:)
    !!     Fecal coliform bacteria decay rate coefficient (units: m^3/day)
    !! @param[in] septic_data%coeff_mrt(:)
    !!     mortality rate coefficient
    !! @param[in] septic_data%coeff_nitr(:)
    !!     Nitrification rate coefficient
    !! @param[in] septic_data%coeff_plq(:)
    !!     Conversion factor for plaque from TDS
    !! @param[in] septic_data%coeff_rsp(:)
    !!     respiration rate coefficient
    !! @param[in] septic_data%coeff_slg1(:)
    !!     slough-off calibration parameter
    !! @param[in] septic_data%coeff_slg2(:)
    !!     slough-off calibration parameter
    !! @param[in] bacteria_data%fcoli(:)
    !!     concentration of the fecal coliform in the biozone |septic tank effluent (units:
    !!     cfu/100ml)
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] control_data%iida
    !!     day being simulated (units: day)
    !! @param[in] septic_data%i_sep(:)
    !!     soil layer where biozone exists
    !! @param[in] septic_data%isep_typ(:)
    !!     Septic system type
    !! @param[in] septic_data%isep_opt(:)
    !!     Septic system operation flag (1=active,2=failing,0=not operated)
    !! @param[in] septic_data%plqm
    !!     plaque in biozone (units: kg/ha)
    !! @param[in] septic_data%rbiom(:)
    !!     daily change in biomass of live bacteria (units: kg/ha)
    !! @param[in] rplqm
    !!     daily change in plaque (units: kg/ha)
    !! @param[in] septic_data%sepday
    !!     percolation from soil layer (units: mm H2O)
    !! @param[in] soil_data%sol_bd(:,:)
    !!     bulk density of the soil (units: Mg/m**3)
    !! @param[in] soil_data%sol_fc(:,:)
    !!     amount of water available to plants in soil layer at field capacity (fc -
    !!     wp),Index:(layer,HRU) (units: mm H2O)
    !! @param[in] nitrogen_data%sol_fon(:,:)
    !!     amount of nitrogen stored in the fresh organic (residue) pool (units: kg N/ha)
    !! @param[in] phosphorus_data%sol_fop(:,:)
    !!     amount of phosphorus stored in the fresh organic (residue) pool (units: kg P/ha)
    !! @param[in] soil_data%sol_k(:,:)
    !!     saturated hydraulic conductivity of soil layer. Index:(layer,HRU) (units: mm/hr)
    !! @param[in] nitrogen_data%sol_nh3(:,:)
    !!     amount of nitrogen stored in the ammonium pool in soil layer (units: kg N/ha)
    !! @param[in] soil_data%sol_nly(:)
    !!     number of soil layers
    !! @param[in] nitrogen_data%sol_no3(:,:)
    !!     amount of nitrogen stored in the nitrate pool in soil layer (units: kg N/ha)
    !! @param[in] nitrogen_data%sol_orgn(:,:)
    !!     amount of nitrogen stored in the stable organic N pool (units: kg N/ha)
    !! @param[in] phosphorus_data%sol_orgp(:,:)
    !!     amount of phosphorus stored in the organic P pool (units: kg P/ha)
    !! @param[in] soil_data%sol_por(:,:)
    !!     total porosity of soil layer expressed as a fraction of the total volume,
    !!     Index:(layer,HRU)
    !! @param[in] phosphorus_data%sol_solp(:,:)
    !!     amount of phosohorus stored in solution (units: kg P/ha)
    !! @param[in] water_state_data%sol_st(:,:)
    !!     amount of water stored in the soil layer on any given day (less wp water) (units: mm H2O)
    !! @param[in] soil_data%sol_ul(:,:)
    !!     amount of water held in the soil layer at saturation (sat - wp water) (units: mm H2O)
    !! @param[in] soil_data%sol_up(:,:)
    !!     water content of soil at -0.033 MPa (field capacity) (units: mm H2O/mm soil)
    !! @param[in] soil_data%sol_z(:,:)
    !!     depth to bottom of soil layer,Index:(layer,HRU) (units: mm)
    !! @param[in] septic_data%sptqs(:)
    !!     Flow rate of the septic tank effluent |per capita (units: m3/d/cap)
    !! @param[in] septic_data%sptbodconcs(:)
    !!     Biological Oxygen Demand of the septic |tank effluent (units: mg/l)
    !! @param[in] septic_data%spttssconcs(:)
    !!     Concentration of total suspended solid in the |septic tank effluent (units: mg/l)
    !! @param[in] septic_data%spttnconcs(:)
    !!     Concentration of total nitrogen |in the septic tank effluent (units: mg/l)
    !! @param[in] septic_data%sptnh4concs(:)
    !!     Concentration of total phosphorus |of the septic tank effluent (units: mg/l)
    !! @param[in] septic_data%sptno3concs(:)
    !!     Concentration of nitrate |in the septic tank effluent (units: mg/l)
    !! @param[in] septic_data%sptno2concs(:)
    !!     Concentration of nitrite |in the septic tank effluent (units: mg/l)
    !! @param[in] septic_data%sptorgnconcs(:)
    !!     Concentration of organic nitrogen in |the septic tank effluent (units: mg/l)
    !! @param[in] septic_data%spttpconcs(:)
    !!     Concentration of total phosphorus in |the septic tank effluent (units: mg/l)
    !! @param[in] septic_data%sptminps(:)
    !!     Concentration of mineral phosphorus in |the septic tank effluent (units: mg/l)
    !! @param[in] septic_data%sptorgps(:)
    !!     concentration of organic phosphorus in the |septic tank effluent (units: mg/l)
    !! @param[in] septic_data%sptfcolis(:)
    !!     concentration of the facel caliform in the |septic tank effluent (units: cfu/100ml)
    !! @par Local definitions
    !! - bod_rt: BOD reaction rate (units: 1/day)
    !! - bz_lyr: soil layer where biozone exists
    !! - bz_vol: volume of biozone (units: m^3)
    !! - dentr_rt: denitrification reaction rate (units: 1/day)
    !! - fcoli_rt: fecal coliform reaction rate (units: 1/day)
    !! - isp: type of septic system for current hru
    !! - ntr_rt: nitrification reaction rate (units: 1/day)
    !! - rbod: daily change in bod concentration (units: mg/l)
    !! - rdenit: denitrification during the day (units: kg/ha)
    !! - rfcoli: daily change in fecal coliform (units: cfu/100ml)
    !! - rmort: daily mortality of bacteria (units: kg/ha)
    !! - rnit: nitrification during the day (units: kg/ha)
    !! - rrsp: daily resparation of bacteria (units: kg/ha)
    !! - rslg: daily slough-off bacteria (units: kg/ha)
    !! - rtof: weighting factor used to partition the organic N & P concentration of septic effluent
    !! - rtof: between the fresh organic and the stable organic pools
    !!

    ! Coded by J.Jeong and C.Santhi. BRC, Temple TX
    ! Septic algorithm adapted from Siegrist et al., 2005

    implicit none

    ! Local variables
    integer(int64) :: bz_lyr, isp, j, nly
    real(real64) :: bz_vol, rtrate, bodconc, qin, qout, qmm, qvol, pormm, rplqm
    real(real64) :: ntr_rt, dentr_rt, bod_rt, fcoli_rt, rtof, xx, bodi, bode
    real(real64) :: rnit, rdenit, rbio, rmort, rrsp, rslg, rbod, rfcoli
    real(real64) :: nh3_begin, nh3_end, nh3_inflw_ste, no3_begin, no3_end
    real(real64) :: no3_inflow_ste, bio_steintobz, bio_outbz, bza, qi, nperc
    real(real64) :: hvol, solpconc, solpsorb, qlyr, qsrf
    real(real64) :: n2, n3, n5, n6, n7, n8, p2, p3, p4
    real(real64) :: solp_begin, solp_end, svolp, totalp, ctmp, plch

    j = indices_data%ihru
    nly = soil_data%sol_nly(j)
    isp = septic_data%isep_typ(j)  ! J.Jeong 3/09/09
    bz_lyr = septic_data%i_sep(j)
    bza = topology_data%hru_ha(j)
    bz_vol = septic_data%bz_thk(j) * bza * 10.  ! M^3
    qlyr = septic_data%qstemm(j)
    qsrf = 0

    ! Temperature correctioin factor for bacteria growth/dieoff (Eppley, 1972)
    ctmp = bacteria_data%thbact ** (soil_data%sol_tmp(bz_lyr, j) - 20.)

    ! Initial water volume
    qi = (water_state_data%sol_st(bz_lyr, j)+soil_data%sol_prk(bz_lyr-1, j)+septic_data%qstemm(j)) * bza * 10.  ! M3
    ! STE volume
    qin = septic_data%qstemm(j) * bza * 10.  ! M^3
    ! Leaching to sub layer
    qout = septic_data%bz_perc(j) * bza * 10.  ! M3/d
    ! Final volume
    hvol = water_state_data%sol_st(bz_lyr, j) * bza * 10.
    rtof = 0.5

    xx = qin / topology_data%hru_ha(j) / 1000.

    ! Failing system: STE saturates upper soil layers
    if (septic_data%isep_opt(j)==2) then

      ! Increment the number of failing days
      if (septic_data%sep_tsincefail(j)>0) septic_data%sep_tsincefail(j) = septic_data%sep_tsincefail(j) + 1

      ! Convert the failing system into an active system if duration of failing ends
      if (septic_data%sep_tsincefail(j) >= septic_data%isep_tfail(j)) then
        septic_data%isep_opt(j) = 1
        soil_data%sol_ul(bz_lyr, j)=septic_data%bz_thk(j)*(soil_data%sol_por(bz_lyr, j)-soil_data%sol_wp(bz_lyr, j))
        soil_data%sol_fc(bz_lyr, j)=septic_data%bz_thk(j)*(soil_data%sol_up(bz_lyr, j)-soil_data%sol_wp(bz_lyr, j))
        nitrogen_data%sol_nh3(bz_lyr, j) = 0
        nitrogen_data%sol_no3(bz_lyr, j) = 0
        nitrogen_data%sol_orgn(bz_lyr, j) = 0
        phosphorus_data%sol_orgp(bz_lyr, j) = 0
        phosphorus_data%sol_fop(bz_lyr, j) = 0
        phosphorus_data%sol_solp(bz_lyr, j) = 0
        phosphorus_data%sol_actp(bz_lyr, j) = 0
        septic_data%biom(j) = 0
        septic_data%plqm(j) = 0
        septic_data%bio_bod(j) = 0
        bacteria_data%fcoli(j) = 0
        septic_data%sep_tsincefail(j) = 0
      end if

      return
    end if

    ! Active system

    bodi = septic_data%bio_bod(j) * bza / qi * 1000.  ! Mg/l

    ! Field capacity in the biozone Eq. 4-6  !
    soil_data%sol_fc(bz_lyr, j) = soil_data%sol_fc(bz_lyr, j) + septic_data%coeff_fc1(j) * &
      (soil_data%sol_ul(bz_lyr, j) - soil_data%sol_fc(bz_lyr, j)) ** septic_data%coeff_fc2(j) &
      * septic_data%rbiom(j) / (septic_data%bio_bd(j) * 10)

    ! Saturated water content in the biozone - Eq. 4-7
    ! Mm = mm - kg/ha / (kg/m^3 * 10)
    soil_data%sol_ul(bz_lyr, j)=soil_data%sol_por(bz_lyr, j)*septic_data%bz_thk(j)-septic_data%plqm(j) &
      /(septic_data%bio_bd(j)*10.)

    if (soil_data%sol_ul(bz_lyr, j).le.soil_data%sol_fc(bz_lyr, j)) then
      soil_data%sol_ul(bz_lyr, j) = soil_data%sol_fc(bz_lyr, j)
      septic_data%isep_opt(j) = 2
      septic_data%failyr(j) = control_data%iida/365. + indices_data%curyr - 1
    end if

    ! Respiration rate(kg/ha)  Eq. 4-2
    rrsp = ctmp * septic_data%coeff_rsp(j) * septic_data%biom(j)

    ! Mortality rate(kg/ha) Eq. 4-3
    rmort = ctmp * septic_data%coeff_mrt(j) * septic_data%biom(j)

    ! Slough-off rate(kg/ha)
    rslg = septic_data%coeff_slg1(j) * septic_data%bz_perc(j) ** septic_data%coeff_slg2(j) * septic_data%biom(j)

    ! Build up of plqm(kg/ha) Eq.4-5
    ! Kg/ha (perday) = kg/ha + dimensionless * m^3/d * mg/l / (1000*ha)
    rplqm = (rmort - rslg) + septic_data%coeff_plq(j) * qin * &
      septic_data%spttssconcs(isp) / (1000. * bza)
    rplqm = max(0., rplqm)

    ! Add build up to plqm  ! kg/ha = kg/ha + kg/ha
    septic_data%plqm(j) = septic_data%plqm(j) + rplqm

    nh3_inflw_ste = xx * septic_data%sptnh4concs(isp)
    no3_inflow_ste = xx * (septic_data%sptno3concs(isp) + septic_data%sptno2concs(isp))
    nh3_begin = nitrogen_data%sol_nh3(bz_lyr, j)
    no3_begin = nitrogen_data%sol_no3(bz_lyr, j)
    solp_begin = phosphorus_data%sol_solp(bz_lyr, j)

    ! Add STE f.coli concentration by volumetric averaging
    xx = 10.* water_state_data%sol_st(bz_lyr, j) * bza / (qin &
      + 10.* water_state_data%sol_st(bz_lyr, j) * bza)
    bacteria_data%fcoli(j) = bacteria_data%fcoli(j) * xx + septic_data%sptfcolis(isp) * (1.- xx)  ! J.Jeong 3/09/09

    ! Nutrients reaction rate (Equation 4-13)
    rtrate =  septic_data%biom(j) * bza / (bz_vol * soil_data%sol_por(bz_lyr, j))

    ! BOD (kg/ha) 4-14 !
    bod_rt = max(0., septic_data%coeff_bod_dc(j) * rtrate)  ! Bod
    if (bod_rt>4) bod_rt=4
    rbod = bodi * (1.- exp(-bod_rt))
    bode = bodi - rbod  ! Mg/l
    septic_data%bio_bod(j) = bode * (water_state_data%sol_st(bz_lyr, j)*10)/1000.  ! Kg/ha

    ! Fecal coliform(cfu/100ml) Eq 4-14, J.Jeong 3/09/09
    fcoli_rt = max(0., septic_data%coeff_fecal(j) * rtrate)  ! Fecal coliform
    rfcoli = bacteria_data%fcoli(j) * (1.- exp(-fcoli_rt))
    bacteria_data%fcoli(j) = bacteria_data%fcoli(j) - rfcoli

    ! Change in nh3 & no3 in soil pools due to nitrification(kg/ha) Eq.4-13, 4-14
    ntr_rt = max(0., septic_data%coeff_nitr(j) * rtrate)  ! Nitrification
    rnit = nitrogen_data%sol_nh3(bz_lyr, j) * (1. - exp(-ntr_rt))  ! J.Jeong 4/03/09
    nitrogen_data%sol_nh3(bz_lyr, j) = nitrogen_data%sol_nh3(bz_lyr, j) - rnit  ! J.Jeong 3/09/09
    nitrogen_data%sol_no3(bz_lyr, j) = nitrogen_data%sol_no3(bz_lyr, j) + rnit  ! J.Jeong 3/09/09

    ! Ammonium percolation
    nperc = 0.2 * qout / qi * nitrogen_data%sol_nh3(bz_lyr, j)
    nperc = min(nperc, 0.5*nitrogen_data%sol_nh3(bz_lyr, j))
    nitrogen_data%sol_nh3(bz_lyr, j) = nitrogen_data%sol_nh3(bz_lyr, j) - nperc
    nitrogen_data%sol_nh3(bz_lyr+1, j) = nitrogen_data%sol_nh3(bz_lyr+1, j) + nperc

    ! Denitrification,(kg/ha) Eq 4-14
    dentr_rt = max(0., septic_data%coeff_denitr(j) * rtrate)  ! Denitrification
    rdenit = nitrogen_data%sol_no3(bz_lyr, j) * (1. - exp(-dentr_rt))  ! J.Jeong 3/09/09
    nitrogen_data%sol_no3(bz_lyr, j) = nitrogen_data%sol_no3(bz_lyr, j) - rdenit  ! J.Jeong 3/09/09

    ! Soil volume for sorption: soil thickness below biozone
    svolp = (soil_data%sol_z(nly, j) - septic_data%bz_z(j)) * bza * 10.*(1-soil_data%sol_por(bz_lyr, j))  ! M3,

    ! Max adsorption amnt: linear isotherm, McCray 2005
    solpconc = phosphorus_data%sol_solp(bz_lyr, j) * bza / qi * 1000.  ! Mg/l
    solpsorb = min(septic_data%coeff_pdistrb(j) * solpconc, septic_data%coeff_psorpmax(j))  ! MgP/kgSoil
    solpsorb = 1.6 * 1.e-3 * solpsorb * svolp  ! KgP sorption potential

    ! Check if max. P sorption is reached
    if (phosphorus_data%sol_solp(bz_lyr, j)*bza<solpsorb) then
      totalp = phosphorus_data%sol_solp(bz_lyr, j)+phosphorus_data%sol_actp(bz_lyr, j)  ! Kg/ha
      totalp = totalp * bza *1e3 / (1.6 * svolp)  ! MgP/kg Soil
      solp_end = septic_data%coeff_solpslp(j) * totalp  + septic_data%coeff_solpintc(j)  ! MgP/kgSoil; Bond et al. (2006)
      solp_end = 1.6 * 1.e-3 * solp_end * svolp / bza  ! Kg/ha
      if (solp_end>phosphorus_data%sol_solp(bz_lyr, j)) then
        solp_end = phosphorus_data%sol_solp(bz_lyr, j)
      end if
      phosphorus_data%sol_actp(bz_lyr, j)=phosphorus_data%sol_actp(bz_lyr, j)+phosphorus_data%sol_solp(bz_lyr, j)-solp_end
      phosphorus_data%sol_solp(bz_lyr, j) = solp_end
    end if

    solpconc = phosphorus_data%sol_solp(bz_lyr, j) * bza / qi * 1000.  ! Mg/l
    plch = solpconc * qout / bza * 1.e-3  ! Kg/ha
    phosphorus_data%sol_solp(bz_lyr, j) = phosphorus_data%sol_solp(bz_lyr, j) - plch  ! Kg/ha
    phosphorus_data%sol_solp(bz_lyr+1, j) = phosphorus_data%sol_solp(bz_lyr+1, j) + plch  ! Kg/ha
    nh3_end = nitrogen_data%sol_nh3(bz_lyr, j)
    no3_end = nitrogen_data%sol_no3(bz_lyr, j)
    solp_end = phosphorus_data%sol_solp(bz_lyr, j)

    ! Daily change in live bacteria biomass(kg/ha) Eq. 4-1
    ! Kg/ha = m^3 * mg/L/(1000.*ha)6
    septic_data%rbiom(j) = ctmp * septic_data%coeff_bod_conv(j)*(qin*septic_data%sptbodconcs(isp)-qout &
      * bode) / (1000. * bza) - (rrsp + rmort + rslg)
    septic_data%rbiom(j) = max(1.e-06, septic_data%rbiom(j))

    ! Total live biomass in biozone(kg/ha)
    septic_data%biom(j) = septic_data%biom(j) + septic_data%rbiom(j)

    ! Summary calculations
    if (indices_data%curyr > control_data%nyskip) then
      nitrogen_data%wshd_nitn = nitrogen_data%wshd_nitn + rnit * topology_data%hru_dafr(j)
      nitrogen_data%wshd_dnit = nitrogen_data%wshd_dnit + rdenit * topology_data%hru_dafr(j)
      nitrogen_data%wdntl = nitrogen_data%wdntl + rdenit
    end if

    ! Print out time seriese results. header is in "readfile.f"
    if (indices_data%curyr>control_data%nyskip) then
      n2=nh3_begin
      n3=nh3_end
      n5=no3_begin
      n6=no3_end  ! *bza/hvol*1000
      n7=rnit
      n8=rdenit
      p2=solp_begin
      p3=solp_end
      p4 = solpconc

      write(173, 1000) indices_data%ihru, control_data%iyr, control_data%iida, weather_data%precipday, septic_data%bz_perc(j), soil_data%sol_ul(bz_lyr, j), &
        water_state_data%sol_st(bz_lyr, j), soil_data%sol_fc(bz_lyr, j), n2, n3, n5, n6, &
        n7, n8, p2, p3, p4
    end if

    ! Output.std variables added 03/01/2011 jga
    septic_data%wshd_sepno3 = septic_data%wshd_sepno3 + xx * (septic_data%sptno3concs(isp) + &
      septic_data%sptno2concs(isp)) * topology_data%hru_dafr(j)
    septic_data%wshd_sepnh3 = septic_data%wshd_sepnh3 + xx * septic_data%sptnh4concs(isp) * topology_data%hru_dafr(j)
    septic_data%wshd_seporgn = septic_data%wshd_seporgn + xx * septic_data%sptorgnconcs(isp) * &
      rtof * topology_data%hru_dafr(j)
    septic_data%wshd_sepfon = septic_data%wshd_sepfon + xx * septic_data%sptorgnconcs(isp)* &
      (1.-rtof) * topology_data%hru_dafr(j)
    septic_data%wshd_seporgp = septic_data%wshd_seporgp + xx * septic_data%sptorgps(isp) * &
      rtof * topology_data%hru_dafr(j)
    septic_data%wshd_sepfop = septic_data%wshd_sepfop + xx * septic_data%sptorgps(isp) * &
      (1.-rtof) * topology_data%hru_dafr(j)
    septic_data%wshd_sepsolp = septic_data%wshd_sepsolp + xx * septic_data%sptminps(isp) * topology_data%hru_dafr(j)
    septic_data%wshd_sepbod = septic_data%wshd_sepbod + xx * septic_data%sptbodconcs(isp) * topology_data%hru_dafr(j)
    septic_data%wshd_sepmm = septic_data%wshd_sepmm + septic_data%qstemm(j) * topology_data%hru_dafr(j)
    ! Output.std variables added 03/01/2011 jga

    1000 format(3i5, 50es15.4)
    return
  end subroutine biozone
end module swat_biozone_kernel
