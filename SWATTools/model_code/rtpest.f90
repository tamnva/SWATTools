module swat_rtpest_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: hydrology_data, pesticide_data, sediment_data, topology_data
  implicit none
  private
  public :: rtpest
contains

  subroutine rtpest

    !> @brief this subroutine computes the daily stream pesticide balance
    !!
    !! @details
    !! (soluble and sorbed)
    !! @param[in] sediment_data%ch_l2(:)
    !!     length of main channel (units: km)
    !! @param[in] hydrology_data%ch_w(2,:)
    !!     average width of main channel (units: m)
    !! @param[in] pesticide_data%chpst_conc(:)
    !!     initial pesticide concentration in reach (units: mg/(m**3))
    !! @param[in] pesticide_data%chpst_koc(:)
    !!     pesticide partition coefficient between water and sediment in reach (units: m**3/g)
    !! @param[in] pesticide_data%chpst_mix(:)
    !!     mixing velocity (diffusion/dispersion) for pesticide in reach (units: m/day)
    !! @param[in] pesticide_data%chpst_rea(:)
    !!     pesticide reaction coefficient in reach (units: 1/day)
    !! @param[in] pesticide_data%chpst_rsp(:)
    !!     resuspension velocity in reach for pesticide sorbed to sediment (units: m/day)
    !! @param[in] pesticide_data%chpst_stl(:)
    !!     settling velocity in reach for pesticide sorbed to sediment (units: m/day)
    !! @param[in] pesticide_data%chpst_vol(:)
    !!     pesticide volatilization coefficient in reach (units: m/day)
    !! @param[in] pesticide_data%drift(:)
    !!     amount of pesticide drifting onto main channel in subbasin (units: kg)
    !! @param[in] topology_data%hru_sub(:)
    !!     subbasin number where reach is located
    !! @param[in] topology_data%inum1
    !!     reach number
    !! @param[in] topology_data%inum2
    !!     inflow hydrograph storage location number
    !! @param[in] hydrology_data%rchdep
    !!     depth of flow on day (units: m)
    !! @param[in] hydrology_data%rchwtr
    !!     water stored in reach at beginning of day (units: m^3 H2O)
    !! @param[in] hydrology_data%rnum1
    !!     fraction of overland flow
    !! @param[in] hydrology_data%rtwtr
    !!     water leaving reach on day (units: m^3 H2O)
    !! @param[in] pesticide_data%sedpst_act(:)
    !!     depth of active sediment layer in reach for pesticide (units: m)
    !! @param[in] pesticide_data%sedpst_bry(:)
    !!     pesticide burial velocity in river bed sediment (units: m/day)
    !! @param[in] pesticide_data%sedpst_conc(:)
    !!     inital pesticide concentration in river bed sediment (units: mg/(m**3))
    !! @param[in] pesticide_data%sedpst_rea(:)
    !!     pesticide reaction coefficient in river bed sediment (units: 1/day)
    !! @param[in] hydrology_data%varoute(11,:)
    !!     pesticide in solution (units: mg pst)
    !! @param[in] hydrology_data%varoute(12,:)
    !!     pesticide sorbed to sediment (units: mg pst)
    !! @param[out] pesticide_data%bury
    !!     loss of pesticide from active sediment layer by burial (units: mg pst)
    !! @param[out] pesticide_data%difus
    !!     diffusion of pesticide from sediment to reach (units: mg pst)
    !! @param[out] pesticide_data%reactb
    !!     amount of pesticide in sediment that is lost through reactions (units: mg pst)
    !! @param[out] pesticide_data%reactw
    !!     amount of pesticide in reach that is lost through reactions (units: mg pst)
    !! @param[out] pesticide_data%resuspst
    !!     amount of pesticide moving from sediment to reach due to resuspension (units: mg pst)
    !! @param[out] pesticide_data%setlpst
    !!     amount of pesticide moving from water to sediment due to settling (units: mg pst)
    !! @param[out] pesticide_data%solpesto
    !!     soluble pesticide concentration in outflow on day (units: mg pst/m^3)
    !! @param[out] pesticide_data%sorpesto
    !!     sorbed pesticide concentration in outflow on day (units: mg pst/m^3)
    !! @param[out] pesticide_data%volatpst
    !!     amount of pesticide in reach lost by volatilization (units: mg pst)
    !! @par Local definitions
    !! - bedvol: volume of river bed sediment (units: m^3)
    !! - chpstmass: mass of pesticide in reach (units: mg pst)
    !! - depth: depth of water in reach fd2 | (units: m)
    !! - frsol: fraction of pesticide in reach that is soluble
    !! - frsrb: fraction of pesticide in reach that is sorbed
    !! - jrch: reach number
    !! - pstin: total pesticide transported into reach during time step (units: mg pst)
    !! - sedcon: sediment concentration (units: g/m^3)
    !! - sedpstmass: mass of pesticide in bed sediment (units: mg pst)
    !! - solpstin: soluble pesticide entering reach during time step (units: mg pst)
    !! - sorpstin: sorbed pesticide entering reach during time step (units: mg pst)
    !! - tday: flow duration (units: days)
    !! - wtrin: volume of water entering reach during time step (units: m^3 H2O)
    !! @par Called routines
    !! - Intrinsic: abs
    !!


    ! Local variables
    integer(int64) :: jrch
    real(real64) :: solpstin, sorpstin, pstin, depth, chpstmass, frsol, frsrb
    real(real64) :: sedpstmass, bedvol, fd2, wtrin, solmax, sedcon, tday

    jrch = topology_data%inum1

    ! Initialize depth of water for pesticide calculations
    depth = 0.
    if (hydrology_data%rchdep < 0.1) then
      depth = .1
    else
      depth = hydrology_data%rchdep
    end if

    ! Calculate volume of active river bed sediment layer
    bedvol = 0.
    bedvol = hydrology_data%ch_w(2, jrch) * sediment_data%ch_l2(jrch) * 1000. * pesticide_data%sedpst_act(jrch)

    ! Calculate volume of water entering reach
    wtrin = 0.
    wtrin = hydrology_data%varoute(2, topology_data%inum2) * (1. - hydrology_data%rnum1)

    ! Pesticide transported into reach during day
    solpstin = 0.
    sorpstin = 0.
    pstin = 0.
    solpstin = hydrology_data%varoute(11, topology_data%inum2) * (1. - hydrology_data%rnum1)
    sorpstin = hydrology_data%varoute(12, topology_data%inum2) * (1. - hydrology_data%rnum1)
    pstin = solpstin + sorpstin

    ! Add pesticide drifting from HRUs in subbasin to reach

    ! Calculate mass of pesticide in reach
    chpstmass = 0.
    chpstmass = pstin + pesticide_data%chpst_conc(jrch) * hydrology_data%rchwtr

    ! Calculate mass of pesticide in bed sediment
    sedpstmass = 0.
    sedpstmass = pesticide_data%sedpst_conc(jrch) * bedvol

    if (chpstmass + sedpstmass < 1.e-6) then
      pesticide_data%chpst_conc(jrch) = 0.
      pesticide_data%sedpst_conc(jrch) = 0.
    end if
    if (chpstmass + sedpstmass < 1.e-6) return

    ! In-stream processes
    if (hydrology_data%rtwtr / 86400. > 0.002) then
      ! Calculated sediment concentration
      sedcon = sediment_data%sedrch / hydrology_data%rtwtr * 1.e6

      ! Calculate fraction of soluble and sorbed pesticide
      frsol = 0.
      frsrb = 0.
      if (solpstin + sorpstin > 1.e-6) then
        if (pesticide_data%chpst_koc(jrch) > 0.) then
          frsol = 1. / (1. + pesticide_data%chpst_koc(jrch)* sedcon)
        else
          frsol = solpstin / (solpstin + sorpstin)
        end if
        frsrb = 1. - frsol
      else
        ! Drifting pesticide is only pesticide entering
        ! And none is sorbed
        frsol = 1.
        frsrb = 0.
      end if

      ! ASSUME POR=0.5; DENSITY=2.6E6; KD2=KD1
      fd2 = 1. / (.5 + pesticide_data%chpst_koc(jrch))

      ! Calculate flow duration
      tday = hydrology_data%rttime / 24.0
      if (tday > 1.0) tday = 1.0
      tday = 1.0

      ! Calculate amount of pesticide that undergoes chemical or
      ! Biological degradation on day in reach
      ! MFW, 3/12/12: modify decay to be 1st order
      ! Pesticide_data%reactw = chpst_rea(jrch) * chpstmass * tday
      pesticide_data%reactw = chpstmass - (chpstmass * exp(-1. * pesticide_data%chpst_rea(jrch) &
        * tday))
      chpstmass = chpstmass - pesticide_data%reactw

      ! Calculate amount of pesticide that volatilizes from reach
      pesticide_data%volatpst = pesticide_data%chpst_vol(jrch) * frsol * chpstmass * tday / depth
      if (pesticide_data%volatpst > frsol * chpstmass) then
        pesticide_data%volatpst = frsol * chpstmass
        chpstmass = chpstmass - pesticide_data%volatpst
      else
        chpstmass = chpstmass - pesticide_data%volatpst
      end if

      ! Calculate amount of pesticide removed from reach by
      ! Settling
      pesticide_data%setlpst = pesticide_data%chpst_stl(jrch) * frsrb * chpstmass * tday / depth
      if (pesticide_data%setlpst >  frsrb * chpstmass) then
        pesticide_data%setlpst = frsrb * chpstmass
        chpstmass = chpstmass - pesticide_data%setlpst
      else
        chpstmass = chpstmass - pesticide_data%setlpst
      end if
      sedpstmass = sedpstmass + pesticide_data%setlpst

      ! Calculate resuspension of pesticide in reach
      pesticide_data%resuspst = pesticide_data%chpst_rsp(jrch) * sedpstmass * tday / depth
      if (pesticide_data%resuspst > sedpstmass) then
        pesticide_data%resuspst = sedpstmass
        sedpstmass = 0.
      else
        sedpstmass = sedpstmass - pesticide_data%resuspst
      end if
      chpstmass = chpstmass + pesticide_data%resuspst

      ! Calculate diffusion of pesticide between reach and sediment
      pesticide_data%difus = pesticide_data%chpst_mix(jrch) * (fd2 * sedpstmass - frsol * &
        chpstmass) * tday / depth
      if (pesticide_data%difus > 0.) then
        if (pesticide_data%difus > sedpstmass) then
          pesticide_data%difus = sedpstmass
          sedpstmass = 0.
        else
          sedpstmass = sedpstmass - abs(pesticide_data%difus)
        end if
        chpstmass = chpstmass + abs(pesticide_data%difus)
      else
        if (abs(pesticide_data%difus) > chpstmass) then
          pesticide_data%difus = -chpstmass
          chpstmass = 0.
        else
          chpstmass = chpstmass - abs(pesticide_data%difus)
        end if
        sedpstmass = sedpstmass + abs(pesticide_data%difus)
      end if

      ! Calculate removal of pesticide from active sediment layer
      ! By burial
      pesticide_data%bury = pesticide_data%sedpst_bry(jrch) * sedpstmass / pesticide_data%sedpst_act(jrch)
      if (pesticide_data%bury > sedpstmass) then
        pesticide_data%bury = sedpstmass
        sedpstmass = 0.
      else
        sedpstmass = sedpstmass - pesticide_data%bury
      end if

      ! Verify that water concentration is at or below solubility
      solmax = pesticide_data%pest_sol * (hydrology_data%rchwtr + wtrin)
      if (solmax < chpstmass * frsol) then
        sedpstmass = sedpstmass + (chpstmass * frsol - solmax)
        chpstmass = chpstmass - (chpstmass * frsol - solmax)
      end if

    else
      ! Insignificant flow
      sedpstmass = sedpstmass + chpstmass
      chpstmass = 0.
    end if

    ! Sediment processes
    ! Calculate loss of pesticide from bed sediments by reaction
    pesticide_data%reactb = pesticide_data%sedpst_rea(jrch) * sedpstmass
    if (pesticide_data%reactb > sedpstmass) then
      pesticide_data%reactb = sedpstmass
      sedpstmass = 0.
    else
      sedpstmass = sedpstmass - pesticide_data%reactb
    end if

    ! Calculate pesticide concentrations at end of day
    pesticide_data%chpst_conc(jrch) = 0.
    pesticide_data%sedpst_conc(jrch) = 0.
    if (hydrology_data%rchwtr + wtrin > 1.e-6) then
      pesticide_data%chpst_conc(jrch) = chpstmass / (hydrology_data%rchwtr + wtrin)
    else
      sedpstmass = sedpstmass + chpstmass
    end if
    pesticide_data%sedpst_conc(jrch) = sedpstmass / bedvol

    ! Calculate amount of pesticide transported out of reach
    if (hydrology_data%rtwtr / 86400. > 0.002) then  ! Claire, corrected to match line 151
      pesticide_data%solpesto = pesticide_data%chpst_conc(jrch) * frsol
      pesticide_data%sorpesto = pesticide_data%chpst_conc(jrch) * frsrb
    else
      pesticide_data%solpesto = 0.
      pesticide_data%sorpesto = 0.
    end if

    return
  end subroutine rtpest
end module swat_rtpest_kernel
