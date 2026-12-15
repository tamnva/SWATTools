module swat_bacteria_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_theta_kernel, only: theta
  use parm, only: bacteria_data, control_data, indices_data, sediment_data, soil_data, topology_data, &
    & water_flux_data, weather_data
  implicit none
  private
  public :: bacteria
contains

  subroutine bacteria

    !> @brief This subroutine calculates bacteria growth, transport with runoff and Loss due to percolation into soil
    !!
    !! @details
    !! bactmn |
    !! bacteria_data%bactmx |
    !! @param[in] bacteria_data%bactkdq
    !!     Bacteria partition coefficient. Partition coefficient for bacteria between soluble and
    !!     sorbed phase in surface runoff.
    !! @param[in,out] bacteria_data%bactlp_plt(:)
    !!     less persistent bacteria on foliage (units: # cfu/m^2)
    !! @param[in,out] bacteria_data%bactlpq(:)
    !!     less persistent bacteria in soil solution (units: # cfu/m^2)
    !! @param[in,out] bacteria_data%bactlps(:)
    !!     less persistent bacteria attached to soil particles (units: # cfu/m^2)
    !! @param[in] bacteria_data%bactminlp
    !!     Threshold detection level for less persistent bacteria when bacteria levels drop to this
    !!     amount the model considers bacteria in the soil to be insignificant and sets the levesl
    !!     to zero (units: # cfu/m^2)
    !! @param[in] bacteria_data%bactminp
    !!     Threshold detection level for persistent bacteria when bacteria levels drop to this
    !!     amount the model considers bacterial in the soil to be insignificant and sets the levels
    !!     to zero (units: # cfu/m^2)
    !! @param[in] bacteria_data%bactmx
    !!     bacteria percolation coefficient Ratio of solution bacteria in surface layer to solution
    !!     bacteria in percolate
    !! @param[in,out] bacteria_data%bactp_plt(:)
    !!     persistent bacteria on foliage (units: # cfu/m^2)
    !! @param[in,out] bacteria_data%bactpq(:)
    !!     persistent bacteria in soil solution (units: # cfu/m^2)
    !! @param[in,out] bacteria_data%bactps(:)
    !!     persistent bacteria attached to soil particles (units: # cfu/m^2)
    !! @param[in] indices_data%curyr
    !!     current year of simulation
    !! @param[in] sediment_data%enratio
    !!     enrichment ratio calculated for current day in HRU
    !! @param[in] conservation_data%filterw(:)
    !!     filter strip width for bacteria transport (units: m)
    !! @param[in] topology_data%hru_dafr(:)
    !!     fraction of watershed area in HRU
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] control_data%nyskip
    !!     number of years to skip output summarization and printing
    !! @param[in] weather_data%precipday
    !!     precipitation for the day in HRU (units: mm H2O)
    !! @param[in,out] bacteria_data%sbactlchlp
    !!     average annual number of less persistent bacteria lost from soil surface layer by
    !!     percolation (units: # cfu/m^2)
    !! @param[in,out] bacteria_data%sbactlchp
    !!     average annual number of persistent bacteria lost from soil surface layer by percolation
    !!     (units: # cfu/m^2)
    !! @param[in,out] bacteria_data%sdiegrolpq
    !!     average annual change in the number of less persistent bacteria colonies in soil solution
    !!     in watershed (units: # cfu/m^2)
    !! @param[in,out] bacteria_data%sdiegrolps
    !!     average annual change in the number of less persistent bacteria colonies on soil
    !!     particles in watershed (units: # cfu/m^2)
    !! @param[in,out] bacteria_data%sdiegropq
    !!     average annual change in the number of persistent bacteria colonies in soil solution in
    !!     watershed (units: # cfu/m^2)
    !! @param[in,out] bacteria_data%sdiegrops
    !!     average annual change in the number of persistent bacteria colonies on soil particles in
    !!     watershed (units: # cfu/m^2)
    !! @param[in] sediment_data%sedyld(:)
    !!     daily soil loss caused by water erosion (units: metric tons)
    !! @param[in] soil_data%sol_bd(:,:)
    !!     bulk density of the soil (units: Mg/m**3)
    !! @param[in] soil_data%sol_z(:,:)
    !!     depth to bottom of soil layer (units: mm)
    !! @param[in] water_flux_data%surfq(:)
    !!     surface runoff generated on day in HRU (units: mm H2O)
    !! @param[in] bacteria_data%thbact
    !!     temperature adjustment factor for bacteria die-off/growth
    !! @param[in] weather_data%tmpav(:)
    !!     average air temperature on current day in HRU (units: deg C)
    !! @param[in] bacteria_data%wlpq20
    !!     Overall rate change for less persistent bacteria in soil solution. (units: 1/day)
    !! @param[in] bacteria_data%wlps20
    !!     Overall rate change for less persistent bacteria adsorbed to soil particles. (units:
    !!     1/day)
    !! @param[in] bacteria_data%wof_lp
    !!     fraction of less persistent bacteria on foliage that is washed off by a rainfall event
    !! @param[in] bacteria_data%wof_p
    !!     fraction of persistent bacteria on foliage that is washed off by a rainfall event
    !! @param[in] bacteria_data%wp20lp_plt
    !!     Overall rate change for less persistent bacteria on foliage (units: 1/day)
    !! @param[in] bacteria_data%wp20p_plt
    !!     Overall rate change for persistent bacteria on foliage (units: 1/day)
    !! @param[in] bacteria_data%wpq20
    !!     Overall rate change for persistent bacteria in soil solution. (units: 1/day)
    !! @param[in] bacteria_data%wps20
    !!     Overall rate change for persistent bacteria adsorbed to soil particles. (units: 1/day)
    !! @param[out] bacteria_data%bactlchlp
    !!     less persistent bacteria removed from soil surface layer by percolation (units: #
    !!     cfu/m^2)
    !! @param[out] bacteria_data%bactlchp
    !!     persistent bacteria removed from soil surface layer by percolation (units: # cfu/m^2)
    !! @param[out] bacteria_data%bactrolp
    !!     less persistent bacteria transported to main channel with surface runoff (units: #
    !!     cfu/m^2)
    !! @param[out] bacteria_data%bactrop
    !!     persistent bacteria transported to main channel with surface runoff (units: # cfu/m^2)
    !! @param[out] bacteria_data%bactsedlp
    !!     less persistent bacteria transported with sediment in surface runoff (units: # cfu/m^2)
    !! @param[out] bacteria_data%bactsedp
    !!     persistent bacteria transported with sediment in surface runoff (units: # cfu/m^2)
    !! @par Local definitions
    !! - blpq: less persistent bacteria in soil solution at beginning of day (units: # cfu/m^2)
    !! - blps: less persistent bacteria attached to soil particles at beginning of day (units: #
    !! - blps: cfu/m^2)
    !! - bpq: persistent bacteria in soil solution at beginning of day (units: # cfu/m^2)
    !! - bps: persistent bacteria attached to soil particles at beginning of day cbact | (units: #
    !! - bps: cfu/m^2)
    !! - j: HRU number
    !! - wt1: conversion factor to convert kg/ha to g/t(ppm) xx |
    !! @par Called routines
    !! - Intrinsic: Exp, Min, Max
    !! - SWAT: Theta
    !!


    ! Local variables
    integer(int64) :: j
    real(real64) :: bpq, blpq, bps, blps, wt1, cbact, xx

    j = indices_data%ihru

    if (bacteria_data%bactlps(j) < 1.e-6) bacteria_data%bactlps(j) = 0.0
    if (bacteria_data%bactlpq(j) < 1.e-6) bacteria_data%bactlpq(j) = 0.0
    if (bacteria_data%bactpq(j) < 1.e-6) bacteria_data%bactpq(j) = 0.0
    if (bacteria_data%bactps(j) < 1.e-6) bacteria_data%bactps(j) = 0.0
    if (bacteria_data%bactp_plt(j) < 1.e-6) bacteria_data%bactp_plt(j) = 0.0

    ! Compute bacteria wash off
    if (weather_data%precipday >= 2.54) then
      xx = 0.
      xx = bacteria_data%wof_p * bacteria_data%bactp_plt(j)
      if (xx > bacteria_data%bactp_plt(j)) xx = bacteria_data%bactp_plt(j)
      bacteria_data%bactpq(j) = bacteria_data%bactpq(j) + xx
      bacteria_data%bactp_plt(j) = bacteria_data%bactp_plt(j) - xx
      xx = 0.
      xx = bacteria_data%wof_lp * bacteria_data%bactlp_plt(j)
      if (xx > bacteria_data%bactlp_plt(j)) xx = bacteria_data%bactlp_plt(j)
      bacteria_data%bactlpq(j) = bacteria_data%bactlpq(j) + xx
      bacteria_data%bactlp_plt(j) = bacteria_data%bactlp_plt(j) - xx
    end if

    ! Compute bacteria die-off and re-growth on foilage
    if (weather_data%tmpav(j) > 1.e-6) then
      bacteria_data%bactp_plt(j) = bacteria_data%bactp_plt(j) * exp(-theta(bacteria_data%wp20p_plt, bacteria_data%thbact, &
        weather_data%tmpav(j))) - bacteria_data%bactminp
      bacteria_data%bactp_plt(j) = max(0., bacteria_data%bactp_plt(j))
      if (bacteria_data%bactp_plt(j) < bacteria_data%bactminp) bacteria_data%bactp_plt(j) = 0.
      bacteria_data%bactlp_plt(j) = bacteria_data%bactlp_plt(j) * exp(-theta(bacteria_data%wp20lp_plt, bacteria_data%thbact, &
        weather_data%tmpav(j))) - bacteria_data%bactminlp
      bacteria_data%bactlp_plt(j) = max(0., bacteria_data%bactlp_plt(j))
      if (bacteria_data%bactlp_plt(j) < bacteria_data%bactminlp) bacteria_data%bactlp_plt(j) = 0.
    end if

    ! Compute bacteria die-off and re-growth in surface soil layer
    bpq = 0.
    blpq = 0.
    bps = 0.
    blps = 0.
    bpq = bacteria_data%bactpq(j)
    bacteria_data%bactpq(j) = bacteria_data%bactpq(j) * exp(-theta(bacteria_data%wpq20, bacteria_data%thbact, weather_data%tmpav(j))) - &
      bacteria_data%bactminp
    bacteria_data%bactpq(j) = max(0., bacteria_data%bactpq(j))
    if (bacteria_data%bactpq(j) < bacteria_data%bactminp) bacteria_data%bactpq(j) = 0.
    blpq = bacteria_data%bactlpq(j)
    bacteria_data%bactlpq(j) = bacteria_data%bactlpq(j) * exp(-theta(bacteria_data%wlpq20, bacteria_data%thbact, weather_data%tmpav(j))) - &
      bacteria_data%bactminlp
    bacteria_data%bactlpq(j) = max(0., bacteria_data%bactlpq(j))
    if (bacteria_data%bactlpq(j) < bacteria_data%bactminlp) bacteria_data%bactlpq(j) = 0.
    bps = bacteria_data%bactps(j)
    bacteria_data%bactps(j) = bacteria_data%bactps(j) * exp(-theta(bacteria_data%wps20, bacteria_data%thbact, weather_data%tmpav(j))) - &
      bacteria_data%bactminp
    bacteria_data%bactps(j) = max(0., bacteria_data%bactps(j))
    if (bacteria_data%bactps(j) < bacteria_data%bactminp) bacteria_data%bactps(j) = 0.
    blps = bacteria_data%bactlps(j)
    bacteria_data%bactlps(j) = bacteria_data%bactlps(j) * exp(-theta(bacteria_data%wlps20, bacteria_data%thbact, weather_data%tmpav(j))) - &
      bacteria_data%bactminlp
    bacteria_data%bactlps(j) = max(0., bacteria_data%bactlps(j))
    if (bacteria_data%bactlps(j) < bacteria_data%bactminlp) bacteria_data%bactlps(j) = 0.

    ! Compute bacteria in the runoff
    bacteria_data%bactrop = bacteria_data%bactpq(j) * water_flux_data%surfq(j) / &
      (soil_data%sol_bd(1, j) * soil_data%sol_z(1, j) * bacteria_data%bactkdq)
    bacteria_data%bactrop = min(bacteria_data%bactrop, bacteria_data%bactpq(j))
    bacteria_data%bactrop = max(bacteria_data%bactrop, 0.)
    bacteria_data%bactpq(j) = bacteria_data%bactpq(j) - bacteria_data%bactrop

    bacteria_data%bactrolp = bacteria_data%bactlpq(j) * water_flux_data%surfq(j) / &
      (soil_data%sol_bd(1, j) * soil_data%sol_z(1, j) * bacteria_data%bactkdq)
    bacteria_data%bactrolp = min(bacteria_data%bactrolp, bacteria_data%bactlpq(j))
    bacteria_data%bactrolp = max(bacteria_data%bactrolp, 0.)
    bacteria_data%bactlpq(j) = bacteria_data%bactlpq(j) - bacteria_data%bactrolp

    ! Compute bacteria transported with sediment
    if (sediment_data%enratio > 0.) then
      wt1 = 0.
      wt1 = soil_data%sol_bd(1, j) * soil_data%sol_z(1, j) / 1000.

      cbact = 0.
      cbact = bacteria_data%bactps(j) * sediment_data%enratio / wt1
      bacteria_data%bactsedp = .0001 * cbact * sediment_data%sedyld(j) / topology_data%hru_ha(j)
      bacteria_data%bactsedp = min(bacteria_data%bactsedp, bacteria_data%bactps(j))
      bacteria_data%bactps(j) = bacteria_data%bactps(j) - bacteria_data%bactsedp

      cbact = 0.
      cbact = bacteria_data%bactlps(j) * sediment_data%enratio / wt1
      bacteria_data%bactsedlp = .0001 * cbact * sediment_data%sedyld(j) / topology_data%hru_ha(j)
      bacteria_data%bactsedlp = min(bacteria_data%bactsedlp, bacteria_data%bactlps(j))
      bacteria_data%bactlps(j) = bacteria_data%bactlps(j) - bacteria_data%bactsedlp
    end if

    ! Compute bacteria incorporated into the soil
    bacteria_data%bactlchp = bacteria_data%bactpq(j) * soil_data%sol_prk(1, j) / ((soil_data%conv_wt(1, j) / 1000.) &
      * bacteria_data%bactmx)
    bacteria_data%bactlchp = min(bacteria_data%bactlchp, bacteria_data%bactpq(j))
    bacteria_data%bactlchp = max(bacteria_data%bactlchp, 0.)
    bacteria_data%bactpq(j) = bacteria_data%bactpq(j) - bacteria_data%bactlchp

    bacteria_data%bactlchlp = bacteria_data%bactlpq(j) * soil_data%sol_prk(1, j) / ((soil_data%conv_wt(1, j) / 1000.) &
      * bacteria_data%bactmx)
    bacteria_data%bactlchlp = min(bacteria_data%bactlchlp, bacteria_data%bactlpq(j))
    bacteria_data%bactlchlp = max(bacteria_data%bactlchlp, 0.)
    bacteria_data%bactlpq(j) = bacteria_data%bactlpq(j) - bacteria_data%bactlchlp

    ! Summary calculations
    if (indices_data%curyr > control_data%nyskip) then
      bacteria_data%sdiegropq = bacteria_data%sdiegropq + (bpq - bacteria_data%bactpq(j)) * topology_data%hru_dafr(j)
      bacteria_data%sdiegrolpq = bacteria_data%sdiegrolpq + (blpq - bacteria_data%bactlpq(j)) * topology_data%hru_dafr(j)
      bacteria_data%sdiegrops = bacteria_data%sdiegrops + (bps - bacteria_data%bactps(j)) * topology_data%hru_dafr(j)
      bacteria_data%sdiegrolps = bacteria_data%sdiegrolps + (blps - bacteria_data%bactlps(j)) * topology_data%hru_dafr(j)
      ! Added 4 here
      bacteria_data%sbactrop = bacteria_data%sbactrop + bacteria_data%bactrop * topology_data%hru_dafr(j)
      bacteria_data%sbactrolp = bacteria_data%sbactrolp + bacteria_data%bactrolp * topology_data%hru_dafr(j)
      bacteria_data%sbactsedp = bacteria_data%sbactsedp + bacteria_data%bactsedp * topology_data%hru_dafr(j)
      bacteria_data%sbactsedlp = bacteria_data%sbactsedlp +  bacteria_data%bactsedlp * topology_data%hru_dafr(j)
      ! Added 4 here
      bacteria_data%sbactlchp = bacteria_data%sbactlchp + bacteria_data%bactlchp * topology_data%hru_dafr(j)
      bacteria_data%sbactlchlp = bacteria_data%sbactlchlp + bacteria_data%bactlchlp * topology_data%hru_dafr(j)
    end if

    ! 1 is HRU number!

    return
  end subroutine bacteria
end module swat_bacteria_kernel
