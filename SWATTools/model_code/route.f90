module swat_reach_routing
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_irr_rch_kernel, only: irr_rch
  use swat_rchinit_kernel, only: rchinit
  use swat_rchuse_kernel, only: rchuse
  use swat_rtbact_kernel, only: rtbact
  use swat_rthpest_kernel, only: rthpest
  use swat_rthsed_kernel, only: rthsed
  use swat_rtout_kernel, only: rtout
  use swat_rtpest_kernel, only: rtpest
  use swat_rtsed_bagnold_kernel, only: rtsed_bagnold
  use swat_rtsed_kodatie_kernel, only: rtsed_kodatie
  use swat_rtsed_molinas_wu_kernel, only: rtsed_molinas_wu
  use swat_rtsed_yangsand_kernel, only: rtsed_yangsand
  use swat_rtsed_kernel, only: rtsed
  use swat_temparms_kernel, only: temparms
  use swat_reach_processes, only: reach_processes
  use parm, only: control_data, hydrology_data, indices_data, nitrogen_data, output_data, &
    & phosphorus_data, sediment_data, septic_data, topology_data, water_flux_data, water_state_data
  implicit none
  private
  public :: route
contains

  subroutine route(reaches)

    !> @brief This subroutine simulates channel routing
    !!
    !! @param[in] hydrology_data%alpha_bnke(:)
    !!     Exp(-alpha_bnk(:))
    !! @param[in] water_state_data%bankst(:)
    !!     bank storage (units: m^3 H2O)
    !! @param[in] sediment_data%ch_eqn
    !!     sediment routing methods 0 = original SWAT method 1 = Bagnold's 2 = Kodatie 3 = Molinas
    !!     Wu 4 = Yang
    !! @param[in] sediment_data%ch_l2(:)
    !!     length of main channel (units: km)
    !! @param[in] hydrology_data%ch_revap(:)
    !!     revap coeff: this variable controls the amount of water moving from bank storage to the
    !!     root zone as a result of soil moisture depletion
    !! @param[in] hydrology_data%ch_w(2,:)
    !!     average width of main channel (units: m)
    !! @param[in] topology_data%da_ha
    !!     area of watershed in hectares (units: ha)
    !! @param[in] topology_data%hru_sub(:)
    !!     subbasin number for HRU
    !! @param[in] control_data%ievent
    !!     rainfall/runoff code 0 daily rainfall/curve number technique 1 sub-daily
    !!     rainfall/Green&Ampt/hourly routing 3 sub-daily rainfall/Green&Ampt/hourly routing
    !! @param[in] topology_data%inum1
    !!     reach number
    !! @param[in] topology_data%inum2
    !!     inflow hydrograph storage location number
    !! @param[in] topology_data%irte
    !!     water routing method: 0 variable storage method 1 Muskingum method
    !! @param[in] control_data%iwq
    !!     stream water quality code 0 do not model stream water quality 1 model stream water
    !!     quality (QUAL2E)
    !! @param[in] topology_data%nhru
    !!     number of HRUs in watershed
    !! @param[in] water_flux_data%pet_day
    !!     potential evapotranspiration on day (units: mm H2O)
    !! @param[in] hydrology_data%rchdep
    !!     depth of flow on day (units: m)
    !! @param[in] hydrology_data%rnum1
    !!     fraction of overland flow
    !! @param[in] water_flux_data%rttlc
    !!     transmission losses from reach on day (units: m^3 H2O)
    !! @param[in,out] hydrology_data%rtwtr
    !!     water leaving reach on day (units: m^3 H2O)
    !! @param[in,out] water_state_data%shallst(:)
    !!     depth of water in shallow aquifer (units: mm H2O)
    !! @param[in] topology_data%sub_fr(:)
    !!     fraction of watershed area in subbasin
    !! @param[in] hydrology_data%varoute(3,:)
    !!     sediment (units: metric tons)
    !! @param[out] water_flux_data%revapday
    !!     amount of water moving from bank storage into the soil profile or being taken up by plant
    !!     roots in the bank storage zone (units: m^3 H2O)
    !! @param[out] sediment_data%sedrch
    !!     sediment transported out of reach on day (units: metric tons)
    !! @par Local definitions
    !! - ii: counter
    !! - jrch: reach number
    !! @par Called routines
    !! - Intrinsic: Min
    !! - SWAT: rchinit, rtover, rtday, rtmusk, rthourly, rtsed, rthsed, watqual
    !! - SWAT: noqual, hhwatqual, hhnoqual, rtpest, rthpest, rtbact, irr_rch
    !! - SWAT: rchuse, reachout
    !!


    ! Input variables
    type(reach_processes), intent(in) :: reaches

    ! Local variables
    integer(int64) :: jrch, ii, j
    real(real64) :: subwtr, bank_flow_step

    jrch = topology_data%inum1
    ! Inum3 is the subbasin for stream-aquifer interaction
    ! Inum5 is the landscape within the subbasin
    indices_data%isub = topology_data%inum3
    hydrology_data%iru = topology_data%inum5
    ! Ru_ovs(isub,iru)

    ! Initialize variables for route command loop
    call rchinit()

    ! Route overland flow
    ! Iru_sub = inum4   !!routing unit number

    hydrology_data%vel_chan(jrch) = 0.
    hydrology_data%dep_chan(jrch) = 0.

    ! Route water through reach
    call reaches%advance_water(control_data%ievent /= 0)

    ! Average daily water depth for sandi doty 09/26/07
    hydrology_data%dep_chan(jrch) = hydrology_data%rchdep

    ! If reach is an irrigation canal, restrict outflow
    if (topology_data%icanal(jrch) == 1) then
      water_state_data%rchstor(jrch) = water_state_data%rchstor(jrch) + hydrology_data%rtwtr
      hydrology_data%rtwtr = 0.
    end if

    ! Add transmission losses to bank storage/deep aquifer in subbasin

    if (water_flux_data%rttlc > 0.) then
      water_state_data%bankst(jrch) = water_state_data%bankst(jrch) + water_flux_data%rttlc * (1. - water_flux_data%trnsrch)
      if (topology_data%da_ha > 1.e-9) then
        subwtr = water_flux_data%rttlc * water_flux_data%trnsrch / (topology_data%da_ha * topology_data%sub_fr(jrch) * 10.)
        do j = topology_data%hru1(jrch), topology_data%hru1(jrch) + topology_data%hrutot(jrch) - 1
          water_state_data%deepst(j) = water_state_data%deepst(j) + subwtr
        end do
      end if
    end if

    ! Compute revap from bank storage
    water_flux_data%revapday = hydrology_data%ch_revap(jrch) * water_flux_data%pet_day * sediment_data%ch_l2(jrch) * hydrology_data%ch_w(2, jrch)
    water_flux_data%revapday = min(water_flux_data%revapday, water_state_data%bankst(jrch))
    water_state_data%bankst(jrch) = water_state_data%bankst(jrch) - water_flux_data%revapday

    ! Compute contribution of water in bank storage to streamflow
    water_flux_data%qdbank = water_state_data%bankst(jrch) * (1. - hydrology_data%alpha_bnke(jrch))
    water_state_data%bankst(jrch) = water_state_data%bankst(jrch) - water_flux_data%qdbank
    hydrology_data%rtwtr = hydrology_data%rtwtr + water_flux_data%qdbank
    if (control_data%ievent > 0) then
      if (control_data%nstep > 0) bank_flow_step = water_flux_data%qdbank / dfloat(control_data%nstep)
      do ii = 1, control_data%nstep
        hydrology_data%hrtwtr(ii) = hydrology_data%hrtwtr(ii) + bank_flow_step
        water_flux_data%hsdti(ii) = max(0., hydrology_data%hrtwtr(ii) / (hydrology_data%dthy * 3600.))  ! M3 -> m3/s
      end do
    end if

    ! Perform in-stream sediment calculations
    sediment_data%sedrch = 0.
    sediment_data%rch_san = 0.
    sediment_data%rch_sil = 0.
    sediment_data%rch_cla = 0.
    sediment_data%rch_sag = 0.
    sediment_data%rch_lag = 0.
    sediment_data%rch_gra = 0.
    nitrogen_data%ch_orgn(jrch) = 0.
    phosphorus_data%ch_orgp(jrch) = 0.
    ! Bank erosion
    output_data%rchdy(55, jrch) = 0.
    ! Channel Degredation
    output_data%rchdy(56, jrch) = 0.
    ! Channel Deposition
    output_data%rchdy(57, jrch) = 0.
    ! Floodplain Deposition
    output_data%rchdy(58, jrch) = 0.
    ! Total suspended sediments
    output_data%rchdy(59, jrch) = 0.

    ! When i_subhw = 0
    if (septic_data%i_subhw == 0 .and. topology_data%inum1 == topology_data%inum2) then
      if (control_data%ievent == 0) then
        if (hydrology_data%rtwtr > 0. .and. hydrology_data%rchdep > 0.) then
          sediment_data%sedrch  = hydrology_data%varoute(3, topology_data%inum2)  * (1. - hydrology_data%rnum1)
          sediment_data%rch_san = hydrology_data%varoute(23, topology_data%inum2) * (1. - hydrology_data%rnum1)
          sediment_data%rch_sil = hydrology_data%varoute(24, topology_data%inum2) * (1. - hydrology_data%rnum1)
          sediment_data%rch_cla = hydrology_data%varoute(25, topology_data%inum2) * (1. - hydrology_data%rnum1)
          sediment_data%rch_sag = hydrology_data%varoute(26, topology_data%inum2) * (1. - hydrology_data%rnum1)
          sediment_data%rch_lag = hydrology_data%varoute(27, topology_data%inum2) * (1. - hydrology_data%rnum1)
          sediment_data%rch_gra = hydrology_data%varoute(28, topology_data%inum2) * (1. - hydrology_data%rnum1)
        end if
      else
        do ii = 1, control_data%nstep
          if (hydrology_data%hrtwtr(ii) > 0. .and. hydrology_data%hdepth(ii) > 0.) then
            sediment_data%hsedyld(ii) = hydrology_data%hhvaroute(3, topology_data%inum2, ii) * (1. - hydrology_data%rnum1)
            sediment_data%sedrch = sediment_data%sedrch + sediment_data%hsedyld(ii)
            sediment_data%rch_san = 0.
            sediment_data%rch_sil = sediment_data%rch_sil + sediment_data%hsedyld(ii)  ! All are assumed to be silt type particles
            sediment_data%rch_cla = 0.
            sediment_data%rch_sag = 0.
            sediment_data%rch_lag = 0.
            sediment_data%rch_gra = 0.
          end if
        end do
      end if
    else
      if (control_data%ievent == 0) then
        if (control_data%inutr /= 0 .and. sediment_data%ch_eqn(jrch) == 0) call rtsed()
        if (control_data%inutr /= 0 .and. sediment_data%ch_eqn(jrch) == 1) call rtsed_bagnold()
        if (control_data%inutr /= 0 .and. sediment_data%ch_eqn(jrch) == 2) call rtsed_kodatie()
        if (control_data%inutr /= 0 .and. sediment_data%ch_eqn(jrch) == 3) call rtsed_molinas_wu()
        if (control_data%inutr /= 0 .and. sediment_data%ch_eqn(jrch) == 4) call rtsed_yangsand()
      else
        if (control_data%inutr /= 0) call rthsed()
        do ii = 1, control_data%nstep
          if (hydrology_data%hrtwtr(ii) > 0. .and. hydrology_data%hdepth(ii) > 0.) then
            sediment_data%sedrch = sediment_data%sedrch + sediment_data%hsedyld(ii)
            sediment_data%rch_sil = sediment_data%rch_sil + sediment_data%hsedyld(ii)  ! All are assumed to be silt type particles
          end if
        end do

      end if
    end if

    if (control_data%inutr == 0) then
      sediment_data%sedrch = 0.
      sediment_data%rch_san = 0.
      sediment_data%rch_sil = 0.
      sediment_data%rch_cla = 0.
      sediment_data%rch_sag = 0.
      sediment_data%rch_lag = 0.
      sediment_data%rch_gra = 0.
      if (allocated(sediment_data%hsedyld)) sediment_data%hsedyld = 0.
    end if

    ! Perform in-stream nutrient calculations
    call reaches%advance_nutrients(control_data%ievent /= 0)

    ! Perform in-stream pesticide calculations

    ! Perform in-stream pesticide calculations
    if (control_data%inutr /= 0) then
      if (control_data%ievent == 0) then
        call rtpest()
      else
        call rthpest()
      end if
    end if

    ! Perform in-stream bacteria calculations
    if (control_data%inutr /= 0) call rtbact()

    ! Remove water from reach for irrigation
    call irr_rch()

    ! Remove water from reach for consumptive water use
    call rchuse()

    call temparms()

    ! Summarize output/determine loadings to next routing unit
    call rtout()

    return
  end subroutine route
end module swat_reach_routing
