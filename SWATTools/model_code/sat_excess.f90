module swat_sat_excess_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: hydrology_data, indices_data, nitrogen_data, phosphorus_data, septic_data, &
    & soil_data, topology_data, water_flux_data, water_quality_data, water_state_data
  implicit none
  private
  public :: sat_excess
contains

  subroutine sat_excess(j1)

    !> @brief This subroutine is the master soil percolation component.
    !!
    !! @param[in] control_data%icrk
    !!     crack flow code 1 simulate crack flow in watershed
    !! @param[in] water_flux_data%inflpcp
    !!     amount of precipitation that infiltrates into soil (enters soil) (units: mm H2O)
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] nn
    !!     number of soil layers
    !! @param[in] soil_data%sol_fc(:,:)
    !!     amount of water available to plants in soil layer at field capacity (fc - wp) (units: mm
    !!     H2O)
    !! @param[in,out] water_state_data%sol_st(:,:)
    !!     amount of water stored in the soil layer on the current day (less wp water) (units: mm
    !!     H2O)
    !! @param[in] soil_data%sol_ul(:,:)
    !!     amount of water held in the soil layer at saturation (units: mm H2O)
    !! @param[in] watershed_data%voltot
    !!     total volume of cracks expressed as depth per unit area (units: mm)
    !! @param[out] soil_data%flat(:,:)
    !!     lateral flow storage array (units: mm H2O)
    !! @param[out] water_flux_data%latlyr
    !!     lateral flow in soil layer for the day (units: mm H2O)
    !! @param[out] water_flux_data%latq
    !!     total lateral flow in soil profile for the day in HRU (units: mm H2O)
    !! @param[out] hydrology_data%lyrtile
    !!     drainage tile flow in soil layer for day (units: mm H2O)
    !! @param[out] water_flux_data%qtile
    !!     drainage tile flow in soil profile for the day (units: mm H2O)
    !! @param[out] sep
    !!     micropore percolation from soil layer (units: mm H2O)
    !! @param[out] septic_data%sepbtm
    !!     percolation from bottom of soil profile for the day in HRU (units: mm H2O)
    !! @param[out] soil_data%sol_prk(:,:)
    !!     percolation storage array (units: mm H2O)
    !! @param[out] water_state_data%sol_sw(:)
    !!     amount of water stored in the soil profile on current day (units: mm H2O)
    !! @param[out] water_state_data%sw_excess
    !!     amount of water in excess of field capacity stored in soil layer on the current day
    !!     (units: mm H2O)
    !! @par Local definitions
    !! - j: HRU number
    !! - j1: counter
    !! @par Called routines
    !! - Intrinsic: Max
    !! - SWAT: percmacro, percmicro
    !!

    ! Input variables
    integer(int64), intent(in) :: j1

    ! Local variables
    integer(int64) :: ly, nn
    real(real64) :: qvol, xx

    integer(int64) :: j, ii, isp
    real(real64) :: ul_excess, qlyr, rtof

    j = indices_data%ihru
    isp = septic_data%isep_typ(j)  ! J.Jeong 3/09/09
    rtof = 0.5

    if (septic_data%isep_opt(j)==2.and.j1==septic_data%i_sep(j)) then

      ii = j1
      qlyr = water_state_data%sol_st(ii, j)

      ! Distribute excess STE to upper soil layers
      do while (qlyr>0.and.ii>1)

        ! Distribute STE to soil layers above biozone layer
        if (water_state_data%sol_st(ii, j) > soil_data%sol_ul(ii, j)) then

          qlyr = max(water_state_data%sol_st(ii, j) - soil_data%sol_ul(ii, j), 0.)  ! Excess water moving to upper layer
          water_state_data%sol_st(ii, j) = water_state_data%sol_st(ii, j) - qlyr

          qvol = qlyr * topology_data%hru_ha(j) * 10.  ! Volume water m^3
          xx = qvol / topology_data%hru_ha(j) / 1000.
          nitrogen_data%sol_no3(ii, j) = nitrogen_data%sol_no3(ii, j) - xx * (septic_data%sptno3concs(isp) &
            + septic_data%sptno2concs(isp))
          nitrogen_data%sol_nh3(ii, j) = nitrogen_data%sol_nh3(ii, j) - xx * septic_data%sptnh4concs(isp)
          nitrogen_data%sol_orgn(ii, j) = nitrogen_data%sol_orgn(ii, j) - xx * septic_data%sptorgnconcs(isp)*0.5
          nitrogen_data%sol_fon(ii, j) = nitrogen_data%sol_fon(ii, j) - xx * septic_data%sptorgnconcs(isp) * 0.5
          phosphorus_data%sol_orgp(ii, j) = phosphorus_data%sol_orgp(ii, j) - xx * septic_data%sptorgps(isp) * 0.5
          phosphorus_data%sol_fop(ii, j) = phosphorus_data%sol_fop(ii, j) - xx * septic_data%sptorgps(isp) * 0.5
          phosphorus_data%sol_solp(ii, j) = phosphorus_data%sol_solp(ii, j) - xx * septic_data%sptminps(isp)

          ! Add soil moisture and nutrient to upper layer
          water_state_data%sol_st(ii-1, j) = water_state_data%sol_st(ii-1, j) + qlyr  ! Add excess water to upper layer
          nitrogen_data%sol_no3(ii-1, j) = nitrogen_data%sol_no3(ii-1, j) + xx * (septic_data%sptno3concs(isp) &
            + septic_data%sptno2concs(isp))
          nitrogen_data%sol_nh3(ii-1, j) = nitrogen_data%sol_nh3(ii-1, j) + xx * septic_data%sptnh4concs(isp)
          nitrogen_data%sol_orgn(ii-1, j) = nitrogen_data%sol_orgn(ii-1, j) + xx*septic_data%sptorgnconcs(isp)*0.5
          nitrogen_data%sol_fon(ii-1, j) = nitrogen_data%sol_fon(ii-1, j) + xx * septic_data%sptorgnconcs(isp)*0.5
          phosphorus_data%sol_orgp(ii-1, j) = phosphorus_data%sol_orgp(ii-1, j) + xx * septic_data%sptorgps(isp) * 0.5
          phosphorus_data%sol_fop(ii-1, j) = phosphorus_data%sol_fop(ii-1, j) + xx * septic_data%sptorgps(isp) * 0.5
          phosphorus_data%sol_solp(ii-1, j) = phosphorus_data%sol_solp(ii-1, j) + xx * septic_data%sptminps(isp)
        else
          qlyr = 0.
        end if

        ! Add surface ponding to the 10mm top layer when the top soil layer is saturated
        ! And surface ponding occurs.
        if (ii==2) then
          qlyr = water_state_data%sol_st(1, j) - soil_data%sol_ul(1, j)
          ! Excess water makes surface runoff
          if (qlyr>0) then
            water_state_data%sol_st(1, j) = soil_data%sol_ul(1, j)
            water_flux_data%surfq(j) = water_flux_data%surfq(j) + qlyr
            qvol = qlyr * topology_data%hru_ha(j) * 10.
            ! Nutrients in surface runoff
            xx = qvol / topology_data%hru_ha(j) / 1000.
            nitrogen_data%surqno3(j) = nitrogen_data%surqno3(j) + xx &
              * (septic_data%sptno3concs(isp) + septic_data%sptno2concs(isp))
            phosphorus_data%surqsolp(j) =  phosphorus_data%surqsolp(j) +  xx * septic_data%sptminps(isp)

            ! Compute runoff lag for the ponded STE and add to already estimated qday
            water_state_data%surf_bs(1, j) = max(1.e-6, water_state_data%surf_bs(1, j) + qlyr)
            water_quality_data%cbodu(j) = (water_quality_data%cbodu(j) * water_flux_data%qday + septic_data%sptbodconcs(septic_data%isep_typ(j)) &
              * qlyr * hydrology_data%brt(j)) / (water_flux_data%qday + qlyr * hydrology_data%brt(j))  ! Add septic effluent cbod (mg/l) concentration
            water_flux_data%qday = water_flux_data%qday + qlyr * hydrology_data%brt(j)  ! Runoff that drains into the main channel for the day
            water_state_data%surf_bs(1, j) = water_state_data%surf_bs(1, j) - water_flux_data%qday

            ! Initiate counting the number of days the system fails and makes surface ponding of STE
            if (septic_data%sep_tsincefail(j)==0) septic_data%sep_tsincefail(j) = 1
            qlyr = 0.
          end if
        end if

        ii = ii - 1
      end do
    end if

    if (septic_data%isep_opt(j)==0) then
      if (j1 < soil_data%sol_nly(j)) then
        if (water_state_data%sol_st(j1, j) - soil_data%sol_ul(j1, j) > 1.e-4) then
          septic_data%sepday = septic_data%sepday + (water_state_data%sol_st(j1, j) - soil_data%sol_ul(j1, j))
          water_state_data%sol_st(j1, j) = soil_data%sol_ul(j1, j)
        end if
      else

        if (water_state_data%sol_st(j1, j) - soil_data%sol_ul(j1, j) > 1.e-4) then
          ul_excess = water_state_data%sol_st(j1, j) - soil_data%sol_ul(j1, j)
          water_state_data%sol_st(j1, j) = soil_data%sol_ul(j1, j)
          nn = soil_data%sol_nly(j)
          do ly = nn - 1, 1, -1
            water_state_data%sol_st(ly, j) = water_state_data%sol_st(ly, j) + ul_excess
            if (water_state_data%sol_st(ly, j) > soil_data%sol_ul(ly, j)) then
              ul_excess = water_state_data%sol_st(ly, j) - soil_data%sol_ul(ly, j)
              water_state_data%sol_st(ly, j) = soil_data%sol_ul(ly, j)
            else
              ul_excess = 0.
              exit
            end if
            if (ly == 1 .and. ul_excess > 0.) then
              ! Add ul_excess to depressional storage and then to surfq
              water_state_data%pot_vol(j) = water_state_data%pot_vol(j) + ul_excess
            end if
          end do
          ! Compute tile flow again after saturation redistribution
        end if
      end if
    end if

    return
  end subroutine sat_excess
end module swat_sat_excess_kernel
