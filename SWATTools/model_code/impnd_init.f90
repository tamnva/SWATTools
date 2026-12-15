module swat_impnd_init_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: bacteria_data, conservation_data, hydrology_data, output_data, sediment_data, &
    & soil_data, topology_data, water_state_data, watershed_data
  implicit none
  private
  public :: impnd_init
contains

  subroutine impnd_init

    !> @brief This subroutine initializes variables related to impoundments (ponds,
    !!
    !! @details
    !! Wetlands, reservoirs and potholes)
    !! @param[in] topology_data%da_ha
    !!     drainage area of watershed in hectares (units: ha)
    !! @param[in] topology_data%hru_dafr(:)
    !!     fraction of watershed area in HRU
    !! @param[in] topology_data%hru_fr(:)
    !!     fraction of subbasin area in HRU
    !! @param[in] topology_data%nhru
    !!     number of HRUs in watershed
    !! @param[in] hydrology_data%pnd_esa(:)
    !!     surface area of ponds when filled to the emergency spillway (units: ha)
    !! @param[in,out] water_state_data%pnd_evol(:)
    !!     runoff volume from catchment area needed to fill the ponds to the emergency spillway
    !!     (units: 10^4 m^3 H2O)
    !! @param[in] hydrology_data%pnd_fr(:)
    !!     fraction of HRU/subbasin that drains into pond
    !! @param[in,out] sediment_data%pnd_nsed(:)
    !!     normal sediment concentration in pond water (units: mg/kg)
    !! @param[in] hydrology_data%pnd_psa(:)
    !!     surface area of ponds when filled to principal spillway (units: ha)
    !! @param[in,out] water_state_data%pnd_pvol(:)
    !!     runoff volume from catchment area needed to fill the ponds to the principal spillway
    !!     (units: 10^4 m^3 H2O)
    !! @param[in,out] sediment_data%pnd_sed(:)
    !!     sediment concentration in pond water (units: mg/kg)
    !! @param[in,out] water_state_data%pnd_vol(:)
    !!     volume of water in pond at any given time (units: 10^4 m^3 H2O)
    !! @param[in] soil_data%sol_silt(:,:)
    !!     percent silt content in soil material (units: %)
    !! @param[in,out] soil_data%sol_clay(:,:)
    !!     percent clay content in soil material (units: %)
    !! @param[in] topology_data%sub_fr(:)
    !!     fraction of watershed area in subbasin
    !! @param[in] hydrology_data%wet_fr(:)
    !!     fraction of HRU/subbasin area that drains into wetlands
    !! @param[in] hydrology_data%wet_mxsa(:)
    !!     surface area of wetlands at maximum water level (units: ha)
    !! @param[in,out] water_state_data%wet_mxvol(:)
    !!     runoff volume from catchment area needed to fill wetlands to maximum water level (units:
    !!     10^4 m^3 H2O)
    !! @param[in] hydrology_data%wet_nsa(:)
    !!     surface area of wetlands at normal water level (units: ha)
    !! @param[in,out] sediment_data%wet_nsed(:)
    !!     normal sediment concentration in wetland water (units: mg/kg)
    !! @param[in,out] water_state_data%wet_nvol(:)
    !!     runoff volume from catchment area needed to fill wetlands to normal water level (units:
    !!     10^4 m^3 H2O)
    !! @param[in,out] sediment_data%wet_sed(:)
    !!     sediment concentration in wetland water (units: mg/L)
    !! @param[in,out] water_state_data%wet_vol(:)
    !!     volume of water in wetlands (units: 10^4 m^3 H2O)
    !! @param[in] output_data%wshd_resfr
    !!     fraction of watershed area that drains into reservoirs
    !! @param[out] bacteria_data%bp1(:)
    !!     1st shape parameter for pond surface area equation
    !! @param[out] bacteria_data%bp2(:)
    !!     2nd shape parameter for the pond surface area equation
    !! @param[out] bacteria_data%bw1(:)
    !!     1st shape parameter for wetland surface area equation
    !! @param[out] bacteria_data%bw2(:)
    !!     2nd shape parameter for the wetland surface area equation
    !! @param[out] sediment_data%sed_stl(:)
    !!     fraction of sediment remaining suspended in impoundment after settling for one day
    !!     (units: kg/kg)
    !! @param[out] soil_data%sol_silt(:)
    !!     fraction silt content in soil material (UNIT CHANGE!)
    !! @param[out] output_data%wshd_pndfr
    !!     fraction of watershed area which drains into ponds
    !! @param[out] output_data%wshd_pndha
    !!     watershed area in hectares which drains into ponds (units: ha)
    !! @param[out] sediment_data%wshd_pndsed
    !!     total amount of suspended sediment in ponds in the watershed (units: metric tons)
    !! @param[out] watershed_data%wshd_pndv
    !!     total volume of water in ponds in the watershed (units: m^3)
    !! @param[out] output_data%wshd_resha
    !!     watershed area in hectares which drains into reservoirs (units: ha)
    !! @param[out] output_data%wshd_wetfr
    !!     fraction of watershed area which drains into wetlands
    !! @par Local definitions
    !! - cl: variable to hold calculation result
    !! - j: counter
    !! - mnpsz: mean particle size
    !! - lnvol: variable to hold denominator value
    !! - pe_sa: local variable to hold value for pnd_esa(:) (units: ha)
    !! - pe_vo: local variable to hold value for pnd_evol(:) (units: m^3)
    !! - pp_sa: local variable to hold value for pnd_psa(:) (units: ha)
    !! - pp_vo: local variable to hold value for pnd_pvol(:) (units: m^3)
    !! - soil_data%sol_sand(:,:): fraction of sand in soil material
    !! - si: variable to hold calculation result
    !! - targ: target pond volume (units: 10^4 m^3 H2O)
    !! - wetdif: difference between maximum and normal amounts of water held in wetlands (units:
    !! - wetdif: m^3)
    !! @par Called routines
    !! - Intrinsic: Exp, Log10
    !!

    ! Local variables
    real(real64) :: sa

    integer(int64) :: j
    real(real64) :: cl, si, mnpsz, targ, lnvol
    real(real64) :: pe_sa, pp_sa, pe_vo, pp_vo, wetdif

    do j = 1, topology_data%nhru

      ! Calculate the sediment settling rate
      cl = 0.
      si = 0.
      sa = 0.
      mnpsz = 0.
      cl = 0.4100 * soil_data%sol_clay(1, j) / 100.
      si = 2.7100 * soil_data%sol_silt(1, j) / 100.
      sa = 5.7000 * soil_data%sol_sand(1, j) / 100.
      mnpsz = exp(cl + si + sa)
      sediment_data%sed_stl(j) = exp(-conservation_data%res_stlr_co * mnpsz)

      ! Set initial pond/wetland parameters
      if (hydrology_data%pnd_fr(j) /= 0.) then

        ! Fill in missing parameters

        if (water_state_data%pnd_evol(j) + water_state_data%pnd_pvol(j) > 0.) then
          if (water_state_data%pnd_evol(j) <= 0.) water_state_data%pnd_evol(j) = 1.11 * water_state_data%pnd_pvol(j)
          if (water_state_data%pnd_pvol(j) <= 0.) water_state_data%pnd_pvol(j) = .9 * water_state_data%pnd_evol(j)
          if (hydrology_data%pnd_psa(j) <= 0.) hydrology_data%pnd_psa(j) = 0.08 * water_state_data%pnd_pvol(j)
          if (hydrology_data%pnd_esa(j) <= 0.) hydrology_data%pnd_esa(j) = 1.5 * hydrology_data%pnd_psa(j)
          targ = 0
          targ = water_state_data%pnd_pvol(j) + .1 * (water_state_data%pnd_evol(j) - water_state_data%pnd_pvol(j))
          if (water_state_data%pnd_vol(j) > targ) water_state_data%pnd_vol(j) = targ

          ! Convert to new units
          sediment_data%pnd_sed(j) = sediment_data%pnd_sed(j) * 1.e-6  ! Mg/L => tons/m^3

          sediment_data%pnd_san(j) = sediment_data%pnd_sed(j) * 1.e-6 * 0.  ! Mg/L => tons/m^3
          sediment_data%pnd_sil(j) = sediment_data%pnd_sed(j) * 1.e-6 * 1.  ! Mg/L => tons/m^3
          sediment_data%pnd_cla(j) = sediment_data%pnd_sed(j) * 1.e-6 * 0.  ! Mg/L => tons/m^3
          sediment_data%pnd_sag(j) = sediment_data%pnd_sed(j) * 1.e-6 * 0.  ! Mg/L => tons/m^3
          sediment_data%pnd_lag(j) = sediment_data%pnd_sed(j) * 1.e-6 * 0.  ! Mg/L => tons/m^3

          sediment_data%pnd_nsed(j) = sediment_data%pnd_nsed(j) * 1.e-6  ! Mg/L => tons/m^3
          water_state_data%pnd_pvol(j) = 10000. * water_state_data%pnd_pvol(j)  ! 10^4 m^3 => m^3
          water_state_data%pnd_evol(j) = 10000. * water_state_data%pnd_evol(j)  ! 10^4 m^3 => m^3
          water_state_data%pnd_vol(j) = 10000. * water_state_data%pnd_vol(j)  ! 10^4 m^3 => m^3

          ! Calculate watershed pond values
          output_data%wshd_pndfr = output_data%wshd_pndfr + (topology_data%hru_dafr(j) * hydrology_data%pnd_fr(j))
          watershed_data%wshd_pndv = watershed_data%wshd_pndv + water_state_data%pnd_vol(j)
          sediment_data%wshd_pndsed = sediment_data%wshd_pndsed + water_state_data%pnd_vol(j) * sediment_data%pnd_sed(j)

          ! Calculate shape parameters for surface area equation
          pe_sa = 0.
          pp_sa = 0.
          pp_vo = 0.
          pe_vo = 0.
          pp_vo = water_state_data%pnd_pvol(j)
          pe_vo = water_state_data%pnd_evol(j)
          pe_sa = hydrology_data%pnd_esa(j)
          pp_sa = hydrology_data%pnd_psa(j)
          if ((pe_sa - pp_sa) > 0. .and. (pe_vo - pp_vo) > 0.) then
            lnvol = 0.
            lnvol = log10(pe_vo) - log10(pp_vo)
            if (lnvol > 1.e-4) then
              bacteria_data%bp2(j) = (log10(pe_sa) - log10(pp_sa)) / lnvol
            else
              bacteria_data%bp2(j) = (log10(pe_sa) - log10(pp_sa)) / 0.001
            end if
            if (bacteria_data%bp2(j) > .9) then
              bacteria_data%bp2(j) = .9
              bacteria_data%bp1(j) = (hydrology_data%pnd_psa(j) / water_state_data%pnd_pvol(j)) ** .9
            else
              bacteria_data%bp1(j) = (hydrology_data%pnd_esa(j) / water_state_data%pnd_evol(j)) ** bacteria_data%bp2(j)
            end if
          else
            bacteria_data%bp2(j) = .9
            bacteria_data%bp1(j) = (hydrology_data%pnd_psa(j) / water_state_data%pnd_pvol(j)) ** .9
          end if

        else
          hydrology_data%pnd_fr(j) = 0.
        end if

        ! Partition pond volume/surface areas between HRUS in subbasin
        hydrology_data%pnd_psa(j) = hydrology_data%pnd_psa(j) * topology_data%hru_fr(j)
        hydrology_data%pnd_esa(j) = hydrology_data%pnd_esa(j) * topology_data%hru_fr(j)
        water_state_data%pnd_pvol(j) = water_state_data%pnd_pvol(j) * topology_data%hru_fr(j)
        water_state_data%pnd_evol(j) = water_state_data%pnd_evol(j) * topology_data%hru_fr(j)
        water_state_data%pnd_vol(j) = water_state_data%pnd_vol(j) * topology_data%hru_fr(j)

      else
        water_state_data%pnd_vol(j) = 0.
      end if

      ! Set initial wetland parameters
      if (hydrology_data%wet_fr(j) /= 0.) then

        ! Fill in missing parameters
        if (water_state_data%wet_mxvol(j) + water_state_data%wet_nvol(j) > 0.) then
          if (water_state_data%wet_mxvol(j) <= 0.) water_state_data%wet_mxvol(j) = 1.11 * water_state_data%wet_nvol(j)
          if (water_state_data%wet_nvol(j) <= 0.) water_state_data%wet_nvol(j) = .9 * water_state_data%wet_mxvol(j)
          if (hydrology_data%wet_nsa(j) <= 0.) hydrology_data%wet_nsa(j) = .08 * water_state_data%wet_nvol(j)
          if (hydrology_data%wet_mxsa(j) <= 0.) hydrology_data%wet_mxsa(j) = 1.5 * hydrology_data%wet_nsa(j)
          if (water_state_data%wet_vol(j) <= 0.) water_state_data%wet_vol(j) = water_state_data%wet_nvol(j)
          if (water_state_data%wet_vol(j) > water_state_data%wet_mxvol(j)) water_state_data%wet_vol(j) = water_state_data%wet_mxvol(j)

          ! Unit conversions
          sediment_data%wet_sed(j) = sediment_data%wet_sed(j) * 1.e-6  ! Mg/L => kg/L

          sediment_data%wet_san(j) = sediment_data%wet_sed(j) * 1.e-6 * 0.  ! Mg/L => kg/L
          sediment_data%wet_sil(j) = sediment_data%wet_sed(j) * 1.e-6 * 1.  ! Mg/L => kg/L
          sediment_data%wet_cla(j) = sediment_data%wet_sed(j) * 1.e-6 * 0.  ! Mg/L => kg/L
          sediment_data%wet_sag(j) = sediment_data%wet_sed(j) * 1.e-6 * 0.  ! Mg/L => kg/L
          sediment_data%wet_lag(j) = sediment_data%wet_sed(j) * 1.e-6 * 0.  ! Mg/L => kg/L

          sediment_data%wet_nsed(j) = sediment_data%wet_nsed(j) * 1.e-6  ! Mg/L => kg/L
          water_state_data%wet_nvol(j) = 10000. * water_state_data%wet_nvol(j)  ! 10^4 m^3 => m^3
          water_state_data%wet_mxvol(j) = 10000. * water_state_data%wet_mxvol(j)  ! 10^4 m^3 => m^3
          water_state_data%wet_vol(j) = 10000. * water_state_data%wet_vol(j)  ! 10^4 m^3 => m^3

          ! Calculate watershed variables
          output_data%wshd_wetfr = output_data%wshd_wetfr + (topology_data%hru_dafr(j) * hydrology_data%wet_fr(j))

          ! Calculate shape parameters for surface area equation
          wetdif = 0.
          wetdif = water_state_data%wet_mxvol(j) - water_state_data%wet_nvol(j)
          if ((hydrology_data%wet_mxsa(j) - hydrology_data%wet_nsa(j)) > 0. .and. wetdif > 0.) then
            lnvol = 0.
            lnvol = log10(water_state_data%wet_mxvol(j)) - log10(water_state_data%wet_nvol(j))
            if (lnvol > 1.e-4) then
              bacteria_data%bw2(j) = (log10(hydrology_data%wet_mxsa(j)) - log10(hydrology_data%wet_nsa(j))) / lnvol
            else
              bacteria_data%bw2(j) = (log10(hydrology_data%wet_mxsa(j)) - log10(hydrology_data%wet_nsa(j))) / 0.001
            end if
            if (bacteria_data%bw2(j) > 0.9) bacteria_data%bw2(j) = .9
            bacteria_data%bw1(j) = (hydrology_data%wet_mxsa(j) / water_state_data%wet_mxvol(j)) ** bacteria_data%bw2(j)
          else
            bacteria_data%bw2(j) = .9
            bacteria_data%bw1(j) = (hydrology_data%wet_nsa(j) / water_state_data%wet_nvol(j)) ** .9
          end if
        else
          hydrology_data%wet_fr(j) = 0.
        end if

        ! Partition wetland volume/surface areas between HRUS in subbasin
        hydrology_data%wet_nsa(j) = hydrology_data%wet_nsa(j) * topology_data%hru_fr(j)
        hydrology_data%wet_mxsa(j) = hydrology_data%wet_mxsa(j) * topology_data%hru_fr(j)
        water_state_data%wet_nvol(j) = water_state_data%wet_nvol(j) * topology_data%hru_fr(j)
        water_state_data%wet_mxvol(j) = water_state_data%wet_mxvol(j) * topology_data%hru_fr(j)
        water_state_data%wet_vol(j) = water_state_data%wet_vol(j) * topology_data%hru_fr(j)

      else
        water_state_data%wet_vol(j) = 0.
      end if

    end do

    ! Initialize watershed variables
    output_data%wshd_resha = output_data%wshd_resfr * topology_data%da_ha
    output_data%wshd_pndha = output_data%wshd_pndfr * topology_data%da_ha

    return
  end subroutine impnd_init
end module swat_impnd_init_kernel
