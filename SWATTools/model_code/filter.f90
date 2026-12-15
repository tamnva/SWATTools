module swat_filter_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: bacteria_data, conservation_data, control_data, indices_data, nitrogen_data, &
    & pesticide_data, phosphorus_data, sediment_data, soil_data, topology_data, water_flux_data
  implicit none
  private
  public :: filter
contains

  subroutine filter

    !> @brief This subroutine calculates the reduction of pollutants in surface runoff
    !!
    !! @details
    !! Due to an edge of field filter or buffer strip
    !! @param[in,out] bacteria_data%bactrolp
    !!     less persistent bacteria transported to main channel with surface runoff (units: #
    !!     colonies/ha)
    !! @param[in,out] bacteria_data%bactrop
    !!     persistent bacteria transported to main channel with surface runoff (units: #
    !!     colonies/ha)
    !! @param[in,out] bacteria_data%bactsedlp
    !!     less persistent bacteria transported with sediment in surface runoff (units: #
    !!     colonies/ha)
    !! @param[in,out] bacteria_data%bactsedp
    !!     persistent bacteria transported with sediment in surface runoff (units: # colonies/ha)
    !! @param[in] indices_data%curyr
    !!     current year of simulation
    !! @param[in] bacteria_data%fsred(:)
    !!     reduction in bacteria loading from filter strip
    !! @param[in] topology_data%hru_dafr(:)
    !!     fraction of watershed area in HRU
    !! @param[in] pesticide_data%hrupest(:)
    !!     pesticide use flag: 0: no pesticides used in HRU 1: pesticides used in HRU
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] topology_data%npmx
    !!     number of different pesticides used in the simulation
    !! @param[in] control_data%nyskip
    !!     number of years to skip output summarization and printing
    !! @param[in,out] pesticide_data%pst_sed(:,:)
    !!     pesticide loading from HRU sorbed onto sediment (units: kg/ha)
    !! @param[in,out] pesticide_data%pst_surq(:,:)
    !!     amount of pesticide type lost in surface runoff on current day in HRU (units: kg/ha)
    !! @param[in,out] bacteria_data%sbactrolp
    !!     average annual number of less persistent bacteria transported to main channel with
    !!     surface runoff in solution (units: # colonies/ha)
    !! @param[in,out] bacteria_data%sbactrop
    !!     average annual number of persistent bacteria transported to main channel with surface
    !!     runoff in solution (units: # colonies/ha)
    !! @param[in,out] bacteria_data%sbactsedlp
    !!     average annual number of less persistent bacteria transported with sediment in surface
    !!     runoff (units: # colonies/ha)
    !! @param[in,out] bacteria_data%sbactsedp
    !!     average annual number of persistent bacteria transported with sediment in surface runoff
    !!     (units: # colonies/ha)
    !! @param[in,out] phosphorus_data%sedminpa(:)
    !!     amount of active mineral phosphorus sorbed to sediment in surface runoff in HRU for day
    !!     (units: kg P/ha)
    !! @param[in,out] phosphorus_data%sedminps(:)
    !!     amount of stable mineral phosphorus sorbed to sediment in surface runoff in HRU for day
    !!     (units: kg P/ha)
    !! @param[in,out] nitrogen_data%sedorgn(:)
    !!     amount of organic nitrogen in surface runoff in HRU for the day (units: kg N/ha)
    !! @param[in,out] phosphorus_data%sedorgp(:)
    !!     amount of organic phosphorus in surface runoff in HRU for the day (units: kg P/ha)
    !! @param[in,out] sediment_data%sedyld(:)
    !!     daily soil loss caused by water erosion (units: metric tons)
    !! @param[in,out] nitrogen_data%surqno3(:)
    !!     amount of NO3-N in surface runoff in HRU for the day (units: kg N/ha)
    !! @param[in,out] phosphorus_data%surqsolp(:)
    !!     amount of soluble phosphorus in surface runoff in HRU for the day (units: kg P/ha)
    !! @param[in] water_flux_data%surfq(:)
    !!     surface runoff generated on day in HRU (units: mm H2O)
    !! @param[in] topology_data%hru_ha(:)
    !!     area of HRU in hectares (units: ha)
    !! @param[in] conservation_data%vfscon(:)
    !!     Fraction of the total runoff from the entire field entering the most concentrated 10% of
    !!     the VFS.
    !! @param[in] conservation_data%vfsratio(:)
    !!     Field area/VFS area ratio
    !! @param[in] hydrology_data%hru_slp(:)
    !!     average slope steepness (units: m/m)
    !! @par Local definitions
    !! - j: HRU number
    !! - k: counter
    !! - drain_vfs1: drainage area of vfs section 1 (units: ha)
    !! - drain_vfs2: drainage area of vfs section 2 (units: ha)
    !! - area_vfs1: Area of vfs section 1 (units: ha)
    !! - area_vfs2: Area of vfs section 2 (units: ha)
    !! - vfs_depth1: Runoff Loading for vfs section 1 (units: mm)
    !! - vfs_depth2: Runoff Loading for vfs section 2 (units: mm)
    !! - vfs_sed1: sediment loading for vfs section 1 (units: kg/m^2)
    !! - vfs_sed2: sediment loading for vfs section 2 (units: kg/m^2)
    !! - surq_remove1: Surface runoff removal for for vfs section 1 (units: %)
    !! - surq_remove2: Surface runoff removal for for vfs section 2 (units: %)
    !! - surq_remove: Average surface runoff removal for for entire vfs (units: %)
    !! - sed_remove1: sediment removal for for vfs section 1 (units: %)
    !! - sed_remove2: sediment removal for for vfs section 2 (units: %)
    !! - sed_remove: Average sediment removal for for entire vfs (units: %)
    !! - remove1: Generic removal for for vfs section 1 (recycled for constituants) (units: %)
    !! - remove2: Generic removal for for vfs section 2 (recycled for constituants) (units: %)
    !! - orgn_remove: Average organic N removal from surface runoff for for entire vfs (units: %)
    !! - surqno3_remove: Average nitrate removal from surface runoff for for entire vfs (units: %)
    !! - partp_remove: Average particulate P removal from surface runoff for for entire vfs (units:
    !! - partp_remove: %)
    !! - solP_remove: Average soluble P removal from surface runoff for for entire vfs (units: %)
    !!

    ! Local variables
    real(real64) :: drain_vfs1, drain_vfs3, vfs_ratio1, vfs_ratio2

    integer(int64) :: j, k
    real(real64) :: sdrain_vfs1, drain_vfs2, area_vfs1, area_vfs2, vfs_depth1, &
      vfs_depth2, vfs_sed1, vfs_sed2, surq_remove1, surq_remove2, &
      surq_remove, sed_remove1, sed_remove2, sed_remove, remove1, &
      remove2, orgn_remove, surqno3_remove, partp_remove, solp_remove, &
      sedtrap, xrem

    j = indices_data%ihru

    if (indices_data%i == 100) then
      remove2=0
    end if

    ! Filter only if there is some surface runoff
    if (water_flux_data%surfq(j) > .0001) then

      ! Vfs comnposed of two sections one with more concentrated flow than the other

      ! Calculate drainage area of vfs 1 2 3 in ha
      drain_vfs1 = (1-conservation_data%vfscon(j))* topology_data%hru_ha(j)
      drain_vfs2 = ((1-conservation_data%vfsch(j)) * conservation_data%vfscon(j))* topology_data%hru_ha(j)
      drain_vfs3 = conservation_data%vfscon(j) * conservation_data%vfsch(j) * topology_data%hru_ha(j)

      ! Calculate area of vfs 1 and 2 in ha
      area_vfs1 = topology_data%hru_ha(j) * 0.9 / conservation_data%vfsratio(j)
      area_vfs2 = topology_data%hru_ha(j) * 0.1 / conservation_data%vfsratio(j)

      ! Calculate drainage area to vfs area ratio (unitless)
      vfs_ratio1 = drain_vfs1/area_vfs1
      vfs_ratio2 = drain_vfs2/area_vfs2

      ! Calculate runoff depth over buffer area in mm
      vfs_depth1 = vfs_ratio1 * water_flux_data%surfq(j)
      vfs_depth2 = vfs_ratio2 * water_flux_data%surfq(j)

      ! Calculate sediment loading over buffer area in kg/m^2
      vfs_sed1 = (sediment_data%sedyld(j) / topology_data%hru_ha(j) * 1000 * drain_vfs1) / &
        (area_vfs1 * 10000)
      vfs_sed2 = (sediment_data%sedyld(j) / topology_data%hru_ha(j) * 1000 * drain_vfs2) / &
        (area_vfs2 * 10000)

      ! Calculate Runoff Removal by vfs (used for nutrient removal estimation only) based on runoff depth and ksat
      ! Based on vfsmod simulations

      surq_remove1 = 75.8 - 10.8 * log(vfs_depth1)+25.9*log(soil_data%sol_k(1, j))
      if (surq_remove1 > 100.) surq_remove1 = 100.
      if (surq_remove1 < 0.) surq_remove1 = 0.

      surq_remove2 = 75.8 - 10.8 * log(vfs_depth2)+25.9*log(soil_data%sol_k(1, j))
      if (surq_remove2 > 100.) surq_remove2 = 100.
      if (surq_remove2 < 0.) surq_remove2 = 0.

      surq_remove = (surq_remove1 * drain_vfs1 + surq_remove2 &
        * drain_vfs2)/topology_data%hru_ha(j)

      ! Calculate sediment Removal
      ! Based on measured data from literature

      sed_remove1 = 79.0 - 1.04 * vfs_sed1 + 0.213 * surq_remove1
      if (sed_remove1 > 100.) sed_remove1 = 100.
      if (sed_remove1 < 0.) sed_remove1 = 0.

      sed_remove2 = 79.0 - 1.04 * vfs_sed2 + 0.213 * surq_remove1
      if (sed_remove2 > 100.) sed_remove2 = 100.
      if (sed_remove2 < 0.) sed_remove2 = 0.

      sed_remove = (sed_remove1 * drain_vfs1 + sed_remove2 &
        * drain_vfs2)/topology_data%hru_ha(j)

      sediment_data%sedyld(j) = sediment_data%sedyld(j) * (1. - sed_remove / 100.)
      sediment_data%sedyld(j) = max(0., sediment_data%sedyld(j))

      sedtrap = sediment_data%sedyld(j) * sed_remove / 100.
      xrem = 0.

      if (sedtrap <= sediment_data%lagyld(j)) then
        sediment_data%lagyld(j) = sediment_data%lagyld(j) - sedtrap
      else
        xrem = sedtrap - sediment_data%lagyld(j)
        sediment_data%lagyld(j) = 0.
        if (xrem <= sediment_data%sanyld(j)) then
          sediment_data%sanyld(j) = sediment_data%sanyld(j) - xrem
        else
          xrem = xrem - sediment_data%sanyld(j)
          sediment_data%sanyld(j) = 0.
          if (xrem <= sediment_data%sagyld(j)) then
            sediment_data%sagyld(j) = sediment_data%sagyld(j) - xrem
          else
            xrem = xrem - sediment_data%sagyld(j)
            sediment_data%sagyld(j) = 0.
            if (xrem <= sediment_data%silyld(j)) then
              sediment_data%silyld(j) = sediment_data%silyld(j) - xrem
            else
              xrem = xrem - sediment_data%silyld(j)
              sediment_data%silyld(j) = 0.
              if (xrem <= sediment_data%clayld(j)) then
                sediment_data%clayld(j) = sediment_data%clayld(j) - xrem
              else
                xrem = xrem - sediment_data%clayld(j)
                sediment_data%clayld(j) = 0.
              end if
            end if
          end if
        end if
      end if
      sediment_data%sanyld(j) = max(0., sediment_data%sanyld(j))
      sediment_data%silyld(j) = max(0., sediment_data%silyld(j))
      sediment_data%clayld(j) = max(0., sediment_data%clayld(j))
      sediment_data%sagyld(j) = max(0., sediment_data%sagyld(j))
      sediment_data%lagyld(j) = max(0., sediment_data%lagyld(j))

      ! Calculate Organic Nitrogen Removal
      ! Based on measured data from literature

      remove1 = 0.036 * sed_remove1 ** 1.69
      if (remove1 > 100.) remove1 = 100.
      if (remove1 < 0.) remove1 = 0.

      remove2 = 0.036 * sed_remove2 ** 1.69
      if (remove2 > 100.) remove2 = 100.
      if (remove2 < 0.) remove2 = 0.

      orgn_remove = (remove1 * drain_vfs1 + remove2 &
        * drain_vfs2)/topology_data%hru_ha(j)
      nitrogen_data%sedorgn(j) = nitrogen_data%sedorgn(j) * (1. - orgn_remove / 100.)

      ! Calculate Nitrate removal from surface runoff
      ! Based on measured data from literature

      remove1 = 39.4 + 0.584 * surq_remove1
      if (remove1 > 100.) remove1 = 100.
      if (remove1 < 0.) remove1 = 0.

      remove2 = 39.4 + 0.584 * surq_remove2
      if (remove2 > 100.) remove2 = 100.
      if (remove2 < 0.) remove2 = 0.

      surqno3_remove = (remove1 * drain_vfs1 + remove2 &
        * drain_vfs2)/topology_data%hru_ha(j)
      nitrogen_data%surqno3(j) = nitrogen_data%surqno3(j) * (1. - surqno3_remove / 100.)

      ! Calculate Particulate P removal from surface runoff
      ! Based on measured data from literature

      remove1 = 0.903 * sed_remove1
      if (remove1 > 100.) remove1 = 100.
      if (remove1 < 0.) remove1 = 0.

      remove2 = 0.903 * sed_remove2
      if (remove2 > 100.) remove2 = 100.
      if (remove2 < 0.) remove2 = 0.

      partp_remove = (remove1 * drain_vfs1 + remove2 &
        * drain_vfs2)/topology_data%hru_ha(j)
      phosphorus_data%sedminpa(j) = phosphorus_data%sedminpa(j) * (1. - partp_remove / 100.)
      phosphorus_data%sedminps(j) = phosphorus_data%sedminps(j) * (1. - partp_remove / 100.)
      phosphorus_data%sedorgp(j) = phosphorus_data%sedorgp(j) * (1. - partp_remove / 100.)

      ! Calculate Soluble P removal from surface runoff
      ! DP% = - 6.14 + 1.13 Runoff%
      remove1 = 29.3 + 0.51 * surq_remove1
      if (remove1 > 100.) remove1 = 100.
      if (remove1 < 0.) remove1 = 0.

      remove2 = 29.3 + 0.51 * surq_remove2
      if (remove2 > 100.) remove2 = 100.
      if (remove2 < 0.) remove2 = 0.

      solp_remove = (remove1 * drain_vfs1 + remove2 &
        * drain_vfs2)/topology_data%hru_ha(j)
      phosphorus_data%surqsolp(j) = phosphorus_data%surqsolp(j) * (1. - solp_remove / 100.)

      ! Calculate pesticide removal
      ! Based on the sediment and runoff removal only
      if (pesticide_data%hrupest(j) == 1) then
        do k = 1, topology_data%npmx
          pesticide_data%pst_surq(k, j) = pesticide_data%pst_surq(k, j) * (1. - surq_remove / 100.)
          pesticide_data%pst_sed(k, j) = pesticide_data%pst_sed(k, j) * (1. - sed_remove / 100.)
        end do
      end if

      ! Compute filter strip reduction
      bacteria_data%bactrop = bacteria_data%bactrop * (1. - surq_remove / 100.)
      bacteria_data%bactrolp = bacteria_data%bactrolp * (1. - surq_remove / 100.)
      bacteria_data%bactsedp = bacteria_data%bactsedp * (1. - sed_remove / 100.)
      bacteria_data%bactsedlp = bacteria_data%bactsedlp * (1. - sed_remove / 100.)

      ! Summary calculations
      if (indices_data%curyr > control_data%nyskip) then
        bacteria_data%sbactrop = bacteria_data%sbactrop + bacteria_data%bactrop * topology_data%hru_dafr(j)
        bacteria_data%sbactrolp = bacteria_data%sbactrolp + bacteria_data%bactrolp * topology_data%hru_dafr(j)
        bacteria_data%sbactsedp = bacteria_data%sbactsedp + bacteria_data%bactsedp * topology_data%hru_dafr(j)
        bacteria_data%sbactsedlp = bacteria_data%sbactsedlp + bacteria_data%bactsedlp * topology_data%hru_dafr(j)
      end if
    end if

    return
  end subroutine filter
end module swat_filter_kernel
