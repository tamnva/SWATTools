module swat_nminrl_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: carbon_data, control_data, indices_data, nitrogen_data, phosphorus_data, &
    & plant_data, septic_data, soil_data, topology_data, water_state_data
  implicit none
  private
  public :: nminrl
contains

  subroutine nminrl

    !> @brief This subroutine estimates daily nitrogen and phosphorus
    !!
    !! @details
    !! Mineralization and immobilization considering fresh organic
    !! Material (plant residue) and active and stable humus material
    !! ca |
    !! @param[in] nitrogen_data%cmn
    !!     rate factor for humus mineralization on active organic N
    !! @param[in] indices_data%curyr
    !!     current year of simulation
    !! @param[in] topology_data%hru_dafr(:)
    !!     fraction of watershed area in HRU (units: km**2/km**2)
    !! @param[in] management_data%icr(:)
    !!     sequence number of crop grown within the current year
    !! @param[in] plant_data%idplt(:)
    !!     land cover code from crop.dat
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] nitrogen_data%nactfr
    !!     nitrogen active pool fraction. The fraction of organic nitrogen in the active pool.
    !! @param[in] management_data%nro(:)
    !!     sequence number of year in rotation
    !! @param[in] control_data%nyskip
    !!     number of years to skip output summarization and printing
    !! @param[in] plant_data%rsdco_pl(:)
    !!     plant residue decomposition coefficient. The fraction of residue which will decompose in
    !!     a day assuming optimal moisture, temperature, C:N ratio, and C:P ratio
    !! @param[in,out] nitrogen_data%sol_aorgn(:,:)
    !!     amount of nitrogen stored in the active organic (humic) nitrogen pool (units: kg N/ha)
    !! @param[in] carbon_data%sol_cbn(:,:)
    !!     percent organic carbon in soil layer (units: %)
    !! @param[in,out] nitrogen_data%sol_fon(:,:)
    !!     amount of nitrogen stored in the fresh organic (residue) pool (units: kg N/ha)
    !! @param[in,out] phosphorus_data%sol_fop(:,:)
    !!     amount of phosphorus stored in the fresh organic (residue) pool (units: kg P/ha)
    !! @param[in] soil_data%sol_nly(:)
    !!     number of layers in soil profile
    !! @param[in,out] nitrogen_data%sol_no3(:,:)
    !!     amount of nitrogen stored in the nitrate pool in soil layer (units: kg N/ha)
    !! @param[in,out] nitrogen_data%sol_orgn(:,:)
    !!     amount of nitrogen stored in the stable organic N pool (units: kg N/ha)
    !! @param[in,out] phosphorus_data%sol_orgp(:,:)
    !!     amount of phosphorus stored in the organic P pool in soil layer (units: kg P/ha)
    !! @param[in,out] plant_data%sol_rsd(:,:)
    !!     amount of organic matter in the soil classified as residue (units: kg/ha)
    !! @param[in,out] phosphorus_data%sol_solp(:,:)
    !!     amount of phosohorus stored in solution (units: kg P/ha)
    !! @param[in] water_state_data%sol_st(:,:)
    !!     amount of water stored in the soil layer on current day (units: mm H2O)
    !! @param[in] soil_data%sol_tmp(:,:)
    !!     daily average temperature of soil layer (units: deg C)
    !! @param[in] soil_data%sol_ul(:,:)
    !!     amount of water held in the soil layer at saturation (units: mm H2O)
    !! @param[in,out] nitrogen_data%wshd_dnit
    !!     average annual amount of nitrogen lost from nitrate pool due to denitrification in
    !!     watershed (units: kg N/ha)
    !! @param[in,out] nitrogen_data%wshd_hmn
    !!     average annual amount of nitrogen moving from active organic to nitrate pool in watershed
    !!     (units: kg N/ha)
    !! @param[in,out] phosphorus_data%wshd_hmp
    !!     average annual amount of phosphorus moving from organic to labile pool in watershed
    !!     (units: kg P/ha)
    !! @param[in,out] nitrogen_data%wshd_rmn
    !!     average annual amount of nitrogen moving from fresh organic (residue) to nitrate and
    !!     active organic pools in watershed (units: kg N/ha)
    !! @param[in,out] phosphorus_data%wshd_rmp
    !!     average annual amount of phosphorus moving from fresh organic (residue) to labile and
    !!     organic pools in watershed (units: kg P/ha)
    !! @param[in,out] nitrogen_data%wshd_rwn
    !!     average annual amount of nitrogen moving from active organic to stable organic pool in
    !!     watershed (units: kg N/ha)
    !! @param[out] nitrogen_data%hmntl
    !!     amount of nitrogen moving from active organic to nitrate pool in soil profile on current
    !!     day in HRU (units: kg N/ha)
    !! @param[out] phosphorus_data%hmptl
    !!     amount of phosphorus moving from the organic to labile pool in soil profile on current
    !!     day in HRU (units: kg P/ha)
    !! @param[out] nitrogen_data%rmn2tl
    !!     amount of nitrogen moving from the fresh organic (residue) to the nitrate(80%) and active
    !!     organic(20%) pools in soil profile on current day in HRU (units: kg N/ha)
    !! @param[out] phosphorus_data%rmptl
    !!     amount of phosphorus moving from the fresh organic (residue) to the labile(80%) and
    !!     organic(20%) pools in soil profile on current day in HRU (units: kg P/ha)
    !! @param[out] nitrogen_data%rwntl
    !!     amount of nitrogen moving from active organic to stable organic pool in soil profile on
    !!     current day in HRU (units: kg N/ha)
    !! @param[out] nitrogen_data%wdntl
    !!     amount of nitrogen lost from nitrate pool by denitrification in soil profile on current
    !!     day in HRU (units: kg N/ha)
    !! @par Local definitions
    !! - cdg: soil temperature factor nitrogen_data%cdn | cnr | cnrf | cpr | cprf |
    !! - csf: combined temperature/soil water factor decr |
    !! - hmn: amount of nitrogen moving from active organic nitrogen pool to nitrate pool in layer
    !! - hmn: (units: kg N/ha)
    !! - hmp: amount of phosphorus moving from the organic pool to the labile pool in layer (units:
    !! - hmp: kg P/ha)
    !! - j: HRU number
    !! - k: counter (soil layer)
    !! - kk: soil layer used to compute soil water and soil temperature factors r4 | rdc |
    !! - rmn1: amount of nitrogen moving from fresh organic to nitrate(80%) and active organic(20%)
    !! - rmn1: pools in layer (units: kg N/ha)
    !! - rmp: amount of phosphorus moving from fresh organic to labile(80%) and organic(20%) pools
    !! - rmp: in layer (units: kg P/ha)
    !! - rwn: amount of nitrogen moving from active organic to stable organic pool in layer (units:
    !! - rwn: kg N/ha)
    !! - nitrogen_data%sdnco: denitrification threshold: fraction of field capacity
    !! - sut: soil water factor
    !! - wdn: amount of nitrogen lost from nitrate pool in layer due to denitrification (units: kg
    !! - wdn: N/ha)
    !! - xx: variable to hold intermediate calculation result (units: varies)
    !! @par Called routines
    !! - Intrinsic: Max, Exp, Sqrt, Min, abs
    !!


    ! Local variables
    integer(int64) :: j, k, kk
    real(real64) :: rmn1, rmp, xx, csf, rwn, hmn, hmp, r4, cnr, cnrf, cpr
    real(real64) :: cprf, ca, decr, rdc, wdn, cdg, sut

    j = indices_data%ihru

    do k = 1, soil_data%sol_nly(j)

      kk =0
      if (k == 1) then
        kk = 2
      else
        kk = k
      end if

      ! Mineralization can occur only if temp above 0 deg
      if (soil_data%sol_tmp(kk, j) > 0.) then
        ! Compute soil water factor
        sut = 0.
        ! Change for domain error 1/29/09 gsm check with Jeff !!!
        if (water_state_data%sol_st(kk, j) < 0.) water_state_data%sol_st(kk, j) = .0000001
        sut = .1 + .9 * sqrt(water_state_data%sol_st(kk, j) / soil_data%sol_fc(kk, j))
        sut = max(.05, sut)

        ! Compute soil temperature factor
        xx = 0.
        cdg = 0.
        xx = soil_data%sol_tmp(kk, j)
        cdg = .9 * xx / (xx + exp(9.93 - .312 * xx)) + .1
        cdg = max(.1, cdg)

        ! Compute combined factor
        xx = 0.
        csf = 0.
        xx = cdg * sut
        if (xx < 0.) xx = 0.
        if (xx > 1.e6) xx = 1.e6
        csf = sqrt(xx)

        ! Compute flow from active to stable pools
        rwn = 0.
        rwn = .1e-4 * (nitrogen_data%sol_aorgn(k, j) * (1. / nitrogen_data%nactfr - 1.) - &
          nitrogen_data%sol_orgn(k, j))
        if (rwn > 0.) then
          rwn = min(rwn, nitrogen_data%sol_aorgn(k, j))
        else
          rwn = -(min(abs(rwn), nitrogen_data%sol_orgn(k, j)))
        end if
        nitrogen_data%sol_orgn(k, j) = max(1.e-6, nitrogen_data%sol_orgn(k, j) + rwn)
        nitrogen_data%sol_aorgn(k, j) = max(1.e-6, nitrogen_data%sol_aorgn(k, j) - rwn)

        ! Compute humus mineralization on active organic n
        hmn = 0.
        hmn = nitrogen_data%cmn(j) * csf * nitrogen_data%sol_aorgn(k, j)
        hmn = min(hmn, nitrogen_data%sol_aorgn(k, j))
        ! Compute humus mineralization on active organic p
        xx = 0.
        hmp = 0.
        xx = nitrogen_data%sol_orgn(k, j) + nitrogen_data%sol_aorgn(k, j)
        if (xx > 1.e-6) then
          hmp = 1.4 * hmn * phosphorus_data%sol_orgp(k, j) / xx
        else
          hmp = 0.
        end if
        hmp = min(hmp, phosphorus_data%sol_orgp(k, j))
        ! Move mineralized nutrients between pools
        nitrogen_data%sol_aorgn(k, j) = max(1.e-6, nitrogen_data%sol_aorgn(k, j) - hmn)
        nitrogen_data%sol_no3(k, j) = nitrogen_data%sol_no3(k, j) + hmn
        phosphorus_data%sol_orgp(k, j) = phosphorus_data%sol_orgp(k, j) - hmp
        phosphorus_data%sol_solp(k, j) = phosphorus_data%sol_solp(k, j) + hmp

        ! Compute residue decomp and mineralization of
        ! Fresh organic n and p (upper two layers only)
        rmn1 = 0.
        rmp = 0.
        if (k <= 2) then
          r4 = 0.
          r4 = .58 * plant_data%sol_rsd(k, j)

          if (nitrogen_data%sol_fon(k, j) + nitrogen_data%sol_no3(k, j) > 1.e-4) then
            cnr = 0.
            cnr = r4 / (nitrogen_data%sol_fon(k, j) + nitrogen_data%sol_no3(k, j))
            if (cnr > 500.) cnr = 500.
            cnrf = 0.
            cnrf = exp(-.693 * (cnr - 25.) / 25.)
          else
            cnrf = 1.
          end if

          if (phosphorus_data%sol_fop(k, j) + phosphorus_data%sol_solp(k, j) > 1.e-4) then
            cpr = 0.
            cpr = r4 / (phosphorus_data%sol_fop(k, j) + phosphorus_data%sol_solp(k, j))
            if (cpr > 5000.) cpr = 5000.
            cprf = 0.
            cprf = exp(-.693 * (cpr - 200.) / 200.)
          else
            cprf = 1.
          end if

          ca = 0.
          decr = 0.
          rdc = 0.
          ca = min(cnrf, cprf, 1.)
          if (plant_data%idplt(j) > 0) then
            decr = plant_data%rsdco_pl(plant_data%idplt(j)) * ca * csf
          else
            decr = 0.05
          end if
          decr = max(plant_data%decr_min, decr)
          decr = min(decr, 1.)
          plant_data%sol_rsd(k, j) = dmax1(1.e-6, plant_data%sol_rsd(k, j))
          rdc = decr * plant_data%sol_rsd(k, j)
          plant_data%sol_rsd(k, j) = plant_data%sol_rsd(k, j) - rdc
          if (plant_data%sol_rsd(k, j) < 0.) plant_data%sol_rsd(k, j) = 0.
          rmn1 = decr * nitrogen_data%sol_fon(k, j)
          phosphorus_data%sol_fop(k, j) = dmax1(1.e-6, phosphorus_data%sol_fop(k, j))
          rmp = decr * phosphorus_data%sol_fop(k, j)

          phosphorus_data%sol_fop(k, j) = phosphorus_data%sol_fop(k, j) - rmp
          nitrogen_data%sol_fon(k, j) = dmax1(1.e-6, nitrogen_data%sol_fon(k, j))
          nitrogen_data%sol_fon(k, j) = nitrogen_data%sol_fon(k, j) - rmn1
          nitrogen_data%sol_no3(k, j) = nitrogen_data%sol_no3(k, j) + .8 * rmn1
          nitrogen_data%sol_aorgn(k, j) = nitrogen_data%sol_aorgn(k, j) + .2 * rmn1
          phosphorus_data%sol_solp(k, j) = phosphorus_data%sol_solp(k, j) + .8 * rmp
          phosphorus_data%sol_orgp(k, j) = phosphorus_data%sol_orgp(k, j) + .2 * rmp
        end if
        ! Septic changes 1/28/09 gsm
        ! Compute denitrification
        wdn = 0.
        if (septic_data%i_sep(j) /= k .or. septic_data%isep_opt(j) /= 1) then
          if (sut >= nitrogen_data%sdnco(j)) then
            wdn = nitrogen_data%sol_no3(k, j) * (1. - exp(-nitrogen_data%cdn(j) * cdg * carbon_data%sol_cbn(k, j)))
          else
            wdn = 0.
          end if
          nitrogen_data%sol_no3(k, j) = nitrogen_data%sol_no3(k, j) - wdn
        end if
        ! Septic changes 1/28/09 gsm


        ! Summary calculations
        if (indices_data%curyr > control_data%nyskip) then
          nitrogen_data%wshd_hmn = nitrogen_data%wshd_hmn + hmn * topology_data%hru_dafr(j)
          nitrogen_data%wshd_rwn = nitrogen_data%wshd_rwn + rwn * topology_data%hru_dafr(j)
          phosphorus_data%wshd_hmp = phosphorus_data%wshd_hmp + hmp * topology_data%hru_dafr(j)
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
  end subroutine nminrl
end module swat_nminrl_kernel
