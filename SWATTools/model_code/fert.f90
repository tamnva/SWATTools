module swat_fert_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: bacteria_data, carbon_data, control_data, indices_data, management_data, &
    & nitrogen_data, phosphorus_data, plant_data, topology_data
  implicit none
  private
  public :: fert
contains

  subroutine fert

    !> @brief This subroutine applies N and P specified by date and Amount in the management file (.mgt)
    !!

    !! @details
    !! frt_t |
    !! gc |
    !! gc1 |
    !! @param[in] bacteria_data%bactkddb(:)
    !!     fraction of bacteria in solution (the remaining fraction is sorbed to soil particles)
    !! @param[in,out] bacteria_data%bactlp_plt(:)
    !!     less persistent bacteria on foliage (units: # cfu/m^2)
    !! @param[in] bacteria_data%bactlpdb(:)
    !!     concentration of less persistent bacteria in fertilizer (units: # cfu/g frt)
    !! @param[in] bacteria_data%bactpdb(:)
    !!     concentration of persistent bacteria in fertilizer (units: # cfu/g frt)
    !! @param[in,out] bacteria_data%bactlpq(:)
    !!     less persistent bacteria in soil solution (units: # cfu/m^2)
    !! @param[in,out] bacteria_data%bactlps(:)
    !!     less persistent bacteria attached to soil particles (units: # cfu/m^2)
    !! @param[in,out] bacteria_data%bactp_plt(:)
    !!     persistent bacteria on foliage (units: # cfu/m^2)
    !! @param[in,out] bacteria_data%bactpq(:)
    !!     persistent bacteria in soil solution (units: # cfu/m^2)
    !! @param[in,out] bacteria_data%bactps(:)
    !!     persistent bacteria attached to soil particles (units: # cfu/m^2)
    !! @param[in] indices_data%curyr
    !!     current year of simulation
    !! @param[in,out] nitrogen_data%fertn
    !!     total amount of nitrogen applied to soil in HRU on day (units: kg N/ha)
    !! @param[in,out] phosphorus_data%fertp
    !!     total amount of phosphorus applied to soil in HRU on day (units: kg P/ha)
    !! @param[in] nitrogen_data%fminn(:)
    !!     fraction of fertilizer that is mineral N (NO3 + NH4) (units: kg minN/kg frt)
    !! @param[in] phosphorus_data%fminp(:)
    !!     fraction of fertilizer that is mineral P (units: kg minP/kg frt)
    !! @param[in] nitrogen_data%fnh3n(:)
    !!     fraction of mineral N in fertilizer that is NH3-N (units: kgNH3-N/kgminN)
    !! @param[in] nitrogen_data%forgn(:)
    !!     fraction of fertilizer that is organic N (units: kg orgN/kg frt)
    !! @param[in] phosphorus_data%forgp(:)
    !!     fraction of fertilizer that is organic P (units: kg orgP/kg frt)
    !! @param[in] management_data%frt_kg
    !!     amount of fertilizer applied to HRU (units: kg/ha)
    !! @param[in] management_data%frt_surface
    !!     fraction of fertilizer which is applied to the top 10 mm of soil (the remaining fraction
    !!     is applied to first soil layer)
    !! @param[in] topology_data%hru_dafr(:)
    !!     fraction of watershed area in HRU (units: km2/km2)
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] plant_data%laiday(:)
    !!     leaf area index (units: m**2/m**2)
    !! @param[in,out] management_data%nfert(:)
    !!     sequence number of fertilizer application within the year
    !! @param[in] management_data%nro(:)
    !!     sequence number of year in rotation
    !! @param[in] control_data%nyskip
    !!     number of years to not print/summarize output
    !! @param[in,out] nitrogen_data%sol_aorgn(:,:)
    !!     amount of nitrogen stored in the active organic (humic) nitrogen pool (units: kg N/ha)
    !! @param[in] soil_data%sol_bd(1,:)
    !!     bulk density of top soil layer in HRU (units: Mg/m^3)
    !! @param[in,out] nitrogen_data%sol_fon(:,:)
    !!     amount of nitrogen stored in the fresh organic (residue) pool (units: kg N/ha)
    !! @param[in,out] phosphorus_data%sol_fop(:,:)
    !!     amount of phosphorus stored in the fresh organic (residue) pool (units: kg P/ha)
    !! @param[in,out] nitrogen_data%sol_nh3(:,:)
    !!     amount of nitrogen stored in the ammonium pool in soil layer (units: kg N/ha)
    !! @param[in,out] nitrogen_data%sol_no3(:,:)
    !!     amount of nitrogen stored in the nitrate pool in soil layer (units: kg N/ha)
    !! @param[in,out] phosphorus_data%sol_orgp(:,:)
    !!     amount of phosphorus stored in the organic P pool (units: kg P/ha)
    !! @param[in,out] phosphorus_data%sol_solp(:,:)
    !!     amount of inorganic phosohorus stored in solution (units: kg P/ha)
    !! @param[in] soil_data%sol_z(:,:)
    !!     depth to bottom of soil layer (units: mm)
    !! @param[in,out] phosphorus_data%wshd_fminp
    !!     average annual amount of mineral P applied in watershed (units: kg P/ha)
    !! @param[in,out] nitrogen_data%wshd_fnh3
    !!     average annual amount of NH3-N applied in watershed (units: kg N/ha)
    !! @param[in,out] nitrogen_data%wshd_fno3
    !!     average annual amount of NO3-N applied in watershed (units: kg N/ha)
    !! @param[in,out] wshd_orgn
    !!     average annual amount of organic N applied in watershed (units: kg N/ha)
    !! @param[in,out] wshd_orgp
    !!     average annual amount of organic P applied in watershed (units: kg P/ha)
    !! @param[in,out] nitrogen_data%wshd_ftotn
    !!     average annual amount of N (mineral & organic) applied in watershed (units: kg N/ha)
    !! @param[in,out] phosphorus_data%wshd_ftotp
    !!     average annual amount of P (mineral & organic) applied in watershed (units: kg P/ha)
    !! @par Local definitions
    !! - j: HRU number
    !! - l: counter (soil layer #)
    !! - rtof: weighting factor used to partition the organic N & P content of the fertilizer
    !! - rtof: between the fresh organic and the active organic pools
    !! - xx: fraction of fertilizer applied to layer
    !! @par Called routines
    !! - SWAT: Erfc
    !!


    ! Local variables
    real(real64), parameter :: rtof=0.5
    integer(int64) :: j, l, ifrt
    real(real64) :: xx, gc, gc1, frt_t

    ! Added by zhang
    ! ======================
    real(real64) :: x1, x8, x10, xxx, yy, zz, xz, yz, rln, orgc_f
    if (control_data%inutr == 0) return
    x1 = 0.
    x8 = 0.
    x10 = 0.
    xxx = 0.
    yy = 0.
    zz = 0.
    xz = 0.
    yz = 0.
    rln = 0.
    orgc_f = 0.
    ! Added by zhang
    ! ======================

    j = indices_data%ihru

    ifrt = management_data%ifrttyp

    do l = 1, 2
      xx = 0.
      if (l == 1) then
        xx = management_data%frt_surface
      else
        xx = 1. - management_data%frt_surface
      end if

      nitrogen_data%sol_no3(l, j) = nitrogen_data%sol_no3(l, j) + xx * management_data%frt_kg                    * &
        (1. - nitrogen_data%fnh3n(ifrt)) * nitrogen_data%fminn(ifrt)

      if (carbon_data%cswat == 0) then
        nitrogen_data%sol_fon(l, j) = nitrogen_data%sol_fon(l, j) + rtof * xx * &
          management_data%frt_kg                    * nitrogen_data%forgn(ifrt)
        nitrogen_data%sol_aorgn(l, j) = nitrogen_data%sol_aorgn(l, j) + (1. - rtof) * xx * &
          management_data%frt_kg                    * nitrogen_data%forgn(ifrt)
        phosphorus_data%sol_fop(l, j) = phosphorus_data%sol_fop(l, j) + rtof * xx * &
          management_data%frt_kg                    * phosphorus_data%forgp(ifrt)
        phosphorus_data%sol_orgp(l, j) = phosphorus_data%sol_orgp(l, j) + (1. - rtof) * xx * &
          management_data%frt_kg                    * phosphorus_data%forgp(ifrt)
      end if
      if (carbon_data%cswat == 1) then
        carbon_data%sol_mc(l, j) = carbon_data%sol_mc(l, j) + xx * management_data%frt_kg                    * &
          nitrogen_data%forgn(ifrt) * 10.
        carbon_data%sol_mn(l, j) = carbon_data%sol_mn(l, j) + xx * management_data%frt_kg                    * &
          nitrogen_data%forgn(ifrt)
        carbon_data%sol_mp(l, j) = carbon_data%sol_mp(l, j) + xx * management_data%frt_kg                    * &
          phosphorus_data%forgp(ifrt)
      end if

      ! By Zhang for C/N cycling
      ! ===========================
      if (carbon_data%cswat == 2) then
        ! Frt_kg(nro(j),nfert(j),j) * forgn(ifrt)
        phosphorus_data%sol_fop(l, j) = phosphorus_data%sol_fop(l, j) + rtof * xx * &
          management_data%frt_kg * phosphorus_data%forgp(ifrt)
        phosphorus_data%sol_orgp(l, j) = phosphorus_data%sol_orgp(l, j) + (1. - rtof) * xx * &
          management_data%frt_kg * phosphorus_data%forgp(ifrt)

        ! Allocate organic fertilizer to Slow (SWAT_active) N pool;
        carbon_data%sol_hsn(l, j) = carbon_data%sol_hsn(l, j) + (1. - rtof) * xx * &
          management_data%frt_kg * nitrogen_data%forgn(ifrt)
        nitrogen_data%sol_aorgn(l, j) = carbon_data%sol_hsn(l, j)

        ! Orgc_f is the fraction of organic carbon in fertilizer
        ! For most fertilziers this value is set to 0.
        orgc_f = 0.0
        ! X1 is fertlizer applied to layer (kg/ha)
        ! Xx is fraction of fertilizer applied to layer
        x1 = xx * management_data%frt_kg
        ! X8: organic carbon applied (kg C/ha)
        x8 = x1 * orgc_f
        ! RLN is calculated as a function of C:N ration in fertilizer
        rln = .175 *(orgc_f)/(nitrogen_data%fminn(ifrt) + nitrogen_data%forgn(ifrt) + 1.e-5)

        ! X10 is the fraction of carbon in fertilizer that is allocated to metabolic litter C pool
        x10 = .85-.018*rln
        if (x10<0.01) then
          x10 = 0.01
        else
          if (x10 > .7) then
            x10 = .7
          end if
        end if

        ! XXX is the amount of organic carbon allocated to metabolic litter C pool
        xxx = x8 * x10
        carbon_data%sol_lmc(l, j) = carbon_data%sol_lmc(l, j) + xxx
        ! YY is the amount of fertilizer (including C and N) allocated into metabolic litter SOM pool
        yy = x1 * x10
        carbon_data%sol_lm(l, j) = carbon_data%sol_lm(l, j) + yy

        ! ZZ is amount of organic N allocated to metabolic litter N pool
        zz = x1 *rtof *nitrogen_data%forgn(ifrt) * x10

        carbon_data%sol_lmn(l, j) = carbon_data%sol_lmn(l, j) + zz

        ! Remaining organic N is llocated to structural litter N pool
        carbon_data%sol_lsn(l, j) = carbon_data%sol_lsn(l, j) + x1 &
          *nitrogen_data%forgn(ifrt) -zz
        ! XZ is the amount of organic carbon allocated to structural litter C pool
        xz = x1 *orgc_f-xxx
        carbon_data%sol_lsc(l, j) = carbon_data%sol_lsc(l, j) + xz

        ! Assuming lignin C fraction of organic carbon to be 0.175; updating lignin amount in strucutral litter pool
        carbon_data%sol_lslc(l, j) = carbon_data%sol_lslc(l, j) + xz * .175
        ! Non-lignin part of the structural litter C is also updated;
        carbon_data%sol_lslnc(l, j) = carbon_data%sol_lslnc(l, j) + xz * (1.-.175)

        ! YZ is the amount of fertilizer (including C and N) allocated into strucutre litter SOM pool
        yz = x1 - yy
        carbon_data%sol_ls(l, j) = carbon_data%sol_ls(l, j) + yz
        ! Assuming lignin fraction of the organic fertilizer allocated into structure litter SOM pool to be 0.175;
        ! Update lignin weight in structural litter.
        carbon_data%sol_lsl(l, j) = carbon_data%sol_lsl(l, j) + yz*.175

        nitrogen_data%sol_fon(l, j) = carbon_data%sol_lmn(l, j) + carbon_data%sol_lsn(l, j)


      end if
      ! By Zhang for C/N cycling
      ! ===========================

      nitrogen_data%sol_nh3(l, j) = nitrogen_data%sol_nh3(l, j) + xx * management_data%frt_kg                    * &
        nitrogen_data%fnh3n(ifrt) * nitrogen_data%fminn(ifrt)

      phosphorus_data%sol_solp(l, j) = phosphorus_data%sol_solp(l, j) + xx * management_data%frt_kg                    * &
        phosphorus_data%fminp(ifrt)

    end do

    ! Write statement for virgina/mari-vaughn study        !!!

    ! Add bacteria - #cfu/g * t(manure)/ha * 1.e6g/t * ha/10,000m^2 = 100.
    ! Calculate ground cover
    gc = 0.
    gc = (1.99532 - erfc(1.333 * plant_data%laiday(j) - 2.)) / 2.1
    if (gc < 0.) gc = 0.

    gc1 = 1. - gc

    frt_t = bacteria_data%bact_swf * management_data%frt_kg                    / 1000.

    bacteria_data%bactp_plt(j) = gc * bacteria_data%bactpdb(ifrt) * frt_t * 100. + bacteria_data%bactp_plt(j)
    bacteria_data%bactlp_plt(j) = gc * bacteria_data%bactlpdb(ifrt) * frt_t * 100. + bacteria_data%bactlp_plt(j)

    bacteria_data%bactpq(j) = gc1 * bacteria_data%bactpdb(ifrt) * frt_t * 100. + bacteria_data%bactpq(j)
    bacteria_data%bactpq(j) = bacteria_data%bactkddb(ifrt) * bacteria_data%bactpq(j)

    bacteria_data%bactps(j) = gc1 * bacteria_data%bactpdb(ifrt) * frt_t * 100. + bacteria_data%bactps(j)
    bacteria_data%bactps(j) = (1. - bacteria_data%bactkddb(ifrt)) * bacteria_data%bactps(j)

    bacteria_data%bactlpq(j) = gc1 * bacteria_data%bactlpdb(ifrt) * frt_t * 100. + bacteria_data%bactlpq(j)
    bacteria_data%bactlpq(j) = bacteria_data%bactkddb(ifrt) * bacteria_data%bactlpq(j)

    bacteria_data%bactlps(j) = gc1 * bacteria_data%bactlpdb(ifrt) * frt_t * 100. + bacteria_data%bactlps(j)
    bacteria_data%bactlps(j) = (1. - bacteria_data%bactkddb(ifrt)) * bacteria_data%bactlps(j)

    ! Summary calculations
    nitrogen_data%fertno3 = management_data%frt_kg * nitrogen_data%fminn(ifrt) * (1. - nitrogen_data%fnh3n(ifrt))
    nitrogen_data%fertnh3 = management_data%frt_kg * (nitrogen_data%fminn(ifrt) * nitrogen_data%fnh3n(ifrt))
    nitrogen_data%fertorgn = management_data%frt_kg * nitrogen_data%forgn(ifrt)
    phosphorus_data%fertsolp = management_data%frt_kg * phosphorus_data%fminp(ifrt)
    phosphorus_data%fertorgp = management_data%frt_kg * phosphorus_data%forgp(ifrt)
    nitrogen_data%fertn = nitrogen_data%fertn + (management_data%frt_kg                    + nitrogen_data%cfertn) * &
      (nitrogen_data%fminn(ifrt) + nitrogen_data%forgn(ifrt))

    phosphorus_data%fertp = phosphorus_data%fertp + (management_data%frt_kg                    + phosphorus_data%cfertp) * &
      (phosphorus_data%fminp(ifrt) + phosphorus_data%forgp(ifrt))

    nitrogen_data%tfertn(j) = nitrogen_data%tfertn(j) + nitrogen_data%fertn
    phosphorus_data%tfertp(j) = phosphorus_data%tfertp(j) + phosphorus_data%fertp

    if (indices_data%curyr > control_data%nyskip) then
      nitrogen_data%wshd_ftotn = nitrogen_data%wshd_ftotn + management_data%frt_kg                    * topology_data%hru_dafr(j) &
        * (nitrogen_data%fminn(ifrt) + nitrogen_data%forgn(ifrt))

      nitrogen_data%wshd_forgn = nitrogen_data%wshd_forgn + management_data%frt_kg                    * topology_data%hru_dafr(j) &
        * nitrogen_data%forgn(ifrt)

      nitrogen_data%wshd_fno3 = nitrogen_data%wshd_fno3 + management_data%frt_kg                    * topology_data%hru_dafr(j) * &
        nitrogen_data%fminn(ifrt) * (1. - nitrogen_data%fnh3n(ifrt))

      nitrogen_data%wshd_fnh3 = nitrogen_data%wshd_fnh3 + management_data%frt_kg                    * topology_data%hru_dafr(j) * &
        nitrogen_data%fminn(ifrt) * nitrogen_data%fnh3n(ifrt)

      phosphorus_data%wshd_ftotp = phosphorus_data%wshd_ftotp + management_data%frt_kg                    * topology_data%hru_dafr(j) &
        * (phosphorus_data%fminp(ifrt) + phosphorus_data%forgp(ifrt))

      phosphorus_data%wshd_fminp = phosphorus_data%wshd_fminp + management_data%frt_kg                    * topology_data%hru_dafr(j) &
        * phosphorus_data%fminp(ifrt)

      phosphorus_data%wshd_forgp = phosphorus_data%wshd_forgp + management_data%frt_kg                    * topology_data%hru_dafr(j) &
        * phosphorus_data%forgp(ifrt)

    end if

    ! Increase fertilizer sequence number by one
    management_data%nfert(j) = management_data%nfert(j) + 1

    return
  end subroutine fert
end module swat_fert_kernel
