module swat_confert_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: bacteria_data, carbon_data, control_data, indices_data, management_data, &
    & nitrogen_data, phosphorus_data, plant_data, topology_data, water_state_data
  implicit none
  private
  public :: confert
contains

  subroutine confert

    !> @brief This subroutine simulates a continuous fertilizer operation
    !!

    !! @details
    !! frt_t |
    !! gc |
    !! gc1 |
    !! @param[in] bacteria_data%bactkddb(:)
    !!     bacteria partition coefficient: 1: all bacteria in solution 0: all bacteria sorbed to
    !!     soil particles
    !! @param[in,out] bacteria_data%bactlp_plt(:)
    !!     less persistent bacteria on foliage (units: # colonies/ha)
    !! @param[in] bacteria_data%bactlpdb(:)
    !!     concentration of less persistent bacteria in manure(fertilizer) (units: # bact/kg man)
    !! @param[in,out] bacteria_data%bactlpq(:)
    !!     less persistent bacteria in soil solution (units: # colonies/ha)
    !! @param[in,out] bacteria_data%bactlps(:)
    !!     less persistent bacteria attached to soil particles (units: # colonies/ha)
    !! @param[in,out] bacteria_data%bactp_plt(:)
    !!     persistent bacteria on foliage (units: #colonies/ha)
    !! @param[in] bacteria_data%bactpdb(:)
    !!     concentration of persistent bacteria in manure(fertilizer) (units: # bact/kg man)
    !! @param[in,out] bacteria_data%bactpq(:)
    !!     persistent bacteria in soil solution (units: # colonies/ha)
    !! @param[in,out] bacteria_data%bactps(:)
    !!     persistent bacteria attached to soil particles (units: # colonies/ha)
    !! @param[in] management_data%cfrt_id(:)
    !!     manure (fertilizer) identification number from fert.dat
    !! @param[in] management_data%cfrt_kg(:)
    !!     dry weight of fertilizer/manure deposited on HRU daily (units: (kg/ha)/day)
    !! @param[in] indices_data%curyr
    !!     current year of simulation
    !! @param[in] nitrogen_data%fminn(:)
    !!     fraction of mineral N (NO3 + NH3) in fertilizer/manure (units: kg minN/kg frt)
    !! @param[in] phosphorus_data%fminp(:)
    !!     fraction of mineral P in fertilizer/manure (units: kg minP/kg frt)
    !! @param[in] nitrogen_data%fnh3n(:)
    !!     fraction of NH3-N in mineral N in fertilizer/manure (units: kg NH3-N/kg minN)
    !! @param[in] nitrogen_data%forgn(:)
    !!     fraction of organic N in fertilizer/manure (units: kg orgN/kg frt)
    !! @param[in] phosphorus_data%forgp(:)
    !!     fraction of organic P in fertilizer/manure (units: kg orgP/kg frt)
    !! @param[in,out] nitrogen_data%cfertn
    !!     total amount of nitrogen applied to soil during continuous fertilizer operation in HRU on
    !!     day (units: kg N/ha)
    !! @param[in,out] phosphorus_data%cfertp
    !!     total amount of phosphorus applied to soil during continuous fertilizer operation in HRU
    !!     on day (units: kg P/ha)
    !! @param[in] topology_data%hru_dafr(:)
    !!     fraction of watershed area in HRU (units: km**2/km**2)
    !! @param[in,out] management_data%icfrt(:)
    !!     continuous fert flag for HRU: 0 HRU currently not continuously fertilized 1 HRU currently
    !!     continuously fertilized
    !! @param[in] control_data%iida
    !!     day being simulated (current julian day (units: julian date)
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] plant_data%laiday(:)
    !!     leaf area index (units: m**2/m**2)
    !! @param[in,out] management_data%ncf(:)
    !!     sequence number of continuous fertilizer operation within the year
    !! @param[in,out] management_data%ndcfrt(:)
    !!     number of days HRU has been continuously fertilized (units: days)
    !! @param[in] management_data%fert_days(:)
    !!     number of days continuous fertilization will be simulated
    !! @param[in] management_data%nro(:)
    !!     sequence number of year in rotation
    !! @param[in] control_data%nyskip
    !!     number of years to skip output summarization and printing
    !! @param[in] plant_data%phuacc(:)
    !!     fraction of plant heat units accumulated continuous fertilization begins
    !! @param[in] soil_data%sol_bd(:,:)
    !!     bulk density of the soil (units: Mg/m**3)
    !! @param[in,out] nitrogen_data%sol_fon(:,:)
    !!     amount of nitrogen stored in the fresh organic (residue) pool (units: kg N/ha)
    !! @param[in,out] phosphorus_data%sol_fop(:,:)
    !!     amount of phosphorus stored in the fresh organic (residue) pool (units: kg P/ha)
    !! @param[in,out] nitrogen_data%sol_nh3(:,:)
    !!     amount of nitrogen stored in the ammonium pool in soil layer (units: kg N/ha)
    !! @param[in,out] nitrogen_data%sol_no3(:,:)
    !!     amount of nitrogen stored in the nitrate pool in soil layer (units: kg N/ha)
    !! @param[in,out] phosphorus_data%sol_solp(:,:)
    !!     amount of phosohorus stored in solution (units: kg P/ha)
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
    !! @param[out] management_data%ifrt_freq(:)
    !!     number of days between applications in continuous fertlizer operation (units: days)
    !! @par Local definitions
    !! - it: manure/fertilizer id number from fert.dat
    !! - j: HRU number
    !! - l: number of soil layer that manure is applied swf | xx |
    !! @par Called routines
    !! - Intrinsic: Max
    !! - SWAT: Erfc
    !!

    ! Local variables
    integer(int64) :: ifrt
    real(real64) :: orgc_f, rln, x1, x10, x8, xxx, xz, yy, yz, zz
    integer(int64) :: j, l, it
    real(real64) :: gc, gc1, frt_t
    if (control_data%inutr == 0) return

    j = indices_data%ihru

    ! If continuous fertilization not currently on, check to see if it is time
    ! To initialize continuous fertilization

    if (management_data%iday_fert(j) == management_data%ifrt_freq(j)) then
      ! Apply manure
      it = 0
      it = management_data%cfrt_id(j)
      if (management_data%cfrt_kg(j) > 0.) then
        l = 1
        if (carbon_data%cswat == 0 .or. carbon_data%cswat == 1) then
          nitrogen_data%sol_no3(l, j) = nitrogen_data%sol_no3(l, j) + management_data%cfrt_kg(j) * &
            (1. - nitrogen_data%fnh3n(it)) * nitrogen_data%fminn(it)
          nitrogen_data%sol_fon(l, j) = nitrogen_data%sol_fon(l, j) + management_data%cfrt_kg(j) * &
            nitrogen_data%forgn(it)
          nitrogen_data%sol_nh3(l, j) = nitrogen_data%sol_nh3(l, j) + management_data%cfrt_kg(j) * &
            nitrogen_data%fnh3n(it) * nitrogen_data%fminn(it)
          phosphorus_data%sol_solp(l, j) = phosphorus_data%sol_solp(l, j) + management_data%cfrt_kg(j) * &
            phosphorus_data%fminp(it)
          phosphorus_data%sol_fop(l, j) = phosphorus_data%sol_fop(l, j) + management_data%cfrt_kg(j) * &
            phosphorus_data%forgp(it)
        end if

        ! Add by zhang
        ! ========================
        if (carbon_data%cswat == 2) then
          phosphorus_data%sol_fop(l, j) = phosphorus_data%sol_fop(l, j) + management_data%cfrt_kg(j) * &
            phosphorus_data%forgp(it)
          nitrogen_data%sol_no3(l, j) = nitrogen_data%sol_no3(l, j) + management_data%cfrt_kg(j) * &
            (1. - nitrogen_data%fnh3n(it)) * nitrogen_data%fminn(it)
          nitrogen_data%sol_nh3(l, j) = nitrogen_data%sol_nh3(l, j) + management_data%cfrt_kg(j) * &
            nitrogen_data%fnh3n(it) * nitrogen_data%fminn(it)
          phosphorus_data%sol_solp(l, j) = phosphorus_data%sol_solp(l, j) + management_data%cfrt_kg(j) * &
            phosphorus_data%fminp(it)

          orgc_f = 0.35
          ! X1 fertilizer attributed to fresh carbon & nitrogen pool
          x1 = management_data%cfrt_kg(j)
          x8 = x1 * orgc_f
          rln = .175 *(orgc_f)/(nitrogen_data%fminn(it) + nitrogen_data%forgn(it) + 1.e-5)
          x10 = .85-.018*rln
          if (x10<0.01) then
            x10 = 0.01
          else
            if (x10 > .7) then
              x10 = .7
            end if
          end if
          xxx = x8 * x10
          carbon_data%sol_lmc(l, j) = carbon_data%sol_lmc(l, j) + xxx
          yy = x1 * x10
          carbon_data%sol_lm(l, j) = carbon_data%sol_lm(l, j) + yy
          ! FIXME: The original SWAT2012 code uses ifrt here without assigning it.
          ! The configured fertilizer ID is already stored in it.
          zz = x1 *nitrogen_data%forgn(ifrt) * x10
          carbon_data%sol_lmn(l, j) = carbon_data%sol_lmn(l, j) + zz
          carbon_data%sol_lsn(l, j) = carbon_data%sol_lsn(l, j) + x1 &
            *nitrogen_data%forgn(it) -zz
          xz = x1 *orgc_f-xxx
          carbon_data%sol_lsc(l, j) = carbon_data%sol_lsc(l, j) + xz
          carbon_data%sol_lslc(l, j) = carbon_data%sol_lslc(l, j) + xz * .175
          carbon_data%sol_lslnc(l, j) = carbon_data%sol_lslnc(l, j) + xz * (1.-.175)
          yz = x1 - yy
          carbon_data%sol_ls(l, j) = carbon_data%sol_ls(l, j) + yz
          carbon_data%sol_lsl(l, j) = carbon_data%sol_lsl(l, j) + yz*.175

          nitrogen_data%sol_fon(l, j) = carbon_data%sol_lmn(l, j) + carbon_data%sol_lsn(l, j)

        end if
        ! Add by zhang
        ! ========================

        ! Add bacteria - (cells/t*t/ha + 10t/m^3*mm*cells/t)/(t/ha + 10t/m^3*mm)
        ! Calculate ground cover
        gc = 0.
        gc = (1.99532 - erfc(1.333 * plant_data%laiday(j) - 2.)) / 2.1
        if (gc < 0.) gc = 0.

        gc1 = 1. - gc

        frt_t = 0.
        frt_t = bacteria_data%bact_swf * management_data%cfrt_kg(j) / 1000.

        bacteria_data%bactp_plt(j) = gc * bacteria_data%bactpdb(it) * frt_t * 100. + &
          bacteria_data%bactp_plt(j)
        bacteria_data%bactlp_plt(j) = gc * bacteria_data%bactlpdb(it) * frt_t * 100. + &
          bacteria_data%bactlp_plt(j)

        bacteria_data%bactpq(j) = gc1 * bacteria_data%bactpdb(it)  * frt_t * 100. + bacteria_data%bactpq(j)
        bacteria_data%bactpq(j) = bacteria_data%bactkddb(it) * bacteria_data%bactpq(j)

        bacteria_data%bactps(j) = gc1 * bacteria_data%bactpdb(it) * frt_t * 100. + bacteria_data%bactps(j)
        bacteria_data%bactps(j) = (1. - bacteria_data%bactkddb(it)) * bacteria_data%bactps(j)

        bacteria_data%bactlpq(j) = gc1 * bacteria_data%bactlpdb(it) * frt_t * 100. + bacteria_data%bactlpq(j)
        bacteria_data%bactlpq(j) = bacteria_data%bactkddb(it) * bacteria_data%bactlpq(j)

        bacteria_data%bactlps(j) = gc1 * bacteria_data%bactlpdb(it) * frt_t * 100. + bacteria_data%bactlps(j)
        bacteria_data%bactlps(j) = (1. - bacteria_data%bactkddb(it)) * bacteria_data%bactlps(j)

      end if

      ! Reset frequency counter
      management_data%iday_fert(j) = 1

      ! Summary calculations
      nitrogen_data%cfertn = nitrogen_data%cfertn + management_data%cfrt_kg(j) * &
        (nitrogen_data%fminn(it) + nitrogen_data%forgn(it))
      phosphorus_data%cfertp = phosphorus_data%cfertp + management_data%cfrt_kg(j) * &
        (phosphorus_data%fminp(it) + phosphorus_data%forgp(it))
      nitrogen_data%tcfrtn(j) = nitrogen_data%tcfrtn(j) + nitrogen_data%cfertn
      phosphorus_data%tcfrtp(j) = phosphorus_data%tcfrtp(j) + phosphorus_data%cfertp

      if (indices_data%curyr > control_data%nyskip) then
        nitrogen_data%wshd_ftotn = nitrogen_data%wshd_ftotn + management_data%cfrt_kg(j) * &
          topology_data%hru_dafr(j) * (nitrogen_data%fminn(it) + nitrogen_data%forgn(it))
        nitrogen_data%wshd_forgn = nitrogen_data%wshd_forgn + management_data%cfrt_kg(j) * &
          topology_data%hru_dafr(j) * nitrogen_data%forgn(it)
        nitrogen_data%wshd_fno3 = nitrogen_data%wshd_fno3 + management_data%cfrt_kg(j) * &
          topology_data%hru_dafr(j) * nitrogen_data%fminn(it) * (1. - nitrogen_data%fnh3n(it))
        nitrogen_data%wshd_fnh3 = nitrogen_data%wshd_fnh3 + management_data%cfrt_kg(j) * topology_data%hru_dafr(j) &
          * nitrogen_data%fminn(it) * nitrogen_data%fnh3n(it)
        phosphorus_data%wshd_ftotp = phosphorus_data%wshd_ftotp + management_data%cfrt_kg(j) * &
          topology_data%hru_dafr(j) * (phosphorus_data%fminp(it) + phosphorus_data%forgp(it))
        phosphorus_data%wshd_fminp = phosphorus_data%wshd_fminp + management_data%cfrt_kg(j) * &
          topology_data%hru_dafr(j) * phosphorus_data%fminp(it)
        phosphorus_data%wshd_forgp = phosphorus_data%wshd_forgp + management_data%cfrt_kg(j) * &
          topology_data%hru_dafr(j) * phosphorus_data%forgp(it)
      end if

      if (management_data%imgt ==1) then
        write (143, 1000) topology_data%subnum(j), topology_data%hruno(j), control_data%iyr, indices_data%i_mo, control_data%iida, &
          topology_data%hru_km(j), "         ", &
          "CONT FERT", plant_data%phubase(j), plant_data%phuacc(j), water_state_data%sol_sw(j), plant_data%bio_ms(j), &
          plant_data%sol_rsd(1, j), nitrogen_data%sol_sumno3(j), phosphorus_data%sol_sumsolp(j), management_data%cfrt_kg(j)
      end if

    else
      management_data%iday_fert(j) = management_data%iday_fert(j) + 1
    end if

    ! Check to set if continuous fertilizer period is over
    if (management_data%ndcfrt(j) == management_data%fert_days(j)) then
      management_data%icfrt(j) = 0
      management_data%ndcfrt(j) = 0
      management_data%iday_fert(j) = 0
      management_data%ncf(j) = management_data%ncf(j) + 1
    end if

    1000 format (a5, 1x, a4, 3i6, 1x, e10.5, 1x, 2a15, 7f10.2, 20x, f10.2)
    return
  end subroutine confert
end module swat_confert_kernel
