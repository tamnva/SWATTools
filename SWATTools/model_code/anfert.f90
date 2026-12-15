module swat_anfert_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: bacteria_data, carbon_data, control_data, indices_data, management_data, &
    & nitrogen_data, phosphorus_data, plant_data, soil_data, topology_data, water_state_data
  implicit none
  private
  public :: anfert
contains

  subroutine anfert

    !> @brief This subroutine automatically applies Nitrogen and Phosphorus when Nitrogen stress exceeds a user input threshhold.
    !!
    !! @param[in] nitrogen_data%fminn(:)
    !!     fraction of fertilizer which is mineral nitrogen (NO3 + NH3) (units: kg minN/kg frt)
    !! @param[in] phosphorus_data%fminp(:)
    !!     fraction of fertilizer which is mineral phosphorus (units: kg minP/kg frt)
    !! @param[in] nitrogen_data%fnh3n(:)
    !!     fraction of mineral N content of fertilizer which is NH3 (units: kg NH3-N/kg N)
    !! @param[in] nitrogen_data%forgn(:)
    !!     fraction of fertilizer which is organic nitrogen (units: kg orgN/kg frt)
    !! @param[in] phosphorus_data%forgp(:)
    !!     fraction of fertilizer which is organic phosphorus (units: kg orgP/kg frt)
    !! @param[in] management_data%afrt_surface(:)
    !!     fraction of fertilizer which is applied to top 10 mm of soil (the remaining fraction is
    !!     applied to first soil layer)
    !! @param[in] management_data%auto_nyr(:)
    !!     maximum NO3-N content allowed to be applied in one year by auto-fertilization (units: kg
    !!     NO3-N/ha)
    !! @param[in] management_data%auto_napp(:)
    !!     maximum NO3-N content allowed in one fertilizer application (units: kg NO3-N/ha)
    !! @param[in] management_data%auto_nstrs(:)
    !!     nitrogen stress factor which triggers auto fertilization
    !! @param[in,out] nitrogen_data%auton
    !!     amount of nitrogen applied in auto-fert application (units: kg N/ha)
    !! @param[in,out] phosphorus_data%autop
    !!     amount of phosphorus applied in auto-fert application (units: kg P/ha)
    !! @param[in] bacteria_data%bactkddb(:)
    !!     fraction of bacteria in solution (the remaining fraction is sorbed to soil particles)
    !! @param[in] bacteria_data%bactlpdb(:)
    !!     concentration of less persistent bacteria in fertilizer (units: # bact/kg frt)
    !! @param[in,out] bacteria_data%bactlpq(:)
    !!     less persistent bacteria in soil solution (units: # colonies/ha)
    !! @param[in,out] bacteria_data%bactlps(:)
    !!     less persistent bacteria attached to soil particles (units: # colonies/ha)
    !! @param[in] bacteria_data%bactpdb(:)
    !!     concentration of persistent bacteria in fertilizer (units: # bact/kg frt)
    !! @param[in,out] bacteria_data%bactpq(:)
    !!     persistent bacteria in soil solution (units: # colonies/ha)
    !! @param[in,out] bacteria_data%bactps(:)
    !!     persistent bacteria attached to soil particles (units: # colonies/ha)
    !! @param[in] indices_data%curyr
    !!     current year of simulation
    !! @param[in] topology_data%hru_dafr(:)
    !!     fraction of watershed area in HRU (units: km**2/km**2)
    !! @param[in] management_data%icr(:)
    !!     sequence number of crop grown within the current year
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] management_data%nro(:)
    !!     sequence number of year in rotation
    !! @param[in] control_data%nyskip
    !!     number of years of output summarization and printing to skip
    !! @param[in] plant_data%phuacc(:)
    !!     fraction of plant heat units accumulated
    !! @param[in] plant_data%plantn(:)
    !!     amount of nitrogen in plant biomass (units: kg N/ha)
    !! @param[in,out] nitrogen_data%sol_aorgn(:,:)
    !!     amount of nitrogen stored in the active organic (humic) nitrogen pool in soil layer
    !!     (units: kg N/ha)
    !! @param[in,out] nitrogen_data%sol_fon(:,:)
    !!     amount of nitrogen stored in the fresh organic (residue) pool in soil layer (units: kg
    !!     N/ha)
    !! @param[in,out] phosphorus_data%sol_fop(:,:)
    !!     amount of phosphorus stored in the fresh organic (residue) pool in soil layer (units: kg
    !!     P/ha)
    !! @param[in,out] nitrogen_data%sol_nh3(:,:)
    !!     amount of nitrogen stored in the ammonium pool in soil layer (units: kg N/ha)
    !! @param[in] soil_data%sol_nly(:)
    !!     number of layers in soil profile
    !! @param[in,out] nitrogen_data%sol_no3(:,:)
    !!     amount of nitrogen stored in the nitrate pool in soil layer (units: kg N/ha)
    !! @param[in,out] phosphorus_data%sol_orgp(:,:)
    !!     amount of phosphorus stored in the organic P pool in soil layer (units: kg P/ha)
    !! @param[in,out] phosphorus_data%sol_solp(:,:)
    !!     amount of phosohorus in solution in soil layer (units: kg P/ha)
    !! @param[in] plant_data%strsn(:)
    !!     fraction of potential plant growth achieved on the day where the reduction is caused by
    !!     nitrogen stress
    !! @param[in] plant_data%strsp(:)
    !!     fraction of potential plant growth achieved on the day where the reduction is caused by
    !!     phosphorus stress
    !! @param[in] plant_data%tnylda(:)
    !!     estimated/target nitrogen content of yield used in autofertilization (units: kg N/kg
    !!     yield)
    !! @param[in,out] phosphorus_data%wshd_fminp
    !!     average annual amount of mineral P applied in watershed (units: kg P/ha)
    !! @param[in,out] nitrogen_data%wshd_fnh3
    !!     average annual amount of NH3-N applied in watershed (units: kg N/ha)
    !! @param[in,out] nitrogen_data%wshd_fno3
    !!     average annual amount of NO3-N applied in watershed (units: kg N/ha)
    !! @param[in,out] nitrogen_data%wshd_forgn
    !!     average annual amount of organic N applied in watershed (units: kg N/ha)
    !! @param[in,out] phosphorus_data%wshd_forgp
    !!     average annual amount of organic P applied in watershed (units: kg P/ha)
    !! @param[in,out] nitrogen_data%wshd_ftotn
    !!     average annual amount of N (mineral & organic) applied in watershed (units: kg N/ha)
    !! @param[in,out] phosphorus_data%wshd_ftotp
    !!     average annual amount of P (mineral & organic) applied in watershed (units: kg P/ha)
    !! @param[out] nitrogen_data%anano3(:)
    !!     total amount of nitrogen applied during the year in auto-fertilization (units: kg N/ha)
    !! @param[out] nitrogen_data%tauton(:)
    !!     amount of N applied in autofert operation in year (units: kg N/ha)
    !! @param[out] phosphorus_data%tautop(:)
    !!     amount of P applied in autofert operation in year (units: kg P/ha)
    !! @par Local definitions
    !! - dwfert: amount of fertilizer to be applied to meet nitrogen requirement (units: kg fert/ha)
    !! - j: HRU number
    !! - ly: counter (soil layers)
    !! - plant_data%nstress: code for approach used to determine amount of nitrogen to HRU 0
    !! - plant_data%nstress: nitrogen target approach 1 annual max approach
    !! - rtoaf: weighting factor used to partition the organic N & P content of the fertilizer
    !! - rtoaf: between the fresh organic and the active organic pools
    !! - targn: target mineral N application (units: kg N/ha)
    !! - tfp: fraction of mineral P to be applied tpno3 | tsno3 | (units: kg minP/kg frt)
    !! - xx: fraction of total amount of fertilizer to be applied to layer
    !!

    ! Local variables
    real(real64) :: orgc_f, rln, x1, x10, x8, xxx, xz, yy, yz, zz

    real(real64), parameter :: rtoaf = 0.50
    integer(int64) :: j, ly, ifrt
    real(real64) :: tsno3, tpno3, dwfert, xx, targn, tfp

    j = indices_data%ihru

    ifrt = 0
    ifrt = management_data%iafrttyp(j)

    ! Determine amount of mineral N to be applied
    if (plant_data%strsn(j) < management_data%auto_nstrs(j)) then
      targn = 0.
      if (plant_data%nstress(j) == 0) then  ! N target approach
        tsno3 = 0.
        tpno3 = 0.
        do ly = 1, soil_data%sol_nly(j)
          tsno3 = tsno3 + nitrogen_data%sol_no3(ly, j) + nitrogen_data%sol_nh3(ly, j)
        end do
        tpno3 = plant_data%plantn(j)

        targn = plant_data%tnylda(j) - tsno3 - tpno3
        if (targn > management_data%auto_napp(j)) targn = management_data%auto_napp(j)
        if (targn < 0.) targn = 0.

        nitrogen_data%anano3(j) = nitrogen_data%anano3(j) + targn
        if (nitrogen_data%anano3(j) >= management_data%auto_nyr(j)) then
          targn = management_data%auto_nyr(j) - (nitrogen_data%anano3(j) - targn)
          if (targn < 0.) targn = 0.
          nitrogen_data%anano3(j) = management_data%auto_nyr(j)
        end if

      else  ! Annual max approach
        targn = management_data%auto_napp(j) * (1. - plant_data%phuacc(j))
        if (targn > management_data%auto_napp(j)) targn = management_data%auto_napp(j)

        nitrogen_data%anano3(j) = nitrogen_data%anano3(j) + targn
        if (nitrogen_data%anano3(j) >= management_data%auto_nyr(j)) then
          targn = management_data%auto_nyr(j) - (nitrogen_data%anano3(j) - targn)
          nitrogen_data%anano3(j) = management_data%auto_nyr(j)
        end if
      end if
      if (targn <= 1.e-6) return

      ! Add nutrients to soil based on nitrogen need
      dwfert = 0.
      if (nitrogen_data%fminn(ifrt) > 0.0001) then
        dwfert = targn / nitrogen_data%fminn(ifrt)
      else
        ! Naresh (npai@stone-env.com) commented this line on 4/12/2016
        ! For cases where fmin(ifrt) = 0 (e.g. for elemental P fertilizer)
        ! Setting this to targn, further edits made around line 317
        ! Dwfert = 0.
        dwfert = targn
      end if

      ! Add bacteria to surface layer
      bacteria_data%bactpq(j) = bacteria_data%bactpq(j) + bacteria_data%bactkddb(ifrt) * bacteria_data%bactpdb(ifrt) * dwfert
      bacteria_data%bactlpq(j) = bacteria_data%bactlpq(j) + bacteria_data%bactkddb(ifrt) * bacteria_data%bactlpdb(ifrt) * &
        dwfert
      bacteria_data%bactps(j) = bacteria_data%bactps(j) + (1. - bacteria_data%bactkddb(ifrt)) * bacteria_data%bactpdb(ifrt)* &
        dwfert
      bacteria_data%bactlps(j) = bacteria_data%bactlps(j) + (1. - bacteria_data%bactkddb(ifrt)) *bacteria_data%bactlpdb(ifrt) &
        * dwfert

      do ly = 1, 2
        xx = 0.
        if (ly == 1) then
          xx = management_data%afrt_surface(j)
        else
          xx = 1. - management_data%afrt_surface(j)
        end if

        nitrogen_data%sol_no3(ly, j) = nitrogen_data%sol_no3(ly, j) + xx * dwfert * nitrogen_data%fminn(ifrt) * &
          (1. - nitrogen_data%fnh3n(ifrt))
        nitrogen_data%sol_nh3(ly, j) = nitrogen_data%sol_nh3(ly, j) + xx * dwfert * nitrogen_data%fminn(ifrt) * &
          nitrogen_data%fnh3n(ifrt)

        if (carbon_data%cswat == 0) then
          nitrogen_data%sol_fon(ly, j) = nitrogen_data%sol_fon(ly, j) + rtoaf * xx * dwfert &
            * nitrogen_data%forgn(ifrt)
          nitrogen_data%sol_aorgn(ly, j) = nitrogen_data%sol_aorgn(ly, j) + (1. - rtoaf) * xx &
            * dwfert * nitrogen_data%forgn(ifrt)
          phosphorus_data%sol_fop(ly, j) = phosphorus_data%sol_fop(ly, j) + rtoaf * xx * dwfert &
            * phosphorus_data%forgp(ifrt)
          phosphorus_data%sol_orgp(ly, j) = phosphorus_data%sol_orgp(ly, j) + (1. - rtoaf) * xx * &
            dwfert* phosphorus_data%forgp(ifrt)
        end if
        if (carbon_data%cswat == 1) then
          carbon_data%sol_mc(ly, j) = carbon_data%sol_mc(ly, j) + xx * dwfert * nitrogen_data%forgn(ifrt)*10.
          carbon_data%sol_mn(ly, j) = carbon_data%sol_mn(ly, j) + xx * dwfert * nitrogen_data%forgn(ifrt)
          carbon_data%sol_mp(ly, j) = carbon_data%sol_mp(ly, j) + xx * dwfert * phosphorus_data%forgp(ifrt)
        end if

        ! Add by zhang
        ! =================
        if (carbon_data%cswat == 2) then
          phosphorus_data%sol_fop(ly, j) = phosphorus_data%sol_fop(ly, j) + rtoaf * xx * dwfert &
            * phosphorus_data%forgp(ifrt)
          phosphorus_data%sol_orgp(ly, j) = phosphorus_data%sol_orgp(ly, j) + (1. - rtoaf) * xx * &
            dwfert* phosphorus_data%forgp(ifrt)
          ! Allocate organic fertilizer to Slow (SWAT_active) N pool;
          carbon_data%sol_hsn(ly, j) = carbon_data%sol_hsn(ly, j) + (1. - rtoaf) * xx &
            * dwfert * nitrogen_data%forgn(ifrt)
          nitrogen_data%sol_aorgn(ly, j) = carbon_data%sol_hsn(ly, j)

          ! Orgc_f is the fraction of organic carbon in fertilizer
          ! For most fertilziers this value is set to 0.
          orgc_f = 0.0

          ! X1 is fertlizer applied to layer (kg/ha)
          ! Xx is fraction of fertilizer applied to layer
          x1 = xx * dwfert
          x8 = x1 * orgc_f
          rln = .175 *(orgc_f)/(nitrogen_data%fminn(ifrt) + nitrogen_data%forgn(ifrt) + 1.e-5)
          x10 = .85-.018*rln
          if (x10<0.01) then
            x10 = 0.01
          else
            if (x10 > .7) then
              x10 = .7
            end if
          end if
          xxx = x8 * x10
          carbon_data%sol_lmc(ly, j) = carbon_data%sol_lmc(ly, j) + xxx
          yy = x1 * x10
          carbon_data%sol_lm(ly, j) = carbon_data%sol_lm(ly, j) + yy

          zz = x1 *rtoaf *nitrogen_data%forgn(ifrt) * x10

          carbon_data%sol_lmn(ly, j) = carbon_data%sol_lmn(ly, j) + zz
          carbon_data%sol_lsn(ly, j) = carbon_data%sol_lsn(ly, j) + x1 &
            *nitrogen_data%forgn(ifrt) -zz
          xz = x1 *orgc_f-xxx
          carbon_data%sol_lsc(ly, j) = carbon_data%sol_lsc(ly, j) + xz
          carbon_data%sol_lslc(ly, j) = carbon_data%sol_lslc(ly, j) + xz * .175
          carbon_data%sol_lslnc(ly, j) = carbon_data%sol_lslnc(ly, j) + xz * (1.-.175)
          yz = x1 - yy
          carbon_data%sol_ls(ly, j) = carbon_data%sol_ls(ly, j) + yz
          carbon_data%sol_lsl(ly, j) = carbon_data%sol_lsl(ly, j) + yz*.175

          nitrogen_data%sol_fon(ly, j) = carbon_data%sol_lmn(ly, j) + carbon_data%sol_lsn(ly, j)

        end if
        ! Add by zhang
        ! =================

        ! Check for P stress
        tfp = 0.
        ! Naresh (npai@stone-env.com) edited on 4/12/2016
        ! To handle fertilizers which have fminn(ifrt) = 0 (e.g. elemental P)
        ! Tfp = fminn(ifrt) / 7.
        ! Tfp = fminp(ifrt)

        if (plant_data%strsp(j) <= 0.75 .and. nitrogen_data%fminn(ifrt) > 0.0001) then
          tfp = nitrogen_data%fminn(ifrt) / 7.  ! All other fertilizers
          phosphorus_data%autop = phosphorus_data%autop + dwfert *(tfp + phosphorus_data%forgp(ifrt))
        else if (plant_data%strsp(j) <= 0.75 .and. nitrogen_data%fminn(ifrt) == 0) then
          tfp = 1/7.  ! Elemental P cases
          phosphorus_data%autop = phosphorus_data%autop + dwfert *(tfp + phosphorus_data%forgp(ifrt))
        else
          tfp = 0  ! No P stress, plant doesn't need any P
          phosphorus_data%autop=0
        end if
        phosphorus_data%sol_solp(ly, j) = phosphorus_data%sol_solp(ly, j) + xx * dwfert * tfp
      end do

      ! Summary calculations
      nitrogen_data%auton = nitrogen_data%auton + dwfert * (nitrogen_data%fminn(ifrt) + nitrogen_data%forgn(ifrt))
      ! Naresh (npai@stone-env.com) commented this code on 4/12/2016
      ! And moved it above to handle elemental P auto-fertilization
      ! Phosphorus_data%autop = autop + dwfert *(tfp + forgp(ifrt))
      nitrogen_data%tauton(j) = nitrogen_data%tauton(j) + nitrogen_data%auton
      phosphorus_data%tautop(j) = phosphorus_data%tautop(j) + phosphorus_data%autop
      if (indices_data%curyr > control_data%nyskip) then
        nitrogen_data%wshd_ftotn = nitrogen_data%wshd_ftotn + dwfert * (nitrogen_data%fminn(ifrt) + &
          nitrogen_data%forgn(ifrt))* topology_data%hru_dafr(j)
        nitrogen_data%wshd_forgn = nitrogen_data%wshd_forgn + dwfert * nitrogen_data%forgn(ifrt) * topology_data%hru_dafr(j)
        nitrogen_data%wshd_fno3 = nitrogen_data%wshd_fno3 + dwfert * nitrogen_data%fminn(ifrt) * &
          (1. - nitrogen_data%fnh3n(ifrt)) * topology_data%hru_dafr(j)
        nitrogen_data%wshd_fnh3 = nitrogen_data%wshd_fnh3 + dwfert * nitrogen_data%fminn(ifrt) * nitrogen_data%fnh3n(ifrt) * &
          topology_data%hru_dafr(j)
        phosphorus_data%wshd_fminp = phosphorus_data%wshd_fminp + dwfert * tfp * topology_data%hru_dafr(j)
        phosphorus_data%wshd_forgp = phosphorus_data%wshd_forgp + dwfert * phosphorus_data%forgp(ifrt) * topology_data%hru_dafr(j)
      end if

      if (management_data%imgt == 1) then
        write (143, 1000) topology_data%subnum(j), topology_data%hruno(j), control_data%iyr, indices_data%i_mo, control_data%iida, &
          topology_data%hru_km(j), "         ", &
          "AUTOFERT", plant_data%phubase(j), plant_data%phuacc(j), water_state_data%sol_sw(j), plant_data%bio_ms(j), &
          plant_data%sol_rsd(1, j), nitrogen_data%sol_sumno3(j), phosphorus_data%sol_sumsolp(j), dwfert, &
          nitrogen_data%fertno3, nitrogen_data%fertnh3, nitrogen_data%fertorgn, phosphorus_data%fertsolp, phosphorus_data%fertorgp
      end if

    end if

    1000 format (a5, 1x, a4, 3i6, 1x, e10.5, 1x, 2a15, 7f10.2, 20x, f10.2, 10x, 5f10.2)

    return
  end subroutine anfert
end module swat_anfert_kernel
