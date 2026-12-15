module swat_harvgrainop_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_curno_kernel, only: curno
  use parm, only: carbon_data, control_data, indices_data, management_data, plant_data, &
    & topology_data
  implicit none
  private
  public :: harvgrainop
contains

  subroutine harvgrainop

    !> @brief This subroutine performs the harvest grain only operation
    !!
    !! @details
    !! hiad1 |
    !! @param[in] management_data%auto_eff(:)
    !!     fertilizer application efficiency calculated as the amount of N applied divided by the
    !!     amount of N removed at harvest
    !! @param[in,out] plant_data%bio_hv(:,:,:)
    !!     harvested biomass (dry weight) (units: kg/ha)
    !! @param[in,out] plant_data%bio_ms(:)
    !!     land cover/crop biomass (dry weight) (units: kg/ha)
    !! @param[in,out] plant_data%bio_yrms(:)
    !!     annual biomass (dry weight) in the HRU (units: metric tons/ha)
    !! @param[in] plant_data%cnop
    !!     SCS runoff curve number for moisture condition II
    !! @param[in] plant_data%cnyld(:)
    !!     fraction of nitrogen in yield (units: kg N/kg yield)
    !! @param[in] plant_data%cpyld(:)
    !!     fraction of phosphorus in yield (units: kg P/kg yield)
    !! @param[in] indices_data%curyr
    !!     current year in simulation
    !! @param[in] plant_data%hi_targ(:,:,:)
    !!     harvest index target of cover defined at planting (units: (kg/ha)/(kg/ha))
    !! @param[in] topology_data%hru_dafr(:)
    !!     fraction of watershed in HRU (units: km2/km2)
    !! @param[in] pesticide_data%hrupest(:)
    !!     pesticide use flag: 0: no pesticides used in HRU 1: pesticides used in HRU
    !! @param[in] plant_data%hvsti(:)
    !!     harvest index: crop yield/aboveground biomass (units: (kg/ha)/(kg/ha))
    !! @param[in,out] plant_data%hvstiadj(:)
    !!     optimal harvest index for current time during growing season (units: (kg/ha)/(kg/ha))
    !! @param[in] management_data%icr(:)
    !!     sequence number of crop grown within the current year
    !! @param[in] plant_data%idplt(:)
    !!     land cover code from crop.dat
    !! @param[in] indices_data%ihru
    !!     HRU number management_data%ncrops(:,:,:)|
    !! @param[in] topology_data%npmx
    !!     number of different pesticides used in the simulation
    !! @param[in] management_data%nro(:)
    !!     sequence number for year in rotation
    !! @param[in] control_data%nyskip
    !!     number of years to not summarize/print output
    !! @param[in,out] plant_data%plantp(:)
    !!     amount of phosphorus in plant biomass (units: kg P/ha)
    !! @param[in] plant_data%plt_et(:)
    !!     actual ET simulated during life of plant (units: mm H2O)
    !! @param[in] plant_data%plt_pet(:)
    !!     potential ET simulated during life of plant (units: mm H2O)
    !! @param[in,out] pesticide_data%plt_pst(:,:)
    !!     pesticide on plant foliage (units: kg/ha)
    !! @param[in] plant_data%pltfr_n(:)
    !!     fraction of plant biomass that is nitrogen
    !! @param[in] plant_data%rwt(:)
    !!     fraction of total plant biomass that is in roots
    !! @param[in,out] plant_data%plantn(:)
    !!     amount of nitrogen in plant biomass (units: kg N/ha)
    !! @param[in,out] nitrogen_data%sol_fon(:,:)
    !!     amount of nitrogen stored in the fresh organic (residue) pool (units: kg N/ha)
    !! @param[in,out] phosphorus_data%sol_fop(:,:)
    !!     amount of phosphorus stored in the fresh (units: kg P/ha)
    !! @param[in,out] pesticide_data%sol_pst(:,:,1)
    !!     pesticide in first layer of soil organic (residue) pool0 (units: kg/ha)
    !! @param[in,out] plant_data%sol_rsd(:,:)
    !!     amount of organic matter in the soil classified as residue (units: kg/ha)
    !! @param[in,out] plant_data%wshd_yldn
    !!     amount of nitrogen removed from soil in watershed in the yield (units: kg N/ha)
    !! @param[in,out] plant_data%wshd_yldp
    !!     amount of phosphorus removed from soil in watershed in the yield (units: kg P/ha)
    !! @param[in] plant_data%wsyf(:)
    !!     Value of harvest index between 0 and HVSTI which represents the lowest value expected due
    !!     to water stress (units: (kg/ha)/(kg/ha))
    !! @param[in,out] plant_data%yldanu(:)
    !!     annual yield (dry weight) in the HRU (units: metric tons/ha)
    !! @param[in,out] plant_data%yldkg(:,:,:)
    !!     yield (dry weight) by crop type in the HRU (units: kg/ha)
    !! @param[out] plant_data%idorm(:)
    !!     dormancy status code: 0 land cover growing (not dormant) 1 land cover dormant
    !! @param[out] plant_data%igro(:)
    !!     land cover status code: 0 no land cover currently growing 1 land cover growing
    !! @param[out] plant_data%laiday(:)
    !!     leaf area index management_data%ncrops(:,:,:)| (units: m**2/m**2)
    !! @param[out] plant_data%phuacc(:)
    !!     fraction of plant heat units accumulated
    !! @param[out] plant_data%strsw(:)
    !!     fraction of potential plant growth achieved on the day where the reduction is caused by
    !!     water stress
    !! @param[out] plant_data%tnyld(:)
    !!     modifier for autofertilization target nitrogen content for plant (units: kg N/kg yield)
    !! @par Local definitions
    !! - j: HRU number
    !! - k: counter resnew | wur |
    !! - plant_data%yield: yield (dry weight) plant_data%yieldn | plant_data%yieldp | (units: kg)
    !! - yldpst: pesticide removed in yield (units: kg pst/ha)
    !! @par Called routines
    !! - Intrinsic: Exp, Max, Min
    !! - SWAT: curno
    !!

    ! Local variables
    real(real64) :: xx

    integer(int64) :: j
    ! Change per JGA 8/31/2011 gsm PUT YIELD IN modparm.f
    ! Real*8 :: wur, hiad1, yield, yieldn, yieldp, yldpst

    real(real64) :: wur, hiad1, resnew

    j = indices_data%ihru

    hiad1 = 0.
    if (plant_data%hi_targ(j) > 0.) then
      hiad1 = plant_data%hi_targ(j)
    else
      if (plant_data%plt_pet(j) < 10.) then
        wur = 100.
      else
        wur = 0.
        wur = 100. * plant_data%plt_et(j) / plant_data%plt_pet(j)
      end if

      hiad1 = (plant_data%hvstiadj(j) - plant_data%wsyf(plant_data%idplt(j))) * &
        (wur / (wur + exp(6.13 - .0883 * wur))) + &
        plant_data%wsyf(plant_data%idplt(j))

      if (hiad1 > plant_data%hvsti(plant_data%idplt(j))) then
        hiad1 = plant_data%hvsti(plant_data%idplt(j))
      end if
    end if

    ! Check if yield is from above or below ground
    plant_data%yield = 0.
    resnew = 0.
    if (plant_data%hvsti(plant_data%idplt(j)) > 1.001) then
      plant_data%yield = plant_data%bio_ms(j) * (1. - 1. / (1. + hiad1))
    else
      plant_data%yield = (1. - plant_data%rwt(j)) * plant_data%bio_ms(j) * hiad1
    end if
    if (plant_data%yield < 0.) plant_data%yield = 0.
    plant_data%yield = plant_data%yield * plant_data%harveff

    ! Add by zhang
    ! ====================
    ! Use idplt(:,:,:) to calculate the crop type, then
    ! Decide which type of crop yield should be used.
    if (carbon_data%cswat == 2) then
      carbon_data%grainc_d(j) = carbon_data%grainc_d(j)+ plant_data%yield * 0.42
    end if
    ! Add by zhang
    ! ====================

    ! Calculate nutrients removed with yield
    plant_data%yieldn = 0.
    plant_data%yieldp = 0.
    plant_data%yieldn = plant_data%yield * plant_data%cnyld(plant_data%idplt(j))
    plant_data%yieldp = plant_data%yield * plant_data%cpyld(plant_data%idplt(j))
    plant_data%yieldn = min(plant_data%yieldn, 0.85 * plant_data%plantn(j))
    plant_data%yieldp = min(plant_data%yieldp, 0.85 * plant_data%plantp(j))
    plant_data%plantn(j) = plant_data%plantn(j) - plant_data%yieldn
    plant_data%plantn(j) = dmax1(0.0d+00, plant_data%plantn(j))
    plant_data%plantp(j) = plant_data%plantp(j) - plant_data%yieldp
    plant_data%plantp(j) = dmax1(0.0d+00, plant_data%plantp(j))

    ! Calculate modifier for autofertilization target nitrogen content
    plant_data%tnyld(j) = 0.
    plant_data%tnyld(j) = (1. - plant_data%rwt(j)) * plant_data%bio_ms(j) * plant_data%pltfr_n(j) * management_data%auto_eff(j)
    ! Tnyld(nro(j),icr(j)-1,j) = tnyld(nro(j),icr(j),j)
    ! Tnyld(nro(j),icr(j)+1,j) = tnyld(nro(j),icr(j),j)

    ! Summary calculations
    xx = plant_data%bio_ms(j)
    plant_data%bio_ms(j) = plant_data%bio_ms(j) - plant_data%yield
    plant_data%rwt(j) = plant_data%rwt(j) * xx / plant_data%bio_ms(j)
    if (indices_data%curyr > control_data%nyskip) then
      plant_data%wshd_yldn = plant_data%wshd_yldn + plant_data%yieldn * topology_data%hru_dafr(j)
      plant_data%wshd_yldp = plant_data%wshd_yldp + plant_data%yieldp * topology_data%hru_dafr(j)
      plant_data%yldkg(management_data%icr(j), j) = plant_data%yldkg(management_data%icr(j), j) + plant_data%yield
      plant_data%bio_hv(management_data%icr(j), j) = plant_data%yield + plant_data%bio_hv(management_data%icr(j), j)
      plant_data%yldanu(j) = plant_data%yldanu(j) + plant_data%yield / 1000.
      plant_data%bio_yrms(j) = plant_data%bio_yrms(j) + plant_data%bio_ms(j) / 1000.
      ! Ncrops(nro(j),icr(j),j) = ncrops(nro(j),icr(j),j) + 1
    end if

    ! Update curve number
    if (plant_data%cnop > 0.) &
      call curno(plant_data%cnop, j)

    ! Increment harvest sequence number
    management_data%ncut(j) = management_data%ncut(j) + 1

    if (indices_data%curyr > control_data%nyskip) then
      management_data%ncrops(management_data%icr(j), j) = management_data%ncrops(management_data%icr(j), j) + 1
    end if

    return
  end subroutine harvgrainop
end module swat_harvgrainop_kernel
