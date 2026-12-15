module swat_lakeq_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: hydrology_data, pesticide_data, sediment_data, topology_data, water_flux_data, &
    & water_state_data
  implicit none
  private
  public :: lakeq
contains

  subroutine lakeq

    !> @brief This subroutine computes the lake hydrologic pesticide balance.
    !!
    !! @param[in] topology_data%inum1
    !!     reservoir number
    !! @param[in,out] pesticide_data%lkpst_conc(:)
    !!     pesticide concentration in lake water (units: mg/m^3)
    !! @param[in] pesticide_data%lkpst_koc(:)
    !!     pesticide partition coefficient between water and sediment in lake water (units: m**3/g)
    !! @param[in] pesticide_data%lkpst_mix(:)
    !!     mixing velocity (diffusion/dispersion) in lake water for pesticide (units: m/day)
    !! @param[in] pesticide_data%lkpst_rea(:)
    !!     pesticide reaction coefficient in lake water (units: 1/day)
    !! @param[in] pesticide_data%lkpst_rsp(:)
    !!     resuspension velocity in lake water for pesticide sorbed to sediment (units: m/day)
    !! @param[in] pesticide_data%lkpst_stl(:)
    !!     settling velocity in lake water for pesticide sorbed to sediment (units: m/day)
    !! @param[in] pesticide_data%lkpst_vol(:)
    !!     pesticide volatilization coefficient in lake water (units: m/day)
    !! @param[in] pesticide_data%lkspst_act(:)
    !!     depth of active sediment layer in lake for for pesticide (units: m)
    !! @param[in] pesticide_data%lkspst_bry(:)
    !!     pesticide burial velocity in lake bed sediment (units: m/day)
    !! @param[in,out] pesticide_data%lkspst_conc(:)
    !!     pesticide concentration in lake bed sediment (units: mg/m^3)
    !! @param[in] pesticide_data%lkspst_rea(:)
    !!     pesticide reaction coefficient in lake bed sediment (units: 1/day)
    !! @param[in] sediment_data%res_sed(:)
    !!     amount of sediment in reservoir (units: kg/L (ton/m^3))
    !! @param[in] water_state_data%res_vol(:)
    !!     reservoir volume (units: m^3 H2O)
    !! @param[in] water_flux_data%resflwo
    !!     water leaving reservoir on day (units: m^3 H2O)
    !! @param[in] hydrology_data%ressa
    !!     surface area of reservoir on day (units: ha)
    !! @param[in] sediment_data%ressedo
    !!     sediment leaving reservoir during time step (units: metric tons)
    !! @param[in] pesticide_data%solpesti
    !!     soluble pesticide entering reservoir (units: mg pst)
    !! @param[in] pesticide_data%sorpesti
    !!     sorbed pesticide entering reservoir (units: mg pst)
    !! @param[out] pesticide_data%bury
    !!     loss of pesticide from active sediment layer by burial (units: mg pst)
    !! @param[out] pesticide_data%difus
    !!     diffusion of pesticide from sediment to lake water (units: mg pst)
    !! @param[out] pesticide_data%reactw
    !!     amount of pesticide in lake water lost through reactions (units: mg pst)
    !! @param[out] pesticide_data%reactb
    !!     amount of pesticide in sediment that is lost through reactions (units: mg pst)
    !! @param[out] pesticide_data%respesti
    !!     pesticide entering reservoir on day (units: mg pst)
    !! @param[out] pesticide_data%resuspst
    !!     amount of pesticide moving from sediment to lake water due to resuspension (units: mg
    !!     pst)
    !! @param[out] pesticide_data%setlpst
    !!     amount of pesticide moving from water to sediment due to settling (units: mg pst)
    !! @param[out] pesticide_data%solpesto
    !!     soluble pesticide in outflow on day (units: mg pst)
    !! @param[out] pesticide_data%sorpesto
    !!     sorbed pesticide in outflow on day (units: mg pst)
    !! @param[out] pesticide_data%volatpst
    !!     amount of pesticide lost from lake water by volatilization (units: mg pst)
    !! @par Local definitions
    !! - dlake: depth of water in reservoir (units: m)
    !! - fd1: fraction of pesticide in water that is soluble
    !! - fd2: fraction of pesticide in sediment that is soluble
    !! - fp1: fraction of pesticide in water that is sorbed
    !! - fp2: fraction of pesticide in sediment that is sorbed
    !! - jres: reservoir number
    !! - tpest1: amount of pesticide in lake water (units: mg pst)
    !! - tpest2: amount of pesticide in lake sediment (units: mg pst)
    !! @par Called routines
    !! - Intrinsic: abs
    !!


    ! Local variables
    integer(int64) :: jres
    real(real64) :: tpest1, tpest2, fd1, fp1, fd2, dlake, fp2

    jres = topology_data%inum1

    tpest1 = 0.
    tpest2 = 0.
    tpest1 = pesticide_data%lkpst_mass(jres)
    tpest2 = pesticide_data%lkspst_mass(jres)

    if (water_state_data%res_vol(jres) > 1.) then
      ! Calculate depth of lake
      dlake = 0.
      dlake = water_state_data%res_vol(jres) / (hydrology_data%ressa * 10000.)

      fd1 = 0.
      fp1 = 0.
      fd2 = 0.
      fp2 = 0.
      fd1 = 1. / (1. + pesticide_data%lkpst_koc(jres) * sediment_data%res_sed(jres) * 1.e6)
      fp1 = 1. - fd1
      ! ASSUME POR=0.8; DENSITY=2.6E6, then concsed = 5.2e5; KD2=KD1
      fd2 = 1. / (.8 + 5.2e5 * pesticide_data%lkpst_koc(jres))
      fp2 = 1. - fd2

      ! Add incoming pesticide to pesticide in water layer
      pesticide_data%respesti = pesticide_data%solpesti + pesticide_data%sorpesti
      tpest1 = tpest1 + pesticide_data%respesti

      ! Determine pesticide lost through reactions in water layer
      pesticide_data%reactw = pesticide_data%lkpst_rea(jres) * tpest1
      tpest1 = tpest1 - pesticide_data%reactw

      ! Determine pesticide lost through volatilization
      pesticide_data%volatpst = pesticide_data%lkpst_vol(jres) * fd1 * tpest1 / dlake
      if (pesticide_data%volatpst > tpest1) then
        pesticide_data%volatpst = tpest1
        tpest1 = 0.
      else
        tpest1 = tpest1 - pesticide_data%volatpst
      end if

      ! Determine amount of pesticide settling to sediment layer
      pesticide_data%setlpst = pesticide_data%lkpst_stl(jres) * fp1 * tpest1 / dlake
      if (pesticide_data%setlpst > tpest1) then
        pesticide_data%setlpst = tpest1
        tpest1 = 0.
        tpest2 = tpest2 + pesticide_data%setlpst
      else
        tpest1 = tpest1 - pesticide_data%setlpst
        tpest2 = tpest2 + pesticide_data%setlpst
      end if

      ! Determine pesticide resuspended into lake water
      pesticide_data%resuspst = pesticide_data%lkpst_rsp(jres) * tpest2 / pesticide_data%lkspst_act(jres)
      if (pesticide_data%resuspst > tpest2) then
        pesticide_data%resuspst = tpest2
        tpest2 = 0.
        tpest1 = tpest1 + pesticide_data%resuspst
      else
        tpest2 = tpest2 - pesticide_data%resuspst
        tpest1 = tpest1 + pesticide_data%resuspst
      end if

      ! Determine pesticide diffusing from sediment to water
      pesticide_data%difus = pesticide_data%lkpst_mix(jres) * &
        (fd2 * tpest2 / pesticide_data%lkspst_act(jres) - fd1 * tpest1 / dlake)
      if (pesticide_data%difus > 0.) then
        if (pesticide_data%difus > tpest2) then
          pesticide_data%difus = tpest2
          tpest2 = 0.
        else
          tpest2 = tpest2 - abs(pesticide_data%difus)
        end if
        tpest1 = tpest1 + abs(pesticide_data%difus)
      else
        if (abs(pesticide_data%difus) > tpest1) then
          pesticide_data%difus = -tpest1
          tpest1 = 0.
        else
          tpest1 = tpest1 - abs(pesticide_data%difus)
        end if
        tpest2 = tpest2 + abs(pesticide_data%difus)
      end if

      ! Determine pesticide lost from sediment by reactions
      pesticide_data%reactb = pesticide_data%lkspst_rea(jres) * tpest2
      if (pesticide_data%reactb > tpest2) then
        pesticide_data%reactb = tpest2
        tpest2 = 0.
      else
        tpest2 = tpest2 - pesticide_data%reactb
      end if

      ! Determine pesticide lost from sediment by burial
      pesticide_data%bury = pesticide_data%lkspst_bry(jres) * tpest2 / pesticide_data%lkspst_act(jres)
      if (pesticide_data%bury > tpest2) then
        pesticide_data%bury = tpest2
        tpest2 = 0.
      else
        tpest2 = tpest2 - pesticide_data%bury
      end if

      ! Calculate soluble pesticide transported out of reservoir
      pesticide_data%solpesto = water_flux_data%resflwo * fd1 * tpest1 / water_state_data%res_vol(jres)
      if (pesticide_data%solpesto > tpest1) then
        pesticide_data%solpesto = tpest1
        tpest1 = 0.
      else
        tpest1 = tpest1 - pesticide_data%solpesto
      end if

      ! Calculate sorbed pesticide transported out of reservoir
      pesticide_data%sorpesto = water_flux_data%resflwo * fp1 * tpest1 / water_state_data%res_vol(jres)
      if (pesticide_data%sorpesto > tpest1) then
        pesticide_data%sorpesto = tpest1
        tpest1 = 0.
      else
        tpest1 = tpest1 - pesticide_data%sorpesto
      end if

      ! Update concentration of pesticide in lake water and sediment
      if (tpest1 < 1.e-10) tpest1 = 0.0
      if (tpest2 < 1.e-10) tpest2 = 0.0
      pesticide_data%lkpst_mass(jres) = tpest1
      pesticide_data%lkspst_mass(jres) = tpest2
      pesticide_data%lkpst_conc(jres) = tpest1 / water_state_data%res_vol(jres)
      pesticide_data%lkspst_conc(jres) = tpest2 / &
        (pesticide_data%lkspst_act(jres) * hydrology_data%ressa * 10000. + 1.)
    else
      pesticide_data%solpesto = 0.
      pesticide_data%sorpesto = 0.
    end if

    return
  end subroutine lakeq
end module swat_lakeq_kernel
