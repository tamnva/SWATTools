module swat_finalbal_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_swbl_kernel, only: swbl
  use swat_vbl_kernel, only: vbl
  use parm, only: management_data, output_data, sediment_data, topology_data, water_state_data, &
    & watershed_data
  implicit none
  private
  public :: finalbal
contains

  subroutine finalbal

    !> @brief This subroutine calculates final water balance for watershed
    !!
    !! @param[in] management_data%aairr(:)
    !!     average annual amount of irrigation water applied to HRU (units: mm H2O)
    !! @param[in] topology_data%hru_dafr(:)
    !!     fraction of watershed area in HRU
    !! @param[in] management_data%irrsc(:)
    !!     irrigation source code: 1 divert water from reach 2 divert water from reservoir 3 divert
    !!     water from shallow aquifer 4 divert water from deep aquifer 5 divert water from source
    !!     outside watershed
    !! @param[in] topology_data%nhru
    !!     number of HRUs in watershed
    !! @param[in] topology_data%nres
    !!     number of reservoirs in watershed
    !! @param[in] sediment_data%pnd_sed(:)
    !!     ratio of sediment to water in pond (units: kg/L)
    !! @param[in] water_state_data%pnd_vol(:)
    !!     volume of water in pond (units: m^3 H2O)
    !! @param[in] sediment_data%res_sed(:)
    !!     amount of sediment in reservoir (units: kg/L (ton/m^3))
    !! @param[in] water_state_data%res_vol(:)
    !!     reservoir volume (units: m^3 H2O)
    !! @param[in] output_data%resouta(3,:)
    !!     sediment entering reservoir during simulation (units: metric tons)
    !! @param[in] output_data%resouta(4,:)
    !!     sediment leaving reservoir during simulation (units: metric tons)
    !! @param[in] output_data%resouta(17,:)
    !!     evaporation from reservoir during simulation (units: m^3 H2O)
    !! @param[in] output_data%resouta(18,:)
    !!     seepage from reservoir during simulation (units: m^3 H2O)
    !! @param[in] output_data%resouta(19,:)
    !!     precipitation on reservoir during simulation (units: m^3 H2O)
    !! @param[in] output_data%resouta(20,:)
    !!     water entering reservoir during simulation (units: m^3 H2O)
    !! @param[in] output_data%resouta(21,:)
    !!     water leaving reservoir during simulation (units: m^3 H2O)
    !! @param[in] water_state_data%sno_hru(:)
    !!     amount of water stored as snow (units: mm H2O)
    !! @param[in] output_data%wshd_pndha
    !!     watershed area in hectares which drains into ponds (units: ha)
    !! @param[in,out] sediment_data%wshd_pndsed
    !!     total amount of suspended sediment in ponds in the watershed (units: metric tons)
    !! @param[in,out] watershed_data%wshd_pndv
    !!     total volume of water in ponds in the watershed (units: m^3)
    !! @param[in] output_data%wshd_resha
    !!     watershed area in hectares which drains into reservoirs (units: ha)
    !! @param[in,out] sediment_data%wshd_ressed
    !!     total amount of suspended sediment in reservoirs in the watershed (units: metric tons)
    !! @param[in,out] watershed_data%wshd_resv
    !!     total volume of water in all reservoirs in the watershed (units: m**3)
    !! @param[in] output_data%wshdaao(13)
    !!     sediment loading to ponds in watershed (units: metric tons)
    !! @param[in] output_data%wshdaao(14)
    !!     sediment loading from ponds in watershed (units: metric tons)
    !! @param[in] output_data%wshdaao(15)
    !!     net change in sediment level in ponds in watershed (units: metric tons)
    !! @param[in] output_data%wshdaao(19)
    !!     evaporation from ponds in watershed (units: m^3 H2O)
    !! @param[in] output_data%wshdaao(20)
    !!     seepage from ponds in watershed (units: m^3 H2O)
    !! @param[in] output_data%wshdaao(21)
    !!     precipitation on ponds in watershed (units: m^3 H2O)
    !! @param[in] output_data%wshdaao(22)
    !!     volume of water entering ponds in watershed (units: m^3 H2O)
    !! @param[in] output_data%wshdaao(23)
    !!     volume of water leaving ponds in watershed (units: m^3 H2O)
    !! @par Local definitions
    !! - j: counter
    !! - res3: sediment entering all reservoirs (units: metric tons)
    !! - res4: sediment leaving all reservoirs (units: metric tons)
    !! - res17: evaporation from all reservoirs (units: m^3 H2O)
    !! - res18: seepage from all reservoirs (units: m^3 H2O)
    !! - res19: precipitation on all reservoirs (units: m^3 H2O)
    !! - res20: water entering all reservoirs (units: m^3 H2O)
    !! - res21: water leaving all reservoirs (units: m^3 H2O)
    !! - sedout: total sediment in ponds at end of simulation (units: metric tons)
    !! - tir: average annual amount of irrigation water applied to watershed (units: mm H2O)
    !! - volout: total volume of water in ponds at end of simulation (units: m^3 H2O)
    !! - wshd_snoe: amount of water in snow in watershed (units: mm H2O)
    !! @par Called routines
    !! - SWAT: swbl, vbl
    !!


    ! Local variables
    integer(int64) :: j
    real(real64) :: tir, wshd_snoe, volout, sedout, res3, res4, res17
    real(real64) :: res18, res19, res20, res21

    ! Compute amount of irrigation water applied in watershed
    tir = 0.
    do j = 1, topology_data%nhru
      if (management_data%irrsc(j) > 0) then
        tir = tir + management_data%aairr(j) * topology_data%hru_dafr(j)
      end if
    end do

    ! Compute amount of water stored in snow at end of simulation in watershed
    wshd_snoe = 0.
    do j = 1, topology_data%nhru
      wshd_snoe = wshd_snoe + water_state_data%sno_hru(j) * topology_data%hru_dafr(j)
    end do

    ! Check final soil water balance
    call swbl(wshd_snoe, tir)

    ! Check pond water and sediment balance
    if (output_data%wshd_pndha > 1.e-4) then
      volout = 0.
      sedout = 0.
      do j = 1, topology_data%nhru
        volout = volout + water_state_data%pnd_vol(j)
        sedout = sedout + water_state_data%pnd_vol(j) * sediment_data%pnd_sed(j)
      end do
      call vbl(output_data%wshdaao(19), output_data%wshdaao(20), output_data%wshdaao(21), output_data%wshdaao(22), &
        output_data%wshdaao(23), watershed_data%wshd_pndv, sediment_data%wshd_pndsed, output_data%wshdaao(13), &
        output_data%wshdaao(14), output_data%wshdaao(15), volout, sedout, output_data%wshd_pndha)
    end if

    ! Check reservoir water and sediment balance
    if (output_data%wshd_resha > 1.e-4) then
      res3 = 0.
      res4 = 0.
      res17 = 0.
      res18 = 0.
      res19 = 0.
      res20 = 0.
      res21 = 0.
      volout = 0.
      sedout = 0.
      do j = 1, topology_data%nres
        res3 = res3 + output_data%resouta(3, j)
        res4 = res4 + output_data%resouta(4, j)
        res17 = res17 + output_data%resouta(17, j)
        res18 = res18 + output_data%resouta(18, j)
        res19 = res19 + output_data%resouta(19, j)
        res20 = res20 + output_data%resouta(20, j)
        res21 = res21 + output_data%resouta(21, j)
        volout = volout + water_state_data%res_vol(j)
        sedout = sedout + water_state_data%res_vol(j) * sediment_data%res_sed(j)
      end do
      call vbl(res17, res18, res19, res20, res21, watershed_data%wshd_resv, sediment_data%wshd_ressed, &
        res3, res4, 0.0d+00, volout, sedout, output_data%wshd_resha)
    end if

    return
  end subroutine finalbal
end module swat_finalbal_kernel
