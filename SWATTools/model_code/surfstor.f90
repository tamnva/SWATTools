module swat_surfstor_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use parm, only: bacteria_data, control_data, hydrology_data, indices_data, nitrogen_data, &
    & pesticide_data, phosphorus_data, sediment_data, topology_data, water_state_data
  implicit none
  private
  public :: surfstor
contains

  subroutine surfstor

    !> @brief This subroutine stores and lags sediment and nutrients in surface runoff
    !!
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
    !! @param[in] hydrology_data%brt(:)
    !!     fraction of surface runoff that takes one day or less to reach the subbasin outlet
    !! @param[in] pesticide_data%hrupest(:)
    !!     pesticide use flag: 0: no pesticides used in HRU 1: pesticides used in HRU
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] topology_data%npmx
    !!     number of different pesticides used in the simulation
    !! @param[in,out] pesticide_data%pst_lag(:,1,:)
    !!     amount of soluble pesticide in surface runoff lagged (units: kg pst/ha)
    !! @param[in,out] pesticide_data%pst_lag(:,2,:)
    !!     amount of sorbed pesticide in surface runoff lagged (units: kg pst/ha)
    !! @param[in,out] pesticide_data%pst_sed(:,:)
    !!     pesticide loading from HRU sorbed onto sediment (units: kg/ha)
    !! @param[in,out] pesticide_data%pst_surq(:,:)
    !!     amount of pesticide type lost in surface runoff on current day in HRU (units: kg/ha)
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
    !! @param[in,out] water_state_data%surf_bs(2,:)
    !!     amount of sediment yield lagged over one day (units: metric tons)
    !! @param[in,out] water_state_data%surf_bs(3,:)
    !!     amount of organic nitrogen loading lagged over one day (units: kg N/ha)
    !! @param[in,out] water_state_data%surf_bs(4,:)
    !!     amount of organic phosphorus loading lagged over one day (units: kg P/ha)
    !! @param[in,out] water_state_data%surf_bs(5,:)
    !!     amount of nitrate loading in surface runoff lagged over one day (units: kg N/ha)
    !! @param[in,out] water_state_data%surf_bs(6,:)
    !!     amount of soluble phosphorus loading lagged over one day (units: kg P/ha)
    !! @param[in,out] water_state_data%surf_bs(7,:)
    !!     amount of active mineral phosphorus loading lagged over one day (units: kg P/ha)
    !! @param[in,out] water_state_data%surf_bs(8,:)
    !!     amount of stable mineral phosphorus loading lagged over one day (units: kg P/ha)
    !! @param[in,out] water_state_data%surf_bs(9,:)
    !!     amount of less persistent bacteria in solution lagged over one day (units: # colonies/ha)
    !! @param[in,out] water_state_data%surf_bs(10,:)
    !!     amount of persistent bacteria in solution lagged over one day (units: # colonies/ha)
    !! @param[in,out] water_state_data%surf_bs(11,:)
    !!     amount of less persistent bacteria sorbed lagged over one day (units: # colonies/ha)
    !! @param[in,out] water_state_data%surf_bs(12,:)
    !!     amount of persistent bacteria sorbed lagged over one day (units: # colonies/ha)
    !! @param[in,out] nitrogen_data%surqno3(:)
    !!     amount of NO3-N in surface runoff in HRU for the day (units: kg N/ha)
    !! @param[in,out] phosphorus_data%surqsolp(:)
    !!     amount of soluble phosphorus in surface runoff in HRU for the day (units: kg P/ha)
    !! @par Local definitions
    !! - j: HRU number
    !! - k: counter
    !! @par Called routines
    !! - Intrinsic: Max
    !!


    ! Local variables
    integer(int64) :: j, k

    j = indices_data%ihru

    if (control_data%ievent == 0) then
      water_state_data%surf_bs(2, j) = max(1.e-9, water_state_data%surf_bs(2, j) + sediment_data%sedyld(j))
      sediment_data%sedyld(j) = water_state_data%surf_bs(2, j) * hydrology_data%brt(j)
      water_state_data%surf_bs(2, j) = water_state_data%surf_bs(2, j) - sediment_data%sedyld(j)

    else  ! Subdaily time steps, Jaehak Jeong 2011
      sediment_data%sedprev = hydrology_data%hhsurf_bs(2, j, control_data%nstep)

      do k=1, control_data%nstep

        ! Left-over (previous timestep) + inflow (current  timestep)
        hydrology_data%hhsurf_bs(2, j, k) = max(0., sediment_data%sedprev + sediment_data%hhsedy(j, k))

        ! New estimation of sediment reaching the main channel
        sediment_data%hhsedy(j, k) = hydrology_data%hhsurf_bs(2, j, k) * hydrology_data%brt(j)  ! Tons
        hydrology_data%hhsurf_bs(2, j, k) = hydrology_data%hhsurf_bs(2, j, k) - sediment_data%hhsedy(j, k)

        ! Lagged at the end of time step
        sediment_data%sedprev = hydrology_data%hhsurf_bs(2, j, k)
        water_state_data%surf_bs(2, j) = max(1.e-9, water_state_data%surf_bs(2, j) + sediment_data%sedyld(j))

      end do

      ! Daily total sediment yield from the HRU
      sediment_data%sedyld(j) = sum(sediment_data%hhsedy(j, :))
    end if

    water_state_data%surf_bs(13, j) = max(1.e-6, water_state_data%surf_bs(13, j) + sediment_data%sanyld(j))
    water_state_data%surf_bs(14, j) = max(1.e-6, water_state_data%surf_bs(14, j) + sediment_data%silyld(j))
    water_state_data%surf_bs(15, j) = max(1.e-6, water_state_data%surf_bs(15, j) + sediment_data%clayld(j))
    water_state_data%surf_bs(16, j) = max(1.e-6, water_state_data%surf_bs(16, j) + sediment_data%sagyld(j))
    water_state_data%surf_bs(17, j) = max(1.e-6, water_state_data%surf_bs(17, j) + sediment_data%lagyld(j))

    water_state_data%surf_bs(3, j) = max(1.e-9, water_state_data%surf_bs(3, j) + nitrogen_data%sedorgn(j))
    water_state_data%surf_bs(4, j) = max(1.e-9, water_state_data%surf_bs(4, j) + phosphorus_data%sedorgp(j))
    water_state_data%surf_bs(5, j) = max(1.e-9, water_state_data%surf_bs(5, j) + nitrogen_data%surqno3(j))
    water_state_data%surf_bs(6, j) = max(1.e-9, water_state_data%surf_bs(6, j) + phosphorus_data%surqsolp(j))
    water_state_data%surf_bs(7, j) = max(1.e-9, water_state_data%surf_bs(7, j) + phosphorus_data%sedminpa(j))
    water_state_data%surf_bs(8, j) = max(1.e-9, water_state_data%surf_bs(8, j) + phosphorus_data%sedminps(j))
    water_state_data%surf_bs(9, j) = max(0., water_state_data%surf_bs(9, j) + bacteria_data%bactrolp)
    water_state_data%surf_bs(10, j) = max(0., water_state_data%surf_bs(10, j) + bacteria_data%bactrop)
    water_state_data%surf_bs(11, j) = max(0., water_state_data%surf_bs(11, j) + bacteria_data%bactsedlp)
    water_state_data%surf_bs(12, j) = max(0., water_state_data%surf_bs(12, j) + bacteria_data%bactsedp)
    if (pesticide_data%hrupest(j) == 1) then
      do k = 1, topology_data%npmx
        ! MFW, 3/15/12: Modified to account for decay during lag
        pesticide_data%pst_lag(k, 1, j) = (pesticide_data%pst_lag(k, 1, j) * exp(-1. * &
          pesticide_data%chpst_rea(topology_data%inum1))) + pesticide_data%pst_surq(k, j)
        if (pesticide_data%pst_lag(k, 1, j) < 1.e-10) pesticide_data%pst_lag(k, 1, j) = 0.0
        pesticide_data%pst_lag(k, 2, j) = (pesticide_data%pst_lag(k, 2, j) * exp(-1. * &
          pesticide_data%sedpst_rea(topology_data%inum1))) + pesticide_data%pst_sed(k, j)
        if (pesticide_data%pst_lag(k, 2, j) < 1.e-10) pesticide_data%pst_lag(k, 2, j) = 0.0
      end do
    end if

    ! Sediment_data%sedyld(j) = surf_bs(2,j) * brt(j)    <----line of code in x 2.  fixes sedyld low prob

    sediment_data%sanyld(j) = water_state_data%surf_bs(13, j) * hydrology_data%brt(j)
    sediment_data%silyld(j) = water_state_data%surf_bs(14, j) * hydrology_data%brt(j)
    sediment_data%clayld(j) = water_state_data%surf_bs(15, j) * hydrology_data%brt(j)
    sediment_data%sagyld(j) = water_state_data%surf_bs(16, j) * hydrology_data%brt(j)
    sediment_data%lagyld(j) = water_state_data%surf_bs(17, j) * hydrology_data%brt(j)

    nitrogen_data%sedorgn(j) = water_state_data%surf_bs(3, j) * hydrology_data%brt(j)
    phosphorus_data%sedorgp(j) = water_state_data%surf_bs(4, j) * hydrology_data%brt(j)
    nitrogen_data%surqno3(j) = water_state_data%surf_bs(5, j) * hydrology_data%brt(j)
    phosphorus_data%surqsolp(j) = water_state_data%surf_bs(6, j) * hydrology_data%brt(j)
    phosphorus_data%sedminpa(j) = water_state_data%surf_bs(7, j) * hydrology_data%brt(j)
    phosphorus_data%sedminps(j) = water_state_data%surf_bs(8, j) * hydrology_data%brt(j)
    bacteria_data%bactrolp = max(0., bacteria_data%bactrolp)
    bacteria_data%bactrop = max(0., bacteria_data%bactrop)
    bacteria_data%bactsedlp = max(0., bacteria_data%bactsedlp)
    bacteria_data%bactsedp = max(0., bacteria_data%bactsedp)
    if (pesticide_data%hrupest(j) == 1) then
      do k = 1, topology_data%npmx
        pesticide_data%pst_surq(k, j) = pesticide_data%pst_lag(k, 1, j) * hydrology_data%brt(j)
        pesticide_data%pst_sed(k, j) = pesticide_data%pst_lag(k, 2, j) * hydrology_data%brt(j)
      end do
    end if

    water_state_data%surf_bs(2, j) = water_state_data%surf_bs(2, j) - sediment_data%sedyld(j)

    water_state_data%surf_bs(13, j) = water_state_data%surf_bs(13, j) - sediment_data%sanyld(j)
    water_state_data%surf_bs(14, j) = water_state_data%surf_bs(14, j) - sediment_data%silyld(j)
    water_state_data%surf_bs(15, j) = water_state_data%surf_bs(15, j) - sediment_data%clayld(j)
    water_state_data%surf_bs(16, j) = water_state_data%surf_bs(16, j) - sediment_data%sagyld(j)
    water_state_data%surf_bs(17, j) = water_state_data%surf_bs(17, j) - sediment_data%lagyld(j)

    water_state_data%surf_bs(3, j) = water_state_data%surf_bs(3, j) - nitrogen_data%sedorgn(j)
    water_state_data%surf_bs(4, j) = water_state_data%surf_bs(4, j) - phosphorus_data%sedorgp(j)
    water_state_data%surf_bs(5, j) = water_state_data%surf_bs(5, j) - nitrogen_data%surqno3(j)
    water_state_data%surf_bs(6, j) = water_state_data%surf_bs(6, j) - phosphorus_data%surqsolp(j)
    water_state_data%surf_bs(7, j) = water_state_data%surf_bs(7, j) - phosphorus_data%sedminpa(j)
    water_state_data%surf_bs(8, j) = water_state_data%surf_bs(8, j) - phosphorus_data%sedminps(j)
    water_state_data%surf_bs(9, j) = water_state_data%surf_bs(9, j) - bacteria_data%bactrolp
    water_state_data%surf_bs(10, j) = water_state_data%surf_bs(10, j) - bacteria_data%bactrop
    water_state_data%surf_bs(11, j) = water_state_data%surf_bs(11, j) - bacteria_data%bactsedlp
    water_state_data%surf_bs(12, j) = water_state_data%surf_bs(12, j) - bacteria_data%bactsedp
    if (pesticide_data%hrupest(j) == 1) then
      do k = 1, topology_data%npmx
        pesticide_data%pst_lag(k, 1, j) = pesticide_data%pst_lag(k, 1, j) - pesticide_data%pst_surq(k, j)
        pesticide_data%pst_lag(k, 2, j) = pesticide_data%pst_lag(k, 2, j) - pesticide_data%pst_sed(k, j)
      end do
    end if

    return
  end subroutine surfstor
end module swat_surfstor_kernel
