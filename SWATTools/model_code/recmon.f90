module swat_recmon_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use parm, only: bacteria_data, control_data, hydrology_data, indices_data, input_data, &
    & nitrogen_data, pesticide_data, phosphorus_data, sediment_data, topology_data, &
    & water_quality_data
  implicit none
  private
  public :: recmon
contains

  subroutine recmon

    !> @brief This subroutine inputs measured loadings to the stream network
    !!
    !! @details
    !! For routing through the watershed where the records are summarized
    !! On a monthly basis
    !! @param[in] bacteria_data%bactlpmon(:,:,:)
    !!     average amount of less persistent bacteria loaded to stream on a given day in the month
    !!     (units: # cfu/100ml)
    !! @param[in] bacteria_data%bactpmon(:,:,:)
    !!     average amount of persistent bacteria loaded to stream on a given day in the month
    !!     (units: # cfu/100ml)
    !! @param[in] water_quality_data%cbodmon(:,:,:)
    !!     average amount of CBOD loaded to stream on a given day in the month (units: kg/day)
    !! @param[in] water_quality_data%chlamon(:,:,:)
    !!     average amount of chlorophyll a loaded to stream on a given day in the month (units:
    !!     kg/day)
    !! @param[in] water_quality_data%cmtl1mon(:,:,:)
    !!     average amount of conservative metal #1 loaded to stream on a given day in the month
    !!     (units: kg/day)
    !! @param[in] water_quality_data%cmtl2mon(:,:,:)
    !!     average amount of conservative metal #2 loaded to stream on a given day in the month
    !!     (units: kg/day)
    !! @param[in] water_quality_data%cmtl3mon(:,:,:)
    !!     average amount of conservative metal #3 loaded to stream on a given day in the month
    !!     (units: kg/day)
    !! @param[in] indices_data%curyr
    !!     year of simulation
    !! @param[in] water_quality_data%disoxmon(:,:,:)
    !!     average amount of dissolved oxygen loaded to stream on a given day in the month (units:
    !!     kg/day)
    !! @param[in] control_data%ievent
    !!     rainfall/runoff code 0 daily rainfall/curve number technique 1 sub-daily
    !!     rainfall/Green&Ampt/hourly routing 3 sub-daily rainfall/Green&Ampt/hourly routing
    !! @param[in] topology_data%ihout
    !!     hydrograph storage location number
    !! @param[in] topology_data%inum1
    !!     file number
    !! @param[in] input_data%flomon(:,:,:)
    !!     average amount of water loaded to stream on a given day in the month (units: m^3/day)
    !! @param[in] phosphorus_data%minpmon(:,:,:)
    !!     average amount of soluble P loaded to stream on a given day in the month (units: kg
    !!     P/day)
    !! @param[in] indices_data%i_mo
    !!     month of simulation
    !! @param[in] topology_data%mvaro
    !!     max number of variables routed through the reach
    !! @param[in] nitrogen_data%nh3mon(:,:,:)
    !!     average amount of NH3-N loaded to stream on a given day in the month (units: kg N/day)
    !! @param[in] nitrogen_data%no2mon(:,:,:)
    !!     average amount of NO2-N loaded to stream on a given day in the month (units: kg N/day)
    !! @param[in] nitrogen_data%no3mon(:,:,:)
    !!     average amount of NO3-N loaded to stream on a given day in the month (units: kg N/day)
    !! @param[in] nitrogen_data%orgnmon(:,:,:)
    !!     average amount of organic N loaded to stream on a given day in the month (units: kg
    !!     N/day)
    !! @param[in] phosphorus_data%orgpmon(:,:,:)
    !!     average amount of organic P loaded to stream on a given day in the month (units: kg
    !!     P/day)
    !! @param[in] sediment_data%sedmon(:,:,:)
    !!     average amount of sediment loaded to stream on a given day in the month (units: metric
    !!     tons/d)
    !! @param[out] hydrology_data%hhvaroute(2,:,:)
    !!     volume of water (units: m^3)
    !! @param[out] hydrology_data%hhvaroute(3,:,:)
    !!     sediment (units: metric tons)
    !! @param[out] hydrology_data%hhvaroute(4,:,:)
    !!     organic N (units: kg N)
    !! @param[out] hydrology_data%hhvaroute(5,:,:)
    !!     organic P (units: kg P)
    !! @param[out] hydrology_data%hhvaroute(6,:,:)
    !!     NO3-N (units: kg N)
    !! @param[out] hydrology_data%hhvaroute(7,:,:)
    !!     mineral (soluble) P (units: kg P)
    !! @param[out] hydrology_data%hhvaroute(13,:,:)
    !!     chlorophyll-a (units: kg)
    !! @param[out] hydrology_data%hhvaroute(14,:,:)
    !!     NH3 (units: kg N)
    !! @param[out] hydrology_data%hhvaroute(15,:,:)
    !!     NO2 (units: kg N)
    !! @param[out] hydrology_data%hhvaroute(16,:,:)
    !!     carbonaceous biological oxygen demand (units: kg)
    !! @param[out] hydrology_data%hhvaroute(17,:,:)
    !!     dissolved oxygen (units: kg)
    !! @param[out] hydrology_data%hhvaroute(18,:,:)
    !!     persistent bacteria (units: # cfu/100ml)
    !! @param[out] hydrology_data%hhvaroute(19,:,:)
    !!     less persistent bacteria (units: # cfu/100ml)
    !! @param[out] hydrology_data%hhvaroute(20,:,:)
    !!     conservative metal #1 (units: kg)
    !! @param[out] hydrology_data%hhvaroute(21,:,:)
    !!     conservative metal #2 (units: kg)
    !! @param[out] hydrology_data%hhvaroute(22,:,:)
    !!     conservative metal #3 (units: kg)
    !! @param[out] hydrology_data%varoute(2,:)
    !!     volume of water (units: m^3)
    !! @param[out] hydrology_data%varoute(3,:)
    !!     sediment (units: metric tons)
    !! @param[out] hydrology_data%varoute(4,:)
    !!     organic N (units: kg N)
    !! @param[out] hydrology_data%varoute(5,:)
    !!     organic P (units: kg P)
    !! @param[out] hydrology_data%varoute(6,:)
    !!     NO3-N (units: kg N)
    !! @param[out] hydrology_data%varoute(7,:)
    !!     mineral (soluble) P (units: kg P)
    !! @param[out] hydrology_data%varoute(13,:)
    !!     chlorophyll-a (units: kg)
    !! @param[out] hydrology_data%varoute(14,:)
    !!     NH3 (units: kg N)
    !! @param[out] hydrology_data%varoute(15,:)
    !!     NO2 (units: kg N)
    !! @param[out] hydrology_data%varoute(16,:)
    !!     CBOD (units: kg)
    !! @param[out] hydrology_data%varoute(17,:)
    !!     dissolved oxygen (units: kg)
    !! @param[out] hydrology_data%varoute(18,:)
    !!     persistent bacteria (units: # cfu/100ml)
    !! @param[out] hydrology_data%varoute(19,:)
    !!     less persistent bacteria (units: # cfu/100ml)
    !! @param[out] hydrology_data%varoute(20,:)
    !!     conservative metal #1 (units: kg)
    !! @param[out] hydrology_data%varoute(21,:)
    !!     conservative metal #2 (units: kg)
    !! @param[out] hydrology_data%varoute(22,:)
    !!     conservative metal #3 (units: kg)
    !! @par Local definitions
    !! - ii: counter
    !!


    ! Local variables
    integer(int64) :: ii

    ! Zero flow out variables
    hydrology_data%varoute(1:topology_data%mvaro, topology_data%ihout) = 0.
    do ii = 1, control_data%nstep
      hydrology_data%hhvaroute(1:topology_data%mvaro, topology_data%ihout, ii) = 0.
    end do

    hydrology_data%varoute(2, topology_data%ihout) = input_data%flomon(topology_data%inum1, indices_data%curyr, indices_data%i_mo)
    hydrology_data%varoute(3, topology_data%ihout) = sediment_data%sedmon(topology_data%inum1, indices_data%curyr, indices_data%i_mo)
    hydrology_data%varoute(4, topology_data%ihout) = nitrogen_data%orgnmon(topology_data%inum1, indices_data%curyr, indices_data%i_mo)
    hydrology_data%varoute(5, topology_data%ihout) = phosphorus_data%orgpmon(topology_data%inum1, indices_data%curyr, indices_data%i_mo)
    hydrology_data%varoute(6, topology_data%ihout) = nitrogen_data%no3mon(topology_data%inum1, indices_data%curyr, indices_data%i_mo)
    hydrology_data%varoute(7, topology_data%ihout) = phosphorus_data%minpmon(topology_data%inum1, indices_data%curyr, indices_data%i_mo)
    hydrology_data%varoute(11, topology_data%ihout) = pesticide_data%solpstmon(topology_data%inum1, indices_data%curyr, indices_data%i_mo)
    hydrology_data%varoute(12, topology_data%ihout) = pesticide_data%srbpstmon(topology_data%inum1, indices_data%curyr, indices_data%i_mo)
    hydrology_data%varoute(13, topology_data%ihout) = water_quality_data%chlamon(topology_data%inum1, indices_data%curyr, indices_data%i_mo)
    hydrology_data%varoute(14, topology_data%ihout) = nitrogen_data%nh3mon(topology_data%inum1, indices_data%curyr, indices_data%i_mo)
    hydrology_data%varoute(15, topology_data%ihout) = nitrogen_data%no2mon(topology_data%inum1, indices_data%curyr, indices_data%i_mo)
    hydrology_data%varoute(16, topology_data%ihout) = water_quality_data%cbodmon(topology_data%inum1, indices_data%curyr, indices_data%i_mo)
    hydrology_data%varoute(17, topology_data%ihout) = water_quality_data%disoxmon(topology_data%inum1, indices_data%curyr, indices_data%i_mo)
    hydrology_data%varoute(18, topology_data%ihout) = bacteria_data%bactpmon(topology_data%inum1, indices_data%curyr, indices_data%i_mo)
    hydrology_data%varoute(19, topology_data%ihout) = bacteria_data%bactlpmon(topology_data%inum1, indices_data%curyr, indices_data%i_mo)
    hydrology_data%varoute(20, topology_data%ihout) = water_quality_data%cmtl1mon(topology_data%inum1, indices_data%curyr, indices_data%i_mo)
    hydrology_data%varoute(21, topology_data%ihout) = water_quality_data%cmtl2mon(topology_data%inum1, indices_data%curyr, indices_data%i_mo)
    hydrology_data%varoute(22, topology_data%ihout) = water_quality_data%cmtl3mon(topology_data%inum1, indices_data%curyr, indices_data%i_mo)

    ! Assumed equal distribution of sediment
    hydrology_data%varoute(23, topology_data%ihout) = sediment_data%sedmon(topology_data%inum1, indices_data%curyr, indices_data%i_mo) * 0.  ! Sand
    hydrology_data%varoute(24, topology_data%ihout) = sediment_data%sedmon(topology_data%inum1, indices_data%curyr, indices_data%i_mo) * 1.  ! Silt
    hydrology_data%varoute(25, topology_data%ihout) = sediment_data%sedmon(topology_data%inum1, indices_data%curyr, indices_data%i_mo) * 0.  ! Cla
    hydrology_data%varoute(26, topology_data%ihout) = sediment_data%sedmon(topology_data%inum1, indices_data%curyr, indices_data%i_mo) * 0.  ! Sag
    hydrology_data%varoute(27, topology_data%ihout) = sediment_data%sedmon(topology_data%inum1, indices_data%curyr, indices_data%i_mo) * 0.  ! Lag
    hydrology_data%varoute(28, topology_data%ihout) = 0.  ! Gravel

    if (control_data%ievent > 0) then
      do ii = 1, control_data%nstep
        hydrology_data%hhvaroute(2, topology_data%ihout, ii) = input_data%flomon(topology_data%inum1, indices_data%curyr, indices_data%i_mo) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(3, topology_data%ihout, ii) = sediment_data%sedmon(topology_data%inum1, indices_data%curyr, indices_data%i_mo) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(4, topology_data%ihout, ii) = nitrogen_data%orgnmon(topology_data%inum1, indices_data%curyr, indices_data%i_mo) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(5, topology_data%ihout, ii) = phosphorus_data%orgpmon(topology_data%inum1, indices_data%curyr, indices_data%i_mo) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(6, topology_data%ihout, ii) = nitrogen_data%no3mon(topology_data%inum1, indices_data%curyr, indices_data%i_mo) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(7, topology_data%ihout, ii) = phosphorus_data%minpmon(topology_data%inum1, indices_data%curyr, indices_data%i_mo) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(11, topology_data%ihout, ii) = pesticide_data%solpstmon(topology_data%inum1, indices_data%curyr, indices_data%i_mo) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(12, topology_data%ihout, ii) = pesticide_data%srbpstmon(topology_data%inum1, indices_data%curyr, indices_data%i_mo) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(13, topology_data%ihout, ii) = water_quality_data%chlamon(topology_data%inum1, indices_data%curyr, indices_data%i_mo) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(14, topology_data%ihout, ii) = nitrogen_data%nh3mon(topology_data%inum1, indices_data%curyr, indices_data%i_mo) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(15, topology_data%ihout, ii) = nitrogen_data%no2mon(topology_data%inum1, indices_data%curyr, indices_data%i_mo) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(16, topology_data%ihout, ii) = water_quality_data%cbodmon(topology_data%inum1, indices_data%curyr, indices_data%i_mo) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(17, topology_data%ihout, ii) = water_quality_data%disoxmon(topology_data%inum1, indices_data%curyr, indices_data%i_mo) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(18, topology_data%ihout, ii) = bacteria_data%bactpmon(topology_data%inum1, indices_data%curyr, indices_data%i_mo) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(19, topology_data%ihout, ii) = bacteria_data%bactlpmon(topology_data%inum1, indices_data%curyr, indices_data%i_mo) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(20, topology_data%ihout, ii) = water_quality_data%cmtl1mon(topology_data%inum1, indices_data%curyr, indices_data%i_mo) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(21, topology_data%ihout, ii) = water_quality_data%cmtl2mon(topology_data%inum1, indices_data%curyr, indices_data%i_mo) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(22, topology_data%ihout, ii) = water_quality_data%cmtl3mon(topology_data%inum1, indices_data%curyr, indices_data%i_mo) / dfloat(control_data%nstep)

        hydrology_data%qhy(ii, topology_data%ihout, hydrology_data%ihx(1))=hydrology_data%hhvaroute(2, topology_data%ihout, ii)/(hydrology_data%dthy * 3600.)  ! M3 -> m3/s Jaehak flood routing 2022

      end do
    end if

    return
  end subroutine recmon
end module swat_recmon_kernel
