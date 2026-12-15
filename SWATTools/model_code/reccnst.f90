module swat_reccnst_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use parm, only: bacteria_data, control_data, hydrology_data, input_data, nitrogen_data, &
    & pesticide_data, phosphorus_data, sediment_data, topology_data, water_quality_data
  implicit none
  private
  public :: reccnst
contains

  subroutine reccnst

    !> @brief This subroutine inputs measured loadings to the stream network
    !!
    !! @details
    !! For routing through the watershed where the records are averaged
    !! Over the entire period of record
    !! @param[in] bacteria_data%bactlpcnst(:)
    !!     average daily less persistent bacteria loading to reach (units: # cfu/100ml)
    !! @param[in] bacteria_data%bactpcnst(:)
    !!     average daily persistent bacteria loading to reach (units: # cfu/100ml)
    !! @param[in] water_quality_data%cbodcnst(:)
    !!     average daily CBOD loading to reach (units: kg/day)
    !! @param[in] water_quality_data%chlacnst(:)
    !!     average daily chlorophyll-a loading to reach (units: kg/day)
    !! @param[in] water_quality_data%cmtl1cnst(:)
    !!     average daily conservative metal #1 loading (units: kg/day)
    !! @param[in] water_quality_data%cmtl2cnst(:)
    !!     average daily conservative metal #2 loading (units: kg/day)
    !! @param[in] water_quality_data%cmtl3cnst(:)
    !!     average daily conservative metal #3 loading (units: kg/day)
    !! @param[in] water_quality_data%disoxcnst(:)
    !!     average daily dissolved oxygen loading to reach (units: kg/day)
    !! @param[in] input_data%flocnst(:)
    !!     average daily water loading to reach (units: m^3 H2O/day)
    !! @param[in] control_data%ievent
    !!     rainfall/runoff code 0 daily rainfall/curve number technique 1 sub-daily
    !!     rainfall/Green&Ampt/hourly routing 3 sub-daily rainfall/Green&Ampt/hourly routing
    !! @param[in] topology_data%ihout
    !!     hydrograph storage location number
    !! @param[in] topology_data%inum1
    !!     file number
    !! @param[in] topology_data%mvaro
    !!     max number of variables routed through the reach
    !! @param[in] phosphorus_data%minpcnst(:)
    !!     average daily soluble P loading to reach (units: kg P/day)
    !! @param[in] nitrogen_data%nh3cnst(:)
    !!     average daily ammonia loading to reach (units: kg N/day)
    !! @param[in] nitrogen_data%no2cnst(:)
    !!     average daily nitrite loading to reach (units: kg N/day)
    !! @param[in] nitrogen_data%no3cnst(:)
    !!     average daily nitrate loading to reach (units: kg N/day)
    !! @param[in] nitrogen_data%orgncnst(:)
    !!     average daily organic N loading to reach (units: kg N/day)
    !! @param[in] phosphorus_data%orgpcnst(:)
    !!     average daily organic P loading to reach (units: kg P/day)
    !! @param[in] sediment_data%sedcnst(:)
    !!     average daily sediment loading to reach (units: metric tons/d)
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
    if (control_data%ievent > 0) then
      do ii = 1, control_data%nstep
        hydrology_data%hhvaroute(1:topology_data%mvaro, topology_data%ihout, ii) = 0.
      end do
    end if

    hydrology_data%varoute(2, topology_data%ihout) = input_data%flocnst(topology_data%inum1)
    hydrology_data%varoute(3, topology_data%ihout) = sediment_data%sedcnst(topology_data%inum1)
    hydrology_data%varoute(4, topology_data%ihout) = nitrogen_data%orgncnst(topology_data%inum1)
    hydrology_data%varoute(5, topology_data%ihout) = phosphorus_data%orgpcnst(topology_data%inum1)
    hydrology_data%varoute(6, topology_data%ihout) = nitrogen_data%no3cnst(topology_data%inum1)
    hydrology_data%varoute(7, topology_data%ihout) = phosphorus_data%minpcnst(topology_data%inum1)
    hydrology_data%varoute(11, topology_data%ihout) = pesticide_data%solpstcnst(topology_data%inum1)
    hydrology_data%varoute(12, topology_data%ihout) = pesticide_data%srbpstcnst(topology_data%inum1)
    hydrology_data%varoute(13, topology_data%ihout) = water_quality_data%chlacnst(topology_data%inum1)
    hydrology_data%varoute(14, topology_data%ihout) = nitrogen_data%nh3cnst(topology_data%inum1)
    hydrology_data%varoute(15, topology_data%ihout) = nitrogen_data%no2cnst(topology_data%inum1)
    hydrology_data%varoute(16, topology_data%ihout) = water_quality_data%cbodcnst(topology_data%inum1)
    hydrology_data%varoute(17, topology_data%ihout) = water_quality_data%disoxcnst(topology_data%inum1)
    hydrology_data%varoute(18, topology_data%ihout) = bacteria_data%bactpcnst(topology_data%inum1)
    hydrology_data%varoute(19, topology_data%ihout) = bacteria_data%bactlpcnst(topology_data%inum1)
    hydrology_data%varoute(20, topology_data%ihout) = water_quality_data%cmtl1cnst(topology_data%inum1)
    hydrology_data%varoute(21, topology_data%ihout) = water_quality_data%cmtl2cnst(topology_data%inum1)
    hydrology_data%varoute(22, topology_data%ihout) = water_quality_data%cmtl3cnst(topology_data%inum1)

    ! Assumed equal distribution of sediment
    hydrology_data%varoute(23, topology_data%ihout) = sediment_data%sedcnst(topology_data%inum1) * 0.  ! Sand
    hydrology_data%varoute(24, topology_data%ihout) = sediment_data%sedcnst(topology_data%inum1) * 1.  ! Silt
    hydrology_data%varoute(25, topology_data%ihout) = sediment_data%sedcnst(topology_data%inum1) * 0.  ! Cla
    hydrology_data%varoute(26, topology_data%ihout) = sediment_data%sedcnst(topology_data%inum1) * 0.  ! Sag
    hydrology_data%varoute(27, topology_data%ihout) = sediment_data%sedcnst(topology_data%inum1) * 0.  ! Lag
    hydrology_data%varoute(28, topology_data%ihout) = 0.  ! Gravel

    if (control_data%ievent > 0) then
      do ii = 1, control_data%nstep
        hydrology_data%hhvaroute(2, topology_data%ihout, ii) = input_data%flocnst(topology_data%inum1) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(3, topology_data%ihout, ii) = sediment_data%sedcnst(topology_data%inum1) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(4, topology_data%ihout, ii) = nitrogen_data%orgncnst(topology_data%inum1) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(5, topology_data%ihout, ii) = phosphorus_data%orgpcnst(topology_data%inum1) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(6, topology_data%ihout, ii) = nitrogen_data%no3cnst(topology_data%inum1) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(7, topology_data%ihout, ii) = phosphorus_data%minpcnst(topology_data%inum1) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(11, topology_data%ihout, ii) = pesticide_data%solpstcnst(topology_data%inum1) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(12, topology_data%ihout, ii) = pesticide_data%srbpstcnst(topology_data%inum1) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(13, topology_data%ihout, ii) = water_quality_data%chlacnst(topology_data%inum1) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(14, topology_data%ihout, ii) = nitrogen_data%nh3cnst(topology_data%inum1) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(15, topology_data%ihout, ii) = nitrogen_data%no2cnst(topology_data%inum1) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(16, topology_data%ihout, ii) = water_quality_data%cbodcnst(topology_data%inum1) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(17, topology_data%ihout, ii) = water_quality_data%disoxcnst(topology_data%inum1) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(18, topology_data%ihout, ii) = bacteria_data%bactpcnst(topology_data%inum1) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(19, topology_data%ihout, ii) = bacteria_data%bactlpcnst(topology_data%inum1) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(20, topology_data%ihout, ii) = water_quality_data%cmtl1cnst(topology_data%inum1) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(21, topology_data%ihout, ii) = water_quality_data%cmtl2cnst(topology_data%inum1) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(22, topology_data%ihout, ii) = water_quality_data%cmtl3cnst(topology_data%inum1) / dfloat(control_data%nstep)

        hydrology_data%qhy(ii, topology_data%ihout, hydrology_data%ihx(1))=hydrology_data%hhvaroute(2, topology_data%ihout, ii)/(hydrology_data%dthy * 3600.)  ! M3 -> m3/s Jaehak flood routing 2022

      end do
    end if

    return
  end subroutine reccnst
end module swat_reccnst_kernel
