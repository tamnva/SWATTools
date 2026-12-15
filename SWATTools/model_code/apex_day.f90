module swat_apex_day_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use parm, only: control_data, hydrology_data, indices_data, input_data, nitrogen_data, &
    & phosphorus_data, sediment_data, topology_data
  implicit none
  private
  public :: apex_day
contains

  subroutine apex_day

    !> @brief This subroutine inputs measured loadings to the stream network for Routing through the watershed where the records are summarized on a Daily basis
    !!
    !! @param[in] control_data%id1
    !!     first day of simulation in year (units: julian date)
    !! @param[in] control_data%ievent
    !!     rainfall/runoff code 0 daily rainfall/curve number technique 1 sub-daily
    !!     rainfall/Green&Ampt/hourly routing 3 sub-daily rainfall/Green&Ampt/hourly routing
    !! @param[in] topology_data%inum1
    !!     reach number
    !! @param[in,out] control_data%ifirstr(:)
    !!     measured data search code 0 first day of measured data located in file 1 first day of
    !!     measured data not located in file
    !! @param[in] topology_data%ihout
    !!     hydrograph storage location number
    !! @param[in] topology_data%inum1
    !!     file number
    !! @param[in] control_data%iyr
    !!     current year of simulation (actual year) (units: year)
    !! @param[in] topology_data%mvaro
    !!     max number of variables routed through the reach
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
    !!     carbonaceous biological oxygen demand (units: kg)
    !! @param[out] hydrology_data%varoute(17,:)
    !!     dissolved oxygen (units: kg)
    !! @param[out] hydrology_data%varoute(18,:)
    !!     persistent bacteria (units: # bact)
    !! @param[out] hydrology_data%varoute(19,:)
    !!     less persistent bacteria (units: # bact)
    !! @param[out] hydrology_data%varoute(20,:)
    !!     conservative metal #1 (units: kg)
    !! @param[out] hydrology_data%varoute(21,:)
    !!     conservative metal #2 (units: kg)
    !! @param[out] hydrology_data%varoute(22,:)
    !!     conservative metal #3 (units: kg)
    !! @par Local definitions
    !! - bactlpday: loading of less persistent bacteria to reach on day (units: # cfu/100ml)
    !! - bactpday: loading of persistent bacteria to reach on day (units: # cfu/100ml)
    !! - cbodday: CBOD loading to reach on day (units: kg)
    !! - chladay: chlorophyll a loading to reach on day (units: kg)
    !! - cmtl1day: loading of conservative metal #1 to reach on day (units: kg)
    !! - cmtl2day: loading of conservative metal #2 to reach on day (units: kg)
    !! - cmtl3day: loading of conservative metal #3 to reach on day (units: kg)
    !! - disoxday: dissolved oxygen loading to reach on day (units: kg)
    !! - floday: water loading to reach on day (units: m^3 H2O)
    !! - idap: julian date of record (units: julian date)
    !! - ii: counter
    !! - iyp: year of record (units: year)
    !! - j: counter
    !! - minpday: soluble P loading to reach on day (units: kg P)
    !! - nh3day: ammonia loading to reach on day (units: kg N)
    !! - no2day: nitrite loading to reach on day (units: kg N)
    !! - no3day: nitrate loading to reach on day (units: kg N)
    !! - orgnday: organic N loading to reach on day (units: kg N)
    !! - orgpday: organic P loading to reach on day (units: kg P)
    !! - sedday: sediment loading to reach on day (units: metric tons)
    !!


    ! Local variables
    integer(int64) :: ii

    hydrology_data%varoute(1:topology_data%mvaro, topology_data%ihout) = 0.
    hydrology_data%varoute(2:7, topology_data%ihout) = 0.
    hydrology_data%varoute(11:22, topology_data%ihout) = 0.
    if (control_data%ievent > 0) then
      do ii = 1, control_data%nstep
        hydrology_data%hhvaroute(1:topology_data%mvaro, topology_data%ihout, ii) = 0.
      end do
    end if

    ! Read from apex measured file
    ! Check if idap/iyp are same

    ! Changes for Mike Winchell if apex.swt files has a different start date than the SWAT run
    if (control_data%ifirsta(topology_data%inum1) == 1) then
      do
        read (400+topology_data%inum1, *) input_data%idapa(topology_data%inum1), input_data%iypa(topology_data%inum1), input_data%flodaya(topology_data%inum1), &
          sediment_data%seddaya(topology_data%inum1), nitrogen_data%orgndaya(topology_data%inum1), phosphorus_data%orgpdaya(topology_data%inum1), nitrogen_data%no3daya(topology_data%inum1), &
          phosphorus_data%minpdaya(topology_data%inum1)
        if (input_data%idapa(topology_data%inum1) == control_data%id1 .and. input_data%iypa(topology_data%inum1) == control_data%iyr) exit
      end do
      control_data%ifirsta(topology_data%inum1) = 0
    end if

    if (input_data%iypa(topology_data%inum1) == control_data%iyr .and. input_data%idapa(topology_data%inum1) == indices_data%i) then
      hydrology_data%varoute(2, topology_data%ihout) = input_data%flodaya(topology_data%inum1)
      hydrology_data%varoute(3, topology_data%ihout) = sediment_data%seddaya(topology_data%inum1)
      hydrology_data%varoute(4, topology_data%ihout) = nitrogen_data%orgndaya(topology_data%inum1)
      hydrology_data%varoute(5, topology_data%ihout) = phosphorus_data%orgpdaya(topology_data%inum1)
      hydrology_data%varoute(6, topology_data%ihout) = nitrogen_data%no3daya(topology_data%inum1)
      hydrology_data%varoute(7, topology_data%ihout) = phosphorus_data%minpdaya(topology_data%inum1)
      if (indices_data%curyr /= control_data%nbyr .and. control_data%iida /= control_data%idal) then
        read (400+topology_data%inum1, *) input_data%idapa(topology_data%inum1), input_data%iypa(topology_data%inum1), input_data%flodaya(topology_data%inum1), &
          sediment_data%seddaya(topology_data%inum1), nitrogen_data%orgndaya(topology_data%inum1), phosphorus_data%orgpdaya(topology_data%inum1), nitrogen_data%no3daya(topology_data%inum1), &
          phosphorus_data%minpdaya(topology_data%inum1)
      end if
    end if

    if (control_data%ievent > 0) then
      if (control_data%nstep > 0) then
        hydrology_data%hhvaroute(2, topology_data%ihout, 1:control_data%nstep) = input_data%flodaya(topology_data%inum1) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(3, topology_data%ihout, 1:control_data%nstep) = sediment_data%seddaya(topology_data%inum1) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(4, topology_data%ihout, 1:control_data%nstep) = nitrogen_data%orgndaya(topology_data%inum1) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(5, topology_data%ihout, 1:control_data%nstep) = phosphorus_data%orgpdaya(topology_data%inum1) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(6, topology_data%ihout, 1:control_data%nstep) = nitrogen_data%no3daya(topology_data%inum1) / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(7, topology_data%ihout, 1:control_data%nstep) = phosphorus_data%minpdaya(topology_data%inum1) / dfloat(control_data%nstep)
      end if
    end if

    return
  end subroutine apex_day
end module swat_apex_day_kernel
