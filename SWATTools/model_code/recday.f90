module swat_recday_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, hydrology_data, salinity_data, topology_data
  implicit none
  private
  public :: recday
contains

  subroutine recday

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
    !! @param[out] hydrology_data%varoute(34,:)
    !!     Salt Constituent 1 (units: ppm)
    !! @param[out] hydrology_data%varoute(35,:)
    !!     Salt Constituent 2 (units: ppm)
    !! @param[out] hydrology_data%varoute(36,:)
    !!     Salt Constituent 3 (units: ppm)
    !! @param[out] hydrology_data%varoute(37,:)
    !!     Salt Constituent 4 (units: ppm)
    !! @param[out] hydrology_data%varoute(38,:)
    !!     Salt Constituent 5 (units: ppm)
    !! @param[out] hydrology_data%varoute(39,:)
    !!     Salt Constituent 6 -- salt Srini (units: ppm)
    !! @param[out] hydrology_data%varoute(40,:)
    !!     Salt Constituent 7 (units: ppm)
    !! @param[out] hydrology_data%varoute(41,:)
    !!     Salt Constituent 8 (units: ppm)
    !! @param[out] hydrology_data%varoute(42,:)
    !!     Salt Constituent 9 (units: ppm)
    !! @param[out] hydrology_data%varoute(43,:)
    !!     Salt Constituent 10 !! ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~
    !!     ~ ~ ~ (units: ppm)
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
    !! - minpday: soluble P loading to reach on day (units: kg P)
    !! - nh3day: ammonia loading to reach on day (units: kg N)
    !! - no2day: nitrite loading to reach on day (units: kg N)
    !! - no3day: nitrate loading to reach on day (units: kg N)
    !! - orgnday: organic N loading to reach on day (units: kg N)
    !! - orgpday: organic P loading to reach on day (units: kg P)
    !! - sedday: sediment loading to reach on day (units: metric tons)
    !!


    ! Local variables
    real(real64) :: floday, sedday, orgnday, orgpday, no3day, minpday
    real(real64) :: nh3day, no2day, cmtl1day, cmtl2day, cmtl3day, solpstday
    real(real64) :: bactpday, bactlpday, chladay, disoxday, cbodday, srbpstday
    integer(int64) :: idap, iyp, ii
    real(real64) :: salt1, salt2, salt3, salt4, salt5  ! Salt srini
    real(real64) :: salt6, salt7, salt8, salt9, salt10  ! Salt srini

    ! Initialize variables
    floday = 0.
    sedday = 0.
    orgnday = 0.
    orgpday = 0.
    no3day = 0.
    minpday = 0.
    nh3day = 0.
    no2day = 0.
    cmtl1day = 0.
    cmtl2day = 0.
    cmtl3day = 0.
    salt1 = 0.  ! Salt Srini
    salt2 = 0.
    salt3 = 0.
    salt4 = 0.
    salt5 = 0.
    salt6 = 0.
    salt7 = 0.
    salt8 = 0.
    salt9 = 0.
    salt10 = 0.  ! Salt Srini
    bactpday = 0.
    bactlpday = 0.
    chladay = 0.
    disoxday = 0.
    cbodday = 0.
    solpstday = 0.
    srbpstday = 0.
    idap = 0
    iyp = 0
    hydrology_data%varoute(1:topology_data%mvaro, topology_data%ihout) = 0.
    do ii = 1, control_data%nstep
      hydrology_data%hhvaroute(1:topology_data%mvaro, topology_data%ihout, ii) = 0.
    end do

    if (control_data%ifirstr(topology_data%inum1) == 0) then
      if (salinity_data%isalt == 0) then
        read (555+topology_data%inum1, *) idap, iyp, floday, sedday, orgnday, &
          orgpday, no3day, nh3day, no2day, minpday, cbodday, &
          disoxday, chladay, solpstday, srbpstday, bactpday, &
          bactlpday, cmtl1day, cmtl2day, cmtl3day
      else
        read (555+topology_data%inum1, *) idap, iyp, floday, sedday, orgnday, &
          orgpday, no3day, nh3day, no2day, minpday, cbodday, &
          disoxday, chladay, solpstday, srbpstday, bactpday, &
          bactlpday, cmtl1day, cmtl2day, cmtl3day, salt1, salt2, &
          salt3, salt4, salt5, salt6, salt7, salt8, salt9, salt10
      end if
    else
      control_data%ifirstr(topology_data%inum1) = 0
      do
        read (555+topology_data%inum1, *) idap, iyp, floday, sedday, orgnday, &
          orgpday, no3day, nh3day, no2day, minpday, cbodday, &
          disoxday, chladay, solpstday, srbpstday, bactpday, &
          bactlpday, cmtl1day, cmtl2day, cmtl3day
        if (iyp + idap <= 0) exit
        if (iyp == control_data%iyr .and. idap == control_data%id1) exit
      end do
    end if

    hydrology_data%varoute(2, topology_data%ihout) = floday
    hydrology_data%varoute(3, topology_data%ihout) = sedday
    hydrology_data%varoute(4, topology_data%ihout) = orgnday
    hydrology_data%varoute(5, topology_data%ihout) = orgpday
    hydrology_data%varoute(6, topology_data%ihout) = no3day
    hydrology_data%varoute(7, topology_data%ihout) = minpday
    hydrology_data%varoute(11, topology_data%ihout) = solpstday
    hydrology_data%varoute(12, topology_data%ihout) = srbpstday
    hydrology_data%varoute(13, topology_data%ihout) = chladay
    hydrology_data%varoute(14, topology_data%ihout) = nh3day
    hydrology_data%varoute(15, topology_data%ihout) = no2day
    hydrology_data%varoute(16, topology_data%ihout) = cbodday
    hydrology_data%varoute(17, topology_data%ihout) = disoxday
    hydrology_data%varoute(18, topology_data%ihout) = bactpday
    hydrology_data%varoute(19, topology_data%ihout) = bactlpday
    hydrology_data%varoute(20, topology_data%ihout) = cmtl1day
    hydrology_data%varoute(21, topology_data%ihout) = cmtl2day
    hydrology_data%varoute(22, topology_data%ihout) = cmtl3day

    ! Assumed equal distribution of sediment
    hydrology_data%varoute(23, topology_data%ihout) = sedday * 0.  ! Sand
    hydrology_data%varoute(24, topology_data%ihout) = sedday * 1.  ! Silt
    hydrology_data%varoute(25, topology_data%ihout) = sedday * 0.  ! Cla
    hydrology_data%varoute(26, topology_data%ihout) = sedday * 0.  ! Sag
    hydrology_data%varoute(27, topology_data%ihout) = sedday * 0.  ! Lag
    hydrology_data%varoute(28, topology_data%ihout) = 0.  ! Gravel

    hydrology_data%varoute(34, topology_data%ihout) = salt1 * hydrology_data%varoute(2, topology_data%ihout) / 1000.
    hydrology_data%varoute(35, topology_data%ihout) = salt2 * hydrology_data%varoute(2, topology_data%ihout) / 1000.
    hydrology_data%varoute(36, topology_data%ihout) = salt3 * hydrology_data%varoute(2, topology_data%ihout) / 1000.
    hydrology_data%varoute(37, topology_data%ihout) = salt4 * hydrology_data%varoute(2, topology_data%ihout) / 1000.
    hydrology_data%varoute(38, topology_data%ihout) = salt5 * hydrology_data%varoute(2, topology_data%ihout) / 1000.  ! Salt
    hydrology_data%varoute(39, topology_data%ihout) = salt6 * hydrology_data%varoute(2, topology_data%ihout) / 1000.  ! Salt srini
    hydrology_data%varoute(40, topology_data%ihout) = salt7 * hydrology_data%varoute(2, topology_data%ihout) / 1000.
    hydrology_data%varoute(41, topology_data%ihout) = salt8 * hydrology_data%varoute(2, topology_data%ihout) / 1000.
    hydrology_data%varoute(42, topology_data%ihout) = salt9 * hydrology_data%varoute(2, topology_data%ihout) / 1000.
    hydrology_data%varoute(43, topology_data%ihout) = salt10 * hydrology_data%varoute(2, topology_data%ihout) / 1000.

    if (control_data%ievent > 0) then
      do ii = 1, control_data%nstep
        hydrology_data%hhvaroute(2, topology_data%ihout, ii) = floday / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(3, topology_data%ihout, ii) = sedday / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(4, topology_data%ihout, ii) = orgnday / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(5, topology_data%ihout, ii) = orgpday / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(6, topology_data%ihout, ii) = no3day / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(7, topology_data%ihout, ii) = minpday / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(11, topology_data%ihout, ii) = solpstday / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(12, topology_data%ihout, ii) = srbpstday / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(13, topology_data%ihout, ii) = chladay / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(14, topology_data%ihout, ii) = nh3day / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(15, topology_data%ihout, ii) = no2day / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(16, topology_data%ihout, ii) = cbodday / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(17, topology_data%ihout, ii) = disoxday / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(18, topology_data%ihout, ii) = bactpday / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(19, topology_data%ihout, ii) = bactlpday / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(20, topology_data%ihout, ii) = cmtl1day / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(21, topology_data%ihout, ii) = cmtl2day / dfloat(control_data%nstep)
        hydrology_data%hhvaroute(22, topology_data%ihout, ii) = cmtl3day / dfloat(control_data%nstep)

        hydrology_data%qhy(ii, topology_data%ihout, hydrology_data%ihx(1))=hydrology_data%hhvaroute(2, topology_data%ihout, ii)/(hydrology_data%dthy * 3600.)  ! M3 -> m3/s Jaehak flood routing 2022

      end do
    end if

    return
  end subroutine recday
end module swat_recday_kernel
