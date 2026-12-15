module swat_rechour_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, hydrology_data, topology_data
  implicit none
  private
  public :: rechour
contains

  subroutine rechour

    !> @brief This subroutine inputs measured loadings to the stream network for Routing through the watershed where the records are summarized on a Hourly basis
    !!
    !! @param[in] control_data%id1
    !!     first day of simulation in year (units: julian date)
    !! @param[in] topology_data%inum1
    !!     reach number
    !! @param[in,out] control_data%ifirsthr(:)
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
    !! - bactlphr: loading of less persistent bacteria to reach in hour (units: # cfu/100ml)
    !! - bactphr: loading of persistent bacteria to reach in hour (units: # cfu/100ml)
    !! - cbodhr: CBOD loading to reach in hour (units: kg)
    !! - chlahr: chlorophyll a loading to reach in hour (units: kg)
    !! - cmtl1hr: loading of conservative metal #1 to reach in hour (units: kg)
    !! - cmtl2hr: loading of conservative metal #2 to reach in hour (units: kg)
    !! - cmtl3hr: loading of conservative metal #3 to reach in hour (units: kg)
    !! - disoxhr: dissolved oxygen loading to reach in hour (units: kg)
    !! - flohr: water loading to reach in hour (units: m^3 H2O)
    !! - idap: julian date of record (units: julian date)
    !! - ihr: hour of record (units: hour (0-23))
    !! - ii: counter
    !! - iyp: year of record (units: year)
    !! - j: counter
    !! - minphr: soluble P loading to reach in hour (units: kg P)
    !! - nh3hr: ammonia loading to reach in hour (units: kg N)
    !! - no2hr: nitrite loading to reach in hour (units: kg N)
    !! - no3hr: nitrate loading to reach in hour (units: kg N)
    !! - orgnhr: organic N loading to reach in hour (units: kg N)
    !! - orgphr: organic P loading to reach in hour (units: kg P)
    !! - sedhr: sediment loading to reach in hour (units: metric tons)
    !!


    ! Local variables
    real(real64) :: flohr, sedhr, orgnhr, orgphr, no3hr, minphr, solpsthr
    real(real64) :: nh3hr, no2hr, cmtl1hr, cmtl2hr, cmtl3hr, srbpsthr
    real(real64) :: bactphr, bactlphr, chlahr, disoxhr, cbodhr
    integer(int64) :: idap, iyp, ii, ihr

    ! Initialize variables
    idap = 0
    iyp = 0
    hydrology_data%varoute(1:topology_data%mvaro, topology_data%ihout) = 0.
    do ii = 1, control_data%nstep  ! Subhourly time step, jaehak jeong
      hydrology_data%hhvaroute(1:topology_data%mvaro, topology_data%ihout, ii) = 0.
    end do

    do ii = 1, control_data%nstep  ! Subhourly time step, jaehak jeong
      flohr = 0.
      sedhr = 0.
      orgnhr = 0.
      orgphr = 0.
      no3hr  = 0.
      minphr = 0.
      nh3hr = 0.
      no2hr = 0.
      cmtl1hr = 0.
      cmtl2hr = 0.
      cmtl3hr = 0.
      bactphr = 0.
      bactlphr = 0.
      chlahr = 0.
      disoxhr = 0.
      cbodhr = 0.
      solpsthr = 0.
      srbpsthr = 0.
      if (control_data%ifirsthr(topology_data%inum1) == 0) then
        read (200+topology_data%inum1, *) idap, iyp, ihr, flohr, sedhr, orgnhr, &
          orgphr, no3hr, nh3hr, no2hr, minphr, cbodhr, disoxhr, &
          chlahr, solpsthr, srbpsthr, bactphr, bactlphr, cmtl1hr, &
          cmtl2hr, cmtl3hr
      else
        control_data%ifirsthr(topology_data%inum1) = 0
        do
          read (200+topology_data%inum1, *) idap, iyp, ihr, flohr, sedhr, orgnhr, &
            orgphr, no3hr, nh3hr, no2hr, minphr, cbodhr, disoxhr, &
            chlahr, solpsthr, srbpsthr, bactphr, bactlphr, cmtl1hr, &
            cmtl2hr, cmtl3hr
          if (iyp + idap <= 0) exit
          if (iyp == control_data%iyr .and. idap == control_data%id1) exit
        end do
      end if

      hydrology_data%hhvaroute(2, topology_data%ihout, ii) = flohr
      hydrology_data%hhvaroute(3, topology_data%ihout, ii) = sedhr
      hydrology_data%hhvaroute(4, topology_data%ihout, ii) = orgnhr
      hydrology_data%hhvaroute(5, topology_data%ihout, ii) = orgphr
      hydrology_data%hhvaroute(6, topology_data%ihout, ii) = no3hr
      hydrology_data%hhvaroute(7, topology_data%ihout, ii) = minphr
      hydrology_data%hhvaroute(11, topology_data%ihout, ii) = solpsthr
      hydrology_data%hhvaroute(12, topology_data%ihout, ii) = srbpsthr
      hydrology_data%hhvaroute(13, topology_data%ihout, ii) = chlahr
      hydrology_data%hhvaroute(14, topology_data%ihout, ii) = nh3hr
      hydrology_data%hhvaroute(15, topology_data%ihout, ii) = no2hr
      hydrology_data%hhvaroute(16, topology_data%ihout, ii) = cbodhr
      hydrology_data%hhvaroute(17, topology_data%ihout, ii) = disoxhr
      hydrology_data%hhvaroute(18, topology_data%ihout, ii) = bactphr
      hydrology_data%hhvaroute(19, topology_data%ihout, ii) = bactlphr
      hydrology_data%hhvaroute(20, topology_data%ihout, ii) = cmtl1hr
      hydrology_data%hhvaroute(21, topology_data%ihout, ii) = cmtl2hr
      hydrology_data%hhvaroute(22, topology_data%ihout, ii) = cmtl3hr

      hydrology_data%varoute(2, topology_data%ihout) = hydrology_data%varoute(2, topology_data%ihout) + flohr
      hydrology_data%varoute(3, topology_data%ihout) = hydrology_data%varoute(3, topology_data%ihout) + sedhr
      hydrology_data%varoute(4, topology_data%ihout) = hydrology_data%varoute(4, topology_data%ihout) + orgnhr
      hydrology_data%varoute(5, topology_data%ihout) = hydrology_data%varoute(5, topology_data%ihout) + orgphr
      hydrology_data%varoute(6, topology_data%ihout) = hydrology_data%varoute(6, topology_data%ihout) + no3hr
      hydrology_data%varoute(7, topology_data%ihout) = hydrology_data%varoute(7, topology_data%ihout) + minphr
      hydrology_data%varoute(11, topology_data%ihout) = hydrology_data%varoute(11, topology_data%ihout) + solpsthr
      hydrology_data%varoute(12, topology_data%ihout) = hydrology_data%varoute(12, topology_data%ihout) + srbpsthr
      hydrology_data%varoute(13, topology_data%ihout) = hydrology_data%varoute(13, topology_data%ihout) + chlahr
      hydrology_data%varoute(14, topology_data%ihout) = hydrology_data%varoute(14, topology_data%ihout) + nh3hr
      hydrology_data%varoute(15, topology_data%ihout) = hydrology_data%varoute(15, topology_data%ihout) + no2hr
      hydrology_data%varoute(16, topology_data%ihout) = hydrology_data%varoute(16, topology_data%ihout) + cbodhr
      hydrology_data%varoute(17, topology_data%ihout) = hydrology_data%varoute(17, topology_data%ihout) + disoxhr
      hydrology_data%varoute(18, topology_data%ihout) = hydrology_data%varoute(18, topology_data%ihout) + bactphr
      hydrology_data%varoute(19, topology_data%ihout) = hydrology_data%varoute(19, topology_data%ihout) + bactlphr
      hydrology_data%varoute(20, topology_data%ihout) = hydrology_data%varoute(20, topology_data%ihout) + cmtl1hr
      hydrology_data%varoute(21, topology_data%ihout) = hydrology_data%varoute(21, topology_data%ihout) + cmtl2hr
      hydrology_data%varoute(22, topology_data%ihout) = hydrology_data%varoute(22, topology_data%ihout) + cmtl3hr

      ! Assumed equal distribution of sediment
      hydrology_data%varoute(23, topology_data%ihout) = hydrology_data%varoute(23, topology_data%ihout) + sedhr * 0.  ! Sand
      hydrology_data%varoute(24, topology_data%ihout) = hydrology_data%varoute(24, topology_data%ihout) + sedhr * 1.  ! Silt
      hydrology_data%varoute(25, topology_data%ihout) = hydrology_data%varoute(25, topology_data%ihout) + sedhr * 0.  ! Cla
      hydrology_data%varoute(26, topology_data%ihout) = hydrology_data%varoute(26, topology_data%ihout) + sedhr * 0.  ! Sag
      hydrology_data%varoute(27, topology_data%ihout) = hydrology_data%varoute(27, topology_data%ihout) + sedhr * 0.  ! Lag
      hydrology_data%varoute(28, topology_data%ihout) = 0.  ! Gravel

      hydrology_data%qhy(ii, topology_data%ihout, hydrology_data%ihx(1)) = hydrology_data%hhvaroute(2, topology_data%ihout, ii) / (hydrology_data%dthy * 3600.)  ! Added by Jaehak for subdaily routing, 2019

    end do

    return
  end subroutine rechour
end module swat_rechour_kernel
