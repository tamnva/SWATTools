module swat_saveconc_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, hydrology_data, indices_data, topology_data
  implicit none
  private
  public :: saveconc
contains

  subroutine saveconc

    !> @brief This subroutine saves hourly or average daily concentrations from A particular hydrograph node to a file
    !!
    !! @param[in] hydrology_data%hhvaroute(1,:)
    !!     temperature (units: deg C)
    !! @param[in] hydrology_data%hhvaroute(2,:)
    !!     water (units: m^3 H2O)
    !! @param[in] hydrology_data%hhvaroute(3,:)
    !!     sediment (units: metric tons)
    !! @param[in] hydrology_data%hhvaroute(4,:)
    !!     organic nitrogen (units: kg N)
    !! @param[in] hydrology_data%hhvaroute(5,:)
    !!     organic phosphorus (units: kg P)
    !! @param[in] hydrology_data%hhvaroute(6,:)
    !!     nitrate (units: kg N)
    !! @param[in] hydrology_data%hhvaroute(7,:)
    !!     mineral phosphorus (units: kg P)
    !! @param[in] hydrology_data%hhvaroute(11,:)
    !!     pesticide in solution (units: mg pst)
    !! @param[in] hydrology_data%hhvaroute(12,:)
    !!     pesticide sorbed to sediment (units: mg pst)
    !! @param[in] hydrology_data%hhvaroute(13,:)
    !!     chlorophyll-a (units: kg)
    !! @param[in] hydrology_data%hhvaroute(14,:)
    !!     ammonia (units: kg N)
    !! @param[in] hydrology_data%hhvaroute(15,:)
    !!     nitrite (units: kg N)
    !! @param[in] hydrology_data%hhvaroute(16,:)
    !!     carbonaceous biological oxygen demand (units: kg)
    !! @param[in] hydrology_data%hhvaroute(17,:)
    !!     dissolved oxygen (units: kg)
    !! @param[in] hydrology_data%hhvaroute(18,:)
    !!     persistent bacteria (units: # cfu/100ml)
    !! @param[in] hydrology_data%hhvaroute(19,:)
    !!     less persistent bacteria (units: # cfu/100ml)
    !! @param[in] hydrology_data%hhvaroute(20,:)
    !!     conservative metal #1 (units: kg)
    !! @param[in] hydrology_data%hhvaroute(21,:)
    !!     conservative metal #2 (units: kg)
    !! @param[in] hydrology_data%hhvaroute(22,:)
    !!     conservative metal #3 (units: kg)
    !! @param[in] topology_data%ihout
    !!     hydrograph storage location of data to be printed to saveconc file
    !! @param[in] control_data%ievent
    !!     rainfall/runoff code 0 daily rainfall/curve number technique 1 daily rainfall/curve
    !!     number technique/daily routing 2 sub-daily rainfall/Green&Ampt technique/ daily routing 3
    !!     sub-daily rainfall/Green&Ampt/hourly routing
    !! @param[in] topology_data%inum2
    !!     printout frequency for saveconc command 0 daily average concentrations 1 hourly average
    !!     concentrations
    !! @param[in] topology_data%mvaro
    !!     max number of variables routed through the reach
    !! @param[in] hydrology_data%varoute(1,:)
    !!     temperature (units: deg C)
    !! @param[in] hydrology_data%varoute(2,:)
    !!     water (units: m^3 H2O)
    !! @param[in] hydrology_data%varoute(3,:)
    !!     sediment or suspended solid load (units: metric tons)
    !! @param[in] hydrology_data%varoute(4,:)
    !!     organic nitrogen (units: kg N)
    !! @param[in] hydrology_data%varoute(5,:)
    !!     organic phosphorus (units: kg P)
    !! @param[in] hydrology_data%varoute(6,:)
    !!     nitrate (units: kg N)
    !! @param[in] hydrology_data%varoute(7,:)
    !!     mineral phosphorus (units: kg P)
    !! @param[in] hydrology_data%varoute(11,:)
    !!     pesticide in solution (units: mg pst)
    !! @param[in] hydrology_data%varoute(12,:)
    !!     pesticide sorbed to sediment (units: mg pst)
    !! @param[in] hydrology_data%varoute(13,:)
    !!     chlorophyll-a (units: kg)
    !! @param[in] hydrology_data%varoute(14,:)
    !!     ammonia (units: kg N)
    !! @param[in] hydrology_data%varoute(15,:)
    !!     nitrite (units: kg N)
    !! @param[in] hydrology_data%varoute(16,:)
    !!     carbonaceous biological oxygen demand (units: kg)
    !! @param[in] hydrology_data%varoute(17,:)
    !!     dissolved oxygen (units: kg)
    !! @param[in] hydrology_data%varoute(18,:)
    !!     persistent bacteria (units: # cfu/100ml)
    !! @param[in] hydrology_data%varoute(19,:)
    !!     less persistent bacteria (units: # cfu/100ml)
    !! @param[in] hydrology_data%varoute(20,:)
    !!     conservative metal #1 (units: kg)
    !! @param[in] hydrology_data%varoute(21,:)
    !!     conservative metal #2 (units: kg)
    !! @param[in] hydrology_data%varoute(22,:)
    !!     conservative metal #3 (units: kg)
    !! @par Local definitions
    !! - ii: counter
    !! - j: counter
    !! - varii(1): rate of flow (units: m^3/s)
    !! - varii(2): sediment concentration (units: mg/L)
    !! - varii(3): organic N concentration (units: mg N/L)
    !! - varii(4): organic P concentration (units: mg P/L)
    !! - varii(5): nitrate concentration (units: mg N/L)
    !! - varii(6): ammonia concentration (units: mg N/L)
    !! - varii(7): nitrite concentration (units: mg N/L)
    !! - varii(8): mineral P concentration (units: mg P/L)
    !! - varii(9): CBOD concentration (units: mg/L)
    !! - varii(10): dissolved oxygen concentration (units: mg/L)
    !! - varii(11): chl-a concentration (units: microg/L)
    !! - varii(12): soluble pesticide concentration (units: mg/L)
    !! - varii(13): sorbed pesiticide concentration (units: mg/L)
    !! - varii(14): persistent bacteria concentration (units: ct/L)
    !! - varii(15): less persistent bacteria concentration (units: ct/L)
    !! - varii(16): conservative metal #1 concentration (units: mg/L)
    !! - varii(17): conservative metal #2 concentration (units: mg/L)
    !! - varii(18): conservative metal #3 concentration (units: mg/L)
    !! - varii(19): temperature (units: deg C)
    !!

    ! Subroutine developed by A. Van Griensven,
    ! Hydrology-Vrije Universiteit Brussel, Belgium

    ! Modified by N.Kannan, Blackland Research at Temple


    ! Local variables
    real(real64), dimension (19) :: varii
    integer(int64) :: ii, j

    if (topology_data%inum1 <= 50 .and. topology_data%inum1 > 0) then
      if (control_data%ievent == 1 .and. topology_data%inum2 == 1) then

        ! Write sub-daily values (any time step) : URBAN MODELING
        ! Convert the unit of "hhvaroute" from "m3/dt" to "m3/sec" where dt in minute

        do ii = 1, control_data%nstep
          varii = 0.
          if (hydrology_data%hhvaroute(2, topology_data%ihout, ii) > 0.001) then
            varii(1) = hydrology_data%hhvaroute(2, topology_data%ihout, ii) / (control_data%idt * 60.)  ! Urban modeling by J.Jeong 4/17/2008
            varii(2) = hydrology_data%hhvaroute(3, topology_data%ihout, ii) * 1.e6 &
              / hydrology_data%hhvaroute(2, topology_data%ihout, ii)
            ! Varii(3) = hhvaroute(4,ihout,ii) * 1000.
            ! Varii(4) = hhvaroute(5,ihout,ii) * 1000.
            ! Varii(5) = hhvaroute(6,ihout,ii) * 1000.
            ! Varii(6) = hhvaroute(14,ihout,ii) * 1000.
            ! Varii(7) = hhvaroute(15,ihout,ii) * 1000.
            ! Varii(8) = hhvaroute(7,ihout,ii) * 1000.
            ! Varii(9) = hhvaroute(16,ihout,ii) * 1000.
            ! Varii(10) = hhvaroute(17,ihout,ii) * 1000.
            ! Varii(11) = hhvaroute(13,ihout,ii) * 1.e6
            ! Varii(12) = hhvaroute(11,ihout,ii)
            ! Varii(13) = hhvaroute(12,ihout,ii)
            ! Varii(14) = hhvaroute(18,ihout,ii)
            ! Varii(15) = hhvaroute(19,ihout,ii)
            ! Varii(16) = hhvaroute(20,ihout,ii) * 1000.
            ! Varii(17) = hhvaroute(21,ihout,ii) * 1000.
            ! Varii(18) = hhvaroute(22,ihout,ii) * 1000.
            ! Varii(19) = hhvaroute(1,ihout,ii)
            ! !end if
            if (indices_data%curyr > control_data%nyskip) then
              write (50+topology_data%inum1, 2000) control_data%iyr, control_data%iida, ii-1, (varii(j), j = 1, 2)
            end if
          end if
        end do
      else
        ! Write daily values
        varii = 0.
        if (control_data%ievent == 1) then  ! Sum sub-daily to daily if needed
          ! Zero daily flow out variables
          do ii = 1, topology_data%mvaro
            hydrology_data%varoute(ii, topology_data%ihout) = 0.
          end do
          do ii = 1, control_data%nstep
            hydrology_data%varoute(2, topology_data%ihout) = hydrology_data%varoute(2, topology_data%ihout) + hydrology_data%hhvaroute(2, topology_data%ihout, ii)
          end do
          if (hydrology_data%varoute(2, topology_data%ihout) > 0.1) then
            do ii = 1, control_data%nstep
              do j = 3, topology_data%mvaro
                hydrology_data%varoute(j, topology_data%ihout) = hydrology_data%varoute(j, topology_data%ihout) + &
                  hydrology_data%hhvaroute(j, topology_data%ihout, ii)
              end do
              hydrology_data%varoute(1, topology_data%ihout) = hydrology_data%varoute(1, topology_data%ihout) + &
                hydrology_data%hhvaroute(2, topology_data%ihout, ii) * hydrology_data%hhvaroute(1, topology_data%ihout, ii)
            end do
            hydrology_data%varoute(1, topology_data%ihout) = hydrology_data%varoute(1, topology_data%ihout) / hydrology_data%varoute(2, topology_data%ihout)
          end if
        end if
        if (hydrology_data%varoute(2, topology_data%ihout) > 0.1) then
          varii(1) = hydrology_data%varoute(2, topology_data%ihout) / 86400.  ! Changed by J.Jeong 4/17/2008
          varii(2) = hydrology_data%varoute(3, topology_data%ihout) * 1.e6 / hydrology_data%varoute(2, topology_data%ihout)
          varii(3) = hydrology_data%varoute(4, topology_data%ihout) * 1000. / hydrology_data%varoute(2, topology_data%ihout)
          varii(4) = hydrology_data%varoute(5, topology_data%ihout) * 1000. / hydrology_data%varoute(2, topology_data%ihout)
          varii(5) = hydrology_data%varoute(6, topology_data%ihout) * 1000. / hydrology_data%varoute(2, topology_data%ihout)
          varii(6) = hydrology_data%varoute(14, topology_data%ihout) * 1000. / hydrology_data%varoute(2, topology_data%ihout)
          varii(7) = hydrology_data%varoute(15, topology_data%ihout) * 1000. / hydrology_data%varoute(2, topology_data%ihout)
          varii(8) = hydrology_data%varoute(7, topology_data%ihout) * 1000. / hydrology_data%varoute(2, topology_data%ihout)
          varii(9) = hydrology_data%varoute(16, topology_data%ihout) * 1000. / hydrology_data%varoute(2, topology_data%ihout)
          varii(10) = hydrology_data%varoute(17, topology_data%ihout) * 1000. / hydrology_data%varoute(2, topology_data%ihout)
          varii(11) = hydrology_data%varoute(13, topology_data%ihout) * 1.e6 / hydrology_data%varoute(2, topology_data%ihout)
          varii(12) = hydrology_data%varoute(11, topology_data%ihout) / (1000. * hydrology_data%varoute(2, topology_data%ihout))
          varii(13) = hydrology_data%varoute(12, topology_data%ihout) / (1000. * hydrology_data%varoute(2, topology_data%ihout))
          varii(14) = hydrology_data%varoute(18, topology_data%ihout)
          varii(15) = hydrology_data%varoute(19, topology_data%ihout)
          varii(16) = hydrology_data%varoute(20, topology_data%ihout) * 1000. / hydrology_data%varoute(2, topology_data%ihout)
          varii(17) = hydrology_data%varoute(21, topology_data%ihout) * 1000. / hydrology_data%varoute(2, topology_data%ihout)
          varii(18) = hydrology_data%varoute(22, topology_data%ihout) * 1000. / hydrology_data%varoute(2, topology_data%ihout)
          varii(19) = hydrology_data%varoute(1, topology_data%ihout)
        end if
        write (50+topology_data%inum1, 1000)control_data%iyr, control_data%iida, '   0', (varii(ii), ii = 1, 19)
      end if
    end if

    return
    2000 format (1x, i4, 2x, i3, 1x, i4, 20(1x, e10.3))
    1000 format (1x, i4, 2x, i3, 3x, a4, 19(1x, e10.3))
  end subroutine saveconc
end module swat_saveconc_kernel
