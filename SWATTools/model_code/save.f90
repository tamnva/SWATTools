module swat_save_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use parm, only: control_data, hydrology_data, topology_data
  implicit none
  private
  public :: save
contains

  subroutine save

    !> @brief This subroutine writes daily records of loadings from a particular
    !!
    !! @details
    !! Hydrograph storage location in the event output file. The save command
    !! Is used when a watershed is broken into several individual runs and
    !! Outflow from an upstream watershed needs to be stored for reading into
    !! A simulation of the downstream portion of the watershed. The recday
    !! Command is used to read in the data.
    !! @param[in] control_data%iida
    !!     current day of simulation (units: julian date)
    !! @param[in] topology_data%ihout
    !!     hydrograph storage location number for data to be printed to event file
    !! @param[in] control_data%iyr
    !!     current year of simulation (actual year) (units: year)
    !! @param[in] hydrology_data%varoute(1,:)
    !!     temperature (units: deg C)
    !! @param[in] hydrology_data%varoute(2,:)
    !!     volume of water (units: m^3)
    !! @param[in] hydrology_data%varoute(3,:)
    !!     sediment (units: metric tons)
    !! @param[in] hydrology_data%varoute(4,:)
    !!     organic N (units: kg N)
    !! @param[in] hydrology_data%varoute(5,:)
    !!     organic P (units: kg P)
    !! @param[in] hydrology_data%varoute(6,:)
    !!     NO3-N (units: kg N)
    !! @param[in] hydrology_data%varoute(7,:)
    !!     mineral (soluble) P (units: kg P)
    !! @param[in] hydrology_data%varoute(11,:)
    !!     pesticide in solution (units: mg pst)
    !! @param[in] hydrology_data%varoute(12,:)
    !!     pesticide sorbed to sediment (units: mg pst)
    !! @param[in] hydrology_data%varoute(13,:)
    !!     chlorophyll-a (units: kg)
    !! @param[in] hydrology_data%varoute(14,:)
    !!     NH3 (units: kg N)
    !! @param[in] hydrology_data%varoute(15,:)
    !!     NO2 (units: kg N)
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
    !!


    ! Local variables
    integer(int64) :: ii

    if (control_data%ievent == 1 .and. topology_data%inum2 == 1) then
      ! Write subdaily values
      do ii = 1, control_data%nstep
        if (topology_data%inum3 == 0) then
          write (30000+topology_data%inum1, 5000) control_data%iida, control_data%iyr, ii-1, &
            hydrology_data%hhvaroute(2, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(3, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(4, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(5, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(6, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(14, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(15, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(7, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(16, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(17, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(13, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(11, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(12, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(18, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(19, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(20, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(21, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(22, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(1, topology_data%ihout, ii)
        else
          write (30000+topology_data%inum1, 5000) &
            hydrology_data%hhvaroute(2, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(3, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(4, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(5, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(6, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(14, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(15, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(7, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(16, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(17, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(13, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(11, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(12, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(18, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(19, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(20, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(21, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(22, topology_data%ihout, ii), &
            hydrology_data%hhvaroute(1, topology_data%ihout, ii)
        end if
      end do
    else
      if (topology_data%inum3 == 0) then
        write (30000+topology_data%inum1, 5002) control_data%iida, control_data%iyr, &
          hydrology_data%varoute(2, topology_data%ihout), &
          hydrology_data%varoute(3, topology_data%ihout), &
          hydrology_data%varoute(4, topology_data%ihout), &
          hydrology_data%varoute(5, topology_data%ihout), &
          hydrology_data%varoute(6, topology_data%ihout), &
          hydrology_data%varoute(14, topology_data%ihout), &
          hydrology_data%varoute(15, topology_data%ihout), &
          hydrology_data%varoute(7, topology_data%ihout), &
          hydrology_data%varoute(16, topology_data%ihout), &
          hydrology_data%varoute(17, topology_data%ihout), &
          hydrology_data%varoute(13, topology_data%ihout), &
          hydrology_data%varoute(11, topology_data%ihout), &
          hydrology_data%varoute(12, topology_data%ihout), &
          hydrology_data%varoute(18, topology_data%ihout), &
          hydrology_data%varoute(19, topology_data%ihout), &
          hydrology_data%varoute(20, topology_data%ihout), &
          hydrology_data%varoute(21, topology_data%ihout), &
          hydrology_data%varoute(22, topology_data%ihout), &
          hydrology_data%varoute(1, topology_data%ihout)
      else
        write (30000+topology_data%inum1, 5003) &
          hydrology_data%varoute(2, topology_data%ihout), &
          hydrology_data%varoute(3, topology_data%ihout), &
          hydrology_data%varoute(4, topology_data%ihout), &
          hydrology_data%varoute(5, topology_data%ihout), &
          hydrology_data%varoute(6, topology_data%ihout), &
          hydrology_data%varoute(14, topology_data%ihout), &
          hydrology_data%varoute(15, topology_data%ihout), &
          hydrology_data%varoute(7, topology_data%ihout), &
          hydrology_data%varoute(16, topology_data%ihout), &
          hydrology_data%varoute(17, topology_data%ihout), &
          hydrology_data%varoute(13, topology_data%ihout), &
          hydrology_data%varoute(11, topology_data%ihout), &
          hydrology_data%varoute(12, topology_data%ihout), &
          hydrology_data%varoute(18, topology_data%ihout), &
          hydrology_data%varoute(19, topology_data%ihout), &
          hydrology_data%varoute(20, topology_data%ihout), &
          hydrology_data%varoute(21, topology_data%ihout), &
          hydrology_data%varoute(22, topology_data%ihout), &
          hydrology_data%varoute(1, topology_data%ihout)
      end if
    end if

    return
    5000 format (1x, i3, 1x, i4, 1x, i2, 1x, 18(e11.5, 1x), f11.1)
    5002 format (1x, i3, 1x, i4, 4x, 18(e11.5, 1x), f11.1)
    5003 format (18(e11.5,","), f11.1)
  end subroutine save
end module swat_save_kernel
