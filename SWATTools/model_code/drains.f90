module swat_drains_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_depstor_kernel, only: depstor
  use parm, only: control_data, hydrology_data, indices_data, soil_data, topology_data, &
    & water_flux_data, water_state_data, weather_data
  implicit none
  private
  public :: drains
contains

  subroutine drains

    !> @brief This subroutine finds the effective lateral hydraulic conductivity
    !!
    !! @details
    !! And computes drainage or subirrigation flux
    !! @param[in] hydrology_data%conk(:,:)
    !!     lateral saturated hydraulic conductivity for each profile layer in a give HRU. For
    !!     example (conk(2,1) is conductivity of layer from sol_z(1,1) to sol_z(2,1) in HRU1 (units:
    !!     mm/hr)
    !! @param[in] indices_data%curyr
    !!     current year in simulation (sequence)
    !! @param[in] hydrology_data%drain_co(:)
    !!     drainage coefficient (units: mm/day)
    !! @param[in] dg(:,:)
    !!     depth of soil layer (units: mm)
    !! @param[in] hydrology_data%ddrain(:)
    !!     depth of drain tube from the soil surface (units: mm)
    !! @param[in] hydrology_data%hru_slp(:)
    !!     average slope steepness in HRU (units: m/m)
    !! @param[in] control_data%id1
    !!     first day of simulation in current year (units: julian date)
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] hydrology_data%latksatf(:)
    !!     multiplication factor to determine conk(j1,j) from sol_k(j1,j) for HRU
    !! @param[in] hydrology_data%pc(:)
    !!     pump capacity (default pump capacity = 1.042mm/hr or 25mm/day) (units: mm/hr)
    !! @param[in] hydrology_data%sdrain(:)
    !!     distance between two drain tubes or tiles (units: mm)
    !! @param[in] hydrology_data%sstmaxd(:)
    !!     static maximum depressional storage; read from .sdr (units: mm)
    !! @param[in] soil_data%sol_k(:,:)
    !!     saturated hydraulic conductivity of soil layer (units: mm/hr)
    !! @param[in] soil_data%sol_nly(:)
    !!     number of layers in soil profile
    !! @param[in] soil_data%sol_z(:,:)
    !!     depth to bottom of each profile layer in a given HRU (units: mm)
    !! @param[in] hydrology_data%stmaxd(:)
    !!     maximum surface depressional storage for the day in a given HRU (units: mm)
    !! @param[in] stor
    !!     surface storage for the day in a given HRU (units: mm)
    !! @param[in] storro
    !!     surface storage that must b can move to the tile drain tube (units: mm)
    !! @param[out] hydrology_data%lyrtile
    !!     drainage tile flow in soil layer for day (units: mm H2O)
    !! @param[out] water_flux_data%qtile
    !!     drainage tile flow in soil profile for the day (units: mm H2O)
    !! @par Local definitions
    !! - above: depth of top layer considered (units: mm)
    !! - depth: actual depth from surface to impermeable layer (units: mm)
    !! - cone: effective saturated lateral conductivity - based on water table depth and conk/sol_k
    !! - cone: of layers (units: mm/hr)
    !! - ddarnp: a variable used to indicate distance slightly less than ddrain. Used to prevent
    !! - ddarnp: calculating subirrigation when water table is below drain bottom or when it is
    !! - ddarnp: empty (units: mm)
    !! - deep: total thickness of saturated zone (units: mm)
    !! - depth: effective depth to impermeable layer from soil surface effective depth may be
    !! - depth: smaller than actual depth to account for convergence near drain tubes (units: mm)
    !! - dflux: drainage flux (units: mm/hr)
    !! - dot: actual depth from impermeable layer to water level above drain during subsurface
    !! - dot: irrigation (units: mm)
    !! - em: distance from water level in the drains to water table at midpoint: em is negative
    !! - em: during subirrigation (units: mm)
    !! - gee: factor -g- in Kirkham equation
    !! - hdrain: equivalent depth from water surface in drain tube to impermeable layer (units: mm)
    !! - i: counter
    !! - j: HRU number
    !! - j1: counter
    !! - w: thickness of saturated zone in layer considered (units: mm)
    !! - y1: dummy variable for dtwt (units: mm)
    !! - nlayer: number of layers to be used to determine cone
    !! @par Called routines
    !! - Intrinsic:
    !! - SWAT: depstor
    !!

    ! Local variables
    integer(int64) :: nlayer
    real(real64) :: above, ddranp, deep, dflux, dot, em, hdmin, stor, storro, sum, x, xx, y1

    integer(int64) :: j1, j, m
    real(real64) :: cone, depth, dg, ad, ap
    real(real64) :: hdrain, gee, gee1, gee2, gee3, pi
    real(real64) :: k2, k3, k4, k5, k6

    ! Initialize variables

    j = indices_data%ihru
    hydrology_data%wnan = 0
    y1 = hydrology_data%dep_imp(j) - water_state_data%wt_shall
    if (y1 > hydrology_data%dep_imp(j)) y1 = hydrology_data%dep_imp(j)
    above = 0.
    pi = 22./7.
    gee1 =0.

    ! Find number of soil layers
    do j1 = 1, topology_data%mlyr
      if (soil_data%sol_z(j1, j) > 0.) nlayer = j1
    end do

    ! Find effective lateral hydraulic conductivity for the profile in hru j
    do j1 = 1, nlayer
      if (y1 > soil_data%sol_z(j1, j)) then
        hydrology_data%wnan(j1) = 0.
      else
        hydrology_data%wnan(j1) = soil_data%sol_z(j1, j) - y1
        x = soil_data%sol_z(j1, j) -  above
        if (hydrology_data%wnan(j1) > x) hydrology_data%wnan(j1) = x
      end if
      above = soil_data%sol_z(j1, j)
    end do
    sum = 0.
    deep = 0.
    do j1=1, nlayer
      hydrology_data%conk(j1, j) = soil_data%sol_k(j1, j) * hydrology_data%latksatf(j)  ! Daniel 2/26/09
      sum = sum + hydrology_data%wnan(j1) * hydrology_data%conk(j1, j)
      deep = deep + hydrology_data%wnan(j1)
    end do
    if ((deep <= 0.001).or.(sum <= 0.001)) then
      sum = 0.
      deep = 0.001
      do j1=1, nlayer
        ! Compute layer depth ! Daniel 10/05/07
        dg = 0.
        if (j1 == 1) then
          dg = soil_data%sol_z(j1, j)
        else
          dg = soil_data%sol_z(j1, j) - soil_data%sol_z(j1-1, j)
        end if
        ! Compute layer depth ! Daniel 10/05/07
        sum=sum+hydrology_data%conk(j1, j)*dg  ! Daniel 10/09/07
        deep=deep+dg  ! Daniel 10/09/07
      end do
      cone=sum/deep
    else
      cone=sum/deep
    end if

    ! Calculate parameters hdrain and gee1
    ad = hydrology_data%dep_imp(j) - hydrology_data%ddrain(j)
    ap = 3.55 - ((1.6 * ad) / hydrology_data%sdrain(j)) + 2 * ((2 / hydrology_data%sdrain(j))**2)
    if (ad/hydrology_data%sdrain(j) < 0.3) then
      hdrain= ad / (1 + ((ad / hydrology_data%sdrain(j)) * (((8 / pi) * &
        log(ad / hydrology_data%re(j)) - ap))))
    else
      hdrain = ad
    end if
    ! Calculate Kirkham G-Factor, gee
    k2 = tan((pi * ((2. * ad) - hydrology_data%re(j))) / (4. * hydrology_data%dep_imp(j)))
    k3 = tan((pi * hydrology_data%re(j)) / (4. * hydrology_data%dep_imp(j)))
    do m=1, 2
      k4 = (pi * m * hydrology_data%sdrain(j)) / (2. * hydrology_data%dep_imp(j))
      k5 = (pi * hydrology_data%re(j)) / (2. * hydrology_data%dep_imp(j))
      k6 = (pi * (2. * ad - hydrology_data%re(j))) / (2. * hydrology_data%dep_imp(j))
      gee2 = (cosh(k4) + cos(k5)) / (cosh(k4) - cos(k5))
      gee3 = (cosh(k4) - cos(k6)) / (cosh(k4) + cos(k6))
      gee1 = gee1 + log(gee2 * gee3)
    end do
    xx = k2 / k3
    if (xx < 1.) then
      gee = 1.
    else
      gee = 2 * log(k2 / k3) + 2 * gee1
    end if
    if (gee < 1.) gee = 1.
    if (gee > 12.) gee = 12.

    ! Calculate drainage and subirrigation flux section
    ! Drainage flux for ponded surface
    depth = hydrology_data%ddrain(j) + hdrain
    hdmin = depth - hydrology_data%ddrain(j)
    if (hydrology_data%ismax == 1) then
      call depstor()  ! Dynamic stmaxd(j): compute current HRU stmaxd based
      ! On cumulative rainfall and cum. intensity
    else
      hydrology_data%stmaxd(j) = hydrology_data%sstmaxd(j)
    end if
    storro = 0.2 * hydrology_data%stmaxd(j)  ! Surface storage that must be filled before surface
    ! Water can move to the tile drain tube
    ! Determine surface storage for the day in a given HRU (stor)
    ! Initialize stor on the beginning day of simulation, Daniel 9/20/2007
    if (indices_data%curyr == 1 .and. control_data%iida == control_data%id1) then
      stor= 0.
    end if
    if (hydrology_data%potsa(j) <= 0.) then  ! Determine stor
      stor = weather_data%precipday - water_flux_data%inflpcp - water_flux_data%etday  ! Daniel 10/05/07
      if (water_flux_data%surfq(j) > 0.0) stor=hydrology_data%stmaxd(j)
    else
      stor = water_state_data%pot_vol(j)  ! /(potsa(j)*1000) pot_vol is already in mm, Jaehak 2020
    end if
    if (hdrain < hdmin) hdrain=hdmin
    if ((stor > storro).and.(y1 < 5.0)) then
      dflux= (12.56637*24.0*cone*(depth-hdrain+stor))/ &
        (gee*hydrology_data%sdrain(j))  ! Eq.10
      if (dflux > hydrology_data%drain_co(j)) dflux = hydrology_data%drain_co(j)  ! Eq.11
    else
      ! Subirrigation flux
      em=depth-y1-hdrain
      if (em < -1.0) then
        ddranp=hydrology_data%ddrain(j)-1.0
        dot=hdrain+hydrology_data%dep_imp(j)-depth
        dflux=4.0*24.0*cone*em*hdrain*(2.0+em/dot)/hydrology_data%sdrain(j)**2
        if ((depth-hdrain) >= ddranp) dflux=0.
        if (abs(dflux) > hydrology_data%pc(j)) then
          dflux = -hydrology_data%pc(j)*24.0
        end if
        ! Drainage flux - for WT below the surface and for ponded depths < storro (S1)
      else
        dflux=4.0*24.0*cone*em*(2.0*hdrain+em)/hydrology_data%sdrain(j)**2  ! Eq.5
        if (dflux > hydrology_data%drain_co(j)) dflux=hydrology_data%drain_co(j)  ! Eq.11
        if (dflux < 0.) dflux=0.
        if (em < 0.) dflux=0.
      end if
    end if
    water_flux_data%qtile=dflux

    return
  end subroutine drains
end module swat_drains_kernel
