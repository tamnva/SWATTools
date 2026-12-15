module swat_hydroinit_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_ttcoef_kernel, only: ttcoef
  use parm, only: control_data, hydrology_data, indices_data, sediment_data, soil_data, &
    & topology_data
  implicit none
  private
  public :: hydroinit
contains

  subroutine hydroinit

    !> @brief This subroutine computes variables related to the watershed hydrology:
    !!
    !! @details
    !! The time of concentration for the subbasins, lagged surface runoff,
    !! The coefficient for the peak runoff rate equation, and lateral flow travel
    !! Time.
    !! @param[in] hydrology_data%ch_l1(:)
    !!     longest tributary channel length in subbasin (units: km)
    !! @param[in] sediment_data%ch_l2(:)
    !!     main channel length in subbasin (units: km)
    !! @param[in] hydrology_data%ch_n(1,:)
    !!     Manning's "n" value for the tributary channels
    !! @param[in] hydrology_data%ch_s(1,:)
    !!     average slope of tributary channels (units: m/m)
    !! @param[in] topology_data%da_km
    !!     area of the watershed in square kilometers (units: km2)
    !! @param[in] hydrology_data%gdrain(:)
    !!     drain tile lag time: the amount of time between the transfer of water from the soil to
    !!     the drain tile and the release of the water from the drain tile to the reach. (units:
    !!     hrs)
    !! @param[in] topology_data%hru_dafr(:)
    !!     fraction of total watershed area contained in HRU (units: km2/km2)
    !! @param[in] topology_data%hru_km(:)
    !!     area of HRU in square kilometers (units: km2)
    !! @param[in] hydrology_data%hru_slp(:)
    !!     average slope steepness (units: m/m)
    !! @param[in] topology_data%hru_sub(:)
    !!     subbasin in which HRU is located
    !! @param[in,out] hydrology_data%lat_ttime(:)
    !!     lateral flow travel time (units: days)
    !! @param[in,out] hydrology_data%tile_ttime(:)
    !!     Exponential of the tile flow travel time
    !! @param[in] hydrology_data%ldrain(:)
    !!     soil layer where drainage tile is located
    !! @param[in] topology_data%nhru
    !!     number of HRUs in watershed
    !! @param[in] hydrology_data%ov_n(:)
    !!     Manning's "n" value for overland flow
    !! @param[in] soil_data%slsoil(:)
    !!     slope length for lateral subsurface flow (units: m)
    !! @param[in] hydrology_data%slsubbsn(:)
    !!     average slope length for subbasin (units: m)
    !! @param[in] soil_data%sol_k(:,:)
    !!     saturated hydraulic conductivity of soil layer (units: mm/hr)
    !! @param[in] soil_data%sol_nly(:)
    !!     number of layers in soil profile
    !! @param[in] topology_data%sub_fr(:)
    !!     fraction of total watershed area contained in subbasin
    !! @param[in] hydrology_data%surlag
    !!     Surface runoff lag time. This parameter is needed in subbasins where the time of
    !!     concentration is greater than 1 day. SURLAG is used to create a "storage" for surface
    !!     runoff to allow the runoff to take longer than 1 day to reach the subbasin outlet (units:
    !!     days)
    !! @param[in,out] hydrology_data%tconc(:)
    !!     time of concentration (units: hr)
    !! @param[in] hydrology_data%uhalpha
    !!     alpha coefficient for estimating unit hydrograph using a gamma function (*.bsn)
    !! @param[out] hydrology_data%brt(:)
    !!     fraction of surface runoff within the subbasin which takes 1 day or less to reach the
    !!     subbasin outlet
    !! @param[out] hydrology_data%sub_tc(:)
    !!     time of concentration for subbasin (units: hr)
    !! @param[out] hydrology_data%t_ov(:)
    !!     time for flow from farthest point in subbasin to enter a channel (units: hr)
    !! @par Local definitions
    !! - j: counter
    !! - l: counter
    !! - scmx: maximum soil hydraulic conductivity (units: mm/hr)
    !! - t_ch: time for flow entering the farthest upstream channel to reach the subbasin outlet
    !! - t_ch: (units: hr)
    !! - xx: variable to hold calculation result
    !! @par Called routines
    !! - SWAT: Ttcoef
    !!

    ! Local variables
    integer(int64) :: loop_index_i
    integer(int64) :: isb
    real(real64) :: q, ql, sumq, tb, tp, xi

    integer(int64) :: j, l, max_hru_points
    real(real64) :: t_ch, scmx, xx, a, b, c, rto

    do j = 1, topology_data%nhru

      ! Subbasin !!
      ! Compute time of concentration (sum of overland and channel times)
      t_ch = 0
      hydrology_data%t_ov(j) = .0556 * (hydrology_data%slsubbsn(j)*hydrology_data%ov_n(j)) ** .6 / hydrology_data%hru_slp(j) ** .3
      t_ch = .62 * hydrology_data%ch_l1(j) * hydrology_data%ch_n(1, topology_data%hru_sub(j)) ** .75 / &
        ((topology_data%da_km * topology_data%sub_fr(topology_data%hru_sub(j)))**.125 * &
        hydrology_data%ch_s(1, topology_data%hru_sub(j))**.375)
      hydrology_data%sub_tc(topology_data%hru_sub(j)) = hydrology_data%t_ov(j) + t_ch
      ! End subbasin !!

      ! HRU !!
      ! Compute time of concentration (sum of overland and channel times)
      t_ch = 0
      hydrology_data%ch_l1(j) = hydrology_data%ch_l1(j) * topology_data%hru_dafr(j) / topology_data%sub_fr(topology_data%hru_sub(j))
      hydrology_data%t_ov(j) = .0556 * (hydrology_data%slsubbsn(j)*hydrology_data%ov_n(j)) ** .6 / hydrology_data%hru_slp(j) ** .3
      t_ch = .62 * hydrology_data%ch_l1(j) * hydrology_data%ch_n(1, topology_data%hru_sub(j)) ** .75 / &
        ((topology_data%da_km*topology_data%hru_dafr(j))**.125*hydrology_data%ch_s(1, topology_data%hru_sub(j))**.375)
      hydrology_data%tconc(j) = hydrology_data%t_ov(j) + t_ch

      ! Compute delivery ratio
      rto = hydrology_data%tconc(j) / hydrology_data%sub_tc(topology_data%hru_sub(j))
      hydrology_data%dr_sub(j) = dmin1(.95, rto ** .5)

      ! Compute fraction of surface runoff that is reaching the main channel
      if (control_data%ievent > 0) then
        hydrology_data%brt(j) = 1. - exp(-hydrology_data%surlag(j) / (hydrology_data%tconc(j) / (control_data%idt / 60.)))  ! Urban modeling by J.Jeong
      else
        hydrology_data%brt(j) = 1. - exp(-hydrology_data%surlag(j) / hydrology_data%tconc(j))
      end if
      if (control_data%isproj == 2) hydrology_data%brt(j) = 1.

      ! Compute lateral flow travel time
      if (hydrology_data%lat_ttime(j) <= 0.) then
        scmx = 0.
        do l = 1, soil_data%sol_nly(j)
          if (soil_data%sol_k(l, j) > scmx) then
            scmx = soil_data%sol_k(l, j)
          end if
        end do
        ! Unit conversion:
        ! Xx = m/(mm/h) * 1000.(mm/m)/24.(h/d) / 4.
        xx = 0.
        xx = 10.4 * soil_data%slsoil(j) / scmx
        hydrology_data%lat_ttime(j) = 1. - exp(-1./xx)
      else
        hydrology_data%lat_ttime(j) = 1. - exp(-1./hydrology_data%lat_ttime(j))
      end if

      if (hydrology_data%ldrain(j) > 0 .and. hydrology_data%gdrain(j) > 0.01) then
        hydrology_data%tile_ttime(j) = 1. - exp(-24. / hydrology_data%gdrain(j))
      else
        hydrology_data%tile_ttime(j) = 0.
      end if

      ! Compute routing coefficients for main channel
      if (sediment_data%ch_l2(topology_data%hru_sub(j)) > 0.) call ttcoef(topology_data%hru_sub(j))
      if (j == topology_data%hru1(topology_data%hru_sub(j))) then
        if (hydrology_data%alpha_bnk(topology_data%hru_sub(j)) <= 0.) then
          hydrology_data%alpha_bnk(topology_data%hru_sub(j)) = hydrology_data%alpha_bf(j)
        end if
        hydrology_data%alpha_bnke(topology_data%hru_sub(j)) = exp(-hydrology_data%alpha_bnk(topology_data%hru_sub(j)))
      end if

    end do

    if (control_data%ievent > 0) then
      ! Compute unit hydrograph for computing subbasin hydrograph from direct runoff

      ! This HRU-wide maximum is common to every subbasin.
      max_hru_points = 0
      do j = 1, topology_data%nhru
        a = hydrology_data%sub_tc(topology_data%hru_sub(j)) / hydrology_data%dthy
        max_hru_points = max(max_hru_points, ceiling(a))
      end do

      do isb = 1, topology_data%msub
        ql = 0.
        sumq = 0.

        tb = .5 + .6 * hydrology_data%sub_tc(isb) + hydrology_data%tb_adj  ! Baseflow time, hr

        if (tb > 96.) tb = 96.  ! Maximum 48hrs
        tp = .375 * tb  ! Time to peak flow

        ! Convert to time step (from hr), J.Jeong March 2009
        tb = ceiling(tb * 60./ dfloat(control_data%idt))
        tp = int(tp * 60./ dfloat(control_data%idt))

        if (tp==0) tp = 1
        if (tb==tp) tb = tb + 1
        topology_data%itb(isb) = int(tb)

        ! Triangular Unit Hydrograph
        if (hydrology_data%iuh==1) then
          do loop_index_i = 1, topology_data%itb(isb)
            indices_data%i = loop_index_i
            xi = float(loop_index_i)
            if (xi < tp) then  ! Rising limb of hydrograph
              q = xi / tp
            else  ! Falling limb of hydrograph
              q = (tb - xi) / (tb - tp)
            end if
            q = max(0., q)
            hydrology_data%uh(isb, loop_index_i) = (q + ql) / 2.
            ql = q
            sumq = sumq + hydrology_data%uh(isb, loop_index_i)
          end do
          indices_data%i = loop_index_i

          do loop_index_i = 1, topology_data%itb(isb)
            indices_data%i = loop_index_i
            hydrology_data%uh(isb, loop_index_i) = hydrology_data%uh(isb, loop_index_i) / sumq
          end do
          indices_data%i = loop_index_i

          ! Gamma Function Unit Hydrograph
        else if (hydrology_data%iuh==2) then
          indices_data%i = 1; q=1.
          do while (q>0.0001)
            xi = float(indices_data%i)
            q = (xi / tp) ** hydrology_data%uhalpha * exp((1.- xi / tp) * hydrology_data%uhalpha)
            q = max(0., q)
            hydrology_data%uh(isb, indices_data%i) = (q + ql) / 2.
            ql = q
            sumq = sumq + hydrology_data%uh(isb, indices_data%i)
            indices_data%i = indices_data%i + 1
            if (indices_data%i>3.*control_data%nstep) exit
          end do
          topology_data%itb(isb) = indices_data%i - 1
          do loop_index_i = 1, topology_data%itb(isb)
            indices_data%i = loop_index_i
            hydrology_data%uh(isb, loop_index_i) = hydrology_data%uh(isb, loop_index_i) / sumq
          end do
          indices_data%i = loop_index_i
        end if

        ! Compute the number of hydrograph points for flood routing Jaehak 2017
        if (topology_data%nhru > 0) then
          b = topology_data%itb(isb)
          c = hydrology_data%phi(13, isb) / hydrology_data%dthy
          hydrology_data%nhy(isb) = max(4*control_data%nstep, max_hru_points, ceiling(b), ceiling(c), &
            hydrology_data%nhy(isb))
        end if
        hydrology_data%rcss(isb) = .5 * (hydrology_data%ch_w(2, isb) - hydrology_data%phi(6, isb)) / hydrology_data%ch_d(isb)
        hydrology_data%rchx(isb) = sqrt(hydrology_data%ch_s(2, isb)) / hydrology_data%ch_n(2, isb)
        hydrology_data%chxa(isb) = hydrology_data%phi(7, isb) * (hydrology_data%phi(6, isb) + hydrology_data%phi(7, isb) * hydrology_data%rcss(isb))
        hydrology_data%chxp(isb) = hydrology_data%phi(6, isb) + 2. * hydrology_data%phi(7, isb) * &
          sqrt(hydrology_data%rcss(isb) * hydrology_data%rcss(isb) + 1.)
        hydrology_data%qcap(isb) = hydrology_data%chxa(isb)**1.66667 * hydrology_data%rchx(isb) / hydrology_data%chxp(isb)**.66667  ! Bankfull flow, m3/s
      end do
    end if

    return
  end subroutine hydroinit
end module swat_hydroinit_kernel
