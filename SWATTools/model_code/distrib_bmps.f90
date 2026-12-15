module swat_distrib_bmps_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_bmp_ri_pond_kernel, only: bmp_ri_pond
  use swat_bmp_sand_filter_kernel, only: bmp_sand_filter
  use swat_bmp_sed_pond_kernel, only: bmp_sed_pond
  use parm, only: conservation_data, control_data, indices_data, sediment_data, topology_data, &
    & weather_data
  implicit none
  private
  public :: distributed_bmps
contains

  subroutine distributed_bmps

    !> @brief This subroutine calls routines for urban BMPs in the subbasin
    !!
    !! @param[in] water_flux_data%hhqday(:)
    !!     surface runoff generated each hour of day in HRU (units: mm H2O)
    !! @param[in] topology_data%hru_ha(:)
    !!     area of HRU in hectares (units: ha)
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in,out] sediment_data%ubntss(:)
    !!     TSS loading from urban impervious cover (units: metric tons)
    !! @par Local definitions
    !! - cnv: conversion factor (mm/ha => m^3) !
    !! @par Called routines
    !! - SWAT: sand_filter
    !! - SWAT: sed_pond
    !!

    implicit none

    ! Local variables
    integer(int64) :: kk, sb, ii
    real(real64) :: sub_ha, bmpfr
    real(real64), dimension(4, 0:control_data%nstep) :: sf_totalflw, sf_totaltss, ri_totalflw
    real(real64), dimension(4, 0:control_data%nstep) :: ri_totaltss
    real(real64), dimension(4, 0:control_data%nstep) :: sfflw, sfsed, riflw, rised  ! Dimensions: 1=inflow/outflow, 2=pond id, 3=time step
    real(real64), dimension(4, 0:control_data%nstep) :: spqm3, spsed, ftqm3, ftsed, riqm3
    sb = topology_data%inum1
    sub_ha = topology_data%da_ha * topology_data%sub_fr(sb)
    sf_totalflw = 0.; sf_totaltss = 0.
    ri_totalflw = 0.; ri_totaltss = 0.
    sfflw = 0.; sfsed = 0.; riflw = 0.; rised = 0.;bmpfr=0.
    spqm3 = 0.; spsed=0.;ftqm3=0.;ftsed=0.;riqm3=0.

    ! Initialize daily recharge from distributed BMPs
    conservation_data%bmp_recharge(sb) = 0.

    ! ---------------------------------
    ! Sedimentation-filtration basin
    if (conservation_data%num_sf(sb)>=1.and.weather_data%hrnopcp(sb, control_data%nstep)<96) then

      do kk=1, conservation_data%num_sf(sb)
        ! Fraction urban runoff to the sed-fil
        sfflw(1, 1:control_data%nstep) = conservation_data%sub_ubnrunoff(sb, 1:control_data%nstep) * conservation_data%sf_fr(sb, kk)  ! Mm
        sfsed(1, 1:control_data%nstep) = sediment_data%sub_ubntss(sb, 1:control_data%nstep) * conservation_data%sf_fr(sb, kk)  ! Tons
        ! Total inflow to sedfils
        sf_totalflw(1, :) = sf_totalflw(1, :) + sfflw(1, :)  ! Mm
        sf_totaltss(1, :) = sf_totaltss(1, :) + sfsed(1, :)  ! Tons

        if (control_data%iyr>conservation_data%sf_iy(sb, kk) .or. &
          (control_data%iyr==conservation_data%sf_iy(sb, kk).and.indices_data%i_mo>=conservation_data%sf_im(sb, kk))) then
          if (conservation_data%sf_typ(sb, kk)==2) then  ! Partial scale
            call bmp_sand_filter(kk, sfflw, sfsed)
            spqm3(:, :) = 0.
            spsed(:, :)=0.
            ftqm3(:, :) = sfflw(:, :) * ((sub_ha - conservation_data%ft_sa(sb, kk) &  ! M3
              / 10000.) *10.)
            ftsed(:, :) = sfsed(:, :)  ! Tons

            ! Total (aggregated) outflow from sedfils
            sf_totalflw(2, :) = sf_totalflw(2, :) + sfflw(2, :) &
              + sfflw(3, :)  ! Mm
            sf_totaltss(2, :) = sf_totaltss(2, :) + ftsed(2, :) &
              + ftsed(3, :)  ! Tons
          else if(conservation_data%sf_typ(sb, kk)==1) then  ! Full scale
            ! First route through sedimentation pond
            call bmp_sed_pond(kk, sfflw, sfsed)

            spqm3(:, :) = sfflw(:, :) * ((sub_ha - conservation_data%sp_sa(sb, kk) &
              / 10000.) *10.)
            spsed(:, :) = sfsed(:, :)

            ! Add bypass flow to total (aggregated) outflow
            sf_totalflw(2, :) = sf_totalflw(2, :) + sfflw(3, :)
            sf_totaltss(2, :) = sf_totaltss(2, :) + sfsed(3, :)

            ! Outflow from the sedimentation basin goest to sand filter
            sfflw(1, :) = sfflw(2, :)
            sfsed(1, :) = sfsed(2, :)

            ! Then the outflow from sed pond goes to sand filter
            call bmp_sand_filter(kk, sfflw, sfsed)

            ftqm3(:, :) = sfflw(:, :) *  ((sub_ha - conservation_data%ft_sa(sb, kk) &
              / 10000.) *10.)  ! M3
            ftsed(:, :) = sfsed(:, :)  ! Tons

            ! Total (aggregated) outflow from sedfils
            sf_totalflw(2, :) = sf_totalflw(2, :) + sfflw(3, :) &
              + sfflw(2, :)  ! Mm
            sf_totaltss(2, :) = sf_totaltss(2, :) + sfsed(3, :) &
              + sfsed(2, :)  ! Tons

          else  ! Sedimentation pond only
            call bmp_sed_pond(kk, sfflw, sfsed)

            ftqm3(:, :) = 0.
            ftsed(:, :)=0.
            spqm3(:, :) = sfflw(:, :) * ((sub_ha - conservation_data%sp_sa(sb, kk) &
              / 10000.) *10.)
            spsed(:, :) = sfsed(:, :)
            ! Total (aggregated) outflow from sedfils
            sf_totalflw(2, :) = sf_totalflw(2, :) + sfflw(3, :) &
              + sfflw(2, :)
            sf_totaltss(2, :) = sf_totaltss(2, :) + sfsed(3, :) &
              + sfsed(2, :)
          end if

        else
          ! Skip bmp simulation before it's constructed
          ! Total (aggregated) outflow from sedfils
          sf_totalflw(2, :) = sf_totalflw(2, :) + sfflw(1, :)
          sf_totaltss(2, :) = sf_totaltss(2, :) + sfsed(1, :)
        end if

        ! Print out bmp result in bmp-sedfil.out
        write(77778,'(5i6,30f12.3)') control_data%iyr, control_data%iida, ii, sb, kk, sum(spqm3(1, :)), &
          sum(spqm3(2, :)), sum(spqm3(3, :)), sum(spqm3(4, :)), &
          sum(spsed(1, :))*1000., sum(spsed(2, :))*1000., sum(spsed(3, :))*1000. &
          , sum(ftqm3(1, :)), sum(ftqm3(2, :)), sum(ftqm3(3, :)), sum(ftqm3(4, :)), &
          sum(ftsed(1, :))*1000., sum(ftsed(2, :))*1000., sum(ftsed(3, :))*1000.

      end do
    end if

    ! ---------------------------------
    ! Retention-irrigation (RI)
    if (conservation_data%num_ri(sb)>=1.and.weather_data%hrnopcp(sb, control_data%nstep)<96) then  ! 72 hours draw-down plus another day (24hrs)

      do kk=1, conservation_data%num_ri(sb)

        ! Skip the pond that has zero inflow
        if (conservation_data%ri_fr(sb, kk)==0) cycle

        ! Fraction urban runoff to the RI
        riflw(1, 1:control_data%nstep) = conservation_data%sub_ubnrunoff(sb, 1:control_data%nstep) * &
          conservation_data%ri_fr(sb, kk)
        rised(1, 1:control_data%nstep) = sediment_data%sub_ubntss(sb, 1:control_data%nstep) * conservation_data%ri_fr(sb, kk)

        ! Total inflow to RIs
        ri_totalflw(1, 1:control_data%nstep) = ri_totalflw(1, 1:control_data%nstep) &
          + riflw(1, 1:control_data%nstep)
        ri_totaltss(1, 1:control_data%nstep) = ri_totaltss(1, 1:control_data%nstep) &
          + rised(1, 1:control_data%nstep)

        ! Skip bmp simulation before it's constructed
        if (control_data%iyr>conservation_data%ri_iy(sb, kk) .or. &
          (control_data%iyr==conservation_data%ri_iy(sb, kk).and.indices_data%i_mo>=conservation_data%ri_im(sb, kk))) then

          call bmp_ri_pond(kk, riflw, rised)

          riqm3(:, :) = riflw(:, :)* ((sub_ha - conservation_data%sp_sa(sb, kk) &
            / 10000.) *10.)
        else
          riflw(2, :) = riflw(1, :)
          rised(2, :) = rised(1, :)
        end if

        do ii=1, control_data%nstep
          ! Aggregate individual pond effluents in subbasin
          ri_totalflw(2, ii) = ri_totalflw(2, ii) + riflw(2, ii)
          ri_totaltss(2, ii) = ri_totaltss(2, ii) + rised(2, ii)
        end do
        write(77779,'(5i6,30f12.3)') control_data%iyr, control_data%iida, ii, sb, kk, sum(riqm3(1, :)), &
          sum(riqm3(2, :)), sum(riqm3(3, :)), sum(riqm3(4, :)), &
          sum(rised(1, :))*1000., sum(rised(2, :))*1000., sum(rised(3, :))*1000.

      end do

    end if

    ! Allocate bmp inflow/outflow to subbasin surface runoff volume
    conservation_data%sub_ubnrunoff(sb, 1:control_data%nstep) = conservation_data%sub_ubnrunoff(sb, 1:control_data%nstep) - &
      sf_totalflw(1, 1:control_data%nstep) - ri_totalflw(1, 1:control_data%nstep) + &
      sf_totalflw(2, 1:control_data%nstep) + ri_totalflw(2, 1:control_data%nstep)
    sediment_data%sub_ubntss(sb, 1:control_data%nstep) = sediment_data%sub_ubntss(sb, 1:control_data%nstep) - &
      sf_totaltss(1, 1:control_data%nstep) - ri_totaltss(1, 1:control_data%nstep) + &
      sf_totaltss(2, 1:control_data%nstep) + ri_totaltss(2, 1:control_data%nstep)

    return
  end subroutine distributed_bmps
end module swat_distrib_bmps_kernel
