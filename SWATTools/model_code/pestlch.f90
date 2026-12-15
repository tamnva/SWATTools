module swat_pestlch_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: indices_data, pesticide_data, phosphorus_data, soil_data, topology_data, &
    & water_flux_data
  implicit none
  private
  public :: pestlch
contains

  subroutine pestlch

    !> @brief This subroutine calculates pesticides leached through each layer,
    !!
    !! @details
    !! Pesticide transported with lateral subsurface flow, and pesticide
    !! Transported with surface runoff
    !! @param[in] soil_data%flat(:,:)
    !!     lateral flow in soil layer on current day (units: mm H2O)
    !! @param[in] pesticide_data%hrupest(:)
    !!     pesticide use flag: 0: no pesticides used in HRU 1: pesticides used in HRU
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] topology_data%npmx
    !!     number of different pesticides used in the simulation
    !! @param[in] topology_data%npno(:)
    !!     array of unique pesticides used in watershed
    !! @param[in] phosphorus_data%percop
    !!     pesticide percolation coefficient (0-1) 0: concentration of pesticide in surface runoff
    !!     is zero 1: percolate has same concentration of pesticide as surface runoff
    !! @param[in] pesticide_data%pst_wsol(:)
    !!     solubility of chemical in water (units: mg/L (ppm))
    !! @param[in] soil_data%sol_bd(:,:)
    !!     bulk density of the soil (units: Mg/m**3)
    !! @param[in] pesticide_data%sol_kp(:,:,:)
    !!     pesticide sorption coefficient, Kp; the or m^3/ton|ratio of the concentration in the
    !!     solid phase to the concentration in solution (units: (mg/kg)/(mg/L))
    !! @param[in] soil_data%sol_nly(:)
    !!     number of layers in soil profile
    !! @param[in] soil_data%sol_por(:,:)
    !!     total porosity of soil layer expressed as a fraction of the total volume
    !! @param[in] soil_data%sol_prk(:,:)
    !!     percolation from soil layer on current day (units: mm H2O)
    !! @param[in] pesticide_data%sol_pst(:,:,:)
    !!     amount of pesticide in layer (units: kg/ha)
    !! @param[in] soil_data%sol_wpmm(:,:)
    !!     water content of soil at -1.5 MPa (wilting point) (units: mm H20)
    !! @param[in] soil_data%sol_z(:,:)
    !!     depth to bottom of soil layer (units: mm)
    !! @param[in] water_flux_data%surfq(:)
    !!     surface runoff generated on day in HRU (units: mm H2O)
    !! @param[out] pesticide_data%lat_pst(:)
    !!     amount of pesticide in lateral flow in HRU for the day (units: kg pst/ha)
    !! @param[out] pesticide_data%pst_surq(:,:)
    !!     amount of pesticide type lost in surface runoff on current day in HRU (units: kg/ha)
    !! @param[out] pesticide_data%pstsol(:)
    !!     amount of pesticide type leached from soil profile on current day pesticide_data%zdb(:,:)
    !!     | (units: kg/ha)
    !! @par Local definitions
    !! - co: concentration of pesticide in water (units: kg/mm-ha)
    !! - cocalc: calc concentration of pesticide in water (units: kg/mm-ha)
    !! - csurf: concentration of pesticide in surq and latq (units: kg/mm-ha)
    !! - dg: depth of soil layer (units: mm)
    !! - j: HRU number
    !! - k: counter
    !! - kk: pesticide number from pest.dat
    !! - ly: counter (soil layers)
    !! - qsurf: surface runoff for layer vf | (units: mm H2O)
    !! - xx: amount of pesticide removed from soil layer yy | zdb1 | (units: kg/ha)
    !! @par Called routines
    !! - Intrinsic: Exp, Min
    !!


    ! Local variables
    integer(int64) :: j, ly, k, kk
    real(real64) :: dg, yy, qsurf, vf, zdb1, xx, co, csurf, cocalc

    j = indices_data%ihru

    if (pesticide_data%hrupest(j) /= 0) then

      do ly = 1, soil_data%sol_nly(j)
        if (ly == 1) then
          yy = 0.
        else
          yy = 0.
          yy = soil_data%sol_z(ly-1, j)
        end if
        dg = 0.
        dg = soil_data%sol_z(ly, j) - yy

        do k = 1, topology_data%npmx
          kk = 0
          kk = topology_data%npno(k)

          if (kk > 0) then
            qsurf = 0.
            if (ly == 1) then
              qsurf = water_flux_data%surfq(j)
            else
              qsurf = 0.
            end if

            zdb1 = 0.
            zdb1 = soil_data%sol_ul(ly, j) + pesticide_data%sol_kp(k, j, ly) * soil_data%sol_bd(1, j) * dg
            ! Units: mm + (m^3/ton)*(ton/m^3)*mm = mm
            if (ly == 1) pesticide_data%zdb(k, j) = zdb1

            vf = 0.
            vf = qsurf + soil_data%sol_prk(ly, j) + soil_data%flat(ly, j)

            if (pesticide_data%sol_pst(k, j, ly) >= 0.0001 .and. vf > 0.) then
              xx = 0.
              xx = pesticide_data%sol_pst(k, j, ly) * (1. - exp(-vf / (zdb1 + 1.e-6)))
              cocalc = 0.
              co = 0.
              if (ly == 1) then
                cocalc = xx / &
                  (soil_data%sol_prk(ly, j) + phosphorus_data%percop * (qsurf + soil_data%flat(ly, j)) + 1.e-6)
              else
                cocalc = xx / (soil_data%sol_prk(ly, j) + soil_data%flat(ly, j) + 1.e-6)
              end if
              co = min(pesticide_data%pst_wsol(kk) / 100., cocalc)

              ! Calculate concentration of pesticide in surface
              ! Runoff and lateral flow
              csurf = 0.
              if (ly == 1) then
                csurf = phosphorus_data%percop * co
              else
                csurf = co
              end if

              ! Calculate pesticide leaching
              xx = 0.
              xx = co * soil_data%sol_prk(ly, j)
              if (xx > pesticide_data%sol_pst(k, j, ly)) xx = pesticide_data%sol_pst(k, j, ly)
              pesticide_data%sol_pst(k, j, ly) = pesticide_data%sol_pst(k, j, ly) - xx

              if (ly < soil_data%sol_nly(j)) then
                pesticide_data%sol_pst(k, j, ly+1) = pesticide_data%sol_pst(k, j, ly+1) + xx
              else
                pesticide_data%pstsol(k) = xx
              end if

              ! Calculate pesticide lost in surface runoff
              if (ly == 1) then
                yy = 0.
                yy = csurf * water_flux_data%surfq(j)
                if (yy > pesticide_data%sol_pst(k, j, ly)) yy = pesticide_data%sol_pst(k, j, ly)
                pesticide_data%sol_pst(k, j, ly) = pesticide_data%sol_pst(k, j, ly) - yy
                pesticide_data%pst_surq(k, j) = yy
              end if

              ! Calculate pesticide lost in lateral flow
              yy = 0.
              yy = csurf * soil_data%flat(ly, j)
              if (yy > pesticide_data%sol_pst(k, j, ly)) yy = pesticide_data%sol_pst(k, j, ly)
              pesticide_data%sol_pst(k, j, ly) = pesticide_data%sol_pst(k, j, ly) - yy
              pesticide_data%lat_pst(k) = pesticide_data%lat_pst(k) + yy

            end if

          end if
        end do
      end do
    end if

    return
  end subroutine pestlch
end module swat_pestlch_kernel
