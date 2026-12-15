module swat_readplant_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_ascrv_kernel, only: ascrv
  use parm, only: plant_data
  implicit none
  private
  public :: readplant
contains

  subroutine readplant

    !> @brief This subroutine reads input parameters from the landuse/landcover
    !!
    !! @details
    !! Database (plant.dat)
    !! @param[in] topology_data%mcrdb
    !!     maximum number of crops/landcover in database file (crop.dat)
    !! @param[in] plant_data%rsdco
    !!     residue decomposition coefficient The fraction of residue which will decompose in a day
    !!     assuming optimal moisture, temperature, C:N ratio, and C:P ratio
    !! @param[out] plant_data%alai_min(:)
    !!     minimum LAI during winter dormant period (units: m**2/m**2)
    !! @param[out] plant_data%bio_e(:)
    !!     biomass-energy ratio The potential (unstressed) growth rate per unit of intercepted
    !!     photosynthetically active radiation. (units: (kg/ha)/(MJ/m**2))
    !! @param[out] plant_data%bio_leaf(:)
    !!     fraction of leaf/needle biomass that drops during dormancy (for trees only)
    !! @param[out] plant_data%bio_n1(:)
    !!     1st shape parameter for plant N uptake equation
    !! @param[out] plant_data%bio_n2(:)
    !!     2nd shape parameter for plant N uptake equation
    !! @param[out] plant_data%bio_p1(:)
    !!     1st shape parameter for plant P uptake equation
    !! @param[out] plant_data%bio_p2(:)
    !!     2st shape parameter for plant P uptake equation
    !! @param[out] plant_data%blai(:)
    !!     maximum (potential) leaf area index bm_dieoff(:) fraction |fraction above ground biomass
    !!     that dies off at dormancy
    !! @param[out] plant_data%chtmx(:)
    !!     maximum canopy height (units: m)
    !! @param[out] plant_data%cnyld(:)
    !!     fraction of nitrogen in yield (units: kg N/kg yield)
    !! @param[out] plant_data%cpnm(:)
    !!     four character code to represent crop name (units: NA)
    !! @param[out] plant_data%cpyld(:)
    !!     fraction of phosphorus in yield (units: kg P/kg yield)
    !! @param[out] plant_data%cvm(:)
    !!     natural log of USLE_C
    !! @param[out] plant_data%dlai(:)
    !!     fraction of growing season when leaf area declines
    !! @param[out] plant_data%gsi(:)
    !!     maximum stomatal conductance (units: m/s)
    !! @param[out] plant_data%hvsti(:)
    !!     harvest index: crop yield/aboveground biomass (units: (kg/ha)/(kg/ha))
    !! @param[out] plant_data%idc(:)
    !!     crop/landcover category: |1 warm season annual legume |2 cold season annual legume |3
    !!     perennial legume |4 warm season annual |5 cold season annual |6 perennial |7 trees
    !! @param[out] plant_data%leaf1(:)
    !!     1st shape parameter for leaf area development equation.
    !! @param[out] plant_data%leaf2(:)
    !!     2nd shape parameter for leaf area development equation.
    !! @param[out] plant_data%pltnfr(1,:)
    !!     nitrogen uptake parameter #1: normal fraction of N in crop biomass at emergence (units:
    !!     kg N/kg biomass)
    !! @param[out] plant_data%pltnfr(2,:)
    !!     nitrogen uptake parameter #2: normal fraction of N in crop biomass at 0.5 maturity
    !!     (units: kg N/kg biomass)
    !! @param[out] plant_data%pltnfr(3,:)
    !!     nitrogen uptake parameter #3: normal fraction of N in crop biomass at maturity (units: kg
    !!     N/kg biomass)
    !! @param[out] plant_data%pltpfr(1,:)
    !!     phosphorus uptake parameter #1: normal fraction of P in crop biomass at emergence (units:
    !!     kg P/kg biomass)
    !! @param[out] plant_data%pltpfr(2,:)
    !!     phosphorus uptake parameter #2: normal fraction of P in crop biomass at 0.5 maturity
    !!     (units: kg P/kg biomass)
    !! @param[out] plant_data%pltpfr(3,:)
    !!     phosphorus uptake parameter #3: normal fraction of P in crop biomass at maturity (units:
    !!     kg P/kg biomass)
    !! @param[out] plant_data%rdmx(:)
    !!     maximum root depth (units: m)
    !! @param[out] plant_data%rsdco_pl(:)
    !!     plant residue decomposition coefficient. The fraction of residue which will decompose in
    !!     a day assuming optimal moisture, temperature, C:N ratio, and C:P ratio
    !! @param[out] rsr1c
    !!     initial root to shoot ratio at the beg of growing season
    !! @param[out] rsr2c
    !!     root to shoot ratio at the end of the growing season
    !! @param[out] plant_data%t_base(:)
    !!     minimum temperature for plant growth (units: deg C)
    !! @param[out] plant_data%t_opt(:)
    !!     optimal temperature for plant growth (units: deg C)
    !! @param[out] plant_data%vpd2(:)
    !!     rate of decline in stomatal conductance per unit increase in vapor pressure deficit
    !!     (units: (m/s)*(1/kPa))
    !! @param[out] plant_data%wac21(:)
    !!     1st shape parameter for radiation use efficiency equation.
    !! @param[out] plant_data%wac22(:)
    !!     2nd shape parameter for radiation use efficiency equation.
    !! @param[out] plant_data%wavp(:)
    !!     Rate of decline in radiation use efficiency as a function of vapor pressure deficit
    !! @param[out] plant_data%wsyf(:)
    !!     Value of harvest index between 0 and HVSTI which represents the lowest value expected due
    !!     to water stress (units: (kg/ha)/(kg/ha))
    !! @par Local definitions
    !! - alaimin: minimum leaf area index for winter dormant period (units: m**2/m**2)
    !! - b1: variable to hold calculation results
    !! - b2: variable to hold calculation results
    !! - b3: variable to hold calculation results
    !! - bioehi: biomass-energy ratio when plant is in an environment with CO2 level equal to the
    !! - bioehi: value of CO2HI. This biomass-energy ratio is used to set the 2nd point on the
    !! - bioehi: radiation use efficiency curve (units: (kg/ha)/(MJ/m**2))
    !! - bioleaf: fraction of biomass accumulated each year that is leaf/needle
    !! - c1: variable to hold calculation results
    !! - co2hi: CO2 concetration higher than the ambient corresponding to the 2nd point on radiation
    !! - co2hi: use efficiency curve (units: uL CO2/L air)
    !! - frgmax: fraction of maximum stomatal conductance that is achieved at the vapor pressure
    !! - frgmax: deficit defined by VPDFR
    !! - frgrw1: fraction of the growing season corresponding to the 1st point on optimal leaf area
    !! - frgrw1: development curve
    !! - frgrw2: fraction of the growing season corresponding to the 2nd point on optimal leaf area
    !! - frgrw2: development curve
    !! - eof: end of file flag (=-1 of eof, else =0)
    !! - ic: landuse/landcover array storage number when a land cover is assigned in the .mgt file,
    !! - ic: the variables for the land cover are accessed by the array number. Landuse/landcover
    !! - ic: numbers (ICNUM) in crop.dat need to be assigned consecutively to ensure that the crop
    !! - ic: number used by the user is the same as the array storage number
    !! - icnum: crop/landcover number. Reference number only.
    !! - laimx1: fraction of maximum leaf area index corresponding to the 1st point on optimal leaf
    !! - laimx1: area development curve
    !! - laimx2: fraction of maximum leaf area index corresponding to the 2nd point on optimal leaf
    !! - laimx2: area development curve
    !! - usle_c: minimum value of the USLE C factor for water erosion
    !! - vpdfr: vapor pressure deficit at which FRGMAX is valid (units: kPa)
    !! - xx: dummy variable to hold IDC expressed as a real*8 number
    !! @par Called routines
    !! - NInt, Int, Log, ascrv
    !!

    ! Local variables
    integer(int64) :: idtype
    real(real64) :: biomxtrees, bmdieoff, extcoef, rsr1c, rsr2c

    integer(int64) :: ic, eof, yrsmat
    real(real64) :: xx, usle_c, frgrw2, laimx2, co2hi, bioehi, vpdfr, blaic
    real(real64) :: b1, b2, b3, c1, frgrw1, laimx1, frgmax, bioe, hvstc, dlaic
    real(real64) :: chtmxc, rdmxc, topt, tbase, cnyldc, cpyldc, bn1, bn2, bn3
    real(real64) :: bp1c, bp2c, bp3c, wsyfc, gsic, wavpc, rsdcopl, alaimin
    real(real64) :: bioleaf
    character (len=4) :: cname

    eof = 0

    do

      ! Initialize locals in loop
      alaimin = 0.0
      bioe = 0.0
      bioehi = 0.0
      bioleaf = 0.0
      blaic = 0.0
      bn1 = 0.0
      bn2 = 0.0
      bn3 = 0.0
      bp1c = 0.0
      bp2c = 0.0
      bp3c = 0.0
      chtmxc = 0.0
      cname = ""
      cnyldc = 0.0
      co2hi = 0.0
      cpyldc = 0.0
      dlaic = 0.0
      frgmax = 0.0
      frgrw1 = 0.0
      frgrw2 = 0.0
      gsic = 0.0
      hvstc = 0.0
      ic = 0
      laimx1 = 0.0
      laimx2 = 0.0
      rdmxc = 0.0
      rsdcopl = 0.0
      tbase = 0.0
      topt = 0.0
      usle_c = 0.0
      vpdfr = 0.0
      wavpc = 0.0
      wsyfc = 0.0
      xx = 0.0

      read (104, *, iostat=eof) ic, cname, idtype
      if (eof < 0) exit
      read (104, *, iostat=eof) bioe, hvstc, blaic, frgrw1, laimx1, &
        frgrw2, laimx2, dlaic, chtmxc, rdmxc
      if (eof < 0) exit
      read (104, *, iostat=eof) topt, tbase, cnyldc, cpyldc, bn1, bn2, &
        bn3, bp1c, bp2c, bp3c
      if (eof < 0) exit
      read (104, *, iostat=eof) wsyfc, usle_c, gsic, vpdfr, frgmax, &
        wavpc, co2hi, bioehi, rsdcopl, alaimin
      if (eof < 0) exit
      read (104, 777, iostat=eof) bioleaf, yrsmat, biomxtrees, extcoef, &
        bmdieoff, rsr1c, rsr2c

      777 format (f8.3, i5, 5f8.3)

      if (eof < 0) exit

      if (ic <= 0) exit

      if (bmdieoff <= 1.e-6) bmdieoff = 1.00

      plant_data%cpnm(ic) = cname
      plant_data%idc(ic) = idtype
      plant_data%bio_e(ic) = bioe
      plant_data%hvsti(ic) = hvstc
      plant_data%blai(ic) = blaic
      plant_data%dlai(ic) = dlaic
      plant_data%chtmx(ic) = chtmxc
      plant_data%rdmx(ic) = rdmxc
      plant_data%t_opt(ic) = topt
      plant_data%t_base(ic) = tbase
      plant_data%cnyld(ic) = cnyldc
      plant_data%cpyld(ic) = cpyldc
      plant_data%pltnfr(1, ic) = bn1
      plant_data%pltnfr(2, ic) = bn2
      plant_data%pltnfr(3, ic) = bn3
      plant_data%pltpfr(1, ic) = bp1c
      plant_data%pltpfr(2, ic) = bp2c
      plant_data%pltpfr(3, ic) = bp3c
      plant_data%wsyf(ic) = wsyfc
      plant_data%gsi(ic) = gsic
      plant_data%wavp(ic) = wavpc
      plant_data%rsdco_pl(ic) = rsdcopl
      plant_data%alai_min(ic) = alaimin
      plant_data%bio_leaf(ic) = bioleaf
      plant_data%mat_yrs(ic) = yrsmat
      plant_data%bmx_trees(ic) = 1000. * biomxtrees
      plant_data%ext_coef(ic) = extcoef
      plant_data%bm_dieoff(ic) = bmdieoff
      plant_data%rsr1(ic) = rsr1c
      plant_data%rsr2(ic) = rsr2c

      ! Set default value
      if (plant_data%ext_coef(ic) < 1.e-6) plant_data%ext_coef(ic) = 0.65
      if (plant_data%rsdco_pl(ic) < 1.e-6) plant_data%rsdco_pl(ic) = plant_data%rsdco
      if (usle_c <= 0.0) usle_c = 0.0
      if (usle_c >= 1.0) usle_c = 1.0
      if (plant_data%blai(ic) <= 0.0) plant_data%blai(ic) = 0.0
      if (plant_data%blai(ic) >= 13.0) plant_data%blai(ic) = 13.0  ! Modified by Cibin from 10 to 13
      if (plant_data%rsr1(ic) <= 0.0) plant_data%rsr1(ic) = 0.4
      if (plant_data%rsr2(ic) <= 0.0) plant_data%rsr2(ic) = 0.2

      if (plant_data%bio_e(ic) > 0. .and. plant_data%cpnm(ic) /= 'WATR') then

        ! Determine shape parameters for the leaf area development equation
        call ascrv(laimx1, laimx2, frgrw1, frgrw2, plant_data%leaf1(ic), plant_data%leaf2(ic))

        ! The other point used to determine shape parameters for radiation
        ! Use efficiency is the ambient CO2 level (330 ul/l) and the
        ! Biomass-energy ratio (bio_e) given for the crop/land cover.
        b1 = 0.0
        b2 = 0.0
        c1 = 330.  ! Ambient CO2
        if (co2hi == 330.) co2hi = 660.
        b1 = plant_data%bio_e(ic) * .01  ! "ambient" bio-e ratio/100
        b2 = bioehi * .01  ! "elevated" bio-e ratio/100

        ! Determine shape parameters for the radiation use efficiency equation
        call ascrv(b1, b2, c1, co2hi, plant_data%wac21(ic), plant_data%wac22(ic))

        if (usle_c < 1.e-4) usle_c = 0.001
        plant_data%cvm(ic) = log(usle_c)

        ! Nitrogen uptake parameters
        ! Fix bad input for pltnfr(3,ic)
        if (plant_data%pltnfr(1, ic) - plant_data%pltnfr(2, ic) < .0001) &
          plant_data%pltnfr(2, ic) = plant_data%pltnfr(1, ic) - .0001
        if (plant_data%pltnfr(2, ic) - plant_data%pltnfr(3, ic) < .0001) &
          plant_data%pltnfr(3, ic) = .75 * plant_data%pltnfr(3, ic)
        b1 = 0.0
        b2 = 0.0
        b3 = 0.0
        b1 = plant_data%pltnfr(1, ic) - plant_data%pltnfr(3, ic)  ! Normalize N fractions
        b2 = 1. - (plant_data%pltnfr(2, ic) - plant_data%pltnfr(3, ic)) / b1
        b3 = 1. - .00001 / b1
        ! Determine shape parameters for plant nitrogen uptake equation
        call ascrv(b2, b3, 5.0d-01, 1.0d+00, plant_data%bio_n1(ic), plant_data%bio_n2(ic))

        ! Phosphorus uptake parameters
        ! Fix bad input for pltpfr(3,ic)
        if (plant_data%pltpfr(1, ic) - plant_data%pltpfr(2, ic) < .0001) &
          plant_data%pltpfr(2, ic) = plant_data%pltpfr(1, ic) - .0001
        if (plant_data%pltpfr(2, ic) - plant_data%pltpfr(3, ic) < .0001) &
          plant_data%pltpfr(3, ic) = .75 * plant_data%pltpfr(3, ic)
        b1 = 0.0
        b2 = 0.0
        b3 = 0.0
        b1 = plant_data%pltpfr(1, ic) - plant_data%pltpfr(3, ic)  ! Normalize P fractions
        b2 = 1. - (plant_data%pltpfr(2, ic) - plant_data%pltpfr(3, ic)) / b1
        b3 = 1. - .00001 / b1
        ! Determine shape parameters for plant phosphorus uptake equation
        call ascrv(b2, b3, 5.0d-01, 1.0d+00, plant_data%bio_p1(ic), plant_data%bio_p2(ic))

        ! Calculate slope in stomatal conductance equation
        plant_data%vpd2(ic) = (1. - frgmax) / (vpdfr - 1.)

      end if

    end do

    close (104)
    return
  end subroutine readplant
end module swat_readplant_kernel
