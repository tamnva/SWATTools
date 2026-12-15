module swat_pesty_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: indices_data, pesticide_data, sediment_data, topology_data
  implicit none
  private
  public :: pesty
contains

  subroutine pesty(iwave)

    !> @brief This subroutine calculates pesticide transported with suspended sediment
    !!
    !! @param[in] sediment_data%enratio
    !!     enrichment ratio calculated for day in HRU
    !! @param[in] pesticide_data%hrupest(:)
    !!     pesticide use flag: 0: no pesticides used in HRU 1: pesticides used in HRU
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] iwave
    !!     flag to differentiate calculation of HRU and subbasin sediment calculation iwave = 0 for
    !!     HRU iwave = subbasin # for subbasin
    !! @param[in] topology_data%npmx
    !!     number of different pesticides used in the simulation
    !! @param[in] topology_data%npno(:)
    !!     array of unique pesticides used in watershed
    !! @param[in] pesticide_data%pst_enr(:,:)
    !!     pesticide enrichment ratio
    !! @param[in] sediment_data%sedyld(:)
    !!     daily soil loss caused by water erosion in HRU (units: metric tons)
    !! @param[in] pesticide_data%sol_kp(:,:,:)
    !!     pesticide sorption coefficient, Kp; the ratio of the concentration in the solid phase to
    !!     the concentration in solution (units: (mg/kg)/(mg/L))
    !! @param[in,out] pesticide_data%sol_pst(:,:,:)
    !!     amount of pesticide in layer in HRU (units: kg/ha)
    !! @param[in] pesticide_data%sub_pst(:,:)
    !!     amount of pesticide in layer in subbasin (units: kg/ha)
    !! @param[in] pesticide_data%zdb(:,:)
    !!     division term from net pesticide equation (units: mm)
    !! @param[out] pesticide_data%pst_sed(:,:)
    !!     pesticide loading from HRU sorbed onto sediment (units: kg/ha)
    !! @par Local definitions
    !! - conc: concentration of pesticide in soil
    !! - er: enrichment ratio for pesticides
    !! - j: HRU number
    !! - k: counter
    !! - kk: pesticide number from database
    !! - xx: amount of pesticide in soil (units: kg/ha)
    !!


    ! Input variables
    integer(int64), intent (in) :: iwave

    ! Local variables
    integer(int64) :: j, k, kk
    real(real64) :: xx, conc, er

    j = indices_data%ihru

    if (pesticide_data%hrupest(j) == 0) return
    do k = 1, topology_data%npmx
      kk = 0
      kk = topology_data%npno(k)
      if (kk > 0) then
        xx = 0.
        if (iwave <= 0) then
          xx = pesticide_data%sol_pst(k, j, 1)
        else
          xx = pesticide_data%sub_pst(kk, iwave)
        end if

        if (xx >= .0001) then
          conc = 0.
          er = 0.
          conc = 100. * pesticide_data%sol_kp(k, j, 1) * xx / (pesticide_data%zdb(k, j)+1.e-10)
          if (pesticide_data%pst_enr(k, j) > 0.) then
            er = pesticide_data%pst_enr(k, j)
          else
            er = sediment_data%enratio
          end if

          pesticide_data%pst_sed(k, j) = .001 * sediment_data%sedyld(j) * conc * er / topology_data%hru_ha(j)
          if (pesticide_data%pst_sed(k, j) < 0.) pesticide_data%pst_sed(k, j) = 0.
          if (pesticide_data%pst_sed(k, j) > xx) pesticide_data%pst_sed(k, j) = xx
          pesticide_data%sol_pst(k, j, 1) = xx - pesticide_data%pst_sed(k, j)
        end if
      end if
    end do

    return
  end subroutine pesty
end module swat_pesty_kernel
