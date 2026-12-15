module swat_eiusle_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_atri_kernel, only: atri
  use parm, only: control_data, indices_data, sediment_data, topology_data, weather_data
  implicit none
  private
  public :: eiusle
contains

  subroutine eiusle

    !> @brief This subroutine computes the USLE erosion index (EI)
    !!
    !! @param[in] weather_data%amp_r(:,:)
    !!     alpha factor for rain (mo max 0.5h rain)
    !! @param[in] topology_data%idg(:)
    !!     array location of random number seed used for a given process
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] indices_data%i_mo
    !!     month being simulated
    !! @param[in] hydrology_data%ovrlnd(:)
    !!     overland flow onto HRU from upstream routing unit (units: mm H2O)
    !! @param[in] weather_data%precipday
    !!     amount of water reaching soil surface (units: mm H2O)
    !! @param[in] control_data%rndseed(:,:)
    !!     random number generator seed
    !! @param[in] water_flux_data%snomlt
    !!     amount of snow melt in HRU on current day (units: mm H2O)
    !! @param[in] hydrology_data%tconc(:)
    !!     time of concentration (units: hr)
    !! @param[out] sediment_data%usle_ei
    !!     USLE rainfall erosion index (units: 100(ft-tn in)/(acre-hr))
    !! @par Local definitions
    !! - ab: lowest value xa can have (units: mm H2O)
    !! - ajp: highest value xa can have (units: mm H2O)
    !! - j: HRU number
    !! - pkrf: intermediate calculation
    !! - pkrf30: maximum 30-min. storm intensity (units: mm/hr)
    !! - preceff: amount of rainfall impacting ground surface on day in HRU (units: mm H2O)
    !! - xa: fraction of daily rainfall occuring during half-hour of max intensity rain
    !! - xb: intermediate calculation
    !! @par Called routines
    !! - Intrinsic: Log, Log10
    !! - SWAT: Exp, Atri
    !!

    ! Local variables
    real(real64) :: xx

    integer(int64) :: j
    real(real64) :: ab, xa, preceff, ajp, xb, pkrf, pkrf30

    j = indices_data%ihru

    ab = 0.02083
    pkrf = 0.
    pkrf30 = 0.
    preceff = 0.
    xa = 0.
    xb = 0.

    preceff = weather_data%precipday  ! - snomlt - ovrlnd(j)
    if (preceff > 1.e-4) then
      xx = (-125. / preceff)
      ajp = 1. - exp(xx)
      xa = atri(ab, weather_data%amp_r(indices_data%i_mo, topology_data%hru_sub(j)), ajp, control_data%rndseed(topology_data%idg(4), j))
      xb = -2. * log(1. - xa)
      pkrf30 = 2. * preceff * xa
      pkrf = 2. * xb * preceff
      sediment_data%usle_ei = preceff * (12.1 + 8.9 * (log10(pkrf) - .4343)) * &
        preceff / 1000.
      if (sediment_data%usle_ei < 1.e-4) sediment_data%usle_ei = 0.
      sediment_data%usle_eifac(j) = sediment_data%usle_ei
    end if

    return
  end subroutine eiusle
end module swat_eiusle_kernel
