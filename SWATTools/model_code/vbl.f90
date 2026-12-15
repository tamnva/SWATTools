module swat_vbl_kernel
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
  private
  public :: vbl
contains

  subroutine vbl(evx, spx, pp, qin, ox, vx1, vy, yi, yo, ysx, vf, vyf, aha)

    !> @brief This subroutine checks the water and sediment balance for ponds
    !!
    !! @details
    !! And reservoirs at the end of a simulation
    !! @param[in] aha
    !!     area draining into water body (units: ha)
    !! @param[in] evx
    !!     evaporation from water body (units: m^3 H2O)
    !! @param[in] ox
    !!     water leaving water body (units: m^3 H2O)
    !! @param[in] pp
    !!     precipitation on water body (units: m^3 H2O)
    !! @param[in] qin
    !!     water entering water body (units: m^3 H2O)
    !! @param[in] spx
    !!     seepage from water body (units: m^3 H2O)
    !! @param[in] vf
    !!     volume of water in water body at end of simulation (units: m^3 H2O)
    !! @param[in,out] vx1
    !!     volume of water in water body at beginning of simulation (units: m^3 H2O)
    !! @param[in,out] vy
    !!     sediment in water body at beginning of simulation (units: metric tons)
    !! @param[in] vyf
    !!     sediment in water body at end of simulation (units: metric tons)
    !! @param[in] yi
    !!     sediment entering water body (units: metric tons)
    !! @param[in] yo
    !!     sediment leaving water body (units: metric tons)
    !! @param[in] ysx
    !!     change in sediment level in water body (units: metric tons)
    !! @par Local definitions
    !! - dfw: difference between mass balance calculated from watershed averages and actual volume
    !! - dfw: of water in water body at end of simulation (units: m^3 H2O)
    !! - dfy: difference between mass balance calculated from watershed averages and actual sediment
    !! - dfy: in water body at end of simulation (units: metric tons)
    !!


    ! Input variables
    real(real64), intent (in) :: evx, spx, pp, qin, ox, yi, yo, ysx
    real(real64), intent (in) :: vf, vyf, aha

    ! In out variables
    real(real64), intent (in out) :: vx1, vy

    ! Local variables
    real(real64) :: dfw, dfy

    ! Ysx undefined for reservoirs

    dfw = 0.
    dfy = 0.
    dfw = vx1 - evx - spx + qin + pp - ox - vf
    dfy = vy + yi - yo - ysx - vyf
    vx1 = 0.
    vy = 0.
    vx1 = .1 * dfw / aha
    vy = dfy / aha

    return
  end subroutine vbl
end module swat_vbl_kernel
