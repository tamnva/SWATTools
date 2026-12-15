module swat_curno_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use swat_ascrv_kernel, only: ascrv
  use parm, only: hydrology_data, indices_data, soil_data, water_state_data
  implicit none
  private
  public :: curno
contains

  subroutine curno(cnn, h)

    !> @brief This subroutine determines the curve numbers for moisture conditions
    !!
    !! @details
    !! I and III and calculates coefficents and shape parameters for the
    !! Water retention curve
    !! The coefficents and shape parameters are calculated by one of two methods:
    !! The default method is to make them a function of soil water, the
    !! Alternative method (labeled new) is to make them a function of
    !! Accumulated PET, precipitation and surface runoff.
    !! @param[in] cnn
    !!     SCS runoff curve number for moisture condition II
    !! @param[in] h
    !!     HRU number
    !! @param[in] soil_data%sol_sumfc(:)
    !!     amount of water held in soil profile at field capacity (units: mm H2O)
    !! @param[in] soil_data%sol_sumul(:)
    !!     amount of water held in soil profile at saturation (units: mm H2O)
    !! @param[out] hydrology_data%cn1(:)
    !!     SCS runoff curve number for moisture condition I
    !! @param[out] hydrology_data%cn3(:)
    !!     SCS runoff curve number for moisture condition III
    !! @param[out] water_state_data%sci(:)
    !!     retention coefficient for cn method based on plant ET
    !! @param[out] water_state_data%smx(:)
    !!     retention coefficient for cn method based on soil moisture
    !! @param[out] hydrology_data%wrt(1,:)
    !!     1st shape parameter for calculation of water retention
    !! @param[out] hydrology_data%wrt(2,:)
    !!     2nd shape parameter for calculation of water retention
    !! @par Local definitions
    !! - c2: variable used to hold calculated value
    !! - rto3: fraction difference between CN3 and CN1 retention parameters
    !! - rtos: fraction difference between CN=99 and CN1 retention parameters
    !! - s3: retention parameter for CN3
    !! @par Called routines
    !! - Intrinsic: Exp, Max
    !! - SWAT: ascrv
    !!

    ! Input variables
    integer(int64), intent (in) :: h
    real(real64), intent (in) :: cnn

    ! Local variables
    real(real64) :: smxold

    real(real64) :: c2, s3, rto3, rtos, sumfc_ul

    hydrology_data%cn2(h) = cnn
    smxold = 0.
    if (hydrology_data%cn1(h) > 1.e-6) smxold = 254.* (100. / hydrology_data%cn1(h) - 1.)
    c2 = 0.
    hydrology_data%cn3(h) = 0.
    s3 = 0.
    hydrology_data%cn1(h) = 0.

    ! Calculate moisture condition I and III curve numbers
    c2 = 100. - cnn
    hydrology_data%cn1(h) = cnn - 20. * c2 / (c2 + exp(2.533 - 0.0636 * c2))
    hydrology_data%cn1(h) = max(hydrology_data%cn1(h), .4 * cnn)
    hydrology_data%cn3(h) = cnn * exp(.006729 * c2)

    ! Calculate maximum retention parameter value
    water_state_data%smx(h) = 254. * (100. / hydrology_data%cn1(h) - 1.)

    ! Calculate retention parameter value for CN3
    s3 = 254. * (100. / hydrology_data%cn3(h) - 1.)

    ! Calculate fraction difference in retention parameters
    rto3 = 0.
    rtos = 0.
    rto3 = 1. - s3 / water_state_data%smx(h)
    rtos = 1. - 2.54 / water_state_data%smx(h)

    sumfc_ul = soil_data%sol_sumfc(h)  ! + r2adj(h) * (sol_sumul(h) - sol_sumfc(h))
    ! Calculate shape parameters
    call ascrv(rto3, rtos, sumfc_ul, soil_data%sol_sumul(h), hydrology_data%wrt(1, h), hydrology_data%wrt(2, h))

    if (indices_data%curyr == 0 .or. smxold <= 1.e-6) then
      water_state_data%sci(h) = 0.9 * water_state_data%smx(h)
    else
      water_state_data%sci(h) = (1. - ((smxold - water_state_data%sci(h)) / smxold)) * water_state_data%smx(h)  ! Plant ET
    end if

    return
  end subroutine curno
end module swat_curno_kernel
