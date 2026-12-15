module swat_swbl_kernel
  use, intrinsic :: iso_fortran_env, only: real64
  use parm, only: output_data, watershed_data
  implicit none
  private
  public :: swbl
contains

  subroutine swbl(snow, irrg)

    !> @brief This subroutine checks the soil water balance at the end of the Simulation
    !!
    !! @param[in,out] watershed_data%wshd_sw
    !!     water in soil at beginning of simulation (units: mm H2O)
    !! @param[in] output_data%wshdaao(1)
    !!     precipitation in watershed (units: mm H2O)
    !! @param[in] output_data%wshdaao(3)
    !!     surface runoff loading to main channel in watershed (units: mm H2O)
    !! @param[in] output_data%wshdaao(4)
    !!     lateral flow loading to main channel in watershed (units: mm H2O)
    !! @param[in] output_data%wshdaao(5)
    !!     percolation of water out of root zone in watershed (units: mm H2O)
    !! @param[in] output_data%wshdaao(7)
    !!     actual evapotranspiration in watershed (units: mm H2O)
    !! @param[in] output_data%wshdaao(38)
    !!     transmission losses in watershed (units: mm H2O)
    !! @param[in] output_data%wshddayo(35)
    !!     water stored in soil profile in watershed at end of day (units: mm H2O)
    !! @par Local definitions
    !! - irrg: irrigation water applied to watershed (units: mm H2O)
    !! - snow: snow in watershed at end of simulation (units: mm H2O)
    !!

    ! This calculation ignores water stored in lag terms, also I think
    ! Snow sublimation needs to be taken into account
    ! Ie this equation needs work


    ! Input variables
    real(real64), intent (in) :: snow, irrg

    watershed_data%wshd_sw = watershed_data%wshd_sw  + watershed_data%wshd_snob - snow + output_data%wshdaao(1) - output_data%wshdaao(3) - &
      output_data%wshdaao(4) - output_data%wshdaao(7) - output_data%wshdaao(5) - output_data%wshddayo(35) + &
      output_data%wshdaao(38) + irrg

    return
  end subroutine swbl
end module swat_swbl_kernel
