module swat_readinpt_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use swat_h2omgt_init_kernel, only: h2omgt_init
  use swat_hydroinit_kernel, only: hydroinit
  use swat_impnd_init_kernel, only: impnd_init
  use swat_rteinit_kernel, only: rteinit
  use swat_soil_chem_kernel, only: soil_chem
  use swat_soil_phys_kernel, only: soil_phys
  use parm, only: carbon_data, indices_data, pesticide_data, topology_data
  implicit none
  private
  public :: readinpt
contains

  subroutine readinpt

    !> @brief This subroutine calls subroutines which read input data for the Databases and the HRUs
    !!
    !! @param[in] topology_data%nhru
    !!     total number of HRUs in the watershed
    !! @param[in,out] topology_data%npmx
    !!     total number of pesticides modeled in in watershed plus 1
    !! @param[in] pesticide_data%nope(:)
    !!     sequence number of pesticide in NPNO(:)
    !! @param[in] pesticide_data%pstflg(:)
    !!     array defining different pesticides used in the watershed
    !! @param[out] indices_data%i
    !!     number of specific reservoir or HRU
    !! @param[out] pesticide_data%irtpest
    !!     redefined to the sequence number of pestcide in NPNO(:) which is to be routed through the
    !!     watershed
    !! @param[out] control_data%ndays(:)
    !!     julian date for last day of preceding month (where the array location is the number of
    !!     the month) The dates are for leap years (units: julian date)
    !! @par Called routines
    !! - SWAT: soil_chem, soil_phys, rteinit, h2omgt_init, hydro_init,
    !! - Impnd_init
    !!


    ! By Zhang for C/N cycling
    ! ==============================
    ! Initilizaing several soil parameters
    ! Local variables
    integer(int64) :: loop_index_i
    carbon_data%sol_woc = 0.
    carbon_data%sol_won = 0.
    ! By Zhang for C/N cycling
    ! =============================

    if (pesticide_data%irtpest > 0) pesticide_data%irtpest = pesticide_data%nope(pesticide_data%irtpest)
    topology_data%npmx = 0
    topology_data%npmx = sum(pesticide_data%pstflg)  ! Set equal to # pesticides modeled in
    ! Watershed

    do loop_index_i = 1, topology_data%nhru
      indices_data%i = loop_index_i
      call soil_chem()  ! Initialize soil chemical parameters
      call soil_phys()  ! Initialize soil physical parameters
    end do
    indices_data%i = loop_index_i

    call rteinit()  ! Initialize routing parameters
    call h2omgt_init()  ! Initialize water management parameters
    call hydroinit()  ! Initialize hydrology parameters
    call impnd_init()  ! Initialize impoundment parameters

    return
  end subroutine readinpt
end module swat_readinpt_kernel
