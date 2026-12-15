module swat_model
use, intrinsic :: iso_fortran_env, only: int64
  use swat_allocate_parms_kernel, only: allocate_parms
  use swat_finalbal_kernel, only: finalbal
  use swat_getallo_kernel, only: getallo
  use swat_headout_kernel, only: headout
  use swat_lidinit_kernel, only: lidinit
  use swat_openwth_kernel, only: openwth
  use swat_pestw_kernel, only: pestw
  use swat_readatmodep_kernel, only: readatmodep
  use swat_readbsn_kernel, only: readbsn
  use swat_readfcst_kernel, only: readfcst
  use swat_readfert_kernel, only: readfert
  use swat_readfig_kernel, only: readfig
  use swat_readfile_kernel, only: readfile
  use swat_readinpt_kernel, only: readinpt
  use swat_readlup_kernel, only: readlup
  use swat_readpest_kernel, only: readpest
  use swat_readplant_kernel, only: readplant
  use swat_readseptwq_kernel, only: readseptwq
  use swat_readtill_kernel, only: readtill
  use swat_readurban_kernel, only: readurban
  use swat_readwwq_kernel, only: readwwq
  use swat_rewind_init_kernel, only: rewind_init
  use swat_std1_kernel, only: std1
  use swat_std2_kernel, only: std2
  use swat_storeinitial_kernel, only: storeinitial
  use swat_writeaa_kernel, only: writeaa
  use swat_network, only: watershed_network
  use swat_time_loop, only: simulate
  use parm, only: control_data, indices_data, input_data, output_data, plant_data, topology_data
  implicit none
  private
  public :: watershed_model

  ! The legacy kernels still share the model state and Fortran I/O units.
  logical, save :: started = .false.

  type :: watershed_model
    private
    type(watershed_network) :: network
  contains
    procedure :: run
    procedure, private :: initialize
    procedure, private :: run_scenarios
  end type watershed_model

contains

  subroutine run(self, reach_reactions_enabled)
    ! Input variables
    logical, intent(in) :: reach_reactions_enabled

    ! In out variables
    class(watershed_model), intent(inout) :: self

    ! Local variables
    integer(int64) :: clock_start, clock_end, clock_rate
    real(8) :: elapsed_seconds

    if (started) error stop 'The SWAT kernels support one model run per process.'
    started = .true.
    call system_clock(count=clock_start, count_rate=clock_rate)
    call self%initialize(reach_reactions_enabled)
    call self%run_scenarios()
    call finish()
    call system_clock(count=clock_end)
    ! Preserve sub-second precision in the completion message.
    elapsed_seconds = real(clock_end - clock_start, kind=8) / real(max(1_int64, clock_rate), kind=8)
    write (*, '(a,f0.3,a)') ' Total elapsed run time: ', elapsed_seconds, ' seconds'
  end subroutine run

  subroutine initialize(self, reach_reactions_enabled)
    ! Input variables
    logical, intent(in) :: reach_reactions_enabled

    ! In out variables
    class(watershed_model), intent(inout) :: self

    ! Local variables
    integer(int64) :: loop_index_i

    output_data%prog = 'SWAT Feb 1  VER 2024/Rev 693'
    write (*, '(1x,a,/,a,/,a,/,a,/,a,/)') &
      '               SWAT2024               ', &
      '               Rev. 693               ', &
      '      Soil & Water Assessment Tool    ', &
      '               PC Version             ', &
      ' Program reading from file.cio . . . executing'
    call getcwd(input_data%cwd)
    write (*, *) trim(input_data%cwd)

    call getallo()
    call allocate_parms()
    call readfile()
    call readbsn()
    call self%network%configure(topology_data%irte, control_data%iwq, reach_reactions_enabled)
    call readwwq()
    if (control_data%fcstyr > 0 .and. control_data%fcstday > 0) call readfcst()
    call readplant()
    call readtill()
    call readpest()
    call readfert()
    call readurban()
    call readseptwq()
    call readlup()
    call readfig()
    call readatmodep()
    call readinpt()
    if (control_data%ievent > 0) then
      do loop_index_i = 1, topology_data%msub
        indices_data%i = loop_index_i
        call lidinit()
      end do
      indices_data%i = loop_index_i
    end if
    call std1()
    call std2()
    call openwth()
    call headout()

    topology_data%subnum = ''
    topology_data%hruno = ''
    do loop_index_i = 1, topology_data%mhru
      indices_data%i = loop_index_i
      write (topology_data%subnum(loop_index_i), '(i5.5)') topology_data%hru_sub(loop_index_i)
      write (topology_data%hruno(loop_index_i), '(i4.4)') topology_data%hru_seq(loop_index_i)
    end do
    indices_data%i = loop_index_i
    if (control_data%isproj == 2) plant_data%hi_targ = 0.0
  end subroutine initialize

  subroutine run_scenarios(self)
    ! Input variables
    class(watershed_model), intent(in) :: self

    ! Local variables
    integer(int64) :: loop_index_iscen

    if (control_data%isproj == 1) then
      control_data%scenario = 2
      call storeinitial()
    else if (control_data%fcstcycles > 1) then
      control_data%scenario = control_data%fcstcycles
      call storeinitial()
    else
      control_data%scenario = 1
    end if

    if (control_data%iclb == 4) return
    do loop_index_iscen = 1, control_data%scenario
      indices_data%iscen = loop_index_iscen
      call simulate(self%network)
      call finalbal()
      call writeaa()
      call pestw()
      if (control_data%scenario > loop_index_iscen) call rewind_init()
    end do
    indices_data%iscen = loop_index_iscen
  end subroutine run_scenarios

  subroutine finish()
    ! Local variables
    integer(int64) :: loop_index_i
    do loop_index_i = 101, 109
      indices_data%i = loop_index_i
      close (loop_index_i)
    end do
    indices_data%i = loop_index_i
    close (124)
    write (*, '(/,a)') ' Execution successfully completed '

    indices_data%iscen = 1
    open (9999, file='fin.fin')
    write (9999, *) 'Execution successful'
    close (9999)
  end subroutine finish
end module swat_model
