program main
  use, intrinsic :: iso_fortran_env, only: error_unit, int32, int64
  use swat_model, only: watershed_model
  implicit none

  type(watershed_model) :: model
  character(len=:), allocatable :: option
  integer(int32) :: argument, length
  do argument = 1, command_argument_count()
    call get_command_argument(argument, length=length)
    allocate (character(len=length) :: option)
    call get_command_argument(argument, option)
    select case (option)
    case ('--help', '-h')
      write (*, '(a)') 'Usage: swat'
      write (*, '(a)') 'Run from the directory containing file.cio.'
      stop
    case default
      write (error_unit, '(a)') 'Unknown SWAT option: ' // option
      write (error_unit, '(a)') 'Use --help for the available options.'
      stop 2
    end select
    deallocate (option)
  end do

  call model%run(.true.)
  stop
end program main
