module swat_caps_kernel
use, intrinsic :: iso_fortran_env, only: int64
  implicit none
  private
  public :: caps
contains

  subroutine caps(file_name)

    !> @brief This subroutine reads the input and output names given in file.cio
    !!
    !! @details
    !! And converts all capital letters to lowercase letters.
    !! file_name |NA |dummy argument, file name character string
    !! ii |none |counter in loop
    !! j |none |counter in loop
    !! low_case |NA |string containing all the lowercase letters
    !! temp_name |NA |string with all capitals switched to lowercase
    !! up_case |NA |string containing all the uppercase letters
    !! @par Called routines
    !! - Intrinsic: Len, Index, AdjustL
    !!

    intrinsic len, index, adjustl

    ! In out variables
    character (len=*), intent(inout) :: file_name

    ! Local variables
    character (len=len(file_name)) :: temp_name
    character (len=26) :: low_case = "abcdefghijklmnopqrstuvwxyz", &
      up_case = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    integer(int64) :: ii, j

    temp_name = ""
    j = 0

    temp_name = file_name

    do ii = 1, len(file_name)
      j = index (up_case, file_name(ii:ii))
      if (j /= 0) temp_name(ii:ii) = low_case(j:j)
    end do

    temp_name = adjustl (temp_name)  ! Moves leading blanks to right end

    file_name = temp_name

    return
  end subroutine caps
end module swat_caps_kernel
