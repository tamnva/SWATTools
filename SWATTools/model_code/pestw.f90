module swat_pestw_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: control_data, indices_data, pesticide_data, soil_data, topology_data
  implicit none
  private
  public :: pestw
contains

  subroutine pestw

    !> @brief This suroutine writes summary information on pesticide fate in watershed
    !!
    !! @param[in] topology_data%hru_dafr(:)
    !!     fraction of watershed area in HRU
    !! @param[in] control_data%isproj
    !!     special project code: 1 test rewind (run simulation twice)
    !! @param[in] topology_data%nhru
    !!     number of HRUs in watershed
    !! @param[in] topology_data%npmx
    !!     number of different pesticides used in the simulation
    !! @param[in] topology_data%npno(:)
    !!     array of unique pesticides used in watershed
    !! @param[in] pesticide_data%plt_pst(:,:)
    !!     pesticide on plant foliage (units: kg/ha)
    !! @param[in] soil_data%sol_nly(:)
    !!     number of layers in soil profile
    !! @param[in] pesticide_data%sol_pst(:,:,:)
    !!     pesticide in soil layer (units: kg/ha)
    !! @param[in] pesticide_data%wpstaao(:,1)
    !!     amount of pesticide type in surface runoff contribution to stream in watershed (in
    !!     solution) - average annual (units: mg pst/ha)
    !! @param[in] pesticide_data%wpstaao(:,2)
    !!     amount of pesticide type in surface runoff contribution to stream in watershed (sorbed to
    !!     sediment) -average annual (units: mg pst/ha)
    !! @param[in,out] pesticide_data%wpstaao(:,3)
    !!     amount of pesticide type leached from soil profile in watershed - average annual (units:
    !!     kg pst/ha)
    !! @param[in,out] pesticide_data%wpstaao(:,4)
    !!     amount of pesticide type in lateral flow contribution to stream in watershed average
    !!     annual (units: kg pst/ha)
    !! @param[in,out] pesticide_data%wshd_pstap(:)
    !!     average annual amount of pesticide type applied in watershed during simulation (units: kg
    !!     pst/ha)
    !! @param[in,out] pesticide_data%wshd_pstdg(:)
    !!     average annual amount of pesticide lost through degradation in watershed (units: kg
    !!     pst/ha)
    !! @par Local definitions
    !! - j: counter (HRU number)
    !! - k: counter
    !! - kk: pesticide identification number from database
    !! - l: counter (soil layer)
    !! - pfp: pesticide on plants at end of simulation (units: mg/ha)
    !! - pfg: pesticide in soil at end of simulation (units: mg/ha)
    !! @par Called routines
    !! - Intrinsic: Maxval
    !!


    ! Local variables
    integer(int64) :: k, kk, j, l
    real(real64) :: pfp, pfg

    do k = 1, topology_data%npmx
      kk = 0
      kk = topology_data%npno(k)

      ! Change units from kg/ha to mg/ha
      pesticide_data%wpstaao(k, 3) = pesticide_data%wpstaao(k, 3) * 1.e6
      pesticide_data%wpstaao(k, 4) = pesticide_data%wpstaao(k, 4) * 1.e6
      pesticide_data%wshd_pstap(k) = pesticide_data%wshd_pstap(k) * 1.e6
      pesticide_data%wshd_pstdg(k) = pesticide_data%wshd_pstdg(k) * 1.e6

      if (indices_data%iscen == 1) then
        write (26, 5000) kk, pesticide_data%pname(kk), pesticide_data%wshd_pstap(k), pesticide_data%wshd_pstdg(k), &
          pesticide_data%wpstaao(k, 1), pesticide_data%wpstaao(k, 2), pesticide_data%wpstaao(k, 3), pesticide_data%wpstaao(k, 4)
      else if (control_data%isproj == 1) then
        write (19, 5000) kk, pesticide_data%pname(kk), pesticide_data%wshd_pstap(k), pesticide_data%wshd_pstdg(k), &
          pesticide_data%wpstaao(k, 1), pesticide_data%wpstaao(k, 2), pesticide_data%wpstaao(k, 3), pesticide_data%wpstaao(k, 4)
      end if

      ! Calculate pesticide levels on plants/in soil at end of simulation
      pfp = 0.
      pfg = 0.
      do j = 1, topology_data%nhru
        if (pesticide_data%hrupest(j) == 1) then
          pfp = pfp + pesticide_data%plt_pst(k, j) * topology_data%hru_dafr(j)
          do l = 1, soil_data%sol_nly(j)
            pfg = pfg + pesticide_data%sol_pst(k, j, l) * topology_data%hru_dafr(j)
          end do
        end if
      end do
      ! Change units from kg/ha to mg/ha
      pfp = pfp * 1.e6
      pfg = pfg * 1.e6
      if (indices_data%iscen == 1) then
        write (26, 5100) pfp, pfg
      else if (control_data%isproj == 1) then
        write (19, 5100) pfp, pfg
      end if
    end do

    return
    5000 format (/,'AVERAGE ANNUAL PESTICIDE SUMMARY DATA, PESTICIDE #', i3, &
      ': ', a16, /, t20,'APPLIED = ', f15.4,' mg/ha', /, t20,'DECAYED = ', &
      f15.4,' mg/ha', /, t20, &
      'IN SURFACE RUNOFF ENTERING STREAM (DISSOLVED) = ', f15.4, &
      ' mg/ha', /, t20,'IN SURFACE RUNOFF ENTERING STREAM (SORBED) = ' &
      , f15.4,' mg/ha', /, t20, 'LEACHED OUT OF SOIL PROFILE = ', f15.4, &
      ' mg/ha', /, t20,'IN LATERAL FLOW ENTERING STREAM = ', f15.4, &
      ' mg/ha')
    5100 format (/, t20,'FINAL AMOUNT OF PESTICIDE ON PLANT = ', f15.4, &
      ' mg/ha', /, t20,'FINAL AMOUNT OF PESTICIDE IN GROUND = ', f15.4, &
      ' mg/ha')
    5200 format (//,'PESTICIDE RISK BY ROUTING REACH', /,'REACH', t12, &
      '4 DAY', t30,'21 DAY', t49,'60 DAY', t69,'90 DAY', /, t6, &
      'DAY YEAR CON(PPB)', t24,'DAY YEAR CON(PPB)', t42, &
      'DAY YEAR CON(PPB)', t60,'DAY YEAR CON(PPB)', t80,'% FLOW')
    5300 format (i4, 4(2i4, e10.3), f8.2)
  end subroutine pestw
end module swat_pestw_kernel
