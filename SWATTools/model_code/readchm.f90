module swat_readchm_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: indices_data, nitrogen_data, pesticide_data, phosphorus_data, topology_data
  implicit none
  private
  public :: readchm
contains

  subroutine readchm

    !> @brief This subroutine reads data from the HRU/subbasin soil chemical input
    !!
    !! @details
    !! File (.chm). This file contains initial amounts of pesticides/nutrients
    !! In the first soil layer. (Specifics about the first soil layer are given
    !! In the .sol file.) All data in the .chm file is optional input.
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] topology_data%mlyr
    !!     maximum number of soil layers
    !! @param[in] pesticide_data%mpst
    !!     maximum number of pesticides used in watershed
    !! @param[in,out] pesticide_data%nope(:)
    !!     sequence number of pesticide in NPNO(:)
    !! @param[in,out] topology_data%npmx
    !!     number of different pesticides used in the simulation
    !! @param[in,out] topology_data%npno(:)
    !!     array of unique pesticides used in watershed
    !! @param[out] pesticide_data%hrupest(:)
    !!     pesticide use flag: 0: no pesticides used in HRU 1: pesticides used in HRU
    !! @param[out] pesticide_data%plt_pst(:,:)
    !!     pesticide on plant foliage (units: kg/ha)
    !! @param[out] pesticide_data%sol_pst(:,:,1)
    !!     pesticide concentration in soil (units: mg/kg)
    !! @param[out] pesticide_data%pst_enr(:,:)
    !!     pesticide enrichment ratio
    !! @param[out] nitrogen_data%sol_no3(:,:)
    !!     concentration of nitrate in soil layer (units: mg N/kg)
    !! @param[out] nitrogen_data%sol_orgn(1,:)
    !!     organic N concentration in top soil layer (units: mg N/kg soil)
    !! @param[out] phosphorus_data%sol_orgp(1,:)
    !!     organic P concentration in top soil layer (units: mg P/kg soil)
    !! @param[out] phosphorus_data%sol_solp(1,:)
    !!     soluble P concentration in top soil layer (units: mg P/kg soil)
    !! @par Local definitions
    !! - eof: end of file flag
    !! - j: counter
    !! - k: counter
    !! - newpest: new pesticide flag
    !! - pltpst: pesticide on plant foliage (units: kg/ha)
    !! - pstenr: pesticide enrichment ratio
    !! - pstnum: pesticide number
    !! - solpst: pesticide concentration in soil (units: mg/kg)
    !! - titldum: title line for .chm file (units: NA)
    !!


    ! Local variables
    character (len=80) :: titldum
    integer(int64) :: j, eof, k, newpest, pstnum
    real(real64) :: pltpst, solpst, pstenr

    eof = 0

    do
      read (106, 5000, iostat=eof) titldum
      if (eof < 0) exit
      read (106, 5000, iostat=eof) titldum
      if (eof < 0) exit
      read (106, 5000, iostat=eof) titldum
      if (eof < 0) exit
      read (106, 5100, iostat=eof) (nitrogen_data%sol_no3(j, indices_data%ihru), j = 1, topology_data%mlyr)
      if (eof < 0) exit
      read (106, 5100, iostat=eof) (nitrogen_data%sol_orgn(j, indices_data%ihru), j = 1, topology_data%mlyr)
      if (eof < 0) exit
      read (106, 5100, iostat=eof) (phosphorus_data%sol_solp(j, indices_data%ihru), j = 1, topology_data%mlyr)
      if (eof < 0) exit
      read (106, 5100, iostat=eof) (phosphorus_data%sol_orgp(j, indices_data%ihru), j = 1, topology_data%mlyr)
      if (eof < 0) exit
      read (106, 5100, iostat=eof) (phosphorus_data%pperco_sub(j, indices_data%ihru), j = 1, topology_data%mlyr)
      if (eof < 0) exit
      read (106, 5000, iostat=eof) titldum
      if (eof < 0) exit
      read (106, 5000, iostat=eof) titldum
      if (eof < 0) exit
      read (106, 5000, iostat=eof) titldum
      if (eof < 0) exit

      do j = 1, pesticide_data%mpst
        pstnum = 0
        pltpst = 0.
        solpst = 0.
        pstenr = 0.
        read (106, *, iostat=eof) pstnum, pltpst, solpst, pstenr
        if (pstnum > 0) then
          pesticide_data%hrupest(indices_data%ihru) = 1
          newpest = 0
          do k = 1, topology_data%npmx
            if (pstnum == topology_data%npno(k)) then
              newpest = 1
              exit
            end if
          end do
          if (newpest == 0) then
            topology_data%npno(topology_data%npmx) = pstnum
            pesticide_data%nope(pstnum) = topology_data%npmx
            topology_data%npmx = topology_data%npmx + 1
          end if

          k = 0
          k = pesticide_data%nope(pstnum)
          pesticide_data%plt_pst(k, indices_data%ihru) = pltpst
          pesticide_data%sol_pst(k, indices_data%ihru, 1) = solpst
          pesticide_data%pst_enr(k, indices_data%ihru) = pstenr
        end if

        if (eof < 0) exit
      end do
      exit

    end do

    close (106)

    do j = 1, topology_data%mlyr
      if (phosphorus_data%pperco_sub(j, indices_data%ihru) <= 1.e-6) phosphorus_data%pperco_sub(j, indices_data%ihru) = phosphorus_data%pperco_bsn
    end do

    return
    5000 format (a)
    5100 format (27x, 10f12.2)
  end subroutine readchm
end module swat_readchm_kernel
