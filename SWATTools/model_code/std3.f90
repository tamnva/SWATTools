module swat_std3_kernel
  use parm, only: control_data, indices_data, output_data
  implicit none
  private
  public :: std3
contains

  subroutine std3

    !> @brief This subroutine writes the annual table header to the standard output
    !!
    !! @details
    !! File
    !! @param[in] indices_data%curyr
    !!     current year in simulation
    !! @param[in] control_data%isproj
    !!     special project code: 1 test rewind (run simulation twice)
    !! @param[in] output_data%prog
    !!     program name and version (units: NA)
    !! @param[in] output_data%title
    !!     title lines from file.cio (units: NA)
    !!


    ! Standard output file
    if (indices_data%iscen == 1) then
      write (26, 1000) output_data%prog
      write (26, 1100) output_data%title
      write (26, 1200) indices_data%curyr
      write (26, 1300)
    else if (control_data%isproj == 1) then
      write (19, 1000) output_data%prog
      write (19, 1100) output_data%title
      write (19, 1200) indices_data%curyr
      write (19, 1300)
    end if

    return
    1000 format ('1', /t5, a80, t105, 2(a2,'/'), a2, 5x, 2(i2,':'), i2)
    1100 format (/(t5, 20a4))
    1200 format ('Annual Summary for Watershed in year ', i4, &
      ' of simulation', /)
    1300 format ('UNIT', t41,'PERCO', t50,'TILE', t81,'WATER', t91,'SED', t99, &
      'NO3', t107,'NO3', t115,'NO3', t123,'NO3', t134,'N', t142,'P', t150,'P', &
      /,'TIME', t10,'PREC', t18,'SURQ', t26,'LATQ', t35,'GWQ', t42,'LATE', &
      t53,'Q', t59,'SW', t68,'ET', t75,'PET', t81,'YIELD', t89,'YIELD', t98, &
      'SURQ', t106,'LATQ', t114,'PERC', t122,'CROP', t128,'ORGANIC', t136, &
      'SOLUBLE', t144,'ORGANIC', t152,'TILENO3'/, t10,'(mm)', t18,'(mm)', &
      t26,'(mm)', t34,'(mm)', t42,'(mm)', t50,'(mm)', t58,'(mm)', t66,'(mm)', &
      t74,'(mm)', t82,'(mm)', t89,'(t/ha)', t97'------------------(kg nutri                                                            &
      &ent/ha)--------------------', t152,'(kg/ha)')
  end subroutine std3
end module swat_std3_kernel
