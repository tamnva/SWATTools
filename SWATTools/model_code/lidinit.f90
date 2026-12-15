module swat_lidinit_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: conservation_data, control_data, indices_data, input_data, soil_data, &
    & topology_data
  implicit none
  private
  public :: lidinit
contains

  subroutine lidinit

    !> @brief This subroutine sets default values for LID parameters
    !!
    !! @param[in] indices_data%i
    !!     subbasin number
    !! @param[in] topology_data%msub
    !!     the number of subbasins
    !! @param[in] topology_data%mudb
    !!     the number of urban land uses
    !! @param[out] conservation_data%gr_farea
    !!     fractional area of a green roof to the HRU
    !! @param[out] gr_sol_k
    !!     saturated hydraulic conductivity of the amended soil layer (units: mm/hr)
    !! @param[out] gr_sol_por
    !!     total porosity of the amended soil layer expressed as a fraction of the total volume
    !! @param[out] gr_sol_fc
    !!     amount of water held in the amended soil profile at the field capacity (units: mm/mm H2O)
    !! @param[out] gr_sol_wp
    !!     amount of water held in the amended soil profile at the wilting point (units: mm/mm H2O)
    !! @param[out] gr_sol_sw(:)
    !!     amount of water stored in the amended soil profile (units: mm/mm H2O)
    !! @param[out] gr_sol_sw_last
    !!     soil water content of the amended soil layer at the last time step in a day (units: mm/mm
    !!     H2O)
    !! @param[out] vgcl
    !!     van Genuchten equation's coefficient, l
    !! @param[out] vgcm
    !!     van Genuchten equation's coefficient, m
    !! @par Local definitions
    !! - kk: end of file flag
    !!
    implicit none

    ! Local variables
    integer(int64) :: loop_index_ihru
    integer(int64) :: kk

    ! Common Variables
    ! Van Genuchten equation's coefficients
    conservation_data%lid_vgcl = 0.50
    conservation_data%lid_vgcm = 0.50

    conservation_data%lid_qsurf = 0.
    conservation_data%lid_qsurf_total = 0.
    conservation_data%lid_farea_sum = 0.
    conservation_data%lid_cuminf_last = 0.
    conservation_data%lid_sw_last = 0.00
    conservation_data%interval_last = 0.
    conservation_data%lid_f_last = 0.
    conservation_data%lid_cumr_last = 0.
    conservation_data%lid_str_last = 0.
    conservation_data%lid_cumqperc_last = 0.
    conservation_data%lid_cumirr_last = 0.
    conservation_data%lid_sw_add = 0.
    conservation_data%lid_str_curday = 0.
    conservation_data%lid_excum_last = 0.

    ! Green Roof
    do kk = 1, conservation_data%nlid(indices_data%i)
      if (conservation_data%gr_onoff(indices_data%i, kk)==1) then
        if (conservation_data%gr_imo(indices_data%i, kk)<=0)         conservation_data%gr_imo(indices_data%i, kk) = 1
        if (conservation_data%gr_iyr(indices_data%i, kk)<=1000)      conservation_data%gr_iyr(indices_data%i, kk) = control_data%iyr
        if (conservation_data%gr_farea(indices_data%i, kk)<=0)       conservation_data%gr_farea(indices_data%i, kk) = 0.1

        ! Take the chracteristics of the native HRU soil
        if (conservation_data%gr_solop(indices_data%i, kk)==0) then
          do loop_index_ihru=1, topology_data%mhru
            indices_data%ihru = loop_index_ihru
            if (topology_data%hru_sub(loop_index_ihru)==indices_data%i.and.conservation_data%urblu(loop_index_ihru)>0) then
              if (conservation_data%lid_lunam(indices_data%i, kk)==input_data%urbname(conservation_data%urblu(loop_index_ihru))) then
                conservation_data%gr_fc(indices_data%i, kk) = soil_data%sol_fc(1, loop_index_ihru)/10.  ! Mm/mm
                conservation_data%gr_wp(indices_data%i, kk) = soil_data%sol_wp(1, loop_index_ihru)/10.  ! Mm/mm
                conservation_data%gr_ksat(indices_data%i, kk) = soil_data%sol_k(1, loop_index_ihru)  ! Mm/hr
                conservation_data%gr_por(indices_data%i, kk) = soil_data%sol_por(1, loop_index_ihru)  ! Mm/mm
              end if
            end if
          end do
          indices_data%ihru = loop_index_ihru
        end if
        if (conservation_data%gr_fc(indices_data%i, kk)<=0)         conservation_data%gr_fc(indices_data%i, kk) = 0.40
        if (conservation_data%gr_wp(indices_data%i, kk)<=0)         conservation_data%gr_wp(indices_data%i, kk) = 0.15
        if (conservation_data%gr_ksat(indices_data%i, kk)<=0)       conservation_data%gr_ksat(indices_data%i, kk) = 7.5
        if (conservation_data%gr_por(indices_data%i, kk)<=0)        conservation_data%gr_por(indices_data%i, kk) = 0.50
        if (conservation_data%gr_hydeff(indices_data%i, kk)<=0)     conservation_data%gr_hydeff(indices_data%i, kk) = 0.70
        if (conservation_data%gr_soldpt(indices_data%i, kk)<=0)     conservation_data%gr_soldpt(indices_data%i, kk) = 0.25
        if (conservation_data%gr_etcoef(indices_data%i, kk)<=0)     conservation_data%gr_etcoef(indices_data%i, kk) = 0.6

      end if
    end do

    ! Rain Garden
    do kk = 1, conservation_data%nlid(indices_data%i)
      if (conservation_data%rg_onoff(indices_data%i, kk)==1) then
        if (conservation_data%rg_imo(indices_data%i, kk)<=0)          conservation_data%rg_imo(indices_data%i, kk) = 1
        if (conservation_data%rg_iyr(indices_data%i, kk)<=1000)       conservation_data%rg_iyr(indices_data%i, kk) = control_data%iyr
        if (conservation_data%rg_farea(indices_data%i, kk) <=0)       conservation_data%rg_farea(indices_data%i, kk) = 0.1

        ! Take the chracteristics of the native HRU soil
        if (conservation_data%rg_solop(indices_data%i, kk)==0) then
          do loop_index_ihru=1, topology_data%mhru
            indices_data%ihru = loop_index_ihru
            if (topology_data%hru_sub(loop_index_ihru)==indices_data%i.and.conservation_data%urblu(loop_index_ihru)>0) then
              if (conservation_data%lid_lunam(indices_data%i, kk)==input_data%urbname(conservation_data%urblu(loop_index_ihru))) then
                conservation_data%rg_fc(indices_data%i, kk) = soil_data%sol_fc(1, loop_index_ihru)/10.  ! Mm/mm
                conservation_data%rg_wp(indices_data%i, kk) = soil_data%sol_wp(1, loop_index_ihru)/10.  ! Mm/mm
                conservation_data%rg_ksat(indices_data%i, kk) = soil_data%sol_k(1, loop_index_ihru)  ! Mm/hr
                conservation_data%rg_por(indices_data%i, kk) = soil_data%sol_por(1, loop_index_ihru)  ! Mm/mm
                exit
              end if
            end if
          end do
          indices_data%ihru = loop_index_ihru
        end if
        if (conservation_data%rg_fc(indices_data%i, kk)<=0)         conservation_data%rg_fc(indices_data%i, kk) = 0.40
        if (conservation_data%rg_wp(indices_data%i, kk)<=0)         conservation_data%rg_wp(indices_data%i, kk) = 0.15
        if (conservation_data%rg_ksat(indices_data%i, kk)<=0)       conservation_data%rg_ksat(indices_data%i, kk) = 7.5
        if (conservation_data%rg_por(indices_data%i, kk)<=0)        conservation_data%rg_por(indices_data%i, kk) = 0.50
        if (conservation_data%rg_hydeff(indices_data%i, kk)<=0)     conservation_data%rg_hydeff(indices_data%i, kk) = 0.10
        if (conservation_data%rg_soldpt(indices_data%i, kk) <=0)    conservation_data%rg_soldpt(indices_data%i, kk) = 0.25
        if (conservation_data%rg_etcoef(indices_data%i, kk)<=0)       conservation_data%rg_etcoef(indices_data%i, kk) = 0.6
        if (conservation_data%rg_vol(indices_data%i, kk)<=0)       conservation_data%rg_vol(indices_data%i, kk) = conservation_data%rg_farea(indices_data%i, kk) &
          * 0.5  ! Assuming the depth of 0.5 m
        if (conservation_data%rg_sarea(indices_data%i, kk)<=0)      conservation_data%rg_sarea(indices_data%i, kk) = 0.1
        if (conservation_data%rg_sth(indices_data%i, kk)<=0)        conservation_data%rg_sth(indices_data%i, kk) = 0.1
        if (conservation_data%rg_sdia(indices_data%i, kk)<=0)       conservation_data%rg_sdia(indices_data%i, kk) = 0.1
        if (conservation_data%rg_bdia(indices_data%i, kk)<=0)       conservation_data%rg_bdia(indices_data%i, kk) = 0.1
        if (conservation_data%rg_sts(indices_data%i, kk)<=0)        conservation_data%rg_sts(indices_data%i, kk) = 0.1
        if (conservation_data%rg_orifice(indices_data%i, kk)==1) then
          if (conservation_data%rg_oheight(indices_data%i, kk)<=0)    conservation_data%rg_oheight(indices_data%i, kk) = 0.05
          if (conservation_data%rg_odia(indices_data%i, kk)<=0)       conservation_data%rg_odia(indices_data%i, kk) = 0.05
        end if
      end if
    end do

    ! CiStern
    do kk = 1, conservation_data%nlid(indices_data%i)
      if (conservation_data%cs_onoff(indices_data%i, kk)==1) then
        if (conservation_data%cs_imo(indices_data%i, kk)<=0)          conservation_data%cs_imo(indices_data%i, kk) = 1
        if (conservation_data%cs_iyr(indices_data%i, kk)<=1000)       conservation_data%cs_iyr(indices_data%i, kk) = control_data%iyr
        if (conservation_data%cs_farea(indices_data%i, kk) <=0)       conservation_data%cs_farea(indices_data%i, kk) = 0.1
        do loop_index_ihru=1, topology_data%mhru
          indices_data%ihru = loop_index_ihru
          if (topology_data%hru_sub(loop_index_ihru)==indices_data%i.and.conservation_data%urblu(loop_index_ihru)>0) then
            if (conservation_data%lid_lunam(indices_data%i, kk)==input_data%urbname(conservation_data%urblu(loop_index_ihru))) then
              if (conservation_data%cs_vol(indices_data%i, kk) <= 0) then
                conservation_data%cs_vol(indices_data%i, kk) = (conservation_data%cs_rdepth(indices_data%i, kk) / 1000.) * &
                  (conservation_data%cs_farea(indices_data%i, kk) * conservation_data%fcimp(conservation_data%urblu(loop_index_ihru)) * topology_data%hru_ha(loop_index_ihru) * 10000.)
              end if
            end if
          end if
        end do
        indices_data%ihru = loop_index_ihru
      end if
    end do

    ! Poropus paVement
    do kk = 1, conservation_data%nlid(indices_data%i)
      conservation_data%pv_soldpt(indices_data%i, kk) = 0.25
      if (conservation_data%pv_onoff(indices_data%i, kk)==1) then
        if (conservation_data%pv_imo(indices_data%i, kk)<=0)          conservation_data%pv_imo(indices_data%i, kk) = 1
        if (conservation_data%pv_iyr(indices_data%i, kk)<=1000)       conservation_data%pv_iyr(indices_data%i, kk) = control_data%iyr
        if (conservation_data%pv_grvdep(indices_data%i, kk)<=0)       conservation_data%pv_grvdep(indices_data%i, kk) = 130
        if (conservation_data%pv_grvpor(indices_data%i, kk)<=0)       conservation_data%pv_grvpor(indices_data%i, kk) = 0.35
        if (conservation_data%pv_farea(indices_data%i, kk) <=0)       conservation_data%pv_farea(indices_data%i, kk) = 0.1
        if (conservation_data%pv_drcoef(indices_data%i, kk) <=0)      conservation_data%pv_drcoef(indices_data%i, kk) = 0.6
        if (conservation_data%pv_solop(indices_data%i, kk)==0) then

          ! Take the chracteristics of the native HRU soil
          if (conservation_data%pv_solop(indices_data%i, kk)==0) then
            do loop_index_ihru=1, topology_data%mhru
              indices_data%ihru = loop_index_ihru
              if (topology_data%hru_sub(loop_index_ihru)==indices_data%i.and.conservation_data%urblu(loop_index_ihru)>0) then
                if (conservation_data%lid_lunam(indices_data%i, kk)==input_data%urbname(conservation_data%urblu(loop_index_ihru))) then
                  conservation_data%pv_fc(indices_data%i, kk) = soil_data%sol_fc(1, loop_index_ihru)/10.  ! Mm/mm
                  conservation_data%pv_wp(indices_data%i, kk) = soil_data%sol_wp(1, loop_index_ihru)/10.  ! Mm/mm
                  conservation_data%pv_ksat(indices_data%i, kk) = soil_data%sol_k(1, loop_index_ihru)  ! Mm/hr
                  conservation_data%pv_por(indices_data%i, kk) = soil_data%sol_por(1, loop_index_ihru)  ! Mm/mm
                  exit
                end if
              end if
            end do
            indices_data%ihru = loop_index_ihru
          end if
          if (conservation_data%pv_fc(indices_data%i, kk)<=0)         conservation_data%pv_fc(indices_data%i, kk) = 0.40
          if (conservation_data%pv_wp(indices_data%i, kk)<=0)         conservation_data%pv_wp(indices_data%i, kk) = 0.15
          if (conservation_data%pv_ksat(indices_data%i, kk)<=0)       conservation_data%pv_ksat(indices_data%i, kk) = 7.5
          if (conservation_data%pv_por(indices_data%i, kk)<=0)        conservation_data%pv_por(indices_data%i, kk) = 0.50
          if (conservation_data%pv_hydeff(indices_data%i, kk)<=0)     conservation_data%pv_hydeff(indices_data%i, kk) = 0.10
        end if
      end if
    end do

    ! Combine indices for the lids
    do kk = 1, conservation_data%nlid(indices_data%i)
      if (conservation_data%gr_onoff(indices_data%i, kk)==1 .or. conservation_data%rg_onoff(indices_data%i, kk)==1 .or. &
        conservation_data%cs_onoff(indices_data%i, kk)==1 .or. conservation_data%pv_onoff(indices_data%i, kk)==1) then
        conservation_data%lid_onoff(indices_data%i, kk)=1
      end if
    end do

  end subroutine lidinit
end module swat_lidinit_kernel
