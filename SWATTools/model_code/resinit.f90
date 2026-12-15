module swat_resinit_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use parm, only: control_data, hydrology_data, nitrogen_data, pesticide_data, phosphorus_data, &
    & sediment_data, topology_data, water_flux_data, water_quality_data, weather_data
  implicit none
  private
  public :: resinit
contains

  subroutine resinit

    !> @brief This subroutine initializes variables for the daily simulation of the Channel routing command loop
    !!
    !! @param[in] topology_data%ihout
    !!     outflow hydrograph storage location number
    !! @param[in] topology_data%inum1
    !!     reservoir number
    !! @param[in] topology_data%inum2
    !!     inflow hydrograph storage location number
    !! @param[in] topology_data%mvaro
    !!     max number of variables routed through the reach
    !! @param[in] topology_data%res_sub(:)
    !!     number of subbasin reservoir is in
    !! @param[in] weather_data%sub_pet(:)
    !!     potential evapotranspiration for day in subbasin (units: mm H2O)
    !! @param[in] hydrology_data%varoute(2,:)
    !!     water (units: m^3 H2O)
    !! @param[in] hydrology_data%varoute(3,:)
    !!     sediment or suspended solid load (units: metric tons)
    !! @param[in] hydrology_data%varoute(11,:)
    !!     pesticide in solution (units: mg pst)
    !! @param[in] hydrology_data%varoute(12,:)
    !!     pesticide sorbed to sediment (units: mg pst)
    !! @param[out] pesticide_data%bury
    !!     loss of pesticide from active sediment layer by burial (units: mg pst)
    !! @param[out] pesticide_data%difus
    !!     diffusion of pesticide from sediment to lake water (units: mg pst)
    !! @param[out] water_flux_data%pet_day
    !!     potential evapotranspiration on day (units: mm H2O)
    !! @param[out] pesticide_data%reactb
    !!     amount of pesticide in sediment that is lost through reactions (units: mg pst)
    !! @param[out] pesticide_data%reactw
    !!     amount of pesticide in lake water lost through reactions (units: mg pst)
    !! @param[out] water_quality_data%reschlao
    !!     chlorophyll-a leaving reservoir on day (units: kg chl-a)
    !! @param[out] water_flux_data%resev
    !!     evaporation from reservoir on day (units: m^3 H2O)
    !! @param[out] water_flux_data%resflwi
    !!     water entering reservoir on day (units: m^3 H2O)
    !! @param[out] water_flux_data%resflwo
    !!     water leaving reservoir on day (units: m^3 H2O)
    !! @param[out] nitrogen_data%resnh3o
    !!     ammonia leaving reservoir on day (units: kg N)
    !! @param[out] nitrogen_data%resno2o
    !!     nitrite leaving reservoir on day (units: kg N)
    !! @param[out] nitrogen_data%resno3o
    !!     nitrate leaving reservoir on day (units: kg N)
    !! @param[out] nitrogen_data%resorgno
    !!     organic N leaving reservoir on day (units: kg N)
    !! @param[out] phosphorus_data%resorgpo
    !!     orgainc P leaving reservoir on day (units: kg P)
    !! @param[out] water_flux_data%respcp
    !!     precipitation on reservoir for day (units: m^3 H2O)
    !! @param[out] pesticide_data%respesti
    !!     pesticide entering reservoir on day (units: mg pst)
    !! @param[out] hydrology_data%ressa
    !!     surface area of reservoir on day (units: ha)
    !! @param[out] sediment_data%ressedc
    !!     net change in sediment in reservoir during day (units: metric tons)
    !! @param[out] sediment_data%ressedi
    !!     sediment entering reservoir during time step (units: metric tons)
    !! @param[out] sediment_data%ressedo
    !!     sediment leaving reservoir during time step (units: metric tons)
    !! @param[out] water_flux_data%ressep
    !!     seepage from reservoir on day (units: m^3 H2O)
    !! @param[out] phosphorus_data%ressolpo
    !!     soluble P leaving reservoir on day (units: kg P)
    !! @param[out] pesticide_data%resuspst
    !!     amount of pesticide moving from sediment to lake water due to resuspension (units: mg
    !!     pst)
    !! @param[out] pesticide_data%setlpst
    !!     amount of pesticide moving from water to sediment due to settling (units: mg pst)
    !! @param[out] pesticide_data%solpesti
    !!     soluble pesticide entering reservoir (units: mg pst)
    !! @param[out] pesticide_data%solpesto
    !!     soluble pesticide in outflow on day (units: mg pst)
    !! @param[out] pesticide_data%sorpesti
    !!     sorbed pesticide entering reservoir (units: mg pst)
    !! @param[out] pesticide_data%sorpesto
    !!     sorbed pesticide in outflow on day (units: mg pst)
    !! @param[out] hydrology_data%varoute(:,:)
    !!     routing storage array (units: varies)
    !! @param[out] pesticide_data%volatpst
    !!     amount of pesticide lost from lake water by volatilization (units: mg pst)
    !! @par Local definitions
    !! - ii: counter
    !! - jres: reservoir number
    !!


    ! Local variables
    integer(int64) :: ii, jres

    jres = topology_data%inum1

    ! Add transfer amounts
    do ii = 2, topology_data%mvaro
      hydrology_data%varoute(ii, topology_data%inum2) = hydrology_data%varoute(ii, topology_data%inum2) + hydrology_data%vartran(ii, jres)
      hydrology_data%vartran(ii, jres) = 0.
    end do

    ! Zero flow out variables
    hydrology_data%varoute(1:topology_data%mvaro, topology_data%ihout) = 0.

    ! Initialize daily variables
    pesticide_data%bury = 0.
    pesticide_data%difus = 0.
    water_flux_data%pet_day = 0.
    water_flux_data%pet_day = weather_data%sub_pet(topology_data%res_sub(jres))
    pesticide_data%reactb = 0.
    pesticide_data%reactw = 0.
    water_quality_data%reschlao = 0.
    water_flux_data%resev = 0.
    water_flux_data%resflwi = 0.
    if (control_data%ievent == 0) then  ! Urban modeling by J.Jeong
      water_flux_data%resflwi = hydrology_data%varoute(2, topology_data%inum2)
    else
      water_flux_data%resflwi = hydrology_data%hhvaroute(2, topology_data%inum2, 1)
    end if
    ! Water_flux_data%resflwi = varoute(2,inum2)
    water_flux_data%resflwo = 0.
    water_flux_data%respcp = 0.
    nitrogen_data%resnh3o = 0.
    nitrogen_data%resno2o = 0.
    nitrogen_data%resno3o = 0.
    nitrogen_data%resorgno = 0.
    phosphorus_data%resorgpo = 0.
    pesticide_data%respesti = 0.
    hydrology_data%ressa = 0.
    sediment_data%ressedc = 0.
    sediment_data%ressedi = 0.
    if (hydrology_data%varoute(3, topology_data%inum2) < 1.e-6) hydrology_data%varoute(3, topology_data%inum2) = 0.0
    sediment_data%ressedi = hydrology_data%varoute(3, topology_data%inum2)
    sediment_data%ressani = hydrology_data%varoute(23, topology_data%inum2)
    sediment_data%ressili = hydrology_data%varoute(24, topology_data%inum2)
    sediment_data%resclai = hydrology_data%varoute(25, topology_data%inum2)
    sediment_data%ressagi = hydrology_data%varoute(26, topology_data%inum2)
    sediment_data%reslagi = hydrology_data%varoute(27, topology_data%inum2)
    sediment_data%resgrai = hydrology_data%varoute(28, topology_data%inum2)

    if (hydrology_data%varoute(3, topology_data%inum2) < 1.e-6) hydrology_data%varoute(3, topology_data%inum2) = 0.0
    if (control_data%ievent == 0) then  ! Urban modeling by J.Jeong
      sediment_data%ressedi = hydrology_data%varoute(3, topology_data%inum2)
    else
      sediment_data%ressedi = hydrology_data%hhvaroute(3, topology_data%inum2, 1)
    end if
    sediment_data%ressedo = 0.

    sediment_data%ressano = 0.
    sediment_data%ressilo = 0.
    sediment_data%resclao = 0.
    sediment_data%ressago = 0.
    sediment_data%reslago = 0.
    sediment_data%resgrao = 0.

    water_flux_data%ressep = 0.
    phosphorus_data%ressolpo = 0.
    pesticide_data%resuspst = 0.
    pesticide_data%setlpst = 0.
    pesticide_data%solpesti = 0.
    pesticide_data%solpesti = hydrology_data%varoute(11, topology_data%inum2)
    pesticide_data%solpesto = 0.
    pesticide_data%sorpesti = 0.
    pesticide_data%sorpesti = hydrology_data%varoute(12, topology_data%inum2)
    pesticide_data%sorpesto = 0.
    pesticide_data%volatpst = 0.

    return
  end subroutine resinit
end module swat_resinit_kernel
