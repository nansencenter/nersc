module nersc_model_library

   use fabm_types, only: type_base_model_factory,type_base_model

   implicit none

   private

   type,extends(type_base_model_factory) :: type_factory
      contains
      procedure :: create
   end type

   type (type_factory),save,target,public :: nersc_model_factory

contains

   subroutine create(self,name,model)

      use fabm_nersc_ecosmo_operational
      use fabm_nersc_ecosmo
      use fabm_nersc_ecosmo_gmd_2023_25
      use dvm_conservative_migrator
      use dvm_get_dependencies
      use dvm_upper_lower_boundaries_operational
      use dvm_weight_distribution
      use dvm_move
      use dvm_swim
      use fabm_nersc_icealgae_G
      use nersc_light
      use nersc_ice_wind
      ! Add modular model components here
      use ecosmo_shared
      use ecosmo_nutrient
      use ecosmo_oxygen
      use ecosmo_organic_matter
      use ecosmo_opal
      use ecosmo_phy
      use ecosmo_zooplankton
      use ecosmo_caco3
      use ecosmo_sediment
      ! ADD OTHER MODELS (e.g. development versions) HERE

      class (type_factory),intent(in) :: self
      character(*),        intent(in) :: name
      class (type_base_model),pointer :: model

      select case (name)
         case ('ecosmo_operational');       allocate(type_nersc_ecosmo_operational::model)
         case ('ecosmo');       allocate(type_nersc_ecosmo::model)
         case ('ecosmo_gmd_2023_25');       allocate(type_nersc_ecosmo_gmd_2023_25::model)
         case ('dvm_conservative_migrator'); allocate(type_conservative_migrator::model)
         case ('dvm_get_dependencies'); allocate(type_get_dependencies::model)
         case ('dvm_upper_lower_boundaries_operational'); allocate(type_upper_lower_boundaries_operational::model)
         case ('dvm_weight_distribution'); allocate(type_weight_distribution::model)
         case ('dvm_move'); allocate(type_move::model)
         case ('dvm_swim'); allocate(type_swim::model)
         case ('icealgae_G'); allocate(type_nersc_icealgae_G::model)
         case ('light'); allocate(type_nersc_light::model)
         case ('ice_wind'); allocate(type_nersc_ice_wind::model)
         ! Add modular model components here
         case ('ecosmo_shared');     allocate(type_ecosmo_shared::model)
         case ('ecosmo_nutrient');     allocate(type_ecosmo_nutrient::model)
         case ('ecosmo_oxygen');     allocate(type_ecosmo_oxygen::model)
         case ('ecosmo_organic_matter');     allocate(type_ecosmo_organic_matter::model)
         case ('ecosmo_opal');     allocate(type_ecosmo_opal::model)
         case ('ecosmo_phy');     allocate(type_ecosmo_phy::model)
         case ('ecosmo_zooplankton');     allocate(type_ecosmo_zooplankton::model)
         case ('ecosmo_caco3');     allocate(type_ecosmo_caco3::model)
         case ('ecosmo_sediment');     allocate(type_ecosmo_sediment::model)
         ! Add new models here
      end select

   end subroutine



end module
