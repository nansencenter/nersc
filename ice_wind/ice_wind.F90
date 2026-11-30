#include "fabm_driver.h"

! Lightweight helper model that computes an ice-corrected effective 10 m wind
! speed for quadratic air-sea gas transfer formulations that do not apply an
! explicit open-water fraction (1 - ice_area_fraction) scaling (e.g.,
! ersem/carbonate with iswASFLUX == 2 or 6).
!
! Output variable `effective_wind_speed` intentionally does NOT declare
! standard_variables%wind_speed (and uses a distinct name from the `wind_speed`
! dependency) so that only models explicitly coupled to it in fabm.yaml
! (e.g. `wind_speed: ice_wind/effective_wind_speed`) receive the scaled wind,
! while all other models continue receiving the host's physical wind.

module nersc_ice_wind

   use fabm_types

   implicit none

   private

   type, extends(type_base_model), public :: type_nersc_ice_wind
      type (type_surface_dependency_id)          :: id_wind
      type (type_surface_dependency_id)          :: id_icearea
      type (type_surface_diagnostic_variable_id) :: id_wind_eff
   contains
      procedure :: initialize
      procedure :: do_surface
   end type type_nersc_ice_wind

contains

   subroutine initialize(self, configunit)
      class (type_nersc_ice_wind), intent(inout), target :: self
      integer,                     intent(in)            :: configunit

      call self%register_dependency(self%id_wind,    standard_variables%wind_speed)
      call self%register_dependency(self%id_icearea, standard_variables%ice_area_fraction)

      ! Intentionally omit standard_variable and use a distinct name from the wind_speed dependency
      call self%register_diagnostic_variable(self%id_wind_eff, 'effective_wind_speed', 'm s-1', &
         'ice-corrected effective wind speed', source=source_do_surface)
   end subroutine initialize

   subroutine do_surface(self, _ARGUMENTS_DO_SURFACE_)
      class (type_nersc_ice_wind), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_SURFACE_

      real(rk) :: wnd, icearea, open_water, wnd_eff

      _SURFACE_LOOP_BEGIN_
         _GET_SURFACE_(self%id_wind, wnd)
         _GET_SURFACE_(self%id_icearea, icearea)

         open_water = max(0.0_rk, min(1.0_rk, 1.0_rk - icearea))
         wnd_eff = sqrt(open_water) * max(wnd, 0.0_rk)

         _SET_SURFACE_DIAGNOSTIC_(self%id_wind_eff, wnd_eff)
      _SURFACE_LOOP_END_
   end subroutine do_surface

end module nersc_ice_wind
