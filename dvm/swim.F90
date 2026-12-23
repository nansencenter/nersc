#include "fabm_driver.h"

module dvm_swim

   use fabm_types

   implicit none

   private

   public :: type_swim

   ! ===========================================================================
   ! Velocity-based Diel Vertical Migration (registered as nersc/dvm_swim)
   !
   ! Purpose:
   !   Alternative to dvm_weight_distribution + dvm_move that expresses DVM as a
   !   physical vertical swimming velocity w_swim (m/s) through FABM's standard
   !   get_vertical_movement interface. The hydrodynamic host (e.g., HYCOM's
   !   characteristic semi-Lagrangian vertical-movement solver) then advects the
   !   target tracer conservatively without hardcoding tstep in fabm.yaml.
   !
   ! Ecological & numerical design:
   !   1. Optimal habitat zone [z_min_opt, z_max_opt]: defined by coupled
   !      present > 0.5 (from dvm_upper_lower_boundaries_operational).
   !   2. Partial migration (ratioMig in [0, 1]) on a single target tracer:
   !      Above z_min_opt, only the deeper ratioMig fraction of column biomass
   !      (where cumulative mass strictly below depth z is < ratioMig * m_total)
   !      swims downward at -w_transit. The upper (1 - ratioMig) resident
   !      fraction stays above z_min_opt and forages toward food-weighted layers.
   !   3. Anti-piling foraging inside both the optimal zone and upper resident
   !      zone: instead of w = 0 across the optimal band (which piles incoming
   !      swimmers at the band edge) or a hard single-layer stop (which spikes
   !      thin layers), a random target depth (z_rand_opt / z_rand_res) is drawn
   !      each step via 1-pass weighted reservoir sampling, and organisms move
   !      toward it with a smooth tanh velocity ramp of half-width l_ramp.
   !   4. Efficiency & host independence: strictly 2 vertical loops per column,
   !      zero dynamic allocations, and automatic detection of vertical loop
   !      direction (works in both top-to-bottom HYCOM and bottom-to-top GOTM).
   !
   ! FABM vertical velocity sign convention:
   !   w_swim > 0  =>  swimming UPWARD   (toward sea surface, smaller depth)
   !   w_swim < 0  =>  swimming DOWNWARD (toward seabed, larger depth)
   !   w_swim = 0  =>  stationary
   ! ===========================================================================
   type, extends(type_base_model) :: type_swim
      ! Coupled inputs from BGC, DVM boundary/food modules, and physical host
      type (type_state_variable_id)      :: id_target     ! moving tracer (e.g. ECO/mesozoo)
      type (type_dependency_id)          :: id_present    ! 1 inside optimal light/O2 zone, 0 outside
      type (type_dependency_id)          :: id_food       ! normalized prey availability (mgC/m3)
      type (type_dependency_id)          :: id_depth      ! cell center depth below surface (m, >0 downward)
      type (type_dependency_id)          :: id_thickness  ! layer thickness (m)
      type (type_surface_dependency_id)  :: id_par0       ! surface PAR (W/m2) to distinguish day vs night

      ! Self-coupled diagnostic pair: do_column writes id_w_swim; get_vertical_movement reads id_w_swim_in
      type (type_diagnostic_variable_id) :: id_w_swim
      type (type_dependency_id)          :: id_w_swim_in

      ! Tunable behavioral parameters (speeds converted from m/d to m/s in initialize)
      real(rk) :: w_transit           ! fast migration speed outside optimal zone (m/s)
      real(rk) :: w_forage            ! gentle foraging speed inside optimal & upper resident zones (m/s)
      real(rk) :: ratioMig            ! fraction of column biomass migrating downward by day (0..1)
      real(rk) :: l_ramp              ! half-width (m) of smooth tanh ramp around random target depth
      real(rk) :: h_min_target        ! minimum layer thickness (m) eligible as a target depth (prevents sliver spikes)
      real(rk) :: par_night_threshold ! surface PAR (W/m2) below which optimal zone uses food weighting
      logical  :: use_food_weighting  ! enable food-weighted target sampling (night optimal + upper residents)
   contains
      procedure :: initialize
      procedure :: do_column
      procedure :: get_vertical_movement
   end type type_swim

contains

   subroutine initialize(self, configunit)
      class (type_swim), intent(inout), target :: self
      integer,           intent(in)            :: configunit

      real(rk) :: w_transit_d, w_forage_d

      ! Read behavioral parameters from fabm.yaml (speeds in intuitive m/d units)
      call self%get_parameter(w_transit_d, 'w_transit', 'm/d', &
         'swimming speed outside optimal zone', default=2000.0_rk)
      call self%get_parameter(w_forage_d, 'w_forage', 'm/d', &
         'foraging swimming speed inside optimal and upper resident zones', default=300.0_rk)
      call self%get_parameter(self%ratioMig, 'ratioMig', '-', &
         'fraction of column biomass migrating downward into daytime optimal zone', &
         default=0.5_rk, minimum=0.0_rk, maximum=1.0_rk)
      call self%get_parameter(self%l_ramp, 'l_ramp', 'm', &
         'smooth tanh ramp half-width around random target depth', default=30.0_rk, minimum=1.0_rk)
      call self%get_parameter(self%h_min_target, 'h_min_target', 'm', &
         'minimum layer thickness eligible for optimal zone / random target depth', default=1.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%par_night_threshold, 'par_night_threshold', 'W/m2', &
         'surface PAR below which nighttime food weighting applies in optimal zone', default=1.0_rk)
      call self%get_parameter(self%use_food_weighting, 'use_food_weighting', '-', &
         'bias random target depth toward food at night and in upper resident zone', default=.true.)

      ! Convert swimming speeds from m/d to FABM standard units (m/s)
      self%w_transit = w_transit_d / 86400.0_rk
      self%w_forage  = w_forage_d  / 86400.0_rk

      ! Register target tracer and ecological/physical dependencies
      call self%register_state_dependency(self%id_target, 'target', '', &
         'state variable to move vertically')
      call self%register_dependency(self%id_present, 'present', '-', &
         'migrator optimal habitat presence (1=optimal, 0=outside)')
      call self%register_dependency(self%id_food, 'migrator_food', 'mgC/m3', &
         'food availability for migrators')
      call self%register_dependency(self%id_depth, standard_variables%depth)
      call self%register_dependency(self%id_thickness, standard_variables%cell_thickness)
      call self%register_dependency(self%id_par0, &
         standard_variables%surface_downwelling_photosynthetic_radiative_flux)

      ! Register column-computed w_swim diagnostic and couple a read handle so
      ! get_vertical_movement (which operates slice-by-slice) can retrieve it
      call self%register_diagnostic_variable(self%id_w_swim, 'w_swim', 'm/s', &
         'vertical swimming velocity (>0 upward, <0 downward)', &
         missing_value=0.0_rk, source=source_do_column)
      call self%register_dependency(self%id_w_swim_in, 'w_swim_in', 'm/s', &
         'read handle for w_swim in get_vertical_movement')
      call self%request_coupling(self%id_w_swim_in, 'w_swim')

      call random_seed()
   end subroutine initialize

   subroutine do_column(self, _ARGUMENTS_DO_COLUMN_)
      class (type_swim), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_COLUMN_

      real(rk) :: present, food, depth, thickness, par0, local, m_layer
      real(rk) :: z_min_opt, z_max_opt, z_rand_opt, z_res_pre, z_res_post, z_rand_res
      real(rk) :: w_k, cum_opt, cum_pre, cum_post, r, w_swim
      real(rk) :: m_total, target_mig, cum_m, m_below_strict, m_below_incl, frac_leave
      real(rk) :: depth_first, depth_last
      logical  :: has_opt, night_food, first_cell, top_to_bottom, has_res_tgt

      ! At night (surface PAR <= threshold), food weights target depth inside the
      ! optimal zone; during daytime, light overrules food inside the optimal zone
      _GET_SURFACE_(self%id_par0, par0)
      night_food = self%use_food_weighting .and. (par0 <= self%par_night_threshold)

      ! -----------------------------------------------------------------------
      ! PASS 1 (single upward or downward column sweep):
      !   - Integrate total column biomass m_total (mg/m2) of target tracer.
      !   - Detect whether the host loops top-to-bottom (HYCOM) or bottom-to-top
      !     (GOTM) by comparing first and last cell depths.
      !   - Find optimal habitat depth envelope [z_min_opt, z_max_opt].
      !   - Select random target depths via 1-pass weighted reservoir sampling:
      !       adding layer weight w_k to cum_w and accepting with probability
      !       w_k / cum_w guarantees exact final selection probability
      !       P(layer k) = w_k / sum(w) with zero extra loops or arrays.
      !   - Because loop direction is not known until Pass 1 finishes, we track
      !     resident target candidates both BEFORE the first optimal layer
      !     (z_res_pre -> upper ocean in top-to-bottom HYCOM) and AFTER the last
      !     optimal layer (z_res_post -> upper ocean in bottom-to-top GOTM).
      ! -----------------------------------------------------------------------
      has_opt     = .false.
      first_cell  = .true.
      z_min_opt   =  huge(1.0_rk)
      z_max_opt   = -huge(1.0_rk)
      z_rand_opt  =  0.0_rk
      z_res_pre   =  0.0_rk
      z_res_post  =  0.0_rk
      cum_opt     =  0.0_rk
      cum_pre     =  0.0_rk
      cum_post    =  0.0_rk
      m_total     =  0.0_rk
      depth_first =  0.0_rk
      depth_last  =  0.0_rk

      _VERTICAL_LOOP_BEGIN_
         _GET_(self%id_depth, depth)
         _GET_(self%id_thickness, thickness)
         _GET_(self%id_target, local)
         _GET_(self%id_present, present)

         if (first_cell) then
            depth_first = depth
            first_cell  = .false.
         end if
         depth_last = depth

         ! Accumulate column-integrated target mass (clipped at 0 for safety)
         m_layer = max(local, 0.0_rk) * max(thickness, 0.0_rk)
         m_total = m_total + m_layer

         if (present > 0.5_rk .and. thickness >= self%h_min_target) then
            ! Inside optimal habitat zone (skipping sub-h_min_target slivers to prevent thin-layer spikes):
            ! expand depth bounds and reset post-zone resident sampler
            has_opt   = .true.
            z_min_opt = min(z_min_opt, depth)
            z_max_opt = max(z_max_opt, depth)
            cum_post  = 0.0_rk

            ! Weight by layer thickness (uniform concentration in expectation);
            ! multiply by food at night so migrators track prey while feeding
            if (night_food) then
               _GET_(self%id_food, food)
               w_k = max(thickness, 0.0_rk) * max(food, 1.0e-6_rk)
            else
               w_k = max(thickness, 0.0_rk)
            end if
            if (w_k > 0.0_rk) then
               cum_opt = cum_opt + w_k
               call random_number(r)
               if (r * cum_opt <= w_k) z_rand_opt = depth
            end if
         else if (thickness >= self%h_min_target) then
            ! Outside optimal zone (eligible layers only): sample food-weighted resident target
            ! candidates (used exclusively for upper resident layers above z_min_opt)
            if (self%use_food_weighting) then
               _GET_(self%id_food, food)
               w_k = max(thickness, 0.0_rk) * max(food, 1.0e-6_rk)
            else
               w_k = max(thickness, 0.0_rk)
            end if
            if (w_k > 0.0_rk) then
               if (.not. has_opt) then
                  ! Layers encountered before the optimal zone (depth < z_min_opt in HYCOM)
                  cum_pre = cum_pre + w_k
                  call random_number(r)
                  if (r * cum_pre <= w_k) z_res_pre = depth
               else
                  ! Layers encountered after the optimal zone (depth < z_min_opt in GOTM)
                  cum_post = cum_post + w_k
                  call random_number(r)
                  if (r * cum_post <= w_k) z_res_post = depth
               end if
            end if
         end if
      _VERTICAL_LOOP_END_

      ! Select the candidate that corresponds strictly to upper layers (depth < z_min_opt)
      top_to_bottom = (depth_last > depth_first)
      if (top_to_bottom) then
         z_rand_res  = z_res_pre
         has_res_tgt = (cum_pre > 0.0_rk)
      else
         z_rand_res  = z_res_post
         has_res_tgt = (cum_post > 0.0_rk)
      end if

      ! Target column mass (mg/m2) allowed to migrate downward into the optimal zone
      target_mig = self%ratioMig * m_total
      cum_m      = 0.0_rk

      ! -----------------------------------------------------------------------
      ! PASS 2: assign vertical swimming velocity w_swim (m/s) to each layer.
      !   FABM convention: w_swim > 0 upward, w_swim < 0 downward.
      !   Note on tanh sign: (depth - z_rand) is < 0 above z_rand (so w < 0,
      !   downward toward z_rand) and > 0 below z_rand (so w > 0, upward).
      ! -----------------------------------------------------------------------
      _VERTICAL_LOOP_BEGIN_
         if (.not. has_opt .or. cum_opt <= 0.0_rk .or. m_total <= 0.0_rk) then
            ! Fallback (e.g. fully anoxic column or empty target): stay put
            w_swim = 0.0_rk
         else
            _GET_(self%id_depth, depth)
            _GET_(self%id_thickness, thickness)
            _GET_(self%id_target, local)
            m_layer = max(local, 0.0_rk) * max(thickness, 0.0_rk)

            ! Compute cumulative biomass strictly deeper than this layer (m_below_strict)
            ! and including this layer (m_below_incl) in either loop direction
            if (top_to_bottom) then
               cum_m          = cum_m + m_layer
               m_below_strict = max(0.0_rk, m_total - cum_m)
            else
               m_below_strict = cum_m
               cum_m          = cum_m + m_layer
            end if
            m_below_incl = m_below_strict + m_layer

            if (depth < z_min_opt) then
               ! ABOVE optimal zone (e.g. sunlit upper ocean during daytime):
               if (m_below_strict >= target_mig) then
                  ! Upper (1 - ratioMig) resident fraction: stays above z_min_opt
                  ! and gently tracks food-weighted z_rand_res
                  if (has_res_tgt) then
                     w_swim = self%w_forage * tanh((depth - z_rand_res) / self%l_ramp)
                  else
                     w_swim = 0.0_rk
                  end if
               else if (m_below_incl <= target_mig) then
                  ! Deeper ratioMig migrating fraction: swims downward at full transit speed
                  w_swim = -self%w_transit
               else
                  ! Single layer straddling the ratioMig mass cutoff: taper downward speed
                  ! proportionally so only the needed fraction exits downward
                  frac_leave = (target_mig - m_below_strict) / max(m_layer, 1.0e-30_rk)
                  w_swim     = -self%w_transit * frac_leave
               end if
            else if (depth > z_max_opt) then
               ! BELOW optimal zone (too dark/deep/anoxic, or migrators returning at dusk):
               ! swim upward at full transit speed into the optimal zone
               w_swim = self%w_transit
            else
               ! INSIDE optimal zone [z_min_opt, z_max_opt]:
               ! At night, db Case 4 keeps present=1 down to 500 m, so organisms below
               ! the food-weighted nighttime target z_rand_opt ascend at w_transit (~3 h dusk
               ! return); otherwise gentle tanh-ramped foraging around z_rand_opt prevents piling
               if (night_food .and. depth > z_rand_opt) then
                  w_swim = self%w_transit * tanh((depth - z_rand_opt) / self%l_ramp)
               else
                  w_swim = self%w_forage  * tanh((depth - z_rand_opt) / self%l_ramp)
               end if
            end if
         end if

         _SET_DIAGNOSTIC_(self%id_w_swim, w_swim)
      _VERTICAL_LOOP_END_
   end subroutine do_column

   subroutine get_vertical_movement(self, _ARGUMENTS_GET_VERTICAL_MOVEMENT_)
      class (type_swim), intent(in) :: self
      _DECLARE_ARGUMENTS_GET_VERTICAL_MOVEMENT_

      real(rk) :: w_swim

      ! Emit the column-computed swimming velocity to the host advection solver
      _LOOP_BEGIN_
         _GET_(self%id_w_swim_in, w_swim)
         _ADD_VERTICAL_VELOCITY_(self%id_target, w_swim)
      _LOOP_END_
   end subroutine get_vertical_movement

end module dvm_swim
