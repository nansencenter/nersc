#include "fabm_driver.h"

!-----------------------------------------------------------------------
!BOP
!
! !MODULE: fabm_nersc_ecosmo --- ECOSMO biogeochemical model
!
! !INTERFACE:
   module fabm_nersc_ecosmo_operational
!
! !DESCRIPTION:
!
! Operational ECOSMO II(CHL) biogeochemical model based on Daewel & Schrum
! (JMS, 2013) with dynamic Chl:C photo-acclimation (Geider et al., 1997;
! Evans & Parslow, 1985), coccolithophores/CaCO3 (Keir, 1980), community-
! dependent detritus sinking (Yumruktepe et al., 2022/2023), and optional
! Wanninkhof (2014) / Weiss (1970) air-sea O2 exchange.
!
! Internal model currency:
!   - Organic pools (phyto, zoo, det, dom, opa, caco3) and dissolved nutrients
!     (no3, nh4, pho, sil) are carried in carbon-equivalent units [mg C m-3]
!     assuming fixed Redfield stoichiometry C:N:P:Si = 106:16:1:16.
!   - Chlorophyll-a is carried in [mg Chl m-3], dissolved oxygen in
!     [mmol O2 m-3], carbonate variables (DIC, ALK) in [mmol m-3], and
!     single-layer sediment pools (sed1..4) in [mg C m-2].
!
! !USES:
   use fabm_types
   use fabm_expressions
   implicit none

   ! default: all is private.
   private
!
! !PUBLIC MEMBER FUNCTIONS:
   public type_nersc_ecosmo_operational
!
! !PRIVATE DATA MEMBERS:
   real(rk), parameter :: secs_pr_day   = 86400.0_rk
   real(rk), parameter :: sedy0         = 86400.0_rk
   real(rk), parameter :: mmolm3_in_mll = 44.6608009_rk

   ! Stoichiometric and unit conversion factors (matching nersc/modular/shared.F90).
   ! Intended to be multiplied: converts between molar nutrient/O2/C units and
   ! the internal carbon-mass currency [mg C m-3] (Redfield C:N = 6.625, C:P = 106).
   real(rk), parameter :: Nmmol_to_Cmmol      = 6.625_rk              ! redf(1)
   real(rk), parameter :: Pmmol_to_Cmmol      = 106.0_rk              ! redf(2)
   real(rk), parameter :: Simmol_to_Cmmol     = 6.625_rk              ! redf(3)
   real(rk), parameter :: Pmmol_to_Nmmol      = 16.0_rk               ! redf(4)
   real(rk), parameter :: Simmol_to_Nmmol     = 1.0_rk                ! redf(5)
   real(rk), parameter :: Cmmol_to_Cmg        = 12.01_rk              ! redf(6)
   real(rk), parameter :: O2ml_l_to_O2mmol_m3 = 44.6608009_rk         ! redf(7)
   real(rk), parameter :: Nmmol_to_Nmg        = 14.007_rk             ! redf(8)
   real(rk), parameter :: Pmmol_to_Pmg        = 30.97_rk              ! redf(9)
   real(rk), parameter :: Simmol_to_Simg      = 28.09_rk              ! redf(10)

   real(rk), parameter :: Cmmol_to_Nmmol      = 1._rk/6.625_rk        ! redf(11)
   real(rk), parameter :: Cmmol_to_Pmmol      = 1._rk/106.0_rk        ! redf(12)
   real(rk), parameter :: Cmmol_to_Simmol     = 1._rk/6.625_rk        ! redf(13)
   real(rk), parameter :: Nmmol_to_Pmmol      = 1._rk/16.0_rk         ! redf(14)
   real(rk), parameter :: Nmmol_to_Simmol     = 1.0_rk                ! redf(15)
   real(rk), parameter :: Cmg_to_Cmmol        = 1._rk/12.01_rk        ! redf(16)
   real(rk), parameter :: O2mmol_m3_to_O2ml_l = 1._rk/44.6608009_rk   ! redf(17)
   real(rk), parameter :: Nmg_to_Nmmol        = 1._rk/14.007_rk       ! redf(18)
   real(rk), parameter :: Pmg_to_Pmmol        = 1._rk/30.97_rk        ! redf(19)
   real(rk), parameter :: Simg_to_Simmol      = 1._rk/28.09_rk        ! redf(20)

   ! Aggregate total chlorophyll-a variable (short 'Chl' alias for compact host output)
   type (type_interior_standard_variable), parameter :: chl_aggregate = &
      type_interior_standard_variable(name='Chl', units='mg/m^3', aggregate_variable=.true.)
!
! !PUBLIC DERIVED TYPES:
   type, extends(type_base_model) :: type_nersc_ecosmo_operational
      ! Variable identifiers
      type (type_state_variable_id)                :: id_no3, id_nh4, id_pho, id_sil
      type (type_state_variable_id)                :: id_opa, id_det, id_detf, id_dia, id_fla
      type (type_state_variable_id)                :: id_diachl, id_flachl, id_bgchl, id_coccochl
      type (type_state_variable_id)                :: id_mesozoo, id_microzoo, id_bg, id_dom, id_oxy
      type (type_state_variable_id)                :: id_dic, id_alk
      type (type_bottom_state_variable_id)         :: id_sed1, id_sed2, id_sed3
      type (type_dependency_id)                    :: id_temp, id_salt, id_par
      type (type_dependency_id)                    :: id_parmean
      type (type_horizontal_dependency_id)         :: id_tbs
      type (type_horizontal_dependency_id)         :: id_sfpar, id_meansfpar
      type (type_diagnostic_variable_id)           :: id_denit, id_primprod, id_secprod, id_netpp
      type (type_diagnostic_variable_id)           :: id_parmean_diag
      type (type_diagnostic_variable_id)           :: id_c2chl_fla, id_c2chl_dia, id_c2chl_bg, id_c2chl_cocco
      type (type_diagnostic_variable_id)           :: id_nlim, id_plim, id_slim, id_llim
      ! extra per-group nutrient and light limitation diagnostics (turn_on_additional_diagnostics_extras)
      type (type_diagnostic_variable_id)           :: id_nlim_ps, id_nlim_pl, id_plim_ps, id_plim_pl, id_silim_pl
      type (type_diagnostic_variable_id)           :: id_nutlim_ps, id_nutlim_pl, id_llim_ps, id_llim_pl
      type (type_diagnostic_variable_id)           :: id_nlim_cocco, id_plim_cocco, id_nutlim_cocco, id_llim_cocco
      type (type_horizontal_diagnostic_variable_id) :: id_tbsout
      ! community sinking identifiers
      type (type_state_variable_id)                :: id_dsnk    ! variable that advects detritus sinking speeds
      type (type_diagnostic_variable_id)           :: id_snkspd  ! simulated average sinking speed
      ! coccolithophores + caco3 identifiers
      type (type_state_variable_id)                :: id_cocco, id_caco3
      type (type_dependency_id)                    :: id_Om_cal
      type (type_bottom_state_variable_id)         :: id_sed4   ! CaCO3 in sediment
      ! physical / forcing dependencies
      type (type_dependency_id)                    :: id_thickness
      type (type_horizontal_dependency_id)         :: id_lat
      type (type_global_dependency_id)             :: id_yearday
      type (type_horizontal_dependency_id)         :: id_icearea, id_wind

      ! Model parameters
      real(rk) :: muPl, muPs, muBG
      real(rk) :: aa, EXw, Exphy
      real(rk) :: rNH4, rNO3, psi, rPO4, rSi
      real(rk) :: mPl, mPs, mBG, mZl, mZs
      real(rk) :: GrZlP, GrZsP, GrZlZ, GrBG, RgZs
      real(rk) :: excZl, excZs
      real(rk) :: gammaZlp, gammaZsp, gammaZd
      real(rk) :: reminD, regenSi
      real(rk) :: TctrlBG, TrefBG, upliftBG
      real(rk) :: crBotStr, resuspRt, sedimRt, burialRt
      real(rk) :: reminSED, TctrlDenit, RelSEDp1, RelSEDp2, reminSEDsi
      real(rk) :: sinkDet, Wa, sinkOPAL, sinkBG, sinkDia
      real(rk) :: extdet, extdom
      real(rk) :: zpr, frr
      real(rk) :: prefZsPs, prefZsPl, prefZsBG, prefZsD
      real(rk) :: prefZlPs, prefZlPl, prefZlBG, prefZlD, prefZlZs
      real(rk) :: surface_deposition_no3, surface_deposition_nh4
      real(rk) :: surface_deposition_pho, surface_deposition_sil
      real(rk) :: nfixation_minimum_daily_par, bg_growth_minimum_daily_rad
      real(rk) :: MAXchl2cPs, MINchl2cPs
      real(rk) :: MAXchl2cPl, MINchl2cPl
      real(rk) :: MAXchl2cBG, MINchl2cBG
      real(rk) :: alfaPl, alfaPs, alfaBG
      ! ice-algae parameter
      real(rk) :: sinkIdet
      ! 2024 additions
      real(rk) :: m2Pl, m2Ps, m2Zl, m2Zs, mort2Cocco
      real(rk) :: Km2Pl, Km2Ps, Km2Zl, Km2Zs, Km2Cocco
      real(rk) :: RgZl
      ! 2025 additions from EU NECCTON project WP5
      real(rk) :: exulim, qexcr, KsLightDep
      real(rk) :: scaleRg
      ! community dependent sinking parameters
      real(rk) :: sinkDiaD, sinkFlaD, sinkMicD, sinkMesD, sinkBgD, sinkCoccoD
      ! coccolithophore + caco3 parameters
      real(rk) :: prefZsCocco, prefZlCocco
      real(rk) :: muCocco, mortCocco
      real(rk) :: alfaCocco, MAXchl2cCocco, MINchl2cCocco, aaCocco
      real(rk) :: rNH4cocco, rNO3cocco, rPO4cocco
      real(rk) :: GrZlCocco, GrZsCocco
      real(rk) :: sinkCocco
      real(rk) :: incCarbR, calcR, calcDis
      real(rk) :: Rain0, Kcalom, ndissC, fdissC
      real(rk) :: SiUptLim
      ! optional temperature dependence parameters (use_temp_dependency = .true.)
      real(rk) :: Tref_Q10, q10Pl, q10Ps, TminCocco, TrefCocco, expCocco, q10Zs, q10Zl

      ! ECOSMO module switches
      logical :: use_chl                        ! activates explicit chlorophyll-a variable
      logical :: use_cyanos                     ! activates cyanobacteria, effective for low salinity conditions
      logical :: couple_co2                     ! activates PML (Blackford, 2004) carbon module
      logical :: use_community_sinking          ! activates community composition dependent sinking rates (via dsnk tracer)
      logical :: use_chl_in_PI_curve            ! activates chl-dependent light limitation
      logical :: turn_on_additional_diagnostics        ! activates additional diagnostics for model debugging
      logical :: turn_on_additional_diagnostics_extras ! activates extra per-group limitation diagnostics inside additional diagnostics
      logical :: use_coccolithophores           ! activates coccolithophores
      logical :: couple_ice                     ! activates ice-algae
      logical :: use_niva_ersem_oxygen_exchange ! activates NIVA ERSEM surface oxygen exchange
      logical :: use_temp_dependency            ! activates Q10 / Fielding (2013) temperature scaling on phyto & zoo rates

   contains

      ! Model procedures
      procedure :: initialize
      procedure :: do
      procedure :: do_surface
      procedure :: do_bottom
      procedure :: get_light_extinction
      procedure :: get_vertical_movement
      procedure :: check_state

   end type type_nersc_ecosmo_operational
!EOP
!-----------------------------------------------------------------------
   type (type_bulk_standard_variable), parameter :: total_chlorophyll = &
      type_bulk_standard_variable(name='total_chlorophyll', units='mg/m^3', aggregate_variable=.true.)

   contains

!-----------------------------------------------------------------------
!BOP
!
! !IROUTINE: Initialise the ECOSMO model
!
! !INTERFACE:
   subroutine initialize(self, configunit)
!
! !INPUT PARAMETERS:
      class (type_nersc_ecosmo_operational), intent(inout), target :: self
      integer,                               intent(in)            :: configunit
!
! !REVISION HISTORY:
!  Original author(s): Richard Hofmeister
!
!  Caglar Yumruktepe:
!     Added fabm.yaml support with named parameters matching yaml keys
!     Added dynamic chlorophyll-a from Geider et al., 1997
!     Added community dependent particle sinking rates
!     Added chlorophyll-a dependent light-limitation
!
! !LOCAL VARIABLES:
      real(rk) :: min_c2chl, max_c2chl
!EOP
!-----------------------------------------------------------------------
!BOC
      ! Module switches
      call self%get_parameter(self%use_cyanos,                     'use_cyanos',                     '', 'switch cyanobacteria',                             default=.true.)
      call self%get_parameter(self%couple_co2,                     'couple_co2',                     '', 'switch coupling to carbonate module',              default=.false.)
      call self%get_parameter(self%couple_ice,                     'couple_ice',                     '', 'switch coupling to ice biogeochemistry module',    default=.false.)
      call self%get_parameter(self%use_chl,                        'use_chl',                        '', 'switch chlorophyll/c dynamics',                    default=.true.)
      call self%get_parameter(self%use_community_sinking,          'use_community_sinking',          '', 'community composition dependent sinking rates',    default=.false.)
      call self%get_parameter(self%use_chl_in_PI_curve,            'use_chl_in_PI_curve',            '', 'activated chl dependent light limitation',         default=.false.)
      call self%get_parameter(self%turn_on_additional_diagnostics,        'turn_on_additional_diagnostics',        '', 'activates additional diagnostics for debugging',              default=.false.)
      call self%get_parameter(self%turn_on_additional_diagnostics_extras, 'turn_on_additional_diagnostics_extras', '', 'activates extra per-group limitation diagnostics',            default=.false.)
      call self%get_parameter(self%use_coccolithophores,           'use_coccolithophores',           '', 'switch coccolithophores',                          default=.false.)
      if (self%use_coccolithophores .and. .not. self%couple_co2) then
         call self%fatal_error('initialize', 'use_coccolithophores requires couple_co2 = .true. (for Om_cal_target)')
      end if
      call self%get_parameter(self%use_niva_ersem_oxygen_exchange, 'use_niva_ersem_oxygen_exchange', '', 'switch NIVA ERSEM surface oxygen exchange',        default=.false.)
      call self%get_parameter(self%use_temp_dependency,            'use_temp_dependency',            '', 'switch Q10/Fielding temperature scaling on phyto & zoo', default=.false.)

      ! General parameters & atmospheric deposition [mgC/m2/s]
      call self%get_parameter(self%zpr, 'zpr', '1/day', 'zpr_long_name_needed',           default=0.001_rk, scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%frr, 'frr', '-',     'fraction of dissolved from det.', default=0.4_rk)
      call self%get_parameter(self%nfixation_minimum_daily_par, 'nfixation_minimum_daily_par', 'nfixation minimum daily par', default=40.0_rk)
      call self%get_parameter(self%bg_growth_minimum_daily_rad, 'bg_growth_minimum_daily_rad', 'bg growth minimum daily rad', default=120.0_rk)
      call self%get_parameter(self%surface_deposition_no3, 'surface_deposition_no3', 'mmolN/m**2 d',  'surface deposition no3', default=0.0_rk, scale_factor=Nmmol_to_Cmmol*Cmmol_to_Cmg/sedy0)
      call self%get_parameter(self%surface_deposition_nh4, 'surface_deposition_nh4', 'mmolN/m**2 d',  'surface deposition nh4', default=0.0_rk, scale_factor=Nmmol_to_Cmmol*Cmmol_to_Cmg/sedy0)
      call self%get_parameter(self%surface_deposition_pho, 'surface_deposition_pho', 'mmolP/m**2 d',  'surface deposition pho', default=0.0_rk, scale_factor=Pmmol_to_Cmmol*Cmmol_to_Cmg/sedy0)
      call self%get_parameter(self%surface_deposition_sil, 'surface_deposition_sil', 'mmolSi/m**2 d', 'surface deposition sil', default=0.0_rk, scale_factor=Simmol_to_Cmmol*Cmmol_to_Cmg/sedy0)

      ! Core biogeochemical parameters (convert 1/day -> 1/s and mmol N,P,Si -> mg C)
      call self%get_parameter(self%muPl,  'muPl',  '1/day',  'max growth rate for Pl', default=1.30_rk, scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%muPs,  'muPs',  '1/day',  'max growth rate for Ps', default=1.10_rk, scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%aa,    'aa',    'm**2/W', 'photosynthesis ef-cy',   default=0.04_rk)
      call self%get_parameter(self%EXw,   'EXw',   '1/m',    'light extinction',       default=0.0_rk) ! we use light model g2 in fabm.yaml instead
      if (self%use_chl) then
         call self%get_parameter(self%Exphy, 'Exphy', 'm**2/mgCHL', 'phyto self-shading', default=0.04_rk)
      else
         call self%get_parameter(self%Exphy, 'Exphy', 'm**2/mmolN', 'phyto self-shading', default=0.04_rk, scale_factor=1.0_rk/(Nmmol_to_Cmmol*Cmmol_to_Cmg))
      end if
      call self%get_parameter(self%extdet,     'Exdet',      'm**2/molC',   'detritus self-shading',                   default=0.0_rk,    scale_factor=1.0_rk/1000.0_rk)
      call self%get_parameter(self%extdom,     'Exdom',      'm**2/molC',   'dom self-shading',                        default=0.0_rk,    scale_factor=1.0_rk/1000.0_rk)
      call self%get_parameter(self%rNH4,       'rNH4',       'mmolN/m**3',  'NH4 half saturation',                     default=0.20_rk,   scale_factor=Nmmol_to_Cmmol*Cmmol_to_Cmg)
      call self%get_parameter(self%rNO3,       'rNO3',       'mmolN/m**3',  'NO3 half saturation',                     default=0.50_rk,   scale_factor=Nmmol_to_Cmmol*Cmmol_to_Cmg)
      call self%get_parameter(self%psi,        'psi',        'm**3/mmolN',  'NH4 inhibition',                          default=3.0_rk,    scale_factor=1.0_rk/(Nmmol_to_Cmmol*Cmmol_to_Cmg))
      call self%get_parameter(self%mPl,        'mPl',        '1/day',       'Pl mortality rate',                       default=0.04_rk,   scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%m2Pl,       'm2Pl',       '1/day',       'Pl higher mortality rate',                default=0.0_rk,    scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%Km2Pl,      'Km2Pl',      'mgC/m**3',    'half saturation for Pl higher mortality', default=150.0_rk)
      call self%get_parameter(self%mPs,        'mPs',        '1/day',       'Ps mortality rate',                       default=0.08_rk,   scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%m2Ps,       'm2Ps',       '1/day',       'Ps higher mortality rate',                default=0.0_rk,    scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%Km2Ps,      'Km2Ps',      'mgC/m**3',    'half saturation for Ps higher mortality', default=150.0_rk)
      call self%get_parameter(self%GrZlP,      'GrZlP',      '1/day',       'Grazing rate Zl on Phyto',                default=0.80_rk,   scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%GrZsP,      'GrZsP',      '1/day',       'Grazing rate Zs on Phyto',                default=1.00_rk,   scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%GrZlZ,      'GrZlZ',      '1/day',       'Grazing rate Zl on Zs',                   default=0.50_rk,   scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%RgZs,       'RgZs',       'mmolN/m**3',  'Zs half saturation',                      default=0.50_rk,   scale_factor=Nmmol_to_Cmmol*Cmmol_to_Cmg)
      call self%get_parameter(self%RgZl,       'RgZl',       'mmolN/m**3',  'Zl half saturation',                      default=0.25_rk,   scale_factor=Nmmol_to_Cmmol*Cmmol_to_Cmg)
      call self%get_parameter(self%mZl,        'mZl',        '1/day',       'Zl mortality rate',                       default=0.10_rk,   scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%m2Zl,       'm2Zl',       '1/day',       'Zl higher mortality rate',                default=0.0_rk,    scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%Km2Zl,      'Km2Zl',      'mgC/m**3',    'half saturation for Zl higher mortality', default=150.0_rk)
      call self%get_parameter(self%mZs,        'mZs',        '1/day',       'Zs mortality rate',                       default=0.20_rk,   scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%m2Zs,       'm2Zs',       '1/day',       'Zs higher mortality rate',                default=0.0_rk,    scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%Km2Zs,      'Km2Zs',      'mgC/m**3',    'half saturation for Zs higher mortality', default=150.0_rk)
      call self%get_parameter(self%excZl,      'excZl',      '1/day',       'Zl excretion rate',                       default=0.06_rk,   scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%excZs,      'excZs',      '1/day',       'Zs excretion rate',                       default=0.08_rk,   scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%gammaZlp,   'gammaZlp',   '1',           'Zl assim. eff. on plankton',              default=0.75_rk)
      call self%get_parameter(self%gammaZsp,   'gammaZsp',   '1',           'Zs assim. eff. on plankton',              default=0.75_rk)
      call self%get_parameter(self%gammaZd,    'gammaZd',    '1',           'Zl & Zs assim. eff. on det',              default=0.75_rk)
      call self%get_parameter(self%reminD,     'reminD',     '1/day',       'Detritus remin. rate',                    default=0.003_rk,  scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%sinkDet,    'sinkDet',    'm/day',       'Detritus sinking rate',                   default=5.00_rk,   scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%Wa,         'Wa',         'm/day',       '???',                                     default=1.00_rk,   scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%rPO4,       'rPO4',       'mmolP/m**3',  'PO4 half saturation',                     default=0.05_rk,   scale_factor=Pmmol_to_Cmmol*Cmmol_to_Cmg)
      call self%get_parameter(self%rSi,        'rSi',        'mmolSi/m**3', 'SiO2 half saturation',                    default=0.50_rk,   scale_factor=Simmol_to_Cmmol*Cmmol_to_Cmg)
      call self%get_parameter(self%regenSi,    'regenSi',    '1/day',       'Si regeneration rate',                    default=0.015_rk,  scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%muBG,       'muBG',       '1/day',       'max growth rate for BG',                  default=1.00_rk,   scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%TctrlBG,    'TctrlBG',    '1/degC',      'BG T control beta',                       default=1.00_rk)
      call self%get_parameter(self%TrefBG,     'TrefBG',     'degC',        'BG reference temperature',                default=0.00_rk)
      call self%get_parameter(self%GrBG,       'GrBG',       '1/day',       'BG max grazing rate',                     default=0.30_rk,   scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%mBG,        'mBG',        '1/day',       'BG mortality rate',                       default=0.08_rk,   scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%upliftBG,   'upliftBG',   'm/day',       'BG uplifting rate',                       default=0.10_rk,   scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%crBotStr,   'crBotStr',   'N/m**2',      'critic. bot. stress for resusp.',         default=0.1_rk)
      call self%get_parameter(self%resuspRt,   'resuspRt',   '1/day',       'resuspension rate',                       default=25.0_rk,   scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%sedimRt,    'sedimRt',    'm/day',       'sedimentation rate',                      default=3.5_rk,    scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%burialRt,   'burialRt',   '1/day',       'burial rate',                             default=1E-5_rk,   scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%reminSED,   'reminSED',   '1/day',       'sediment remineralization rate',          default=0.001_rk,  scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%TctrlDenit, 'TctrlDenit', '1/degC',      'temp. control denitrification',           default=0.15_rk)
      call self%get_parameter(self%RelSEDp1,   'RelSEDp1',   'units??',     'P sedim. rel. p1',                        default=0.15_rk)
      call self%get_parameter(self%RelSEDp2,   'RelSEDp2',   'units??',     'P sedim. rel. p2',                        default=0.10_rk)
      call self%get_parameter(self%reminSEDsi, 'reminSEDsi', '1/day',       'sed. remineralization rate Si',           default=0.0002_rk, scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%sinkOPAL,   'sinkOPAL',   'm/day',       'OPAL sinking rate',                       default=5.0_rk,    scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%sinkBG,     'sinkBG',     'm/day',       'BG sinking rate',                         default=-1.0_rk,   scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%sinkDia,    'sinkDia',    'm/day',       'Diatom sinking rate',                     default=0.0_rk,    scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%sinkIdet,   'sinkIdet',   'm/day',       'Ice algae sinking rate',                  default=50.0_rk,   scale_factor=1.0_rk/sedy0)

      ! Grazing preferences
      call self%get_parameter(self%prefZsPs,    'prefZsPs',    '-', 'Grazing preference Zs on Ps',    default=0.70_rk)
      call self%get_parameter(self%prefZsPl,    'prefZsPl',    '-', 'Grazing preference Zs on Pl',    default=0.25_rk)
      call self%get_parameter(self%prefZsD,     'prefZsD',     '-', 'Grazing preference Zs on Det.',  default=0.00_rk)
      call self%get_parameter(self%prefZsBG,    'prefZsBG',    '-', 'Grazing preference Zs on BG',    default=0.30_rk)
      call self%get_parameter(self%prefZlPs,    'prefZlPs',    '-', 'Grazing preference Zl on Ps',    default=0.10_rk)
      call self%get_parameter(self%prefZlPl,    'prefZlPl',    '-', 'Grazing preference Zl on Pl',    default=0.85_rk)
      call self%get_parameter(self%prefZlZs,    'prefZlZs',    '-', 'Grazing preference Zl on Zs',    default=0.15_rk)
      call self%get_parameter(self%prefZlD,     'prefZlD',     '-', 'Grazing preference Zl on Det.',  default=0.00_rk)
      call self%get_parameter(self%prefZlBG,    'prefZlBG',    '-', 'Grazing preference Zl on BG',    default=0.30_rk)
      call self%get_parameter(self%prefZsCocco, 'prefZsCocco', '-', 'Grazing preference Zs on Cocco', default=0.70_rk)
      call self%get_parameter(self%prefZlCocco, 'prefZlCocco', '-', 'Grazing preference Zl on Cocco', default=0.10_rk)

      ! Coccolithophore + CaCO3 parameters
      call self%get_parameter(self%muCocco,    'muCocco',    '1/day',      'max growth rate for Coccolithophores',                              default=1.10_rk,   scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%mortCocco,  'mortCocco',  '1/day',      'Coccolithophore mortality rate',                                    default=0.04_rk,   scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%mort2Cocco, 'mort2Cocco', '1/day',      'Coccolithophores higher mortality rate',                            default=0.0_rk,    scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%Km2Cocco,   'Km2Cocco',   'mgC/m**3',   'half saturation for Coccolithophores higher mortality rate',        default=150.0_rk)
      call self%get_parameter(self%rNH4cocco,  'rNH4cocco',  'mmolN/m**3', 'NH4 half saturation for Coccolithophores',                          default=0.20_rk,   scale_factor=Nmmol_to_Cmmol*Cmmol_to_Cmg)
      call self%get_parameter(self%rNO3cocco,  'rNO3cocco',  'mmolN/m**3', 'NO3 half saturation for Coccolithophores',                          default=1.0_rk,    scale_factor=Nmmol_to_Cmmol*Cmmol_to_Cmg)
      call self%get_parameter(self%rPO4cocco,  'rPO4cocco',  'mmolP/m**3', 'PO4 half saturation for Coccolithophores',                          default=0.0015_rk, scale_factor=Pmmol_to_Cmmol*Cmmol_to_Cmg)
      call self%get_parameter(self%aaCocco,    'aaCocco',    'm**2/W',     'photosynthesis ef-cy for Coccolithophores',                         default=0.012_rk)
      call self%get_parameter(self%GrZlCocco,  'GrZlCocco',  '1/day',      'Grazing rate Zl on Cocco',                                          default=0.80_rk,   scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%GrZsCocco,  'GrZsCocco',  '1/day',      'Grazing rate Zs on Cocco',                                          default=1.00_rk,   scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%sinkCocco,  'sinkCocco',  'm/day',      'Coccolithophore sinking rate',                                      default=0.0_rk,    scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%incCarbR,   'incCarbR',   'TBF',        'increa carb.rat cocc',                                              default=1.42_rk)
      call self%get_parameter(self%calcR,      'calcR',      '-',          'Maximum calcification to organic carbon production RCaCO3',         default=0.4_rk)
      call self%get_parameter(self%Rain0,      'Rain0',      '-',          'maximum Rain Ratio (PIC:POC) within calcifiers',                    default=1.0_rk)
      call self%get_parameter(self%Kcalom,     'Kcalom',     '-',          'half-saturation for Rain Ratio dependence on calcite saturation',   default=1.0_rk)
      call self%get_parameter(self%calcDis,    'calcDis',    '1/day',      'calcite dissolution rate',                                          default=0.03_rk,   scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%ndissC,     'ndissC',     '-',          'power of the dissolution law (Keir 1980)',                          default=2.22_rk)
      call self%get_parameter(self%fdissC,     'fdissC',     '-',          'fraction of grazed calcite dissolved in gut',                       default=0.5_rk)

      ! Chlorophyll-a & P-I curve parameters (C-based):
      ! YAML specifies intuitive C:Chl bounds [mgC/mgChl] (matching c2chl_* diagnostics),
      ! inverted once here to Chl:C [mgChl/mgC] so MINc2chl -> MAXchl2c (low-light ceiling)
      ! and MAXc2chl -> MINchl2c (high-light floor) with zero division cost in do().
      call self%get_parameter(min_c2chl, 'MINc2chlPs',    'mgC/mgChl', 'minimum C to Chl ratio Ps',    default=20.77_rk)
      call self%get_parameter(max_c2chl, 'MAXc2chlPs',    'mgC/mgChl', 'maximum C to Chl ratio Ps',    default=159.13_rk)
      self%MAXchl2cPs = 1.0_rk / min_c2chl
      self%MINchl2cPs = 1.0_rk / max_c2chl

      call self%get_parameter(min_c2chl, 'MINc2chlPl',    'mgC/mgChl', 'minimum C to Chl ratio Pl',    default=27.06_rk)
      call self%get_parameter(max_c2chl, 'MAXc2chlPl',    'mgC/mgChl', 'maximum C to Chl ratio Pl',    default=159.13_rk)
      self%MAXchl2cPl = 1.0_rk / min_c2chl
      self%MINchl2cPl = 1.0_rk / max_c2chl

      call self%get_parameter(min_c2chl, 'MINc2chlBG',    'mgC/mgChl', 'minimum C to Chl ratio BG',    default=20.77_rk)
      call self%get_parameter(max_c2chl, 'MAXc2chlBG',    'mgC/mgChl', 'maximum C to Chl ratio BG',    default=159.13_rk)
      self%MAXchl2cBG = 1.0_rk / min_c2chl
      self%MINchl2cBG = 1.0_rk / max_c2chl

      call self%get_parameter(min_c2chl, 'MINc2chlCocco', 'mgC/mgChl', 'minimum C to Chl ratio Cocco', default=20.77_rk)
      call self%get_parameter(max_c2chl, 'MAXc2chlCocco', 'mgC/mgChl', 'maximum C to Chl ratio Cocco', default=159.13_rk)
      self%MAXchl2cCocco = 1.0_rk / min_c2chl
      self%MINchl2cCocco = 1.0_rk / max_c2chl

      call self%get_parameter(self%alfaPs,    'alfaPs',    'mgC m2/(mgChl day W)**-1', 'initial slope P-I curve Ps',    default=3.126953625_rk, scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%alfaPl,    'alfaPl',    'mgC m2/(mgChl day W)**-1', 'initial slope P-I curve Pl',    default=4.224967875_rk, scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%alfaBG,    'alfaBG',    'mgC m2/(mgChl day W)**-1', 'initial slope P-I curve BG',    default=3.126953625_rk, scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%alfaCocco, 'alfaCocco', 'mgC m2/(mgChl day W)**-1', 'initial slope P-I curve Cocco', default=3.126953625_rk, scale_factor=1.0_rk/sedy0)

      ! Community sinking & Si uptake threshold parameters
      call self%get_parameter(self%sinkDiaD,   'sinkDiaD',   'm/day',  'Detritus originating from diatom sinking rate',      default=5.0_rk,  scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%sinkFlaD,   'sinkFlaD',   'm/day',  'Detritus originating from flagellates sinking rate', default=5.0_rk,  scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%sinkMicD,   'sinkMicD',   'm/day',  'Detritus originating from microzoo sinking rate',    default=5.0_rk,  scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%sinkMesD,   'sinkMesD',   'm/day',  'Detritus originating from mesozoo sinking rate',     default=5.0_rk,  scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%sinkBgD,    'sinkBgD',    'm/day',  'Detritus originating from cyanob. sinking rate',     default=5.0_rk,  scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%sinkCoccoD, 'sinkCoccoD', 'm/day',  'Detritus originating from coccolith. sinking rate',  default=5.0_rk,  scale_factor=1.0_rk/sedy0)
      call self%get_parameter(self%SiUptLim,   'SiUptLim',   'mgC/m3', 'Stop Si uptake below this concentration',            default=80.0_rk)

      ! 2025 additions from EU NECCTON project WP5
      ! Default values are set to 0.0 for backward compatibility (modify via fabm.yaml).
      ! Suggested values from NECCTON partners: exulim = 0.3, qexcr = 0.05, KsLightDep = 0.001
      call self%get_parameter(self%exulim,     'exulim',     '',      'fraction of GPP released as DOC (exudation) due to nutrient limitation', default=0.0_rk)
      call self%get_parameter(self%qexcr,      'qexcr',      '',      'fraction of GPP released as DOC (excretion) due to activity',            default=0.0_rk)
      call self%get_parameter(self%KsLightDep, 'KsLightDep', 'W m-2', 'PAR half saturation for light dependent mortality',                      default=1.0e-20_rk) ! do not make default=0.0
      call self%get_parameter(self%scaleRg,    'scaleRg',    'the minimum value for RgZl scaling for faster grazing while DVM active',          default=1.0_rk)     ! default is off (full RgZl); smaller Rg means faster feeding

      ! Optional temperature dependence parameters (active when use_temp_dependency = .true.):
      !   - Tref_Q10 = 5.0 degC anchors Q10 scaling to the Nordic/Labrador spring calibration
      !     sweet spot so existing mu* and Gr* values require no retuning at 5 degC.
      !   - Phytoplankton Q10 defaults from high-latitude (>50N) synthesis & s1c validation:
      !     Diatoms Q10=1.60 (Chen, 2015; Lacour et al., 2016, 2017; Kremer et al., 2017;
      !       Anderson et al., 2021; Rehder et al., 2024);
      !     Flagellates Q10=1.75 (Verity et al., 1991; Schoemann et al., 2005; Chen, 2015;
      !       Kremer et al., 2017; Rehder et al., 2024).
      !   - Coccolithophores use Fielding (2013) sub-linear power-law with community-mean
      !     normalization (TminCocco=1.5 degC, TrefCocco=7.7 degC, expCocco=0.815; Fielding,
      !     2013; Sett et al., 2014; Daniels et al., 2014; Neukermans et al., 2018), avoiding
      !     Arctic overestimation and unbounded exponential growth into warm waters.
      !   - Zooplankton Q10 scales grazing, excretion, and mortality together to preserve
      !     gross growth efficiency and warm-water food-web turnover balance:
      !     Microzoo Q10=2.00 > phytoplankton (Rose & Caron, 2007; Hansen et al., 1997;
      !       Franzé & Lavrentyev, 2014; Riisgaard et al., 2014);
      !     Mesozoo Q10=1.90 (Castellani et al., 2005b; Aumont et al., 2015).
      call self%get_parameter(self%Tref_Q10,  'Tref_Q10',  'degC', 'reference temperature for Q10 scaling',                       default=5.0_rk)
      call self%get_parameter(self%q10Pl,     'q10Pl',     '-',    'Q10 temperature coefficient for diatom growth',               default=1.60_rk)
      call self%get_parameter(self%q10Ps,     'q10Ps',     '-',    'Q10 temperature coefficient for flagellate growth',           default=1.75_rk)
      call self%get_parameter(self%TminCocco, 'TminCocco', 'degC', 'cold cutoff temperature for coccolithophore growth',          default=1.5_rk)
      call self%get_parameter(self%TrefCocco, 'TrefCocco', 'degC', 'reference temperature for Fielding coccolithophore scaling',  default=7.7_rk)
      call self%get_parameter(self%expCocco,  'expCocco',  '-',    'Fielding (2013) power-law exponent for coccolithophores',     default=0.815_rk)
      call self%get_parameter(self%q10Zs,     'q10Zs',     '-',    'Q10 temperature coefficient for microzooplankton rates',      default=2.00_rk)
      call self%get_parameter(self%q10Zl,     'q10Zl',     '-',    'Q10 temperature coefficient for mesozooplankton rates',       default=1.90_rk)
      if (self%use_temp_dependency .and. self%TrefCocco <= self%TminCocco) then
         call self%fatal_error('initialize', 'TrefCocco must be strictly greater than TminCocco')
      end if

      ! -------------------------------------------------------------------
      ! Register state variables
      ! -------------------------------------------------------------------
      call self%register_state_variable(self%id_no3, 'no3', 'mgC/m3',    'nitrate',             minimum=0.0_rk,    vertical_movement=0.0_rk,         &
                                        initial_value=5.0_rk*Nmmol_to_Cmmol*Cmmol_to_Cmg)
      call self%register_state_variable(self%id_nh4, 'nh4', 'mgC/m3',    'ammonium',            minimum=0.0_rk,    vertical_movement=0.0_rk,         &
                                        initial_value=0.1_rk*Nmmol_to_Cmmol*Cmmol_to_Cmg)
      call self%register_state_variable(self%id_pho, 'pho', 'mgC/m3',    'phosphate',           minimum=0.0_rk,    vertical_movement=0.0_rk,         &
                                        initial_value=0.3_rk*Pmmol_to_Cmmol*Cmmol_to_Cmg)
      call self%register_state_variable(self%id_sil, 'sil', 'mgC/m3',    'silicate',            minimum=0.0_rk,    vertical_movement=0.0_rk,         &
                                        initial_value=5.0_rk*Simmol_to_Cmmol*Cmmol_to_Cmg)
      call self%register_state_variable(self%id_oxy, 'oxy', 'mmolO2/m3', 'oxygen',              minimum=0.0_rk,    vertical_movement=0.0_rk,         &
                                        initial_value=85.0_rk)
      call self%register_state_variable(self%id_fla, 'fla', 'mgC/m3',    'small phytoplankton', minimum=1.0e-7_rk, vertical_movement=0.0_rk,         &
                                        initial_value=1e-4_rk*Nmmol_to_Cmmol*Cmmol_to_Cmg)
      call self%register_state_variable(self%id_dia, 'dia', 'mgC/m3',    'large phytoplankton', minimum=1.0e-7_rk, vertical_movement=-self%sinkDia,  &
                                        initial_value=1e-4_rk*Nmmol_to_Cmmol*Cmmol_to_Cmg)

      if (self%use_cyanos) then
         call self%register_state_variable(self%id_bg, 'bg', 'mgC/m3', 'cyanobacteria', minimum=1.0e-14_rk, vertical_movement=-self%sinkBG, &
                                           initial_value=1e-4_rk*Nmmol_to_Cmmol*Cmmol_to_Cmg)
         if (self%use_chl) then
            call self%register_state_variable(self%id_bgchl, 'bgchl', 'mgChl/m3', 'cyanobacteria chl-a', minimum=1.0e-14_rk/20., vertical_movement=-self%sinkBG, &
                                              initial_value=1e-4_rk*Nmmol_to_Cmmol*Cmmol_to_Cmg/27.)
            call self%add_to_aggregate_variable(chl_aggregate, self%id_bgchl)
         else
            call self%add_to_aggregate_variable(chl_aggregate, self%id_bg, scale_factor=1.0_rk/60.0_rk)
         end if
      end if

      if (self%use_coccolithophores) then
         call self%register_state_variable(self%id_cocco, 'ccl', 'mgC/m3', 'coccolithophores', minimum=1.0e-14_rk, vertical_movement=-self%sinkCocco, &
                                           initial_value=1e-4_rk*Nmmol_to_Cmmol*Cmmol_to_Cmg)
         if (self%use_chl) then
            call self%register_state_variable(self%id_coccochl, 'cclchl', 'mgChl/m3', 'coccolithophores chl-a', minimum=1.0e-14_rk/20., vertical_movement=-self%sinkCocco, &
                                              initial_value=1e-4_rk*Nmmol_to_Cmmol*Cmmol_to_Cmg/27.)
            call self%add_to_aggregate_variable(chl_aggregate, self%id_coccochl)
         else
            call self%add_to_aggregate_variable(chl_aggregate, self%id_cocco, scale_factor=1.0_rk/60.0_rk)
         end if
         call self%register_state_variable(self%id_caco3, 'caco3', 'mgC/m3', 'calcite',          minimum=1.0e-14_rk, initial_value=1e-3_rk,              maximum=1000.0_rk)
         call self%register_state_variable(self%id_sed4,  'sed4',  'mgC/m2', 'sediment calcite', minimum=0.0_rk,     initial_value=1e-2_rk*Cmmol_to_Cmg, maximum=10000.0_rk)
      end if

      if (self%use_chl) then
         call self%register_state_variable(self%id_diachl, 'diachl', 'mgChl/m3', 'large phytoplankton chl-a', minimum=1.0e-7_rk/27., vertical_movement=-self%sinkDia, &
                                           initial_value=1e-4_rk*Nmmol_to_Cmmol*Cmmol_to_Cmg/27.)
         call self%register_state_variable(self%id_flachl, 'flachl', 'mgChl/m3', 'small phytoplankton chl-a', minimum=1.0e-7_rk/20., vertical_movement=0.0_rk,        &
                                           initial_value=1e-4_rk*Nmmol_to_Cmmol*Cmmol_to_Cmg/20.)
         call self%add_to_aggregate_variable(chl_aggregate, self%id_diachl)
         call self%add_to_aggregate_variable(chl_aggregate, self%id_flachl)
      else
         call self%add_to_aggregate_variable(chl_aggregate, self%id_dia, scale_factor=1.0_rk/60.0_rk)
         call self%add_to_aggregate_variable(chl_aggregate, self%id_fla, scale_factor=1.0_rk/60.0_rk)
      end if

      call self%register_state_variable(self%id_microzoo, 'microzoo', 'mgC/m3', 'microzooplankton', minimum=1.0e-7_rk,  vertical_movement=0.0_rk, &
                                        initial_value=1e-6_rk*Nmmol_to_Cmmol*Cmmol_to_Cmg)
      call self%register_state_variable(self%id_mesozoo,  'mesozoo',  'mgC/m3', 'mesozooplankton',  minimum=1.0e-7_rk,  vertical_movement=0.0_rk, &
                                        initial_value=1e-6_rk*Nmmol_to_Cmmol*Cmmol_to_Cmg)
      call self%register_state_variable(self%id_det,      'det',      'mgC/m3', 'detritus',         minimum=1.0e-10_rk,                           &
                                        initial_value=2.0_rk*Nmmol_to_Cmmol*Cmmol_to_Cmg)
      if (self%couple_ice) then
         call self%register_state_variable(self%id_detf, 'detf', 'mgC/m3', 'fast sinking detritus', minimum=0.0_rk, &
                                           initial_value=0.0_rk*Nmmol_to_Cmmol*Cmmol_to_Cmg)
      end if
      call self%register_state_variable(self%id_opa,  'opa',  'mgC/m3', 'opal',                   minimum=0.0_rk, &
                                        initial_value=2.0_rk*Simmol_to_Cmmol*Cmmol_to_Cmg,                 maximum=1000.0_rk)
      call self%register_state_variable(self%id_dom,  'dom',  'mgC/m3', 'labile dissolved om',    minimum=0.0_rk, &
                                        initial_value=3.0_rk*Nmmol_to_Cmmol*Cmmol_to_Cmg)
      call self%register_state_variable(self%id_sed1, 'sed1', 'mgC/m2', 'sediment detritus',      minimum=0.0_rk, &
                                        initial_value=20.0_rk*Nmmol_to_Cmmol*Cmmol_to_Cmg*Nmg_to_Nmmol,    maximum=10000.0_rk)
      call self%register_state_variable(self%id_sed2, 'sed2', 'mgC/m2', 'sediment opal',          minimum=0.0_rk, &
                                        initial_value=20.0_rk*Simmol_to_Cmmol*Cmmol_to_Cmg*Simg_to_Simmol, maximum=10000.0_rk)
      call self%register_state_variable(self%id_sed3, 'sed3', 'mgC/m2', 'sediment adsorbed pho.', minimum=0.0_rk, &
                                        initial_value=2.0_rk*Pmmol_to_Cmmol*Cmmol_to_Cmg*Pmg_to_Pmmol,     maximum=10000.0_rk)
      if (self%use_community_sinking) then
         call self%register_state_variable(self%id_dsnk, 'dsnk', 'mgC/m3', 'detritus sinking speed advector', minimum=1.0e-10_rk/sedy0, &
                                           initial_value=2.0_rk*Nmmol_to_Cmmol*Cmmol_to_Cmg*self%sinkDet)
      end if

      ! -------------------------------------------------------------------
      ! Register diagnostic variables
      ! -------------------------------------------------------------------
      call self%register_diagnostic_variable(self%id_primprod, 'primprod', 'mgC/m**3/s', &
         'gross primary production rate', output=output_time_step_averaged)
      call self%register_diagnostic_variable(self%id_secprod,  'secprod',  'mgC/m**3/s', &
         'secondary production rate',     output=output_time_step_averaged)
      call self%register_diagnostic_variable(self%id_netpp,    'netpp',    'mgC/m**3/s', &
         'net primary production rate',   output=output_time_step_averaged)

      if (self%turn_on_additional_diagnostics) then
         call self%register_diagnostic_variable(self%id_parmean_diag, 'parmean',  'W/m**2',       &
            'daily-mean photosynthetically active radiation', output=output_time_step_averaged)
         call self%register_diagnostic_variable(self%id_nlim,         'Nlim',     '-',            &
            'N-limitation on primary production',             output=output_time_step_averaged)
         call self%register_diagnostic_variable(self%id_plim,         'Plim',     '-',            &
            'P-limitation on primary production',             output=output_time_step_averaged)
         call self%register_diagnostic_variable(self%id_slim,         'Slim',     '-',            &
            'Si-limitation on primary production',            output=output_time_step_averaged)
         call self%register_diagnostic_variable(self%id_llim,         'Llim',     '-',            &
            'Light-limitation on primary production',         output=output_time_step_averaged)
         call self%register_diagnostic_variable(self%id_denit,        'denit',    'mmolN/m**3/s', &
            'denitrification rate',                           output=output_time_step_averaged)
         call self%register_diagnostic_variable(self%id_tbsout,       'botstrss', 'fill_later',   &
            'total bottom stress',                            source=source_do_bottom)
         if (self%use_community_sinking) then
            call self%register_diagnostic_variable(self%id_snkspd, 'snkspd', 'm/d', &
               'daily-mean detritus sinking speed', output=output_time_step_averaged)
         end if
         if (self%use_chl) then
            call self%register_diagnostic_variable(self%id_c2chl_fla, 'c2chl_fla', 'mgC/mgCHL', &
               'daily-mean C to CHL ratio for flagellates', output=output_time_step_averaged)
            call self%register_diagnostic_variable(self%id_c2chl_dia, 'c2chl_dia', 'mgC/mgCHL', &
               'daily-mean C to CHL ratio for diatoms',     output=output_time_step_averaged)
            if (self%use_cyanos) then
               call self%register_diagnostic_variable(self%id_c2chl_bg, 'c2chl_bg', 'mgC/mgCHL', &
                  'daily-mean C to CHL ratio for cyanobacteria', output=output_time_step_averaged)
            end if
            if (self%use_coccolithophores) then
               call self%register_diagnostic_variable(self%id_c2chl_cocco, 'c2chl_cocco', 'mgC/mgCHL', &
                  'daily-mean C to CHL ratio for coccolithophores', output=output_time_step_averaged)
            end if
         end if
         if (self%turn_on_additional_diagnostics_extras) then
            call self%register_diagnostic_variable(self%id_nlim_ps,   'NlimPs',   '-', &
               'N-limitation of small phytoplankton production',          output=output_time_step_averaged)
            call self%register_diagnostic_variable(self%id_nlim_pl,   'NlimPl',   '-', &
               'N-limitation of large phytoplankton production',          output=output_time_step_averaged)
            call self%register_diagnostic_variable(self%id_plim_ps,   'PlimPs',   '-', &
               'P-limitation of small phytoplankton production',          output=output_time_step_averaged)
            call self%register_diagnostic_variable(self%id_plim_pl,   'PlimPl',   '-', &
               'P-limitation of large phytoplankton production',          output=output_time_step_averaged)
            call self%register_diagnostic_variable(self%id_silim_pl,  'SilimPl',  '-', &
               'Si-limitation of large phytoplankton production',         output=output_time_step_averaged)
            call self%register_diagnostic_variable(self%id_nutlim_ps, 'NutlimPs', '-', &
               'nutrient limitation of small phytoplankton production',   output=output_time_step_averaged)
            call self%register_diagnostic_variable(self%id_nutlim_pl, 'NutlimPl', '-', &
               'nutrient limitation of large phytoplankton production',   output=output_time_step_averaged)
            call self%register_diagnostic_variable(self%id_llim_ps,   'LlimPs',   '-', &
               'light limitation of small phytoplankton production',      output=output_time_step_averaged)
            call self%register_diagnostic_variable(self%id_llim_pl,   'LlimPl',   '-', &
               'light limitation of large phytoplankton production',      output=output_time_step_averaged)
            if (self%use_coccolithophores) then
               call self%register_diagnostic_variable(self%id_nlim_cocco,   'NlimCocco',   '-', &
                  'N-limitation of coccolithophore production',           output=output_time_step_averaged)
               call self%register_diagnostic_variable(self%id_plim_cocco,   'PlimCocco',   '-', &
                  'P-limitation of coccolithophore production',           output=output_time_step_averaged)
               call self%register_diagnostic_variable(self%id_nutlim_cocco, 'NutlimCocco', '-', &
                  'nutrient limitation of coccolithophore production',    output=output_time_step_averaged)
               call self%register_diagnostic_variable(self%id_llim_cocco,   'LlimCocco',   '-', &
                  'light limitation of coccolithophore production',       output=output_time_step_averaged)
            end if
         end if
      end if

      ! -------------------------------------------------------------------
      ! Register dependencies
      ! -------------------------------------------------------------------
      call self%register_dependency(self%id_thickness, standard_variables%cell_thickness)
      call self%register_dependency(self%id_temp,      standard_variables%temperature)
      call self%register_dependency(self%id_salt,      standard_variables%practical_salinity)
      call self%register_dependency(self%id_par,       standard_variables%downwelling_photosynthetic_radiative_flux)
      call self%register_dependency(self%id_tbs,       standard_variables%bottom_stress)
      call self%register_dependency(self%id_sfpar,     standard_variables%surface_downwelling_photosynthetic_radiative_flux)
      ! temporal mean of light over the last 24 hours
      call self%register_dependency(self%id_parmean,   temporal_mean(self%id_par,   period=86400._rk, resolution=3600._rk))
      call self%register_dependency(self%id_meansfpar, temporal_mean(self%id_sfpar, period=86400._rk, resolution=3600._rk))

      if (self%couple_co2) then
         call self%register_state_dependency(self%id_dic, 'dic_target', 'mmol m-3', 'dic budget')
         call self%register_state_dependency(self%id_alk, 'alk_target', 'mmol m-3', 'alkalinity budget')
         if (self%use_coccolithophores) then
            call self%register_dependency(self%id_Om_cal, 'Om_cal_target', '-', 'calcite saturation')
         end if
      end if

      call self%register_dependency(self%id_lat,     standard_variables%latitude)
      call self%register_dependency(self%id_yearday, standard_variables%number_of_days_since_start_of_the_year)
      call self%register_dependency(self%id_icearea, standard_variables%ice_area_fraction)
      if (self%use_niva_ersem_oxygen_exchange) then
         call self%register_dependency(self%id_wind, standard_variables%wind_speed)
      end if

      return
   end subroutine initialize
!EOC

!-----------------------------------------------------------------------
!BOP
!
! !IROUTINE: Right hand sides of ECOSMO model
!
! !INTERFACE:
   subroutine do(self, _ARGUMENTS_DO_)
!
! !INPUT PARAMETERS:
      class (type_nersc_ecosmo_operational), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_
!
! !REVISION HISTORY:
!  Original author(s): Richard Hofmeister
!
! !LOCAL VARIABLES:
      real(rk) :: no3, nh4, pho, sil, t_sil, oxy, fla, dia
      real(rk) :: flachl, diachl, chl2c_fla, chl2c_dia
      real(rk) :: microzoo, mesozoo, opa, det, detf, dom
      real(rk) :: temp, temp_tdep, salt, par
      real(rk) :: frem, fremDOM, blight
      real(rk) :: Ts, Tl, Tcocco, etZs, etZl, om_excess
      real(rk) :: muPs_act, muPl_act, muCocco_act
      real(rk) :: Prod_Dia_Fla, Ps_prod, Pl_prod
      real(rk) :: Fs, Fl, ZlonPs, ZlonPl, ZsonD, ZsonDf, ZlonD, ZlonDf, ZsonPs, ZsonPl, ZlonZs
      real(rk) :: up_no3, up_nh4, up_n, up_pho, up_sil
      real(rk) :: f_O2pos, f_O2resp, f_denit, f_SO4resp, Onitr
      real(rk) :: rhs, dxxdet, dxxdetf, sinkdxxdet
      ! pre-computed pelagic fluxes (mg C m-3 s-1)
      real(rk) :: ProdPs, ProdPl, ProdBg, ProdNfixBg, ProdCocco
      real(rk) :: ExuPs, ExuPl, ExuBg, ExuCocco, ExuTot
      real(rk) :: mortPs, mortPl, mortBg, mortCocco
      real(rk) :: mortZs, mortZl, zprZs, zprZl
      real(rk) :: excrZs, excrZl, excrmin
      real(rk) :: ingZsP, ingZlP, egesZs, egesZl, egesDf, prodZs, prodZl
      real(rk) :: remdet, remdetf, remdom, remtot
      real(rk) :: nitrif_rate, nitrif, denit, dissO, dissC, rhs_caco3
      real(rk) :: mean_par, mean_surface_par
      real(rk) :: fla_loss = 1.0_rk
      real(rk) :: dia_loss = 1.0_rk
      real(rk) :: mic_loss = 1.0_rk
      real(rk) :: mes_loss = 1.0_rk
      real(rk) :: rhs_oxy, rhs_amm, rhs_nit

      ! 2024 additions
      real(rk) :: highMortPl, highMortPs, highMortZl, highMortZs, highMortCocco
      real(rk) :: sumgpp, sumnetpp

      ! 2025 additions from EU NECCTON project WP5
      real(rk) :: light_dep_mort
      real(rk) :: exu_dia, exu_fla, exu_cocco, exu_bg
      real(rk) :: rhs_dom
      real(rk) :: latitude, yearday, declination, day_length
      real, parameter :: pi = 3.14159265358979323846
      real(rk) :: inside_acos
      real(rk) :: scale_Rg

      ! cyanobacteria
      real(rk) :: bg, bgchl, chl2c_bg
      real(rk) :: Bg_fix
      real(rk) :: ZlonBg, ZsonBg
      real(rk) :: Bg_prod, Tbg
      real(rk) :: bg_loss = 1.0_rk

      ! community sinking
      real(rk) :: dsnk, mean_snkspd

      ! community-specific P-I curves
      real(rk) :: blightDIA, blightFLA, blightCYA, blightCOCCO

      ! coccolithophores + CaCO3
      real(rk) :: cocco, coccochl, chl2c_cocco, caco3
      real(rk) :: Cocco_prod
      real(rk) :: ZlonCocco, ZsonCocco
      real(rk) :: cocco_loss = 1.0_rk
      real(rk) :: caco3_loss = 1.0_rk
      real(rk) :: up_nh4_cocco, up_no3_cocco, up_pho_cocco, up_n_cocco
      real(rk) :: Pcaco3, Rstar, Lstar, Om_cal
!EOP
!-----------------------------------------------------------------------
!BOC
      _LOOP_BEGIN_

      ! -------------------------------------------------------------------
      ! Retrieve local state and environmental variables
      ! -------------------------------------------------------------------
      _GET_(self%id_temp, temp)
      _GET_(self%id_salt, salt)
      _GET_(self%id_par,  par)
      _GET_(self%id_no3,  no3)
      _GET_(self%id_nh4,  nh4)
      _GET_(self%id_pho,  pho)
      _GET_(self%id_sil,  sil)
      _GET_(self%id_dia,  dia)
      _GET_(self%id_fla,  fla)

      if (self%use_cyanos) then
         _GET_(self%id_bg, bg)
      else
         bg = 0.0_rk
      end if

      if (self%use_coccolithophores) then
         _GET_(self%id_cocco,  cocco)
         _GET_(self%id_caco3,  caco3)
         _GET_(self%id_Om_cal, Om_cal)
      end if

      if (self%use_chl) then
         _GET_(self%id_diachl, diachl)
         _GET_(self%id_flachl, flachl)
         if (self%use_coccolithophores) then
            _GET_(self%id_coccochl, coccochl)
         end if
         if (self%use_cyanos) then
            _GET_(self%id_bgchl, bgchl)
         end if
      end if

      if (self%use_community_sinking) then
         _GET_(self%id_dsnk, dsnk)
      end if

      _GET_(self%id_microzoo, microzoo)
      _GET_(self%id_mesozoo,  mesozoo)
      if (self%couple_ice) then
         _GET_(self%id_detf, detf)
      else
         detf = 0.0_rk
      end if
      _GET_(self%id_det, det)
      _GET_(self%id_dom, dom)
      _GET_(self%id_opa, opa)
      _GET_(self%id_oxy, oxy)
      _GET_(self%id_parmean, mean_par)
      _GET_HORIZONTAL_(self%id_meansfpar, mean_surface_par)
      _GET_SURFACE_(self%id_lat,          latitude) ! degN
      _GET_GLOBAL_(self%id_yearday,       yearday)  ! decimal day of the year

      ! -------------------------------------------------------------------
      ! Diel vertical migration (DVM) scaling (ineffective by default;
      ! controlled by scaleRg and KsLightDep in fabm.yaml)
      ! -------------------------------------------------------------------
      latitude    = latitude * pi / 180.0
      declination = 23.44 * pi / 180.0 * sin(2.0 * pi / 365.0 * (yearday - 81.0))
      inside_acos = max(-1.0_rk, min(1.0_rk, -tan(latitude) * tan(declination)))

      day_length = 24.0 / pi * acos(inside_acos)
      day_length = max(0.0_rk, min(24.0_rk, day_length))
      scale_Rg   = max(self%scaleRg, min(1.0_rk, (24.0_rk - day_length) / 24.0_rk))

      ! light-dependent mortality multiplier for mesozooplankton
      if (self%KsLightDep < 1.0e-18_rk) then
         light_dep_mort = 1.0_rk
      else
         light_dep_mort = par / (par + self%KsLightDep)
      end if

      ! -------------------------------------------------------------------
      ! Biomass extinction-protection loss switches (0 below threshold, 1 above)
      ! -------------------------------------------------------------------
      fla_loss = max(sign(-1.0_rk, fla - 0.5_rk),       0.0_rk) ! flagellates
      dia_loss = max(sign(-1.0_rk, dia - 0.5_rk),       0.0_rk) ! diatoms
      bg_loss  = max(sign(-1.0_rk, bg - 0.5_rk),        0.0_rk) ! cyanobacteria
      mic_loss = max(sign(-1.0_rk, microzoo - 0.05_rk), 0.0_rk) ! microzooplankton
      mes_loss = max(sign(-1.0_rk, mesozoo - 0.05_rk),  0.0_rk) ! mesozooplankton
      if (self%use_coccolithophores) then
         cocco_loss = max(sign(-1.0_rk, cocco - 0.5_rk), 0.0_rk) ! coccolithophores
         caco3_loss = max(sign(-1.0_rk, caco3 - 0.1_rk), 0.0_rk) ! caco3
      end if

      ! -------------------------------------------------------------------
      ! Temperature, nutrient, and light limitation factors
      ! -------------------------------------------------------------------
      ! Temperature-dependent organic matter remineralisation (Daewel & Schrum, 2013);
      ! labile DOM remineralises 10x faster than particulate detritus.
      frem    = self%reminD * (1._rk + 20._rk * (temp**2 / (13._rk**2 + temp**2)))
      fremDOM = 10.0_rk * frem

      ! Optional phytoplankton & zooplankton temperature scaling (use_temp_dependency):
      !   - Diatoms & flagellates: exponential Q10 anchored at Tref_Q10 (default 5 degC),
      !     with Q10(alfa) = 1.0 (Lacour et al., 2016, 2017) so mu*_act enters the P-I curve.
      !   - Coccolithophores: Fielding (2013) sub-linear power-law with cold cutoff TminCocco
      !     (1.5 degC) and community-mean reference TrefCocco (6.4 degC; Sett et al., 2014).
      !   - Microzoo & mesozoo: Q10 applied consistently to grazing, excretion, and mortality
      !     (Rose & Caron, 2007; Chen et al., 2012; Ikeda et al., 2001; Hirst & Bunker, 2003).
      if (self%use_temp_dependency) then
         temp_tdep = max(-2.0_rk, min(temp, 30.0_rk))
         Tl     = self%q10Pl**((temp_tdep - self%Tref_Q10) / 10.0_rk)
         Ts     = self%q10Ps**((temp_tdep - self%Tref_Q10) / 10.0_rk)
         Tcocco = (max(0.0_rk, temp_tdep - self%TminCocco) / (self%TrefCocco - self%TminCocco))**self%expCocco
         etZs   = self%q10Zs**((temp_tdep - self%Tref_Q10) / 10.0_rk)
         etZl   = self%q10Zl**((temp_tdep - self%Tref_Q10) / 10.0_rk)
      else
         Tl     = 1.0_rk
         Ts     = 1.0_rk
         Tcocco = 1.0_rk
         etZs   = 1.0_rk
         etZl   = 1.0_rk
      end if
      muPl_act    = self%muPl    * Tl
      muPs_act    = self%muPs    * Ts
      muCocco_act = self%muCocco * Tcocco

      ! Cyanobacteria growth is restricted to brackish water (S <= 10) and sufficient daily surface PAR
      if ((salt <= 10.0) .and. (mean_surface_par > self%bg_growth_minimum_daily_rad)) then
         Tbg = 1.0_rk / (1.0_rk + exp(self%TctrlBG * (self%TrefBG - temp)))
      else
         Tbg = 0.0_rk
      end if

      ! Michaelis-Menten nutrient limitation factors (with NH4 inhibition of NO3 uptake
      ! via exp(-psi*nh4), and a minimum silicate threshold SiUptLim for diatom uptake)
      up_nh4 = nh4 / (self%rNH4 + nh4)
      up_no3 = no3 / (self%rNO3 + no3) * exp(-self%psi * nh4)
      up_n   = up_nh4 + up_no3
      up_pho = pho / (self%rPO4 + pho)
      t_sil  = max(sil - self%SiUptLim, 0.0_rk)
      up_sil = t_sil / (self%rSi + t_sil)

      ! Fraction of gross primary production exuded as labile DOM under nutrient stress
      ! (inactive by default when exulim = 0 and qexcr = 0)
      exu_dia = min(1.0_rk, ((1.0_rk - min(up_n, up_pho, up_sil)) * self%exulim + self%qexcr)) * dia_loss
      exu_fla = min(1.0_rk, ((1.0_rk - min(up_n, up_pho))         * self%exulim + self%qexcr)) * fla_loss

      ! Coccolithophore-specific nutrient limitation (distinct half-saturation constants)
      if (self%use_coccolithophores) then
         up_nh4_cocco = nh4 / (self%rNH4cocco + nh4)
         up_no3_cocco = no3 / (self%rNO3cocco + no3) * exp(-self%psi * nh4)
         up_pho_cocco = pho / (self%rPO4cocco + pho)
         up_n_cocco   = up_nh4_cocco + up_no3_cocco
         exu_cocco    = min(1.0_rk, ((1.0_rk - min(up_n_cocco, up_pho_cocco)) * self%exulim + self%qexcr)) * cocco_loss
      else
         up_nh4_cocco = 0.0_rk
         up_no3_cocco = 0.0_rk
         up_pho_cocco = 0.0_rk
         up_n_cocco   = 0.0_rk
      end if

      ! Light limitation and Liebig-minimum growth factors (phi_j):
      ! use_chl_in_PI_curve = true uses Evans & Parslow (1985) with dynamic Chl:C and
      ! temperature-adjusted mu*_act (Q10(alfa) = 1.0; Lacour et al., 2016, 2017);
      ! otherwise falls back to the classic tanh(aa * PAR) formulation.
      if (self%use_chl_in_PI_curve) then
         blightFLA = max(((flachl/fla)*self%alfaPs*par) / sqrt(muPs_act**2 + (flachl/fla)**2 * self%alfaPs**2 * (par**2)), 0.0_rk)
         blightDIA = max(((diachl/dia)*self%alfaPl*par) / sqrt(muPl_act**2 + (diachl/dia)**2 * self%alfaPl**2 * (par**2)), 0.0_rk)
         Ps_prod   = min(blightFLA, up_n, up_pho)
         Pl_prod   = min(blightDIA, up_n, up_pho, up_sil)
         if (self%use_coccolithophores) then
            ! Guard 0/0 when Fielding cold cutoff sets muCocco_act = 0 in dark polar water
            if (muCocco_act > 1.0e-18_rk .and. par > 0.0_rk) then
               blightCOCCO = max(((coccochl/cocco)*self%alfaCocco*par) / sqrt(muCocco_act**2 + (coccochl/cocco)**2 * self%alfaCocco**2 * (par**2)), 0.0_rk)
            else
               blightCOCCO = 0.0_rk
            end if
            Cocco_prod  = min(blightCOCCO, up_n_cocco, up_pho_cocco)
         end if
         if (self%use_cyanos) then
            if (self%muBG > 1.0e-18_rk .and. par > 0.0_rk) then
               blightCYA = max(((bgchl/bg)*self%alfaBG*par) / sqrt(self%muBG**2 + (bgchl/bg)**2 * self%alfaBG**2 * (par**2)), 0.0_rk)
            else
               blightCYA = 0.0_rk
            end if
         end if
      else
         blight    = max(tanh(self%aa * par), 0.0_rk)
         blightFLA = blight
         blightDIA = blight
         blightCYA = blight
         Ps_prod   = min(blight, up_n, up_pho)
         Pl_prod   = min(blight, up_n, up_pho, up_sil)
         if (self%use_coccolithophores) then
            blightCOCCO = max(tanh(self%aaCocco * par), 0.0_rk)
            Cocco_prod  = min(blightCOCCO, up_n_cocco, up_pho_cocco)
         end if
      end if

      ! -------------------------------------------------------------------
      ! Pre-computed pelagic fluxes (mg C m-3 s-1)
      ! -------------------------------------------------------------------

      ! primary production and exudation
      ProdPs       = muPs_act * Ps_prod * fla
      ProdPl       = muPl_act * Pl_prod * dia
      Prod_Dia_Fla = ProdPl + ProdPs
      ExuPs        = ProdPs * exu_fla
      ExuPl        = ProdPl * exu_dia

      if (self%use_coccolithophores) then
         ProdCocco = muCocco_act * Cocco_prod * cocco
         ExuCocco  = ProdCocco * exu_cocco
      else
         ProdCocco = 0.0_rk
         ExuCocco  = 0.0_rk
      end if

      if (self%use_cyanos) then
         Bg_prod = Tbg * min(blightCYA, up_n, up_pho)
         exu_bg  = min(1.0_rk, ((1.0_rk - min(up_n, up_pho)) * self%exulim + self%qexcr)) * bg_loss
         if (mean_par > self%nfixation_minimum_daily_par) then
            Bg_fix = Tbg * min(blightCYA, up_pho) - Bg_prod
         else
            Bg_fix = 0.0_rk
         end if
         ProdBg     = self%muBG * Bg_prod * bg
         ProdNfixBg = self%muBG * Bg_fix  * bg
         ExuBg      = (ProdBg + ProdNfixBg) * exu_bg
      else
         ProdBg     = 0.0_rk
         ProdNfixBg = 0.0_rk
         ExuBg      = 0.0_rk
      end if
      ExuTot = ExuPs + ExuPl + ExuBg + ExuCocco

      ! Dynamic chlorophyll-a synthesis ratio (Geider et al., 1997):
      ! allocates more Chl under low light / nutrient-replete conditions, clamped to [MINchl2c, MAXchl2c].
      ! The 0.01 floor on specific growth and par > 1e-12 dark guard prevent 0/0 NaNs in polar night
      ! (including when Fielding cold cutoff sets muCocco_act = 0 at T <= TminCocco).
      if (self%use_chl) then
         if (par > 1.0e-12_rk) then
            chl2c_fla = self%MAXchl2cPs * max(0.01_rk, Ps_prod) * muPs_act * fla / max(self%alfaPs * par * flachl, 1.0e-20_rk)
            chl2c_dia = self%MAXchl2cPl * max(0.01_rk, Pl_prod) * muPl_act * dia / max(self%alfaPl * par * diachl, 1.0e-20_rk)
         else
            chl2c_fla = self%MAXchl2cPs
            chl2c_dia = self%MAXchl2cPl
         end if
         chl2c_fla = min(self%MAXchl2cPs, max(self%MINchl2cPs, chl2c_fla))
         chl2c_dia = min(self%MAXchl2cPl, max(self%MINchl2cPl, chl2c_dia))
         if (self%use_cyanos) then
            if (par > 1.0e-12_rk) then
               chl2c_bg = self%MAXchl2cBG * max(0.01_rk, Bg_prod) * self%muBG * bg / max(self%alfaBG * par * bgchl, 1.0e-20_rk)
            else
               chl2c_bg = self%MAXchl2cBG
            end if
            chl2c_bg = min(self%MAXchl2cBG, max(self%MINchl2cBG, chl2c_bg))
         end if
         if (self%use_coccolithophores) then
            if (par > 1.0e-12_rk .and. muCocco_act > 1.0e-18_rk) then
               chl2c_cocco = self%MAXchl2cCocco * max(0.01_rk, Cocco_prod) * muCocco_act * cocco / max(self%alfaCocco * par * coccochl, 1.0e-20_rk)
            else
               chl2c_cocco = self%MAXchl2cCocco
            end if
            chl2c_cocco = min(self%MAXchl2cCocco, max(self%MINchl2cCocco, chl2c_cocco))
         end if
      end if

      ! Zooplankton available food pools (Fs: microzoo, Fl: mesozoo) and Holling Type III grazing fluxes:
      ! quadratic prey response prey^2 / (Rg^2 + F^2) provides low-biomass prey refuge;
      ! predator biomass is folded directly into Zson*/Zlon* so all fluxes are in [mg C m-3 s-1].
      Fs = self%prefZsPs * fla + self%prefZsPl * dia + self%prefZsD * det
      Fl = self%prefZlPs * fla + self%prefZlPl * dia + self%prefZlZs * microzoo + self%prefZlD * det
      if (self%couple_ice) then
         Fs = Fs + self%prefZsD * detf
         Fl = Fl + self%prefZlD * detf
      end if
      if (self%use_cyanos) then
         Fs = Fs + self%prefZsBG * bg
         Fl = Fl + self%prefZlBG * bg
      end if
      if (self%use_coccolithophores) then
         Fs = Fs + self%prefZsCocco * cocco
         Fl = Fl + self%prefZlCocco * cocco
      end if

      ZsonPs = fla_loss * etZs * self%GrZsP * self%prefZsPs * fla**2 / (self%RgZs**2 + Fs**2) * microzoo
      ZsonPl = dia_loss * etZs * self%GrZsP * self%prefZsPl * dia**2 / (self%RgZs**2 + Fs**2) * microzoo
      ZsonD  =            etZs * self%GrZsP * self%prefZsD  * det**2 / (self%RgZs**2 + Fs**2) * microzoo
      if (self%couple_ice) then
         ZsonDf =         etZs * self%GrZsP * self%prefZsD  * detf**2 / (self%RgZs**2 + Fs**2) * microzoo
      else
         ZsonDf = 0.0_rk
      end if

      ZlonPs = fla_loss * etZl * self%GrZlP * self%prefZlPs * fla**2 / ((self%RgZl*scale_Rg)**2 + Fl**2) * mesozoo
      ZlonPl = dia_loss * etZl * self%GrZlP * self%prefZlPl * dia**2 / ((self%RgZl*scale_Rg)**2 + Fl**2) * mesozoo
      ZlonD  =            etZl * self%GrZlP * self%prefZlD  * det**2 / ((self%RgZl*scale_Rg)**2 + Fl**2) * mesozoo
      if (self%couple_ice) then
         ZlonDf =         etZl * self%GrZlP * self%prefZlD  * detf**2 / ((self%RgZl*scale_Rg)**2 + Fl**2) * mesozoo
      else
         ZlonDf = 0.0_rk
      end if
      ZlonZs = mic_loss * etZl * self%GrZlZ * self%prefZlZs * microzoo**2 / ((self%RgZl*scale_Rg)**2 + Fl**2) * mesozoo

      if (self%use_cyanos) then
         ZsonBg = bg_loss * etZs * self%GrBG * self%prefZsBG * bg**2 / (self%RgZs**2 + Fs**2) * microzoo
         ZlonBg = bg_loss * etZl * self%GrBG * self%prefZlBG * bg**2 / ((self%RgZl*scale_Rg)**2 + Fl**2) * mesozoo
      else
         ZsonBg = 0.0_rk
         ZlonBg = 0.0_rk
      end if

      if (self%use_coccolithophores) then
         ZsonCocco = cocco_loss * etZs * self%GrZsCocco * self%prefZsCocco * cocco**2 / (self%RgZs**2 + Fs**2) * microzoo
         ZlonCocco = cocco_loss * etZl * self%GrZlCocco * self%prefZlCocco * cocco**2 / ((self%RgZl*scale_Rg)**2 + Fl**2) * mesozoo
      else
         ZsonCocco = 0.0_rk
         ZlonCocco = 0.0_rk
      end if

      ! ingestion, secondary production, and egestion
      ingZsP = ZsonPs + ZsonPl + ZsonBg + ZsonCocco
      ingZlP = ZlonPs + ZlonPl + ZlonBg + ZlonZs + ZlonCocco

      prodZs = self%gammaZsp * ingZsP + self%gammaZd * (ZsonD + ZsonDf)
      prodZl = self%gammaZlp * ingZlP + self%gammaZd * (ZlonD + ZlonDf)

      egesZs = (1.0_rk - self%gammaZsp) * ingZsP + (1.0_rk - self%gammaZd) * ZsonD
      egesZl = (1.0_rk - self%gammaZlp) * ingZlP + (1.0_rk - self%gammaZd) * ZlonD
      egesDf = (1.0_rk - self%gammaZd) * (ZsonDf + ZlonDf)

      ! Mutually exclusive pelagic redox regime switches and nitrification rate:
      !   oxy > 0             -> oxic respiration + nitrification (f_O2pos = 1)
      !   oxy <= 0 & no3 > 0  -> suboxic denitrification, 5x NO3 demand per N-equiv remineralised (f_denit = 1)
      !   oxy <= 0 & no3 <= 0 -> anoxic sulfate reduction tracked as negative O2 equivalents (f_SO4resp = 1)
      !   f_O2resp = f_O2pos + f_SO4resp applies O2-equivalent respiration to both oxic and sulfidic regimes.
      Onitr       = 0.01_rk * O2ml_l_to_O2mmol_m3 ! Neumann et al. (2002) half-sat (0.01 ml O2/L -> mmol O2/m3)
      nitrif_rate = 0.0_rk
      f_O2pos     = 0.0_rk
      f_denit     = 0.0_rk
      f_SO4resp   = 0.0_rk
      if (oxy > 0.0_rk) then
         nitrif_rate = 0.1_rk/secs_pr_day * exp(temp*0.11_rk) * oxy/(Onitr+oxy)
         f_O2pos     = 1.0_rk
      else
         if (no3 > 0.0_rk) then
            f_denit   = 1.0_rk
         else
            f_SO4resp = 1.0_rk
         end if
      end if
      f_O2resp = f_O2pos + f_SO4resp

      ! Mortality (linear + saturating high-biomass term m2*B/(B+Km2)), zooplankton excretion,
      ! and linear top-predator closure (zpr) fluxes [mg C m-3 s-1]
      highMortPs = self%m2Ps * (fla / (fla + self%Km2Ps))
      highMortPl = self%m2Pl * (dia / (dia + self%Km2Pl))
      highMortZs = self%m2Zs * (microzoo / (microzoo + self%Km2Zs))
      highMortZl = self%m2Zl * (mesozoo / (mesozoo + self%Km2Zl)) * light_dep_mort

      mortPs = (self%mPs + highMortPs) * fla_loss * fla
      mortPl = (self%mPl + highMortPl) * dia_loss * dia
      if (self%use_cyanos) then
         mortBg = self%mBG * bg_loss * bg
      else
         mortBg = 0.0_rk
      end if
      if (self%use_coccolithophores) then
         highMortCocco = self%mort2Cocco * (cocco / (cocco + self%Km2Cocco))
         mortCocco     = (self%mortCocco + highMortCocco) * cocco_loss * cocco
      else
         mortCocco = 0.0_rk
      end if

      mortZs  = etZs * (self%mZs + highMortZs) * mic_loss * microzoo
      mortZl  = etZl * (self%mZl * max(0.5_rk, light_dep_mort) + highMortZl) * mes_loss * mesozoo
      excrZs  = etZs * self%excZs * mic_loss * microzoo
      excrZl  = etZl * self%excZl * mes_loss * mesozoo
      excrmin = excrZs + excrZl
      zprZs   = self%zpr * mic_loss * microzoo
      zprZl   = self%zpr * mes_loss * mesozoo

      ! detritus/DOM remineralisation, nitrification, denitrification, opal dissolution
      remdet = frem * det
      if (self%couple_ice) then
         remdetf = frem * detf
      else
         remdetf = 0.0_rk
      end if
      remdom = fremDOM * dom
      remtot = remdet + remdetf + remdom
      nitrif = nitrif_rate * nh4
      denit  = 5.0_rk * f_denit * remtot
      dissO  = self%regenSi * opa

      ! Calcite (CaCO3) production and dissolution:
      ! Rain ratio Rstar scales with calcite oversaturation (Om_cal > 1) and temperature;
      ! calcite enters detrital CaCO3 from non-DOM coccolithophore mortality (1-frr) and
      ! undissolved grazed calcite (1-fdissC). Undersaturated dissolution follows Keir (1980).
      if (self%use_coccolithophores) then
         om_excess = max(0.0_rk, Om_cal - 1.0_rk)
         Rstar     = self%Rain0 * (om_excess / (om_excess + self%Kcalom))
         Rstar     = Rstar * (max(temp, 0.0_rk) / (2.0_rk + max(temp, 0.0_rk)))
         Pcaco3    = Rstar * ((1.0_rk - self%frr) * mortCocco &
                            + (1.0_rk - self%fdissC) * (ZsonCocco + ZlonCocco))
         Lstar     = self%calcDis * max(1.0_rk - Om_cal, 0.0_rk)**self%ndissC
         dissC     = Lstar * caco3
         rhs_caco3 = Pcaco3 - dissC
      else
         Pcaco3    = 0.0_rk
         dissC     = 0.0_rk
         rhs_caco3 = 0.0_rk
      end if

      ! -------------------------------------------------------------------
      ! Right-hand sides (ODE assembly from pre-computed fluxes)
      ! -------------------------------------------------------------------

      ! phytoplankton
      _SET_ODE_(self%id_fla, ProdPs - ExuPs - mortPs - ZsonPs - ZlonPs)
      _SET_ODE_(self%id_dia, ProdPl - ExuPl - mortPl - ZsonPl - ZlonPl)
      if (self%use_cyanos) then
         _SET_ODE_(self%id_bg, ProdBg + ProdNfixBg - ExuBg - mortBg - ZsonBg - ZlonBg)
      end if
      if (self%use_coccolithophores) then
         _SET_ODE_(self%id_cocco, ProdCocco - ExuCocco - mortCocco - ZsonCocco - ZlonCocco)
      end if

      ! chlorophyll-a
      if (self%use_chl) then
         rhs = (ProdPs - ExuPs) * chl2c_fla - (mortPs + ZsonPs + ZlonPs) * flachl / fla
         _SET_ODE_(self%id_flachl, rhs)
         rhs = (ProdPl - ExuPl) * chl2c_dia - (mortPl + ZsonPl + ZlonPl) * diachl / dia
         _SET_ODE_(self%id_diachl, rhs)
         if (self%use_cyanos) then
            rhs = (ProdBg + ProdNfixBg - ExuBg) * chl2c_bg - (mortBg + ZsonBg + ZlonBg) * bgchl / bg
            _SET_ODE_(self%id_bgchl, rhs)
         end if
         if (self%use_coccolithophores) then
            rhs = (ProdCocco - ExuCocco) * chl2c_cocco - (mortCocco + ZsonCocco + ZlonCocco) * coccochl / cocco
            _SET_ODE_(self%id_coccochl, rhs)
         end if
      end if

      ! microzooplankton & mesozooplankton
      _SET_ODE_(self%id_microzoo, prodZs - mortZs - excrZs - zprZs - ZlonZs)
      _SET_ODE_(self%id_mesozoo,  prodZl - mortZl - excrZl - zprZl)

      ! detritus
      dxxdet = egesZs + egesZl + mortZs + mortZl + mortPs + mortPl + mortBg + mortCocco
      rhs    = (1.0_rk - self%frr) * dxxdet - ZsonD - ZlonD - remdet
      _SET_ODE_(self%id_det, rhs)

      dxxdetf = egesDf
      if (self%couple_ice) then
         rhs = (1.0_rk - self%frr) * dxxdetf - ZsonDf - ZlonDf - remdetf
         _SET_ODE_(self%id_detf, rhs)
      end if

      if (self%use_community_sinking) then
         ! community-dependent sinking rate: dsnk/det is the calculated detritus sinking speed
         ! assumption: unassimilated food uses detritus sinking rates from the prey, not the predator
         mean_snkspd = dsnk / max(det, 1.0e-10_rk)
         sinkdxxdet = (1.0_rk - self%gammaZsp) * (ZsonPs * self%sinkFlaD + ZsonPl * self%sinkDiaD &
                                                + ZsonBg * self%sinkBgD  + ZsonCocco * self%sinkCoccoD) &
                    + (1.0_rk - self%gammaZd)  * ZsonD * mean_snkspd &
                    + (1.0_rk - self%gammaZlp) * (ZlonPs * self%sinkFlaD + ZlonPl * self%sinkDiaD &
                                                + ZlonBg * self%sinkBgD  + ZlonZs * self%sinkMicD &
                                                + ZlonCocco * self%sinkCoccoD) &
                    + (1.0_rk - self%gammaZd)  * ZlonD * mean_snkspd &
                    + mortZs    * self%sinkMicD &
                    + mortZl    * self%sinkMesD &
                    + mortPs    * self%sinkFlaD &
                    + mortPl    * self%sinkDiaD &
                    + mortBg    * self%sinkBgD &
                    + mortCocco * self%sinkCoccoD

         rhs = (1.0_rk - self%frr) * sinkdxxdet - (ZsonD + ZlonD) * mean_snkspd - frem * dsnk
         _SET_ODE_(self%id_dsnk, rhs)
      end if

      ! labile dissolved organic matter
      rhs_dom = self%frr * (dxxdet + dxxdetf) - remdom + ExuTot
      _SET_ODE_(self%id_dom, rhs_dom)

      ! nitrate
      rhs_nit = -(up_no3 + 0.5e-10_rk)/(up_n + 1.0e-10_rk) * (Prod_Dia_Fla + ProdBg) &
                - (up_no3_cocco + 0.5e-10_rk)/(up_n_cocco + 1.0e-10_rk) * ProdCocco &
                + nitrif - denit
      _SET_ODE_(self%id_no3, rhs_nit)

      ! ammonium
      rhs_amm = -(up_nh4 + 0.5e-10_rk)/(up_n + 1.0e-10_rk) * (Prod_Dia_Fla + ProdBg) &
                - (up_nh4_cocco + 0.5e-10_rk)/(up_n_cocco + 1.0e-10_rk) * ProdCocco &
                + excrmin + remtot - nitrif
      _SET_ODE_(self%id_nh4, rhs_amm)

      ! phosphate
      _SET_ODE_(self%id_pho, -(Prod_Dia_Fla + ProdCocco + ProdBg + ProdNfixBg) + excrmin + remtot)

      ! silicate & opal (ExuPl is dissolved organic exudation, not silicified frustules;
      ! net diatom Si uptake equals net biomass growth ProdPl - ExuPl for exact Si conservation)
      _SET_ODE_(self%id_sil, -(ProdPl - ExuPl) + dissO)
      _SET_ODE_(self%id_opa, mortPl + ZsonPl + ZlonPl - dissO)

      ! Oxygen [mmol O2 m-3 s-1]:
      ! Photosynthetic O2:N stoichiometry is 6.625 on NH4, 8.125 on NO3 (+1.5 from NO3 reduction),
      ! and 7.375 on N2 fixation (+0.75 from N2 -> NH3 reduction);
      ! nitrification consumes 2 mol O2 per mol NH4 oxidised.
      rhs_oxy = ((6.625_rk*up_nh4 + 8.125_rk*up_no3 + 1.0e-10_rk)/(up_n + 1.0e-10_rk) * (Prod_Dia_Fla + ProdBg) &
               + (6.625_rk*up_nh4_cocco + 8.125_rk*up_no3_cocco + 1.0e-10_rk)/(up_n_cocco + 1.0e-10_rk) * ProdCocco &
               + 7.375_rk * ProdNfixBg &
               - f_O2pos  * 6.625_rk * excrmin &
               - f_O2resp * 6.625_rk * remtot &
               - 2.0_rk * nitrif) * Cmmol_to_Nmmol * Cmg_to_Cmmol
      _SET_ODE_(self%id_oxy, rhs_oxy)

      ! CaCO3
      if (self%use_coccolithophores) then
         _SET_ODE_(self%id_caco3, rhs_caco3)
      end if

      ! Carbonate dynamics [mmol m-3 s-1]:
      ! DIC tracks net respiration minus primary production and net calcification (rhs_caco3);
      ! ALK tracks +NH4 - NO3 transformations, anoxic H2S alkalinity gain (-0.5*rhs_oxy when oxy<=0),
      ! and -2 mol ALK per mol CaCO3 precipitated.
      if (self%couple_co2) then
         rhs = Cmg_to_Cmmol * (excrmin + remtot - Prod_Dia_Fla - ProdBg - ProdNfixBg - ProdCocco - rhs_caco3)
         _SET_ODE_(self%id_dic, rhs)

         rhs = Cmg_to_Cmmol * (rhs_amm - rhs_nit) * Cmmol_to_Nmmol &
             - 0.5_rk * rhs_oxy * (1.0_rk - f_O2pos) &
             - Cmg_to_Cmmol * 2.0_rk * rhs_caco3
         _SET_ODE_(self%id_alk, rhs)
      end if

      ! -------------------------------------------------------------------
      ! Export diagnostic variables
      ! -------------------------------------------------------------------
      ! Auxiliary diagnostic NPP estimate (does not enter state ODEs; ECOSMO
      ! has no explicit phytoplankton respiration term and mu* are calibrated
      ! to net growth rates, so primprod matches DIC uptake / O2 production).
      ! Note for future consideration: 0.1/sedy0 subtracts 10% d-1 of total
      ! biomass (unscaled by T and ignoring ExuTot), which is ~3-5x larger
      ! than typical basal dark respiration (~0.02 d-1) and can strongly
      ! depress depth-integrated netpp in cold/deep waters.
      sumgpp   = Prod_Dia_Fla + ProdBg + ProdNfixBg + ProdCocco
      sumnetpp = sumgpp - 0.1_rk/sedy0 * (dia + fla)
      if (self%use_cyanos) then
         sumnetpp = sumnetpp - 0.1_rk/sedy0 * bg
      end if
      if (self%use_coccolithophores) then
         sumnetpp = sumnetpp - 0.1_rk/sedy0 * cocco
      end if

      _SET_DIAGNOSTIC_(self%id_primprod, sumgpp)
      _SET_DIAGNOSTIC_(self%id_netpp,    sumnetpp)
      _SET_DIAGNOSTIC_(self%id_secprod,  prodZl + prodZs)

      if (self%turn_on_additional_diagnostics) then
         _SET_DIAGNOSTIC_(self%id_parmean_diag, mean_par)
         _SET_DIAGNOSTIC_(self%id_denit,        denit * Cmmol_to_Nmmol * Cmg_to_Cmmol)

         ! CAGLAR: nutrient limitation diagnostics do not include coccolithophores
         _SET_DIAGNOSTIC_(self%id_nlim, up_n)
         _SET_DIAGNOSTIC_(self%id_plim, up_pho)
         _SET_DIAGNOSTIC_(self%id_slim, up_sil)
         if (self%use_chl_in_PI_curve) then
            if (self%use_coccolithophores) then
               _SET_DIAGNOSTIC_(self%id_llim, (blightFLA + blightDIA + blightCOCCO)/3.)
            else
               _SET_DIAGNOSTIC_(self%id_llim, (blightFLA + blightDIA)/2.) ! cyanobacteria not included
            end if
         else
            _SET_DIAGNOSTIC_(self%id_llim, blight)
         end if

         if (self%use_community_sinking) then
            _SET_DIAGNOSTIC_(self%id_snkspd, mean_snkspd*sedy0) ! m d-1
         end if

         if (self%use_chl) then
            _SET_DIAGNOSTIC_(self%id_c2chl_fla, 1.0_rk/chl2c_fla)
            _SET_DIAGNOSTIC_(self%id_c2chl_dia, 1.0_rk/chl2c_dia)
            if (self%use_cyanos) then
               _SET_DIAGNOSTIC_(self%id_c2chl_bg, 1.0_rk/chl2c_bg)
            end if
            if (self%use_coccolithophores) then
               _SET_DIAGNOSTIC_(self%id_c2chl_cocco, 1.0_rk/chl2c_cocco)
            end if
         end if

         if (self%turn_on_additional_diagnostics_extras) then
            _SET_DIAGNOSTIC_(self%id_nlim_ps,   up_n)
            _SET_DIAGNOSTIC_(self%id_nlim_pl,   up_n)
            _SET_DIAGNOSTIC_(self%id_plim_ps,   up_pho)
            _SET_DIAGNOSTIC_(self%id_plim_pl,   up_pho)
            _SET_DIAGNOSTIC_(self%id_silim_pl,  up_sil)
            _SET_DIAGNOSTIC_(self%id_nutlim_ps, min(up_n, up_pho))
            _SET_DIAGNOSTIC_(self%id_nutlim_pl, min(up_n, up_pho, up_sil))
            _SET_DIAGNOSTIC_(self%id_llim_ps,   blightFLA)
            _SET_DIAGNOSTIC_(self%id_llim_pl,   blightDIA)
            if (self%use_coccolithophores) then
               _SET_DIAGNOSTIC_(self%id_nlim_cocco,   up_n_cocco)
               _SET_DIAGNOSTIC_(self%id_plim_cocco,   up_pho_cocco)
               _SET_DIAGNOSTIC_(self%id_nutlim_cocco, min(up_n_cocco, up_pho_cocco))
               _SET_DIAGNOSTIC_(self%id_llim_cocco,   blightCOCCO)
            end if
         end if
      end if

      _LOOP_END_
   end subroutine do
!EOC

!-----------------------------------------------------------------------
!BOP
!
! !IROUTINE: Surface fluxes for the ECOSMO model
!
! !INTERFACE:
   subroutine do_surface(self, _ARGUMENTS_DO_SURFACE_)
      class (type_nersc_ecosmo_operational), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_SURFACE_
!
! !LOCAL VARIABLES:
      real(rk) :: o2flux, T, tr, S, o2sat, oxy
      real(rk) :: pho, par, bg
      real(rk) :: icearea
      real(rk) :: wnd, OSAT, ko2o, sc
!EOP
!-----------------------------------------------------------------------
!BOC
      _HORIZONTAL_LOOP_BEGIN_

      _GET_(self%id_temp, T)
      _GET_(self%id_salt, S)
      _GET_(self%id_oxy,  oxy)
      _GET_(self%id_par,  par)
      _GET_(self%id_pho,  pho)
      _GET_SURFACE_(self%id_icearea, icearea)

      if (self%use_cyanos) then
         _GET_(self%id_bg, bg)
      else
         bg = 0.0_rk
      end if

      ! Air-sea O2 gas exchange [mmol O2 m-2 s-1]:
      !   true  -> wind-driven Wanninkhof (2014) piston velocity + Weiss (1970) saturation (NIVA ERSEM)
      !   false -> constant 1 m/d piston velocity + Benson & Krause (1984) saturation (Daewel & Schrum, 2013)
      ! Both options scale the open-water transfer velocity by (1 - icearea).
      if (self%use_niva_ersem_oxygen_exchange) then
         _GET_SURFACE_(self%id_wind, wnd)
         ! NIVA ERSEM oxygen exchange
         T    = max(min(T, 40.0_rk), -2.0_rk)
         S    = max(S,   0.0_rk)
         wnd  = max(wnd, 0.0_rk)
         OSAT = oxygen_saturation_concentration(self, T, S)

         ! Schmidt number for O2 following Wanninkhof (2014)
         sc = 1920.4_rk - 135.6_rk*T + 5.2122_rk*T**2 - 0.10939_rk*T**3 + 0.00093777_rk*T**4

         ko2o = 0.251_rk * (wnd**2) * (sc/660._rk)**(-0.5_rk) ! Wanninkhof (2014)
         ko2o = ko2o / 360000._rk                              ! cm/hr -> m/s

         ! ice area must be set to 0.0 for ocean by the physics model
         ko2o   = max(0.0_rk, min(1.0_rk, 1.0_rk - icearea)) * ko2o
         o2flux = ko2o * (OSAT - oxy)
      else
         ! Daewel & Schrum (2013) oxygen exchange
         ! Oxygen saturation in micromol/L (Benson & Krause, 1984)
         tr    = 1.0_rk / (T + 273.15_rk)
         o2sat = exp(- 135.90205_rk              &
                     + (1.575701d05) * tr        &
                     - (6.642308d07) * tr**2     &
                     + (1.243800d10) * tr**3     &
                     - (8.621949d11) * tr**4     &
                     - S * (0.017674_rk - 10.754_rk*tr + 2140.7_rk*tr**2))
         o2flux = 1._rk/secs_pr_day * (o2sat - oxy) * max(0.0_rk, min(1.0_rk, 1.0_rk - icearea))
      end if

      _SET_SURFACE_EXCHANGE_(self%id_oxy, o2flux)
      _SET_SURFACE_EXCHANGE_(self%id_no3, self%surface_deposition_no3)
      _SET_SURFACE_EXCHANGE_(self%id_nh4, self%surface_deposition_nh4)
      _SET_SURFACE_EXCHANGE_(self%id_pho, self%surface_deposition_pho)
      _SET_SURFACE_EXCHANGE_(self%id_sil, self%surface_deposition_sil)

      _HORIZONTAL_LOOP_END_
   end subroutine do_surface
!EOC

!-----------------------------------------------------------------------
!BOP
!
! !IROUTINE: Bottom fluxes for the ECOSMO model
!
! !INTERFACE:
   subroutine do_bottom(self, _ARGUMENTS_DO_BOTTOM_)
      class (type_nersc_ecosmo_operational), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_BOTTOM_
!
! !LOCAL VARIABLES:
      real(rk) :: temp, tbs, oxy, no3, det, detf, opa, sed1, sed2, sed3
      real(rk) :: pho, Rds, Rsd, Rsa, Rsdenit, Rsa_p, yt1, yt2
      real(rk) :: rhs, oxy_flux, alk_flux
      real(rk) :: f_O2pos, f_denit, f_SO4resp
      ! pre-computed benthic fluxes (mg C m-2 s-1, except oxy_flux in mmol O2 m-2 s-1)
      real(rk) :: resusp_sed1, resusp_sed2, resusp_sed4
      real(rk) :: bur_sed1, bur_sed2, bur_sed4
      real(rk) :: remSED_oxic, remSED_anoxic, remSED_tot
      real(rk) :: nh4_flux, denitSED, dissSED_opa, dissSED_caco3, releaseP
      real(rk) :: thickness
      real(rk) :: opal_sedimentation, det_sedimentation, detf_sedimentation, caco3_sedimentation, dsnk_sedimentation
      real(rk) :: long_time_step_for_assumed_sedimentation_flux = 200.0_rk
      real(rk) :: dsnk
      real(rk) :: caco3, sed4
!EOP
!-----------------------------------------------------------------------
!BOC
      _HORIZONTAL_LOOP_BEGIN_

      ! -------------------------------------------------------------------
      ! Retrieve bottom-layer and sediment state variables
      ! -------------------------------------------------------------------
      _GET_(self%id_thickness, thickness)
      _GET_(self%id_temp,      temp)
      _GET_(self%id_oxy,       oxy)
      if (self%couple_ice) then
         _GET_(self%id_detf, detf)
      else
         detf = 0.0_rk
      end if
      _GET_(self%id_det, det)
      _GET_(self%id_opa, opa)
      _GET_(self%id_no3, no3)
      if (self%use_community_sinking) then
         _GET_(self%id_dsnk, dsnk)
      end if
      if (self%use_coccolithophores) then
         _GET_(self%id_caco3, caco3)
      end if
      _GET_HORIZONTAL_(self%id_sed1, sed1)
      _GET_HORIZONTAL_(self%id_sed2, sed2)
      _GET_HORIZONTAL_(self%id_sed3, sed3)
      if (self%use_coccolithophores) then
         _GET_HORIZONTAL_(self%id_sed4, sed4)
      end if
      _GET_HORIZONTAL_(self%id_tbs, tbs)

      ! -------------------------------------------------------------------
      ! Redox regime switches, shear stress, and remineralisation rates
      ! (4 benthic pools: sed1=organic C/N, sed2=opal Si, sed3=adsorbed P, sed4=CaCO3)
      ! -------------------------------------------------------------------
      f_O2pos     = 0.0_rk
      f_denit     = 0.0_rk
      f_SO4resp   = 0.0_rk
      if (oxy > 0.0_rk) then
         f_O2pos  = 1.0_rk
      else
         if (no3 > 0.0_rk) then
            f_denit   = 1.0_rk
         else
            f_SO4resp = 1.0_rk
         end if
      end if

      ! Critical bottom shear stress: mutually exclusive resuspension (tbs >= crBotStr)
      ! vs. sedimentation (tbs < crBotStr); resuspension saturates at self%resuspRt for tbs >= 2
      if (tbs >= self%crBotStr) then
         Rsd = min(self%resuspRt, self%resuspRt * tbs**2 / 4.0_rk)
         Rds = 0.0_rk
      else
         Rsd = 0.0_rk
         Rds = self%sedimRt
      end if

      ! Temperature-dependent benthic organic remineralisation rates:
      ! Under oxic conditions (oxy > 0), total sed1 C/P mineralisation is 2*Rsa*sed1:
      ! half (Rsa*sed1) is released as NH4 and half is lost to coupled benthic nitrification-denitrification.
      if (oxy > 0.0_rk) then
         Rsa     = self%reminSED * exp(self%TctrlDenit * temp)
         Rsdenit = 0.0_rk
      else
         Rsdenit = self%reminSED * exp(self%TctrlDenit * temp) * 2.0_rk
         Rsa     = 0.0_rk
      end if
      Rsa_p = self%reminSED * exp(self%TctrlDenit * temp) * 2.0_rk

      ! -------------------------------------------------------------------
      ! Pre-computed benthic fluxes (sedimentation, resuspension, burial,
      ! remineralisation, denitrification, dissolution, P release)
      ! -------------------------------------------------------------------

      ! Sedimentation fluxes with depletion guard (zeroed if flux over 200 s exceeds bottom-cell inventory);
      ! det and detf are guarded separately and applied symmetrically to sed1 and pelagic exchanges.
      det_sedimentation = Rds * det
      if (det_sedimentation * long_time_step_for_assumed_sedimentation_flux > det * thickness) det_sedimentation = 0.0_rk

      if (self%couple_ice) then
         detf_sedimentation = Rds * detf
         if (detf_sedimentation * long_time_step_for_assumed_sedimentation_flux > detf * thickness) detf_sedimentation = 0.0_rk
      else
         detf_sedimentation = 0.0_rk
      end if

      if (self%use_community_sinking) then
         dsnk_sedimentation = Rds * dsnk
         if (det_sedimentation == 0.0_rk .or. &
             dsnk_sedimentation * long_time_step_for_assumed_sedimentation_flux > dsnk * thickness) dsnk_sedimentation = 0.0_rk
      end if

      opal_sedimentation = 1.0_rk * Rds * opa
      if (opal_sedimentation * long_time_step_for_assumed_sedimentation_flux > opa * thickness) opal_sedimentation = 0.0_rk

      if (self%use_coccolithophores) then
         caco3_sedimentation = Rds * caco3
         if (caco3_sedimentation * long_time_step_for_assumed_sedimentation_flux > caco3 * thickness) caco3_sedimentation = 0.0_rk
      else
         caco3_sedimentation = 0.0_rk
      end if

      ! Resuspension and quadratic permanent burial fluxes (prevents unbounded sediment accumulation)
      resusp_sed1 = Rsd * sed1
      resusp_sed2 = Rsd * sed2
      bur_sed1    = (2.0e-3_rk * self%burialRt * sed1) * sed1
      bur_sed2    = (2.0e-3_rk * self%burialRt * sed2) * sed2
      if (self%use_coccolithophores) then
         resusp_sed4   = Rsd * sed4
         bur_sed4      = (2.0e-3_rk * self%burialRt * sed4) * sed4
         dissSED_caco3 = self%reminSEDsi * sed4
      else
         resusp_sed4   = 0.0_rk
         bur_sed4      = 0.0_rk
         dissSED_caco3 = 0.0_rk
      end if

      ! organic sediment remineralisation, N/O2 exchanges, opal dissolution, P release
      remSED_oxic   = 2.0_rk * Rsa * sed1
      remSED_anoxic = Rsdenit * sed1
      remSED_tot    = remSED_oxic + remSED_anoxic
      nh4_flux      = (Rsdenit + Rsa) * sed1
      denitSED      = 5.0_rk * f_denit * remSED_anoxic
      dissSED_opa   = self%reminSEDsi * sed2

      ! Benthic oxygen exchange [mmol O2 m-2 s-1]:
      ! Previously the 3rd term was `+ 2.0_rk * nitrif_rate * Rsa * sed1` (inherited from legacy ECOSMO II),
      ! which had a dimensional error: `Rsa * sed1` is already a flux [mgC m-2 s-1], so multiplying by
      ! `nitrif_rate` [s-1] (~1e-6 s-1) yielded [mgC m-2 s-2] and made the term effectively zero.
      ! Under oxic bottom water (oxy > 0), `remSED_oxic = 2*Rsa*sed1` remineralises 2 mol N (13.25 mol C):
      !   - 1 mol N exits as NH4+ (`nh4_flux = Rsa*sed1`),
      !   - 1 mol N (`Rsa*sed1`) undergoes coupled benthic nitrification-denitrification:
      !       NH4+ + 2 O2                     -> NO3- + H2O + 2 H+             (+2.00 mol O2)
      !       NO3- + 1.25 CH2O + H+           -> 0.5 N2 + 1.25 CO2 + 1.75 H2O  (-1.25 mol O2 saved vs oxic C oxidation)
      !       Net extra O2 beyond full C oxidation (6.625 * remSED_oxic): 2.00 - 1.25 = +0.75 mol O2 per mol N.
      ! (Equivalently, direct electron balance: 13.25 mol C -> 13.25 mol O2 plus 1 mol NH3 -> 0.5 N2 = 0.75 mol O2 = 14.00 mol O2.)
      oxy_flux = -(f_O2pos   * (6.625_rk * remSED_oxic + 0.75_rk * Rsa * sed1) &
                 + f_SO4resp *  6.625_rk * remSED_anoxic) &
                * Cmmol_to_Nmmol * Cmg_to_Cmmol

      ! Redox-dependent benthic phosphate release (Neumann et al., 2002):
      ! oxic Fe-oxide adsorption retains a fraction (RelSEDp1*yt1) in sed3; anoxia releases P freely.
      if (oxy > 0.0_rk) then
         yt2      = oxy / 375.0_rk ! O2 normalised by 375 mmol O2 m-3
         yt1      = yt2**2.0_rk / (self%RelSEDp2**2.0_rk + yt2**2.0_rk)
         releaseP = Rsa_p * (1.0_rk - self%RelSEDp1 * yt1) * sed3
      else
         releaseP = Rsa_p * sed3
      end if

      ! -------------------------------------------------------------------
      ! Bottom ODEs and pelagic-benthic boundary exchanges
      ! -------------------------------------------------------------------

      ! sediment 1: organic detritus and nitrogen pool
      rhs = det_sedimentation + detf_sedimentation - resusp_sed1 - remSED_tot - bur_sed1
      _SET_BOTTOM_ODE_(self%id_sed1, rhs)

      ! sediment 2: opal (Si) pool
      _SET_BOTTOM_ODE_(self%id_sed2, opal_sedimentation - resusp_sed2 - dissSED_opa - bur_sed2)

      ! sediment 3: adsorbed phosphate pool (remineralisation - P release)
      _SET_BOTTOM_ODE_(self%id_sed3, remSED_tot - releaseP)

      ! sediment 4: CaCO3 pool
      if (self%use_coccolithophores) then
         rhs = caco3_sedimentation - resusp_sed4 - dissSED_caco3 - bur_sed4
         _SET_BOTTOM_ODE_(self%id_sed4, rhs)
         _SET_BOTTOM_EXCHANGE_(self%id_caco3, resusp_sed4 - caco3_sedimentation)
      end if

      ! detritus & community sinking exchanges
      if (self%couple_ice) then
         _SET_BOTTOM_EXCHANGE_(self%id_detf, -detf_sedimentation)
      end if
      _SET_BOTTOM_EXCHANGE_(self%id_det, resusp_sed1 - det_sedimentation)

      if (self%use_community_sinking) then
         _SET_BOTTOM_EXCHANGE_(self%id_dsnk, resusp_sed1 * (dsnk / max(det, 1.0e-10_rk)) - dsnk_sedimentation)
      end if

      ! opal & silicate exchanges
      _SET_BOTTOM_EXCHANGE_(self%id_opa, resusp_sed2 - opal_sedimentation)
      _SET_BOTTOM_EXCHANGE_(self%id_sil, dissSED_opa)

      ! oxygen, nitrate, ammonium, phosphate exchanges
      _SET_BOTTOM_EXCHANGE_(self%id_oxy, oxy_flux)
      _SET_BOTTOM_EXCHANGE_(self%id_no3, -denitSED)
      _SET_BOTTOM_EXCHANGE_(self%id_nh4, nh4_flux)
      _SET_BOTTOM_EXCHANGE_(self%id_pho, releaseP)

      ! DIC & alkalinity exchanges
      if (self%couple_co2) then
         _SET_BOTTOM_EXCHANGE_(self%id_dic, Cmg_to_Cmmol * (remSED_tot + dissSED_caco3))
         alk_flux = Cmg_to_Cmmol * Cmmol_to_Nmmol * (nh4_flux + denitSED) &
                  - 0.5_rk * oxy_flux * (1.0_rk - f_O2pos) &
                  + 2.0_rk * Cmg_to_Cmmol * dissSED_caco3
         _SET_BOTTOM_EXCHANGE_(self%id_alk, alk_flux)
      end if

      if (self%turn_on_additional_diagnostics) then
         _SET_HORIZONTAL_DIAGNOSTIC_(self%id_tbsout, tbs)
      end if

      _HORIZONTAL_LOOP_END_
   end subroutine do_bottom
!EOC

!-----------------------------------------------------------------------
!BOP
!
! !IROUTINE: Light extinction
!
! !INTERFACE:
   subroutine get_light_extinction(self, _ARGUMENTS_GET_EXTINCTION_)
      class (type_nersc_ecosmo_operational), intent(in) :: self
      _DECLARE_ARGUMENTS_GET_EXTINCTION_
!
! !LOCAL VARIABLES:
      real(rk) :: dom, det, detf, diachl, flachl, bgchl, coccochl
      real(rk) :: dia, fla, bg, cocco
      real(rk) :: my_extinction
!EOP
!-----------------------------------------------------------------------
!BOC
      _LOOP_BEGIN_

      if (self%couple_ice) then
         _GET_(self%id_detf, detf)
      else
         detf = 0.0
      end if
      _GET_(self%id_det, det)
      _GET_(self%id_dom, dom)
      _GET_(self%id_dia, dia)
      _GET_(self%id_fla, fla)
      if (self%use_cyanos) then
         _GET_(self%id_bg, bg)
      else
         bg = 0.0_rk
      end if
      if (self%use_coccolithophores) then
         _GET_(self%id_cocco, cocco)
      else
         cocco = 0.0_rk
      end if

      my_extinction = 0.0 ! water background attenuation is handled by light.F90
      if (self%use_chl) then
         _GET_(self%id_diachl, diachl)
         _GET_(self%id_flachl, flachl)
         if (self%use_cyanos) then
            _GET_(self%id_bgchl, bgchl)
         else
            bgchl = 0.0_rk
         end if
         if (self%use_coccolithophores) then
            _GET_(self%id_coccochl, coccochl)
         else
            coccochl = 0.0_rk
         end if
         if (self%couple_ice) then
            my_extinction = my_extinction + self%Exphy*(diachl+flachl+bgchl+coccochl) + self%extdet*(det+detf) + self%extdom*dom
         else
            my_extinction = my_extinction + self%Exphy*(diachl+flachl+bgchl+coccochl) + self%extdet*det + self%extdom*dom
         end if
      else
         diachl   = 0.0_rk
         flachl   = 0.0_rk
         coccochl = 0.0_rk
         if (self%couple_ice) then
            my_extinction = my_extinction + self%Exphy*(dia+fla+bg+cocco) + self%extdet*(det+detf) + self%extdom*dom
         else
            my_extinction = my_extinction + self%Exphy*(dia+fla+bg+cocco) + self%extdet*det + self%extdom*dom
         end if
      end if

      _SET_EXTINCTION_(my_extinction)

      _LOOP_END_
   end subroutine get_light_extinction
!EOC

!-----------------------------------------------------------------------
!BOP
!
! !IROUTINE: Community-dependent variable vertical sinking
!
! !INTERFACE:
   subroutine get_vertical_movement(self, _ARGUMENTS_GET_VERTICAL_MOVEMENT_)
      class (type_nersc_ecosmo_operational), intent(in) :: self
      _DECLARE_ARGUMENTS_GET_VERTICAL_MOVEMENT_
!
! !LOCAL VARIABLES:
      real(rk) :: det, detf, dsnk, meanspd, minspd, maxspd
!EOP
!-----------------------------------------------------------------------
!BOC
      _LOOP_BEGIN_

      ! Ice-algae fast-sinking detritus always sinks at sinkIdet whenever couple_ice is active
      if (self%couple_ice) then
         _SET_VERTICAL_MOVEMENT_(self%id_detf, -self%sinkIdet)
      end if

      ! Community-dependent detritus sinking: recover flux-weighted speed w_avg = dsnk / det
      ! and clamp to [min, max] of constituent detritus sinking rates (opal & CaCO3 sink at sinkOPAL).
      if (self%use_community_sinking) then
         _GET_(self%id_det,  det)
         _GET_(self%id_dsnk, dsnk)

         meanspd = dsnk / max(det, 1E-10_rk)

         minspd = min(self%sinkFlaD, self%sinkDiaD, self%sinkMicD, self%sinkMesD)
         maxspd = max(self%sinkFlaD, self%sinkDiaD, self%sinkMicD, self%sinkMesD)
         if (self%use_coccolithophores) then
            minspd = min(minspd, self%sinkCoccoD)
            maxspd = max(maxspd, self%sinkCoccoD)
         end if

         meanspd = max(meanspd, minspd)
         meanspd = min(meanspd, maxspd)

         _SET_VERTICAL_MOVEMENT_(self%id_det,  -meanspd)
         _SET_VERTICAL_MOVEMENT_(self%id_dsnk, -meanspd)
         _SET_VERTICAL_MOVEMENT_(self%id_opa,  -self%sinkOPAL)
         if (self%use_coccolithophores) then
            _SET_VERTICAL_MOVEMENT_(self%id_caco3, -self%sinkOPAL)
         end if
      else
         _SET_VERTICAL_MOVEMENT_(self%id_det, -self%sinkDet)
         _SET_VERTICAL_MOVEMENT_(self%id_opa, -self%sinkOPAL)
         if (self%use_coccolithophores) then
            _SET_VERTICAL_MOVEMENT_(self%id_caco3, -self%sinkOPAL) ! set CaCO3 sinking to Opal
         end if
      end if

      _LOOP_END_
   end subroutine get_vertical_movement
!EOC

!-----------------------------------------------------------------------
!BOP
!
! !IROUTINE: State bounds check
!
! !INTERFACE:
   subroutine check_state(self, _ARGUMENTS_CHECK_STATE_)
      class (type_nersc_ecosmo_operational), intent(in) :: self
      _DECLARE_ARGUMENTS_CHECK_STATE_
!
! !LOCAL VARIABLES:
      real(rk) :: minspd, maxspd, meanspd
      real(rk) :: det, dsnk
      real(rk) :: alk, dic
!EOP
!-----------------------------------------------------------------------
!BOC
      _LOOP_BEGIN_

      ! Variable sinking speed min/max check
      if (self%use_community_sinking) then
         _GET_(self%id_det,  det)
         _GET_(self%id_dsnk, dsnk)

         meanspd = dsnk / max(det, 1E-10_rk)
         minspd  = min(self%sinkFlaD, self%sinkDiaD, self%sinkMicD, self%sinkMesD)
         maxspd  = max(self%sinkFlaD, self%sinkDiaD, self%sinkMicD, self%sinkMesD)
         if (self%use_coccolithophores) then
            minspd = min(minspd, self%sinkCoccoD)
            maxspd = max(maxspd, self%sinkCoccoD)
         end if

         if (meanspd < minspd) then
            _SET_(self%id_dsnk, max(det, 1E-10_rk) * minspd)
         end if

         if (meanspd > maxspd) then
            _SET_(self%id_dsnk, max(det, 1E-10_rk) * maxspd)
         end if
      end if

      ! Keep DIC and ALK within acceptable limits (prevents crashes in low-DIC river plumes)
      if (self%couple_co2) then
         _GET_(self%id_dic, dic)
         _GET_(self%id_alk, alk)
         _SET_(self%id_dic, max(900.0_rk, dic))
         _SET_(self%id_alk, max(900.0_rk, alk))
      end if

      _LOOP_END_
   end subroutine check_state
!EOC

!-----------------------------------------------------------------------
!BOP
!
! !IROUTINE: Oxygen saturation concentration (Weiss, 1970; adapted from NIVA ERSEM)
!
! !INTERFACE:
   function oxygen_saturation_concentration(self, ETW, X1X) result(OSAT)
      class (type_nersc_ecosmo_operational), intent(in) :: self
      real(rk),                              intent(in) :: ETW, X1X
      real(rk)                                          :: OSAT
!
! !LOCAL VARIABLES:
      real(rk), parameter :: A1 = -173.4292_rk
      real(rk), parameter :: A2 =  249.6339_rk
      real(rk), parameter :: A3 =  143.3483_rk
      real(rk), parameter :: A4 =  -21.8492_rk
      real(rk), parameter :: B1 =   -0.033096_rk
      real(rk), parameter :: B2 =    0.014259_rk
      real(rk), parameter :: B3 =   -0.0017_rk
      real(rk), parameter :: R  =    8.3145_rk
      real(rk), parameter :: P  =  101325_rk
      real(rk), parameter :: T  =    273.15_rk

      ! volume of an ideal gas at standard temp (0 C) and pressure (1 atm)
      real(rk), parameter :: VIDEAL = (R * 273.15_rk / P) * 1000._rk

      real(rk) :: ABT
!EOP
!-----------------------------------------------------------------------
!BOC
      ! absolute temperature
      ABT = ETW + T

      ! theoretical oxygen saturation for temp + salinity (Weiss, 1970, Deep Sea Res. 17, 721-735)
      ! units of ln(ml(STP)/l)
      OSAT = A1 + A2 * (100._rk/ABT) + A3 * log(ABT/100._rk) &
           + A4 * (ABT/100._rk) &
           + X1X * (B1 + B2 * (ABT/100._rk) + B3 * ((ABT/100._rk)**2))

      ! convert units to ml(STP)/l then to mmol/m3
      OSAT = exp(OSAT)
      OSAT = OSAT * 1000._rk / VIDEAL
   end function oxygen_saturation_concentration
!EOC

   end module fabm_nersc_ecosmo_operational
