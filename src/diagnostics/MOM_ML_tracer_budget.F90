!> Online diagnostics of the budgets of mixed-layer-averaged tracer concentrations.
module MOM_ML_tracer_budget

! This file is part of MOM6. See LICENSE.md for the license.

use MOM_diag_mediator,    only : post_data, register_diag_field, diag_ctrl, time_type
use MOM_diagnose_MLD,     only : diagnoseMLDbyDensityDifference
use MOM_error_handler,    only : MOM_error, FATAL
use MOM_file_parser,      only : get_param, log_version, param_file_type
use MOM_grid,             only : ocean_grid_type
use MOM_interface_heights, only : thickness_to_dz
use MOM_restart,          only : MOM_restart_CS, register_restart_field
use MOM_tracer_registry,  only : tracer_registry_type
use MOM_unit_scaling,     only : unit_scale_type
use MOM_variables,        only : thermo_var_ptrs
use MOM_verticalGrid,     only : verticalGrid_type, get_thickness_units

implicit none ; private

#include <MOM_memory.h>

public register_ML_budget_restarts, ML_tracer_budget_init, ML_budget_register_tracers
public ML_budget_set_state, ML_budget_stage_end, ML_budget_set_H, ML_budget_set_H_from_density
public ML_budget_hold_state
public ML_budget_post, ML_tracer_budget_end

!>@{ Identifiers of the stages of a thermodynamic time step at whose end the change in the
!! mixed-layer-averaged tracer concentrations is evaluated.
integer, parameter, public :: MLB_ADV      = 1  !< Dynamics plus tracer advection
integer, parameter, public :: MLB_HDIFF    = 2  !< Lateral tracer diffusion
integer, parameter, public :: MLB_FRAZIL   = 3  !< Frazil ice formation (both calls)
integer, parameter, public :: MLB_GEOTHERM = 4  !< Geothermal heating
integer, parameter, public :: MLB_BFLUX    = 5  !< Surface boundary fluxes, other than penetrating shortwave
integer, parameter, public :: MLB_VMIX     = 6  !< Vertical diffusion, including KPP nonlocal transport
integer, parameter, public :: MLB_COLUMN   = 7  !< The column physics of the tracer packages, including the
                                                !! boundary fluxes and vertical mixing of passive tracers
integer, parameter, public :: MLB_SPONGE   = 8  !< Sponges
integer, parameter, public :: MLB_ALE_ADJ  = 9  !< Adjustments prior to ALE regridding
integer, parameter, public :: MLB_REMAP    = 10 !< ALE regridding and remapping
integer, parameter, public :: MLB_OTHER    = 11 !< Any other change, e.g. data assimilation increments
integer, parameter, public :: MLB_SPPT     = 12 !< Stochastically perturbed parameterization tendencies
integer, parameter :: MLB_ENTRAIN_H   = 13 !< Change of the mixed layer depth H
integer, parameter :: MLB_VADV        = 14 !< Vertical motion of the grid relative to a mixed layer base that
                                           !! stays at depth H below the moving free surface
integer, parameter :: MLB_PEN_SW      = 15 !< Absorption of penetrating shortwave radiation
integer, parameter :: NUM_STAGES      = 15 !< The number of distinct budget terms
!>@}

!> Short names of the budget terms, used in diagnostic names
character(len=12), parameter :: stage_name(NUM_STAGES) = (/ &
    "adv         ", "hdiff       ", "frazil      ", "geotherm    ", "bflux       ", "vmix        ", &
    "column      ", "sponge      ", "ale_adj     ", "remap       ", "other       ", "sppt        ", &
    "entrain_H   ", &
    "vadv        ", "pen_sw      " /)
!> Descriptions of the budget terms, used in diagnostic long names
character(len=80), parameter :: stage_desc(NUM_STAGES) = (/ &
    "dynamics and tracer advection                                                   ", &
    "lateral tracer diffusion                                                        ", &
    "frazil formation                                                                ", &
    "geothermal heating                                                              ", &
    "surface boundary fluxes, except the absorption of penetrating shortwave         ", &
    "vertical diffusion, including KPP nonlocal transport                            ", &
    "tracer package column physics, including passive tracer fluxes and mixing       ", &
    "sponges                                                                         ", &
    "adjustments before ALE regridding                                               ", &
    "ALE regridding and remapping, at a fixed mixed layer base                       ", &
    "other unattributed changes                                                      ", &
    "stochastically perturbed parameterization tendencies (SPPT)                     ", &
    "entrainment due to changes in the mixed layer depth                             ", &
    "vertical advection through a mixed layer base that moves with the free surface  ", &
    "absorption of penetrating shortwave radiation                                   " /)

!>@{ Sources of the mixed layer depth used by the budgets
integer, parameter, public :: ML_H_FROM_EPBL = 1 !< The mixed layer depth diagnosed by the energetic PBL scheme
integer, parameter, public :: ML_H_FROM_KPP  = 2 !< The boundary layer depth diagnosed by KPP
integer, parameter, public :: ML_H_FROM_DENSITY = 3 !< The depth where the potential density exceeds its
                                                   !! value at a reference depth by a threshold
!>@}

!>@{ Groups of tracers that share a reference thickness
integer, parameter :: GRP_ACTIVE  = 1 !< Temperature and salinity, which the diabatic driver updates directly
integer, parameter :: GRP_PASSIVE = 2 !< Other tracers, which are updated by the tracer packages' column
                                      !! physics, so that their thicknesses lag between the boundary fluxes
                                      !! and the call to those column physics
!>@}

!> The control structure for the mixed layer tracer budget diagnostics
type, public :: ML_tracer_budget_CS ; private
  logical :: initialized = .false. !< True once the reference state has been set
  integer :: ntr = 0               !< The number of tracers whose budgets are diagnosed
  integer :: ind_T = 0             !< The index of temperature in the tracer registry, or 0
  integer :: ind_S = 0             !< The index of salinity in the tracer registry, or 0
  logical :: held = .false.        !< True between a call to ML_budget_hold_state and the next update of
                                   !! the mixed layer depth
  integer :: H_source = ML_H_FROM_EPBL !< The source of the mixed layer depth, ML_H_FROM_EPBL,
                                   !! ML_H_FROM_KPP or ML_H_FROM_DENSITY
  real :: drho_ML = 0.0            !< The potential density difference from the reference depth that
                                   !! defines the base of the mixed layer with ML_H_FROM_DENSITY [R ~> kg m-3]
  real :: z_ref_ML = 0.0           !< The reference depth for the potential density difference with
                                   !! ML_H_FROM_DENSITY [Z ~> m]
  type(tracer_registry_type), pointer :: Reg => NULL() !< The tracer registry
  integer, allocatable :: group(:) !< The thickness group of each tracer
  real, allocatable :: H_ML(:,:)   !< The mixed layer thickness currently in use [H ~> m or kg m-2]
  real, allocatable :: h_ref(:,:,:,:) !< The layer thicknesses at the end of the latest stage, for each
                                   !! group of tracers [H ~> m or kg m-2]
  real, allocatable :: T_hold(:,:,:) !< The temperatures before the boundary fluxes [C ~> degC]
  real, allocatable :: S_hold(:,:,:) !< The salinities before the boundary fluxes [S ~> ppt]
  real, allocatable :: CH_ref(:,:,:) !< The mixed-layer-averaged tracers at the end of the latest
                                   !! stage, in the tracers' internal units [CU ~> conc]
  real, allocatable :: CH_post(:,:,:) !< The mixed-layer-averaged tracers at the time of the
                                   !! latest posting of diagnostics [CU ~> conc]
  real, allocatable :: acc(:,:,:,:) !< Changes in the mixed-layer-averaged tracers accumulated by
                                   !! budget term since the latest posting [CU ~> conc]
  integer :: id_H = -1             !< Diagnostic ID for the mixed layer depth
  integer, allocatable :: id_CH(:)    !< Diagnostic IDs for the mixed-layer-averaged tracers
  integer, allocatable :: id_tend(:)  !< Diagnostic IDs for the total tendencies
  integer, allocatable :: id_resid(:) !< Diagnostic IDs for the budget closure residuals
  integer, allocatable :: id_term(:,:) !< Diagnostic IDs for the individual budget terms
  type(diag_ctrl), pointer :: diag => NULL() !< A structure that regulates diagnostic output
end type ML_tracer_budget_CS

contains

!> Register the mixed layer depth used by the mixed layer tracer budget diagnostics as a restart
!! field, so that a restarted run reproduces the diagnostics of a continuous run.  CS is only
!! allocated here if the diagnostics are enabled.
subroutine register_ML_budget_restarts(G, GV, param_file, CS, restart_CS)
  type(ocean_grid_type),     intent(in)    :: G          !< The ocean's grid structure
  type(verticalGrid_type),   intent(in)    :: GV         !< The ocean's vertical grid structure
  type(param_file_type),     intent(in)    :: param_file !< A structure to parse for run-time parameters
  type(ML_tracer_budget_CS), pointer       :: CS         !< The control structure for this module
  type(MOM_restart_CS),      intent(inout) :: restart_CS !< MOM restart control structure

  character(len=40) :: mdl = "MOM_ML_tracer_budget" ! This module's name.
  logical :: use_diags, restart_H

  if (associated(CS)) call MOM_error(FATAL, &
      "register_ML_budget_restarts called with an associated control structure.")
  call get_param(param_file, mdl, "ML_BUDGET_DIAGS", use_diags, default=.false., do_not_log=.true.)
  if (.not.use_diags) return
  call get_param(param_file, mdl, "ML_BUDGET_RESTART_H", restart_H, default=.true., do_not_log=.true.)

  allocate(CS)
  allocate(CS%H_ML(SZI_(G),SZJ_(G)), source=0.0)
  if (restart_H) call register_restart_field(CS%H_ML, "ML_budget_H", .false., restart_CS, &
      longname="Mixed layer thickness used in the mixed layer tracer budgets", &
      units=get_thickness_units(GV), conversion=GV%H_to_MKS)

end subroutine register_ML_budget_restarts

!> Initialize the mixed layer tracer budget diagnostics, reading their run-time parameters and checking
!! that the model configuration is supported.  CS is only allocated if the diagnostics are enabled, and
!! may already have been allocated by register_ML_budget_restarts.  The tracers whose budgets are
!! diagnosed are set later, by ML_budget_register_tracers.
subroutine ML_tracer_budget_init(Time, G, GV, US, param_file, diag, CS)
  type(time_type), target,    intent(in)    :: Time       !< The current model time
  type(ocean_grid_type),      intent(in)    :: G          !< The ocean's grid structure
  type(verticalGrid_type),    intent(in)    :: GV         !< The ocean's vertical grid structure
  type(unit_scale_type),      intent(in)    :: US         !< A dimensional unit scaling type
  type(param_file_type),      intent(in)    :: param_file !< A structure to parse for run-time parameters
  type(diag_ctrl), target,    intent(inout) :: diag       !< Regulates diagnostic output
  type(ML_tracer_budget_CS),  pointer       :: CS         !< The control structure for this module

  ! This include declares and sets the variable "version".
# include "version_variable.h"
  character(len=40) :: mdl = "MOM_ML_tracer_budget" ! This module's name.
  logical :: use_diags, restart_H, use_ePBL, use_KPP, use_ALE, use_temperature
  character(len=16) :: H_source_str ! The name of the source of the mixed layer depth
  character(len=16) :: H_source_dflt ! The default for H_source_str

  call log_version(param_file, mdl, version, &
      "Online diagnostics of the budgets of mixed-layer-averaged tracer concentrations, with the "//&
      "mixed layer depth taken from a boundary layer scheme. The budgets are evaluated by "//&
      "differencing the mixed-layer averages at the end of each stage of the time step.")
  call get_param(param_file, mdl, "ML_BUDGET_DIAGS", use_diags, &
      "If true, enable the diagnostics of the budgets of mixed-layer-averaged temperature, salinity "//&
      "and other tracers, with the mixed layer depth given by a boundary layer scheme.", default=.false.)
  if (.not.use_diags) return
  call get_param(param_file, mdl, "ENERGETICS_SFC_PBL", use_ePBL, default=.false., do_not_log=.true.)
  call get_param(param_file, mdl, "USE_KPP", use_KPP, default=.false., do_not_log=.true.)
  H_source_dflt = "EPBL" ; if (use_KPP .and. .not.use_ePBL) H_source_dflt = "KPP"
  call get_param(param_file, mdl, "ML_BUDGET_H_SOURCE", H_source_str, &
      "The source of the mixed layer depth used by the mixed layer tracer budgets:\n"//&
      "\t EPBL - the mixed layer depth diagnosed by the energetic PBL scheme\n"//&
      "\t KPP - the boundary layer depth diagnosed by KPP\n"//&
      "\t DENSITY - the depth at which the potential density first exceeds its value at "//&
      "ML_BUDGET_DENSITY_REF_DEPTH by ML_BUDGET_DENSITY_DIFF, found at the end of each "//&
      "thermodynamic step", default=H_source_dflt)
  call get_param(param_file, mdl, "ML_BUDGET_RESTART_H", restart_H, &
      "If true, save the mixed layer depth used by the mixed layer tracer budget diagnostics in the "//&
      "restart files, so that the diagnostics of a restarted run match those of a continuous run.  "//&
      "Otherwise, the first time step after a restart has a spurious entrainment term.", default=.true.)

  ! Check that the model configuration is one for which the stages of the budget are complete.
  call get_param(param_file, mdl, "ENABLE_THERMODYNAMICS", use_temperature, default=.true., do_not_log=.true.)
  call get_param(param_file, mdl, "USE_REGRIDDING", use_ALE, default=.false., do_not_log=.true.)

  if (.not.use_temperature) call MOM_error(FATAL, "ML_tracer_budget_init: "//&
      "ML_BUDGET_DIAGS requires ENABLE_THERMODYNAMICS = True.")
  select case (trim(H_source_str))
    case ("EPBL")
      if (.not.use_ePBL) call MOM_error(FATAL, "ML_tracer_budget_init: "//&
          "ML_BUDGET_H_SOURCE = EPBL requires ENERGETICS_SFC_PBL = True.")
    case ("KPP")
      if (.not.use_KPP) call MOM_error(FATAL, "ML_tracer_budget_init: "//&
          "ML_BUDGET_H_SOURCE = KPP requires USE_KPP = True.")
    case ("DENSITY")
    case default
      call MOM_error(FATAL, "ML_tracer_budget_init: Unrecognized ML_BUDGET_H_SOURCE "//trim(H_source_str)//".")
  end select
  if (.not.use_ALE) call MOM_error(FATAL, "ML_tracer_budget_init: "//&
      "ML_BUDGET_DIAGS requires USE_REGRIDDING = True.")

  if (.not.associated(CS)) then
    allocate(CS)
    allocate(CS%H_ML(SZI_(G),SZJ_(G)), source=0.0)
  endif
  CS%diag => diag
  CS%H_source = ML_H_FROM_EPBL
  if (trim(H_source_str) == "KPP") CS%H_source = ML_H_FROM_KPP
  if (trim(H_source_str) == "DENSITY") CS%H_source = ML_H_FROM_DENSITY
  call get_param(param_file, mdl, "ML_BUDGET_DENSITY_DIFF", CS%drho_ML, &
      "The potential density difference from its value at ML_BUDGET_DENSITY_REF_DEPTH that defines "//&
      "the base of the mixed layer with ML_BUDGET_H_SOURCE = DENSITY.", &
      units="kg m-3", default=0.03, scale=US%kg_m3_to_R, do_not_log=(CS%H_source /= ML_H_FROM_DENSITY))
  call get_param(param_file, mdl, "ML_BUDGET_DENSITY_REF_DEPTH", CS%z_ref_ML, &
      "The depth of the reference potential density with ML_BUDGET_H_SOURCE = DENSITY.", &
      units="m", default=0.0, scale=US%m_to_Z, do_not_log=(CS%H_source /= ML_H_FROM_DENSITY))
  allocate(CS%h_ref(SZI_(G),SZJ_(G),SZK_(GV),2), source=0.0)
  if (CS%H_source == ML_H_FROM_EPBL) then
    allocate(CS%T_hold(SZI_(G),SZJ_(G),SZK_(GV)), source=0.0)
    allocate(CS%S_hold(SZI_(G),SZJ_(G),SZK_(GV)), source=0.0)
  endif

  CS%id_H = register_diag_field('ocean_model', 'ML_budget_H', diag%axesT1, Time, &
      'Mixed layer thickness used in the mixed layer tracer budgets (a mass per unit area in '//&
      'non-Boussinesq mode)', get_thickness_units(GV), conversion=GV%H_to_MKS)

end subroutine ML_tracer_budget_init

!> Set the tracers whose mixed layer budgets are diagnosed, which are all those in the tracer
!! registry, and register their diagnostics.  The diagnostics of a tracer are named after its
!! flux_nameroot, or its name if that is blank, as in T_ML, T_ML_tend and T_ML_tend_bflux.
subroutine ML_budget_register_tracers(CS, Reg, tv, Time, G, GV, US)
  type(ML_tracer_budget_CS),  pointer    :: CS   !< The control structure for this module
  type(tracer_registry_type), pointer    :: Reg  !< The tracer registry
  type(thermo_var_ptrs),      intent(in) :: tv   !< Thermodynamic variables
  type(time_type), target,    intent(in) :: Time !< The current model time
  type(ocean_grid_type),      intent(in) :: G    !< The ocean's grid structure
  type(verticalGrid_type),    intent(in) :: GV   !< The ocean's vertical grid structure
  type(unit_scale_type),      intent(in) :: US   !< A dimensional unit scaling type

  character(len=64)  :: root     ! The root of the diagnostic names of a tracer
  character(len=240) :: lname    ! The long name of a tracer
  character(len=64)  :: units    ! The units of a tracer
  real :: conv  ! The conversion factor from a tracer's internal units to its output units [conc CU-1 ~> 1]
  integer :: m, s, ntr

  if (.not.associated(CS)) return
  if (.not.associated(Reg)) call MOM_error(FATAL, "ML_budget_register_tracers: "//&
      "ML_BUDGET_DIAGS requires a tracer registry.")
  CS%Reg => Reg
  ntr = Reg%ntr ; CS%ntr = ntr

  allocate(CS%group(ntr), source=GRP_PASSIVE)
  allocate(CS%CH_ref(SZI_(G),SZJ_(G),ntr), source=0.0)
  allocate(CS%CH_post(SZI_(G),SZJ_(G),ntr), source=0.0)
  allocate(CS%acc(SZI_(G),SZJ_(G),NUM_STAGES,ntr), source=0.0)
  allocate(CS%id_CH(ntr), source=-1)
  allocate(CS%id_tend(ntr), source=-1)
  allocate(CS%id_resid(ntr), source=-1)
  allocate(CS%id_term(NUM_STAGES,ntr), source=-1)

  do m=1,ntr
    if (associated(Reg%Tr(m)%t, tv%T)) then
      CS%group(m) = GRP_ACTIVE ; CS%ind_T = m
    elseif (associated(Reg%Tr(m)%t, tv%S)) then
      CS%group(m) = GRP_ACTIVE ; CS%ind_S = m
    endif

    root = Reg%Tr(m)%flux_nameroot
    if (len_trim(root) == 0) root = Reg%Tr(m)%name
    lname = Reg%Tr(m)%longname
    if (len_trim(lname) == 0) lname = Reg%Tr(m)%name
    units = Reg%Tr(m)%units
    conv = Reg%Tr(m)%conc_scale

    CS%id_CH(m) = register_diag_field('ocean_model', trim(root)//'_ML', CS%diag%axesT1, Time, &
        'Mixed-layer average of '//trim(lname), trim(units), conversion=conv)
    CS%id_tend(m) = register_diag_field('ocean_model', trim(root)//'_ML_tend', CS%diag%axesT1, Time, &
        'Tendency of the mixed-layer average of '//trim(lname), &
        trim(units)//' s-1', conversion=conv*US%s_to_T)
    CS%id_resid(m) = register_diag_field('ocean_model', trim(root)//'_ML_tend_resid', CS%diag%axesT1, Time, &
        'Residual of the budget of the mixed-layer average of '//trim(lname), &
        trim(units)//' s-1', conversion=conv*US%s_to_T)
    do s=1,NUM_STAGES
      if ((s == MLB_PEN_SW) .and. (m /= CS%ind_T)) cycle
      CS%id_term(s,m) = register_diag_field('ocean_model', &
          trim(root)//'_ML_tend_'//trim(stage_name(s)), CS%diag%axesT1, Time, &
          'Tendency of the mixed-layer average of '//trim(lname)//' due to '//trim(stage_desc(s)), &
          trim(units)//' s-1', conversion=conv*US%s_to_T)
    enddo
  enddo

end subroutine ML_budget_register_tracers

!> Set the reference state for the budget from the current model state, e.g. at initialization.
subroutine ML_budget_set_state(CS, h, G, GV)
  type(ML_tracer_budget_CS), pointer    :: CS !< The control structure for this module
  type(ocean_grid_type),     intent(in) :: G  !< The ocean's grid structure
  type(verticalGrid_type),   intent(in) :: GV !< The ocean's vertical grid structure
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)), &
                             intent(in) :: h  !< Layer thicknesses [H ~> m or kg m-2]

  integer :: i, j, k, m, nz

  if (.not.associated(CS)) return
  if (.not.associated(CS%Reg)) call MOM_error(FATAL, &
      "ML_budget_set_state called before ML_budget_register_tracers.")
  nz = GV%ke

  do k=1,nz ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
    CS%h_ref(i,j,k,GRP_ACTIVE) = h(i,j,k)
    CS%h_ref(i,j,k,GRP_PASSIVE) = h(i,j,k)
  enddo ; enddo ; enddo
  do m=1,CS%ntr ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
    CS%CH_ref(i,j,m) = column_mean(CS%H_ML(i,j), h(i,j,:), CS%Reg%Tr(m)%t(i,j,:), nz)
    CS%CH_post(i,j,m) = CS%CH_ref(i,j,m)
  enddo ; enddo ; enddo
  CS%acc(:,:,:,:) = 0.0
  CS%initialized = .true.

end subroutine ML_budget_set_state

!> Record the changes in the mixed-layer-averaged tracers since the end of the previous stage,
!! attributing them to the stage that has just ended.  The mixed layer region is held fixed relative
!! to the grid during the stage, and is then re-anchored to depth H below the new free surface.
!! During ALE regridding and remapping, and the adjustments before them, the region is instead held at
!! depth H, because there is no net vertical motion of the water with the grid.
subroutine ML_budget_stage_end(CS, stage, h, G, GV, h_passive, pen_SW_dT)
  type(ML_tracer_budget_CS), pointer    :: CS    !< The control structure for this module
  integer,                   intent(in) :: stage !< The stage that has just ended
  type(ocean_grid_type),     intent(in) :: G     !< The ocean's grid structure
  type(verticalGrid_type),   intent(in) :: GV    !< The ocean's vertical grid structure
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)), &
                             intent(in) :: h     !< Layer thicknesses at the end of the stage [H ~> m or kg m-2]
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)), &
                   optional, intent(in) :: h_passive !< The layer thicknesses that go with the passive
                                                 !! tracers at the end of the stage, if they differ from h,
                                                 !! as they do before their column physics [H ~> m or kg m-2]
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)), &
                   optional, intent(in) :: pen_SW_dT !< The part of the temperature change during this
                                                 !! stage due to penetrating shortwave radiation [C ~> degC],
                                                 !! which is recorded as a separate budget term

  if (.not.associated(CS)) return
  if ((stage < 1) .or. (stage > MLB_SPPT)) call MOM_error(FATAL, &
      "ML_budget_stage_end: invalid stage identifier.")
  if (.not.CS%initialized) then
    call ML_budget_set_state(CS, h, G, GV) ; return
  endif

  call group_stage_end(CS, GRP_ACTIVE, stage, h, G, GV, pen_SW_dT)
  if (present(h_passive)) then
    call group_stage_end(CS, GRP_PASSIVE, stage, h_passive, G, GV)
  else
    call group_stage_end(CS, GRP_PASSIVE, stage, h, G, GV)
  endif

end subroutine ML_budget_stage_end

!> Record the changes during a stage in the mixed-layer-averaged tracers of one thickness group.
subroutine group_stage_end(CS, grp, stage, h, G, GV, pen_SW_dT)
  type(ML_tracer_budget_CS), intent(inout) :: CS    !< The control structure for this module
  integer,                   intent(in)    :: grp   !< The group of tracers
  integer,                   intent(in)    :: stage !< The stage that has just ended
  type(ocean_grid_type),     intent(in)    :: G     !< The ocean's grid structure
  type(verticalGrid_type),   intent(in)    :: GV    !< The ocean's vertical grid structure
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)), &
                             intent(in)    :: h     !< Layer thicknesses at the end of the stage [H ~> m or kg m-2]
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)), &
                   optional, intent(in)    :: pen_SW_dT !< The temperature change during this stage due
                                                    !! to penetrating shortwave radiation [C ~> degC]

  ! Local variables
  real :: wt_h(SZK_(GV)) ! The thickness of each layer at the end of the stage within the grid-following
                   ! mixed layer region [H ~> m or kg m-2]
  real :: V_gf     ! The thickness of the grid-following mixed layer region at the end of the stage [H ~> m or kg m-2]
  real :: z_top    ! The thickness above the top of a layer in the reference state [H ~> m or kg m-2]
  real :: wt       ! The fraction of a layer within the mixed layer in the reference state [nondim]
  real :: CH_gf    ! The tracer average over the grid-following region [CU ~> conc]
  real :: CH_new   ! The tracer average down to depth H below the new surface [CU ~> conc]
  real :: dT_sw    ! The grid-following average temperature change due to penetrating shortwave [C ~> degC]
  integer :: i, j, k, m, nz

  if (.not.any(CS%group(:) == grp)) return
  nz = GV%ke

  do j=G%jsc,G%jec ; do i=G%isc,G%iec ; if (G%mask2dT(i,j) > 0.0) then
    ! Find the thickness at the end of the stage of the region that followed the grid.
    V_gf = 0.0 ; z_top = 0.0
    do k=1,nz
      if (z_top >= CS%H_ML(i,j)) then
        wt = 0.0
      elseif (CS%h_ref(i,j,k,grp) > CS%H_ML(i,j) - z_top) then
        wt = (CS%H_ML(i,j) - z_top) / CS%h_ref(i,j,k,grp)
      else
        wt = 1.0
      endif
      wt_h(k) = wt * h(i,j,k)
      V_gf = V_gf + wt_h(k)
      z_top = z_top + CS%h_ref(i,j,k,grp)
    enddo

    do m=1,CS%ntr ; if (CS%group(m) == grp) then
      CH_new = column_mean(CS%H_ML(i,j), h(i,j,:), CS%Reg%Tr(m)%t(i,j,:), nz)
      if ((stage == MLB_REMAP) .or. (stage == MLB_ALE_ADJ)) then
        ! Regridding moves the grid but not the water, and the adjustments before it exchange water between
        ! layers with no net vertical transport, so the region is fixed in space, not to the grid.  For
        ! remapping, the change is due to remapping errors and to the change in the estimate of the part of
        ! a layer within the mixed layer that comes from treating each layer as uniform.
        CH_gf = CH_new
      else
        CH_gf = column_mean(V_gf, h(i,j,:), CS%Reg%Tr(m)%t(i,j,:), nz)
      endif
      CS%acc(i,j,stage,m) = CS%acc(i,j,stage,m) + (CH_gf - CS%CH_ref(i,j,m))
      if (present(pen_SW_dT) .and. (m == CS%ind_T) .and. (V_gf > 0.0)) then
        ! Move the part of the change due to penetrating shortwave into its own term.
        dT_sw = 0.0
        do k=1,nz ; dT_sw = dT_sw + wt_h(k) * pen_SW_dT(i,j,k) ; enddo
        dT_sw = dT_sw / V_gf
        CS%acc(i,j,stage,m) = CS%acc(i,j,stage,m) - dT_sw
        CS%acc(i,j,MLB_PEN_SW,m) = CS%acc(i,j,MLB_PEN_SW,m) + dT_sw
      endif
      ! Re-anchor the region at depth H below the new free surface.  The change is the vertical advection
      ! of the tracer through a mixed layer base that moves with the free surface (the grid's motion
      ! relative to that base, including the change in the base height as the surface moves).
      CS%acc(i,j,MLB_VADV,m) = CS%acc(i,j,MLB_VADV,m) + (CH_new - CH_gf)
      CS%CH_ref(i,j,m) = CH_new
    endif ; enddo
    do k=1,nz ; CS%h_ref(i,j,k,grp) = h(i,j,k) ; enddo
  endif ; enddo ; enddo

end subroutine group_stage_end

!> Save the temperatures and salinities before the boundary fluxes are applied, when the mixed layer
!! depth is updated after the boundary fluxes but before they are mixed, as it is with energetic PBL.
!! The next call to ML_budget_set_H then evaluates entrainment with this state, so that it does not include
!! the fluxes that have been deposited near the surface, and the stage of the boundary fluxes should end
!! after that call, so that the fluxes are averaged over the same mixed layer as the mixing that follows.
subroutine ML_budget_hold_state(CS, h, tv, G, GV)
  type(ML_tracer_budget_CS), pointer    :: CS !< The control structure for this module
  type(ocean_grid_type),     intent(in) :: G  !< The ocean's grid structure
  type(verticalGrid_type),   intent(in) :: GV !< The ocean's vertical grid structure
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)), &
                             intent(in) :: h  !< Layer thicknesses [H ~> m or kg m-2]
  type(thermo_var_ptrs),     intent(in) :: tv !< Thermodynamic variables

  integer :: i, j, k

  if (.not.associated(CS)) return
  if (CS%H_source /= ML_H_FROM_EPBL) return
  ! Any changes since the end of the previous stage are recorded as unattributed.
  call ML_budget_stage_end(CS, MLB_OTHER, h, G, GV)
  do k=1,GV%ke ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
    CS%T_hold(i,j,k) = tv%T(i,j,k)
    CS%S_hold(i,j,k) = tv%S(i,j,k)
  enddo ; enddo ; enddo
  CS%held = .true.

end subroutine ML_budget_hold_state

!> Update the mixed layer depth used by the budget, attributing the resulting change in the
!! mixed-layer-averaged tracers to entrainment.  This should be called immediately after the
!! boundary layer scheme has determined the new mixed layer depth.  If ML_budget_hold_state has been
!! called, the entrainment is evaluated with the temperatures, salinities and thicknesses at that time.
subroutine ML_budget_set_H(CS, BLD, h, tv, G, GV, source, h_passive)
  type(ML_tracer_budget_CS), pointer    :: CS  !< The control structure for this module
  type(ocean_grid_type),     intent(in) :: G   !< The ocean's grid structure
  type(verticalGrid_type),   intent(in) :: GV  !< The ocean's vertical grid structure
  real, dimension(SZI_(G),SZJ_(G)), &
                             intent(in) :: BLD !< The new mixed layer depth [Z ~> m]
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)), &
                             intent(in) :: h   !< Layer thicknesses [H ~> m or kg m-2]
  type(thermo_var_ptrs),     intent(in) :: tv  !< Thermodynamic variables, used to convert BLD to a
                                               !! mass per unit area in non-Boussinesq mode
  integer,                   intent(in) :: source !< The scheme that provided BLD, ML_H_FROM_EPBL,
                                               !! ML_H_FROM_KPP or ML_H_FROM_DENSITY.  Nothing is done
                                               !! unless this is the source of the mixed layer depth
                                               !! used by the budgets.
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)), &
                   optional, intent(in) :: h_passive !< The layer thicknesses that go with the passive
                                               !! tracers, if they differ from h [H ~> m or kg m-2]

  ! Local variables
  real :: CH_new   ! The tracer average with the new mixed layer depth [CU ~> conc]
  real :: dz(SZI_(G),SZK_(GV)) ! The vertical extent of the layers [Z ~> m]
  real :: z_top    ! The depth of the top of a layer [Z ~> m]
  integer :: i, j, k, m, nz

  if (.not.associated(CS)) return
  if (source /= CS%H_source) return
  if (.not.CS%held) then
    ! Any changes since the end of the previous stage are recorded as unattributed.  This also sets
    ! the reference thicknesses of each group to h or h_passive.
    call ML_budget_stage_end(CS, MLB_OTHER, h, G, GV, h_passive=h_passive)
  endif
  nz = GV%ke

  do j=G%jsc,G%jec
    if (.not.GV%Boussinesq) then
      ! In non-Boussinesq mode the mixed layer is the mass per unit area in the top BLD of the water
      ! column, found with the current density profile, and this mass is held fixed until the next call.
      call thickness_to_dz(h, tv, dz, j, G, GV)
      do i=G%isc,G%iec ; if (G%mask2dT(i,j) > 0.0) then
        CS%H_ML(i,j) = 0.0 ; z_top = 0.0
        do k=1,nz
          if (z_top >= BLD(i,j)) exit
          if (dz(i,k) > BLD(i,j) - z_top) then
            CS%H_ML(i,j) = CS%H_ML(i,j) + h(i,j,k) * ((BLD(i,j) - z_top) / dz(i,k))
          else
            CS%H_ML(i,j) = CS%H_ML(i,j) + h(i,j,k)
          endif
          z_top = z_top + dz(i,k)
        enddo
      endif ; enddo
    else
      do i=G%isc,G%iec ; if (G%mask2dT(i,j) > 0.0) then
        CS%H_ML(i,j) = max(GV%Z_to_H * BLD(i,j), 0.0)
      endif ; enddo
    endif
  do i=G%isc,G%iec ; if (G%mask2dT(i,j) > 0.0) then
    do m=1,CS%ntr
      if (CS%held .and. (m == CS%ind_T)) then
        CH_new = column_mean(CS%H_ML(i,j), CS%h_ref(i,j,:,CS%group(m)), CS%T_hold(i,j,:), nz)
      elseif (CS%held .and. (m == CS%ind_S)) then
        CH_new = column_mean(CS%H_ML(i,j), CS%h_ref(i,j,:,CS%group(m)), CS%S_hold(i,j,:), nz)
      else
        CH_new = column_mean(CS%H_ML(i,j), CS%h_ref(i,j,:,CS%group(m)), CS%Reg%Tr(m)%t(i,j,:), nz)
      endif
      CS%acc(i,j,MLB_ENTRAIN_H,m) = CS%acc(i,j,MLB_ENTRAIN_H,m) + (CH_new - CS%CH_ref(i,j,m))
      CS%CH_ref(i,j,m) = CH_new
    enddo
  endif ; enddo
  enddo
  CS%held = .false.

end subroutine ML_budget_set_H

!> Set the mixed layer depth from a potential density threshold, if that is the source of the mixed
!! layer depth used by the budgets.  This should be called at the end of the diabatic processes.
subroutine ML_budget_set_H_from_density(CS, h, tv, G, GV, US)
  type(ML_tracer_budget_CS), pointer    :: CS  !< The control structure for this module
  type(ocean_grid_type),     intent(in) :: G   !< The ocean's grid structure
  type(verticalGrid_type),   intent(in) :: GV  !< The ocean's vertical grid structure
  type(unit_scale_type),     intent(in) :: US  !< A dimensional unit scaling type
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)), &
                             intent(in) :: h   !< Layer thicknesses [H ~> m or kg m-2]
  type(thermo_var_ptrs),     intent(in) :: tv  !< Thermodynamic variables

  ! Local variables
  real :: MLD(SZI_(G),SZJ_(G)) ! The depth of the density-threshold mixed layer [Z ~> m]

  if (.not.associated(CS)) return
  if (CS%H_source /= ML_H_FROM_DENSITY) return
  call diagnoseMLDbyDensityDifference(-1, h, tv, CS%drho_ML, G, GV, US, CS%diag, CS%z_ref_ML, -1, -1, &
                                      MLD_out=MLD)
  call ML_budget_set_H(CS, MLD, h, tv, G, GV, ML_H_FROM_DENSITY)

end subroutine ML_budget_set_H_from_density

!> Post the mixed layer tracer budget diagnostics, as averages over the interval dt since the
!! previous posting.  This should be called where the model state is synchronized, within an
!! averaging window of length dt.
subroutine ML_budget_post(CS, h, dt, G, GV)
  type(ML_tracer_budget_CS), pointer    :: CS !< The control structure for this module
  type(ocean_grid_type),     intent(in) :: G  !< The ocean's grid structure
  type(verticalGrid_type),   intent(in) :: GV !< The ocean's vertical grid structure
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)), &
                             intent(in) :: h  !< Layer thicknesses [H ~> m or kg m-2]
  real,                      intent(in) :: dt !< The interval since the previous posting [T ~> s]

  ! Local variables
  real :: tend(SZI_(G),SZJ_(G))  ! A tendency of a mixed-layer-averaged tracer [CU T-1 ~> conc s-1]
  real :: resid(SZI_(G),SZJ_(G)) ! The budget residual [CU T-1 ~> conc s-1]
  real :: I_dt   ! The inverse of the averaging interval [T-1 ~> s-1]
  integer :: i, j, m, s

  if (.not.associated(CS)) return
  ! Any changes since the end of the previous stage are recorded as unattributed.
  call ML_budget_stage_end(CS, MLB_OTHER, h, G, GV)

  I_dt = 0.0 ; if (dt > 0.0) I_dt = 1.0 / dt

  if (CS%id_H > 0) call post_data(CS%id_H, CS%H_ML, CS%diag)
  do m=1,CS%ntr
    if (CS%id_CH(m) > 0) call post_data(CS%id_CH(m), CS%CH_ref(:,:,m), CS%diag)
    tend(:,:) = 0.0 ; resid(:,:) = 0.0
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      tend(i,j) = (CS%CH_ref(i,j,m) - CS%CH_post(i,j,m)) * I_dt
      resid(i,j) = CS%CH_ref(i,j,m) - CS%CH_post(i,j,m)
    enddo ; enddo
    do s=1,NUM_STAGES ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
      resid(i,j) = resid(i,j) - CS%acc(i,j,s,m)
    enddo ; enddo ; enddo
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      resid(i,j) = resid(i,j) * I_dt
    enddo ; enddo
    if (CS%id_tend(m) > 0) call post_data(CS%id_tend(m), tend, CS%diag)
    if (CS%id_resid(m) > 0) call post_data(CS%id_resid(m), resid, CS%diag)
    do s=1,NUM_STAGES
      if (CS%id_term(s,m) > 0) then
        do j=G%jsc,G%jec ; do i=G%isc,G%iec
          tend(i,j) = CS%acc(i,j,s,m) * I_dt
        enddo ; enddo
        call post_data(CS%id_term(s,m), tend, CS%diag)
      endif
    enddo
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      CS%CH_post(i,j,m) = CS%CH_ref(i,j,m)
    enddo ; enddo
  enddo
  CS%acc(:,:,:,:) = 0.0

end subroutine ML_budget_post

!> Deallocate the memory used by the mixed layer tracer budget diagnostics.
subroutine ML_tracer_budget_end(CS)
  type(ML_tracer_budget_CS), pointer :: CS !< The control structure for this module

  if (.not.associated(CS)) return
  deallocate(CS)  ! The allocatable components are deallocated automatically.
end subroutine ML_tracer_budget_end

!> Return the average of a tracer over the top D of a column, treating each layer as uniform.  If the
!! column is thinner than D the column average is returned, and if D is zero the top-layer value is.
function column_mean(D, h, C, nz) result(C_avg)
  real,    intent(in) :: D      !< The thickness over which to average [H ~> m or kg m-2]
  integer, intent(in) :: nz     !< The number of layers
  real,    intent(in) :: h(nz)  !< Layer thicknesses [H ~> m or kg m-2]
  real,    intent(in) :: C(nz)  !< Tracer concentrations [CU ~> conc]
  real                :: C_avg  !< The average tracer concentration [CU ~> conc]

  ! Local variables
  real :: z_top    ! The thickness above the top of a layer [H ~> m or kg m-2]
  real :: dh       ! The thickness of a layer within the averaging depth [H ~> m or kg m-2]
  real :: tr_sum   ! The thickness-weighted tracer sum [CU H ~> conc m]
  real :: h_sum    ! The thickness over which the sum is taken [H ~> m or kg m-2]
  integer :: k

  z_top = 0.0 ; tr_sum = 0.0 ; h_sum = 0.0
  do k=1,nz
    if (z_top >= D) exit
    dh = min(h(k), D - z_top)
    tr_sum = tr_sum + dh * C(k)
    h_sum = h_sum + dh
    z_top = z_top + h(k)
  enddo
  if (h_sum > 0.0) then
    C_avg = tr_sum / h_sum
  else
    C_avg = C(1)
  endif
end function column_mean

end module MOM_ML_tracer_budget
