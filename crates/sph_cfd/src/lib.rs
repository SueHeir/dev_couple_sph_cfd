//! # sph_cfd — reusable granular-SPH ↔ CFD coupling seam helpers
//!
//! This crate holds the general pieces every unresolved granular-SPH/CFD case repeats:
//! declarative gas/grid/gravity blocks, packed-bed closure/reference math, parcel
//! deposition and force-balance helpers, and the CFD-side `grass_multi` seam systems.
//! Case geometry, validation tolerances, comparison cases, and plots stay in `examples/`.

pub mod bed;
pub mod config;
pub mod drag;
pub mod host;
pub mod lander;
pub mod reference;
#[cfg(feature = "mpi-routing")]
pub mod routing;
pub mod seam;
pub mod volfrac;

pub mod prelude {
    pub use crate::bed::{
        axis_centers, bed_fluid_force_z, build_deposit_mesh, containing_cell,
        deposit_bed_void_fraction, deposit_worst_err, measure_umf, nearest_center, Parcel,
    };
    pub use crate::config::{GasCfg, GravityCfg, GridCfg};
    pub use crate::drag::{beta_for, ergun_beta, macdonald_beta, SeamMode};
    pub use crate::lander::{
        advance_sph_prescribed_footpads, advance_sph_prescribed_footpads_in,
        advance_sph_prescribed_rigid, advance_sph_prescribed_rigid_in, advance_sph_two_way_2dof,
        advance_sph_two_way_2dof_in, advance_sph_two_way_footpads, advance_sph_two_way_footpads_in,
        measure_under_pad_states, measure_under_pad_states_in, read_footpad_force,
        read_footpad_force_in, read_footpad_telemetry, read_footpad_telemetry_in,
        sample_footpad_forces, set_footpad_rigid_velocity, set_footpad_rigid_velocity_in,
        set_footpad_velocity, set_footpad_velocity_in, FootpadTelemetry, InitialBedPositions,
        LanderFootpadHandle, LanderFootpadPlugin, PadBedProbeConfig, PadBedState, RigidLander2Dof,
        SharedLanderState, VerticalLanderConfig, DEFAULT_CONTACT_FORCE_THRESHOLD,
        DEFAULT_SPH_SUBAPP, FOOTPAD_REST_SENTINEL_VZ,
    };
    pub use crate::reference::{
        archimedes, shields_critical_soulsby_whitehouse, shields_d_star, shields_threshold,
        u_mf_balance, u_mf_wen_yu,
    };
    pub use crate::seam::{
        add_standard_coupled_schedule, build_coupled_cfd, cleanup_subapps, coupled_diag,
        coupled_seam_system, export_kinematics, import_forces, prime_sph_and_spec, read_sph_bed,
        register_sph_fluid_force, sph_bed_state, sph_fluid_force, CoupledGasProps,
        CoupledRunResult, CoupledSeamDiag, ParcelSpec, Phase, R_GAS,
    };
    pub use crate::volfrac::{
        accumulate_volfrac_budget_sources, acoustic_period, allow_unequal_exchange_intervals,
        apply_sph_volfrac_forces_system, apply_subgrid_shields_step,
        assemble_granular_exchange_global_with_dt, assemble_granular_exchange_with_dt,
        assemble_subgrid_shields_sink_global_with_dt, assemble_volume_averaged_viscous_soa,
        bed_shear_stress_rough_wall, build_sph_bed_app, check_exchange_interval,
        clamp_porous_bed_eddy_viscosity, compute_porosity_gradient, couple_sph_cfd_volfrac,
        coupled_mass_inventory, damp_porous_bed_sst_state, damp_velocities_soa,
        damp_velocities_soa_physical, damp_velocities_vec3, damp_velocities_vec3_physical,
        dt_invariant_damp_factor, enforce_floor_z_guard, enforce_floor_z_guard_soa,
        enforce_floor_z_guard_vec3, evaluate_subgrid_shields_erosion, export_parcel_erosion,
        export_sph_points, extract_sph_peri_points, grain_scale_recession_velocity,
        granular_drag_source_system, import_sph_forces, intact_fraction,
        max_volume_averaged_diffusive_lambda, measure_crater, measure_initial_bed_top,
        measure_initial_bed_top_in, measure_initial_bed_top_surface, parse_args, parse_args_from,
        parse_args_with, physical_damping_tau, pipe_jet_nozzle_bc_system,
        porous_bed_sst_damping_system, predeposit_initial_porosity, predeposit_initial_porosity_in,
        refresh_porosity_preserve_intrinsic, refresh_porosity_preserve_intrinsic_in,
        refresh_porosity_preserve_intrinsic_with_scratch,
        refresh_porosity_preserve_intrinsic_with_scratch_in, register_sph_partial_erosion,
        register_sph_subgrid_erosion_data, settle_sph_app_hydrostatic, settle_sph_bed_hydrostatic,
        settle_sph_bed_hydrostatic_for_bed, settle_sph_bed_hydrostatic_physical,
        settle_sph_bed_hydrostatic_with_config, settle_sph_subapp, slope_adjusted_shields_tau_cr,
        solve_point_implicit_granular_speed, solve_point_implicit_granular_speed_with_phi,
        sonic_nozzle_bc_system, subgrid_shields_sink_system, sync_subgrid_shields_progress_to_cfd,
        volume_averaged_turb_cfl_clamp_system, volume_averaged_turb_viscous_system,
        BudgetSourceTracker, CompressibleNozzleState, CoupledMassInventory, CraterConfig,
        CraterMetrics, ExchangeClock, ExchangeInterval, FloorZGuardConfig, FloorZGuardPlugin, GranularDragConfig,
        GranularDragLaw, GranularDragPlugin, HydrostaticDamping, HydrostaticSettleConfig,
        HydrostaticSettleStats, PipeJetNozzleBc, PipeJetNozzleConfig, PipeJetNozzlePlugin,
        PointGranularDrag, PorosityRefreshBalance, PorosityRefreshScratch, RunArgs,
        ShieldsErosionLaw, SonicNozzleBc, SonicNozzleConfig, SonicNozzlePlugin, SphBedConfig,
        SphBedMaterial, SphInsertBox, SphNs, SphPartialErosion, SphSubgridErosionData,
        SphVolFracForces, SphVolFracSpec, SubgridShieldsConfig, SubgridShieldsDiagnostics,
        SubgridShieldsScratch, SubgridShieldsSinkField, SubgridShieldsSinkPlugin,
        VolFracBudgetPlugin, VolFracCouplePhase, VolumeAveragedTurbulenceConfig,
        VolumeAveragedTurbulencePlugin, DEFAULT_FLOOR_GUARD_RESTITUTION, GAMMA_AIR,
        VON_KARMAN_KAPPA,
    };
}
