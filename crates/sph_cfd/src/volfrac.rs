//! Volume-fraction (porous overlap) coupling between granular SPH particles
//! (`dev_soil_sph`) and compressible CFD (`dev_field_efvm`).
//!
//! ## Architecture
//!
//! This module mirrors and **directly reuses** the proven volume-fraction
//! coupling machinery in [`peri_cfd`] (`dev_couple_peri_cfd`) rather than
//! duplicating it:
//!
//! - **Conservative solid-volume deposition**: [`peri_cfd::deposit`]
//!   (`PorosityField`, `PorosityConfig`, `DepositionKernel`, `BoundaryWrap`,
//!   `GlobalUniformGrid`, `deposit_solid_fraction_global`,
//!   `deposit_solid_fraction_mpi`).
//! - **Volume-averaged compressible Euler solver**: [`peri_cfd::euler_porous`]
//!   (`PorosityPlugin`, `VolumeAveragedFluxPlugin`, `VolumeAveragedMusclPlugin`,
//!   well-balanced `p ∇ε` nozzle term and `-p ∂ε/∂t` compaction work).
//! - **Porous-aware boundary conditions**: [`peri_cfd::boundary`]
//!   (`VolumeAveragedBoundaryPlugin`, `PorousSubsonicInflow`,
//!   `PorousPressureOutlet`, `BackPressureOutlet`, `CharacteristicFarField`).
//! - **Adjoint gas-state interpolation & pressure gradient**:
//!   [`peri_cfd::interp`] (`interpolate_gas_to_points_global_into`,
//!   `cell_pressure_gradient`, `cell_intrinsic_pressure`).
//! - **Interphase exchange data types & point-implicit Darcy–Forchheimer**:
//!   [`peri_cfd::drag`] (`PointForce`, `InterphaseForceField`, `DragIntegration`,
//!   `StageWeightScheme`, `DragExchangeTotals`, `PermeabilityLaw`,
//!   `point_implicit_darcy_forchheimer`).
//!
//! On top of those shared primitives, this module adds:
//! 1. **Granular interphase drag closures** spanning dense packed beds to
//!    dilute mobilized / surface grains ([`GranularDragLaw`]):
//!    - **Ergun (1952)** (*Chem. Eng. Prog.* 48(2):89–94), delegating to
//!      `peri_cfd::drag::PermeabilityLaw::Ergun`;
//!    - **MacDonald et al. (1979)** (*Ind. Eng. Chem. Fundam.* 18(3):199–208),
//!      delegating to `peri_cfd::drag::PermeabilityLaw::MacDonald`;
//!    - **Wen & Yu (1966)** (*Chem. Eng. Prog. Symp. Ser.* 62(62):100–111);
//!    - **Gidaspow (1994)** (*Multiphase Flow and Fluidization*, Academic Press,
//!      Ch. 2: Ergun for `ε <= 0.8`, Wen–Yu for `ε > 0.8`);
//!    - **Di Felice (1994)** (*Int. J. Multiphase Flow* 20(1):153–159), smooth
//!      across all `ε ∈ (0, 1]`.
//! 2. **Conservative granular interphase exchange** ([`GranularDragPlugin`],
//!    [`assemble_granular_exchange_global_with_dt`]) using the exact same
//!    stencil weights `w_{p,c}` (`Σ_c w_{p,c} = 1`) as deposition so that
//!    `Σ_c V_c S_mom,c + Σ_p F_drag,p = 0` holds to floating-point round-off,
//!    with point-implicit stiff-drag integration and `-V_p ∇p` pressure-gradient
//!    forcing on particles.
//! 3. **SPH ↔ CFD `grass_multi` seam systems** ([`SphNs`], [`export_sph_points`],
//!    [`import_sph_forces`], [`apply_sph_volfrac_forces_system`],
//!    [`couple_sph_cfd_volfrac`]) reading free granular SPH particles
//!    (`sph.is_boundary[i] <= 0.5`) with physical solid volume `V_p = m_p / ρ_s`.

use std::any::TypeId;

use cfd_eos::{Eos, EosResource};
use cfd_solver::{RkStage, SolverState};
use cfd_state::CfdState;
use field_core::{FieldRegistry, FvMesh, MeshScheduleSet, StructuredMesh, UniformMesh};
use grass_app::prelude::*;
#[cfg(feature = "mpi-routing")]
use grass_mpi::{CommBackend, CommResource};
use grass_multi::{namespace, tick_n_times, Multi, MultiAppExt, MultiRes, MultiResMut, SubApps};
use grass_scheduler::prelude::*;
use grass_scheduler::{Res, ResMut};
use sph_core::prelude::*;

pub mod body_walls;
pub use body_walls::BodyWallPlugin;
pub mod budget;
pub use budget::{
    accumulate_volfrac_budget_sources, BudgetSourceTracker, VolFracBudgetPlugin,
};

pub mod crater;
pub use crater::{
    centre_bed_height, measure_crater, measure_initial_bed_top, measure_initial_bed_top_in,
    measure_initial_bed_top_surface, CraterConfig, CraterMetrics,
};

pub mod exchange_mean;
pub use exchange_mean::{take_exchange_mean, ExchangeMean, ExchangeMeanPlugin};

pub mod floor_guard;
pub use floor_guard::{
    enforce_floor_z_guard, enforce_floor_z_guard_soa, enforce_floor_z_guard_vec3,
    FloorZGuardConfig, FloorZGuardPlugin, DEFAULT_FLOOR_GUARD_RESTITUTION,
};

pub mod nozzle;
pub use nozzle::{
    pipe_jet_nozzle_bc_system, sonic_nozzle_bc_system, CompressibleNozzleState, PipeJetNozzleBc,
    PipeJetNozzleConfig, PipeJetNozzlePlugin, SonicNozzleBc, SonicNozzleConfig, SonicNozzlePlugin,
    RoundJet, StillAirOutlet, GAMMA_AIR,
};
pub mod setup;
pub use setup::{
    build_sph_bed_app, coupled_mass_inventory, exchange_steps, parse_args, parse_args_from,
    parse_args_with, predeposit_initial_porosity, predeposit_initial_porosity_in, BedPorosity,
    refresh_porosity_preserve_intrinsic, refresh_porosity_preserve_intrinsic_in,
    refresh_porosity_preserve_intrinsic_with_scratch,
    refresh_porosity_preserve_intrinsic_with_scratch_in, CoupledMassInventory,
    PorosityRefreshBalance, PorosityRefreshScratch, RunArgs, SphBedConfig, SphBedMaterial,
    SphInsertBox,
};
pub mod settle;
pub use settle::{
    acoustic_period, damp_velocities_soa, damp_velocities_soa_physical, damp_velocities_vec3,
    damp_velocities_vec3_physical, dt_invariant_damp_factor, physical_damping_tau,
    settle_sph_app_hydrostatic, settle_sph_bed_hydrostatic, settle_sph_bed_hydrostatic_for_bed,
    settle_sph_bed_hydrostatic_physical, settle_sph_bed_hydrostatic_with_config,
    HydrostaticDamping, HydrostaticSettleConfig, HydrostaticSettleStats,
};
pub mod shields_erosion;
#[cfg(feature = "mpi-routing")]
pub use shields_erosion::{
    assemble_subgrid_shields_sink_mpi_with_dt, subgrid_shields_sink_mpi_system,
    SubgridShieldsMpiRuntime,
};
pub use shields_erosion::{
    apply_subgrid_shields_step, assemble_subgrid_shields_sink_global_with_dt,
    bed_shear_stress_rough_wall, compute_porosity_gradient, evaluate_subgrid_shields_erosion,
    grain_scale_recession_velocity, register_sph_partial_erosion,
    register_sph_subgrid_erosion_data, slope_adjusted_shields_tau_cr, subgrid_shields_sink_system,
    sync_subgrid_shields_progress_to_cfd, ShieldsErosionLaw, SphPartialErosion,
    SphSubgridErosionData, SubgridShieldsConfig, SubgridShieldsDiagnostics, SubgridShieldsScratch,
    SubgridShieldsSinkField, SubgridShieldsSinkPlugin, VON_KARMAN_KAPPA,
};
pub mod turbulence;
pub use turbulence::{
    assemble_volume_averaged_viscous_soa, clamp_porous_bed_eddy_viscosity,
    damp_porous_bed_sst_state, max_volume_averaged_diffusive_lambda,
    porous_bed_sst_damping_system, volume_averaged_turb_cfl_clamp_system,
    volume_averaged_turb_viscous_system, VolumeAveragedTurbulenceConfig,
    VolumeAveragedTurbulencePlugin, DEFAULT_BED_EPS_THRESHOLD, DEFAULT_DIFFUSIVE_CFL,
    DEFAULT_POROUS_K_AMB, DEFAULT_POROUS_OMEGA_AMB,
};

pub use peri_cfd::boundary::{
    volume_averaged_boundary_system, BackPressureOutlet, CharacteristicFarField,
    CharacteristicInflowSpec, CharacteristicPressureOutlet, CharacteristicSubsonicInflow,
    PorousPressureOutlet, PorousSubsonicInflow, SubsonicVelocityTempInflow, VolumeAveragedBc,
    VolumeAveragedBoundaryPlugin,
};
pub use peri_cfd::deposit::{
    axis_stencil, deposit_solid_fraction, deposit_solid_fraction_global, relative_volume_error,
    total_solid_volume, AxisStencil, BoundaryWrap, DepositionKernel, DepositionStats,
    GlobalUniformGrid, PeriPoint, PeriPointSet, PorosityConfig, PorosityField,
};
pub use peri_cfd::drag::{
    compressible_darcy_forchheimer_dp, point_implicit_darcy_forchheimer, DragConfig,
    DragExchangeTotals, DragIntegration, InterphaseForceField, PermeabilityLaw, PointForce,
    PointImplicitDrag, PressureInlet, StageWeightScheme,
};
pub use peri_cfd::euler_porous::{
    init_porosity_system, porosity_boundary_system, porosity_transient_system, rk_stage_time,
    volume_averaged_flux_system, volume_averaged_muscl_flux_system, IntrinsicLimiter,
    IntrinsicMusclSlopes, PorosityPlugin, VolumeAveragedConfig, VolumeAveragedFluxPlugin,
    VolumeAveragedMusclPlugin,
};
pub use peri_cfd::interp::{
    cell_intrinsic_pressure, cell_pressure_gradient, interpolate_gas_to_points,
    interpolate_gas_to_points_global, interpolate_gas_to_points_global_into,
    interpolate_gas_to_points_into, GasStateAtPoint, InterpolatedGasField,
};
pub use peri_cfd::mpi_util::CommHandle;
pub use peri_cfd::quasi_steady::{
    advance_porous_flow_quasi_steady, advance_subapp_quasi_steady, DualTimeOrder, LowMachPrecond,
    PorousFlowAdvanceMode, QuasiSteadyAdvancePlugin, QuasiSteadyConfig, QuasiSteadyDriverState,
    QuasiSteadyReport, WeissSmithPrecondConfig,
};
#[cfg(feature = "mpi-routing")]
pub use peri_cfd::seam::{
    deposit_solid_fraction_mpi, interpolate_gas_to_points_mpi_into, MpiCouplingBuffers,
};
pub use peri_cfd::seam::{
    deposit_points_system, inspect_subapp_resource, interpolate_gas_system, read_subapp_resource,
    with_subapp_resource, CfdNs, PorosityRateTracker, R_GAS,
};
pub use peri_cfd::snapshot::{
    frame_path, read_f64_frame, read_f64_slice, write_f64_frame, write_f64_slice, CfdCell2DSample,
    CfdSlice2D, PdPoint2DSample, PdSlice2D, SnapshotSeriesReader, SnapshotSeriesWriter,
    CFD_2D_STRIDE, DEFAULT_CFD_PREFIX, DEFAULT_META_FILENAME, DEFAULT_PD_PREFIX,
    DEFAULT_TIMESERIES_FILENAME, PD_2D_STRIDE,
};

namespace!(pub SphNs = "sph");

/// Four-phase parent schedule for volume-fraction SPH ↔ CFD coupling, matching
/// `peri_cfd::seam::CouplePhase`.
#[derive(ScheduleSet, Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum VolFracCouplePhase {
    /// Export free SPH particle positions, velocities, and solid volumes to `CfdNs`.
    Export,
    /// Advance the CFD sub-App (deposit solid fraction, evolve volume-averaged gas).
    TickCfd,
    /// Import stage-averaged fluid forces from `CfdNs` to `SphNs`.
    Import,
    /// Advance the granular SPH sub-App.
    TickSph,
}

/// Granular interphase drag closure spanning dense packed beds (`ε ~ 0.35–0.65`)
/// to dilute fluidized / entrained grains (`ε -> 1`).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum GranularDragLaw {
    /// Zero interphase drag (useful for well-balancing tests and severed-drag controls).
    #[default]
    Zero,
    /// Ergun (1952) packed-bed correlation (150 / 1.75).
    ///
    /// Reference: S. Ergun, *Chem. Eng. Prog.* **48**(2):89–94 (1952).
    Ergun {
        /// Physical grain diameter `d` \[m\].
        diameter: f64,
    },
    /// MacDonald et al. (1979) "Ergun revisited" correlation (180 / 1.8).
    ///
    /// Reference: I. F. MacDonald, M. S. El-Sayed, K. Mow & F. A. L. Dullien,
    /// *Ind. Eng. Chem. Fundam.* **18**(3):199–208 (1979).
    MacDonald {
        /// Physical grain diameter `d` \[m\].
        diameter: f64,
    },
    /// Wen & Yu (1966) dilute-to-moderate suspension drag law.
    ///
    /// Reference: C. Y. Wen & Y. H. Yu, *Chem. Eng. Prog. Symp. Ser.*
    /// **62**(62):100–111 (1966).
    WenYu {
        /// Physical grain diameter `d` \[m\].
        diameter: f64,
    },
    /// Gidaspow (1994) composite closure: Ergun (1952) for `ε <= 0.8` and
    /// Wen & Yu (1966) for `ε > 0.8`.
    ///
    /// Reference: D. Gidaspow, *Multiphase Flow and Fluidization: Continuum and
    /// Kinetic Theory Descriptions*, Academic Press (1994), Ch. 2.
    Gidaspow {
        /// Physical grain diameter `d` \[m\].
        diameter: f64,
    },
    /// Di Felice (1994) smooth voidage-function drag law valid across all
    /// `ε ∈ (0, 1]`.
    ///
    /// Reference: R. Di Felice, "The voidage function for fluid-particle
    /// interaction systems," *Int. J. Multiphase Flow* **20**(1):153–159 (1994).
    DiFelice {
        /// Physical grain diameter `d` \[m\].
        diameter: f64,
    },
}

impl GranularDragLaw {
    /// Particle Reynolds number `Re_p = ε ρ |u_rel| d / μ` (based on superficial
    /// relative velocity `ε |u_rel|`, the standard convention for Wen–Yu and
    /// Di Felice).
    #[inline]
    pub fn particle_re(eps: f64, rho: f64, mu: f64, d: f64, rel_speed: f64) -> f64 {
        if mu <= 0.0 || d <= 0.0 {
            return 0.0;
        }
        eps.clamp(1e-6, 1.0) * rho * rel_speed * d / mu
    }

    /// Nonsingular drag coefficient per unit solid volume `(β / φ)` [kg/(m³·s)],
    /// such that the interphase drag force on a particle of solid volume `V_p` is
    ///
    /// ```text
    ///   F_drag,p = V_p * (β / φ) * (u_g - u_s),
    /// ```
    ///
    /// and the bulk interphase drag density is `f_d = β (u_g - u_s) = φ (β / φ) (u_g - u_s)`.
    ///
    /// Evaluating `β / φ` directly cancels `(1 - ε)` analytically for Wen–Yu,
    /// Gidaspow (`ε > 0.8`), and Di Felice, giving the exact single-sphere drag
    /// force in the dilute limit `ε -> 1` without dividing by `1 - ε`.
    #[inline]
    pub fn beta_over_phi(&self, eps: f64, rho: f64, mu: f64, rel_speed: f64) -> f64 {
        let eps = eps.clamp(1e-6, 1.0);
        let phi = (1.0 - eps).max(0.0);
        match *self {
            Self::Zero => 0.0,
            Self::Ergun { diameter: d } => {
                150.0 * phi * mu / (eps * d * d) + 1.75 * rho * rel_speed / d
            }
            Self::MacDonald { diameter: d } => {
                180.0 * phi * mu / (eps * d * d) + 1.8 * rho * rel_speed / d
            }
            Self::WenYu { diameter: d } => Self::wen_yu_beta_over_phi(eps, rho, mu, d, rel_speed),
            Self::Gidaspow { diameter: d } => {
                if eps <= 0.8 {
                    150.0 * phi * mu / (eps * d * d) + 1.75 * rho * rel_speed / d
                } else {
                    Self::wen_yu_beta_over_phi(eps, rho, mu, d, rel_speed)
                }
            }
            Self::DiFelice { diameter: d } => {
                Self::di_felice_beta_over_phi(eps, rho, mu, d, rel_speed)
            }
        }
    }

    /// Bulk interphase momentum-exchange coefficient `β = φ (β / φ)` [kg/(m³·s)].
    #[inline]
    pub fn beta(&self, eps: f64, rho: f64, mu: f64, rel_speed: f64) -> f64 {
        let eps = eps.clamp(1e-6, 1.0);
        let phi = (1.0 - eps).max(0.0);
        match *self {
            Self::Ergun { diameter } => {
                PermeabilityLaw::Ergun { diameter }.beta_df(eps, rho, mu, rel_speed)
            }
            Self::MacDonald { diameter } => {
                PermeabilityLaw::MacDonald { diameter }.beta_df(eps, rho, mu, rel_speed)
            }
            _ => phi * self.beta_over_phi(eps, rho, mu, rel_speed),
        }
    }

    #[inline]
    fn wen_yu_beta_over_phi(eps: f64, rho: f64, mu: f64, d: f64, rel_speed: f64) -> f64 {
        // β_WY = (3/4) C_d ε (1 - ε) ρ |u_rel| / d * ε^(-2.65)
        // => β_WY / (1 - ε) = (3/4) (C_d Re_p) μ / d^2 * ε^(-2.65)
        // where C_d Re_p = 24 (1 + 0.15 Re_p^0.687) for Re_p < 1000,
        //       C_d Re_p = 0.44 Re_p               for Re_p >= 1000.
        let re = Self::particle_re(eps, rho, mu, d, rel_speed);
        let cd_re = if re < 1000.0 {
            24.0 * (1.0 + 0.15 * re.powf(0.687))
        } else {
            0.44 * re
        };
        0.75 * cd_re * mu / (d * d) * eps.powf(-2.65)
    }

    #[inline]
    fn di_felice_beta_over_phi(eps: f64, rho: f64, mu: f64, d: f64, rel_speed: f64) -> f64 {
        // Di Felice (1994):
        //   C_d0(Re_p) = (0.63 + 4.8 / sqrt(Re_p))^2
        //   chi(Re_p)  = 3.7 - 0.65 * exp(-0.5 * (1.5 - log10(Re_p))^2)
        //   F_drag     = (1/2) C_d0 ρ (π d^2 / 4) ε^2 |u_rel| u_rel * ε^(-chi)
        //   F_drag/V_p = (3/4) C_d0 ρ |u_rel| / d * ε^(2 - chi) * u_rel
        //              = (3/4) (C_d0 Re_p) μ / d^2 * ε^(1 - chi) * u_rel
        let re = Self::particle_re(eps, rho, mu, d, rel_speed);
        let (cd0_re, chi) = if re <= 1e-12 {
            // Smooth Stokes limit: (4.8)^2 = 23.04, chi -> 3.7.
            (23.04, 3.7)
        } else {
            let s = 0.63 * re.sqrt() + 4.8;
            let cd0_re = s * s;
            let log_re = re.log10();
            let diff = 1.5 - log_re;
            let chi = 3.7 - 0.65 * (-0.5 * diff * diff).exp();
            (cd0_re, chi)
        };
        0.75 * cd0_re * mu / (d * d) * eps.powf(1.0 - chi)
    }
}

/// Configuration for granular SPH ↔ CFD interphase momentum exchange.
#[derive(Clone, Copy, Debug)]
pub struct GranularDragConfig {
    /// Gas dynamic viscosity `μ` [Pa·s].
    pub viscosity: f64,
    /// Whether to include the `-V_p ∇p` pressure-gradient force on SPH particles.
    /// Always `true` in production; set `false` only for negative-control tests.
    pub include_pressure_grad: bool,
    /// Whether to include the drag work term `-F_drag · u_s` in the CFD energy RHS.
    pub include_drag_work: bool,
    /// Stage-weight scheme matching the CFD time integrator.
    pub stage_weights: StageWeightScheme,
    /// Time-integration treatment for the drag source (`PointImplicit` by default).
    pub integration: DragIntegration,
    /// Negative-control fault injection: divide drag force by `ε` (injecting
    /// the classic `ε²`-instead-of-`ε³` porosity power error). Always `false`
    /// in production.
    pub corrupt_eps_power: bool,
}

impl Default for GranularDragConfig {
    fn default() -> Self {
        Self {
            viscosity: 1.8e-5,
            include_pressure_grad: true,
            include_drag_work: true,
            stage_weights: StageWeightScheme::TvdRk3,
            integration: DragIntegration::PointImplicit,
            corrupt_eps_power: false,
        }
    }
}

/// Per-point granular drag law storage (SoA column alongside [`PeriPointSet`]).
#[derive(Clone, Debug, Default)]
pub struct PointGranularDrag {
    /// Optional per-point drag laws indexed identically to `PeriPointSet::points`.
    pub laws: Vec<GranularDragLaw>,
    /// Fallback law when `laws` is empty or shorter than `PeriPointSet::points`.
    pub default_law: GranularDragLaw,
    /// Solid volume that feels drag, per point, where it differs from the exported volume.
    pub volumes: Option<Vec<f64>>,
}

impl PointGranularDrag {
    /// Uniform granular drag law applied to every SPH particle.
    pub fn uniform(law: GranularDragLaw) -> Self {
        Self {
            laws: Vec::new(),
            default_law: law,
            volumes: None,
        }
    }

    /// Drag law for particle index `idx`.
    #[inline]
    pub fn law_for(&self, idx: usize) -> GranularDragLaw {
        self.laws.get(idx).copied().unwrap_or(self.default_law)
    }

    /// Solid volume that feels drag for point `idx` with exported volume `exported`.
    #[inline]
    pub fn volume_for(&self, idx: usize, exported: f64) -> f64 {
        self.volumes.as_ref().map_or(exported, |v| v[idx])
    }
}

#[inline]
fn stage_weight_and_reset(scheme: StageWeightScheme, stage: RkStage) -> (f64, bool) {
    match scheme {
        StageWeightScheme::ForwardEuler => (1.0, true),
        StageWeightScheme::TvdRk3 => match stage {
            RkStage::First => (1.0 / 6.0, true),
            RkStage::Second => (1.0 / 6.0, false),
            RkStage::Third => (2.0 / 3.0, false),
        },
    }
}

/// Solve the scalar point-implicit drag balance for a general monotone
/// [`GranularDragLaw`] with an explicit effective solid volume fraction
/// `phi_eff`:
///
/// ```text
///   (m_g_pred + dt * phi_eff * (β/φ)(ε, w*)) * w* = m_g_pred * w_pred,
/// ```
///
/// returning the post-drag relative speed `w* ∈ [0, w_pred]`.
///
/// Passing `phi_eff = (1 - ε).max(φ_drag)` where `φ_drag = Σ_p w_{p,c} V_p / V_c`
/// is the actual drag-producing parcel solid fraction in the cell ensures
/// point-implicit stability even when `1 - ε` understates it, for example where
/// `ε` is clamped at `eps_min`.
#[inline]
#[allow(clippy::too_many_arguments)]
pub fn solve_point_implicit_granular_speed_with_phi(
    law: GranularDragLaw,
    eps: f64,
    phi_eff: f64,
    rho: f64,
    mu: f64,
    m_g_pred: f64,
    w_pred: f64,
    dt: f64,
    corrupt_eps_power: bool,
) -> f64 {
    if w_pred <= 0.0 || dt <= 0.0 || phi_eff <= 0.0 || matches!(law, GranularDragLaw::Zero) {
        return w_pred;
    }
    let eps_c = eps.clamp(1e-6, 1.0);
    let phi_por = 1.0 - eps_c;
    if !corrupt_eps_power && (phi_eff - phi_por).abs() <= 1e-12 {
        match law {
            GranularDragLaw::Ergun { diameter } => {
                let pi = point_implicit_darcy_forchheimer(
                    PermeabilityLaw::Ergun { diameter },
                    eps,
                    rho,
                    mu,
                    m_g_pred,
                    [w_pred, 0.0, 0.0],
                    dt,
                );
                return pi.rel_vel[0];
            }
            GranularDragLaw::MacDonald { diameter } => {
                let pi = point_implicit_darcy_forchheimer(
                    PermeabilityLaw::MacDonald { diameter },
                    eps,
                    rho,
                    mu,
                    m_g_pred,
                    [w_pred, 0.0, 0.0],
                    dt,
                );
                return pi.rel_vel[0];
            }
            GranularDragLaw::Gidaspow { diameter } if eps <= 0.8 => {
                let pi = point_implicit_darcy_forchheimer(
                    PermeabilityLaw::Ergun { diameter },
                    eps,
                    rho,
                    mu,
                    m_g_pred,
                    [w_pred, 0.0, 0.0],
                    dt,
                );
                return pi.rel_vel[0];
            }
            _ => {}
        }
    }

    let scale_err = if corrupt_eps_power { 1.0 / eps_c } else { 1.0 };
    let m = m_g_pred.max(1e-30);
    let rhs = m * w_pred;

    // g(w) = (m + dt * phi_eff * beta_over_phi(w)) * w - m * w_pred is strictly
    // increasing on [0, w_pred] with g(0) = -m * w_pred < 0 and g(w_pred) >= 0.
    let eval = |w: f64| -> f64 {
        let beta = phi_eff * law.beta_over_phi(eps_c, rho, mu, w) * scale_err;
        (m + dt * beta) * w - rhs
    };

    let (mut lo, mut hi) = (0.0, w_pred);
    let beta0 = phi_eff * law.beta_over_phi(eps_c, rho, mu, w_pred) * scale_err;
    let mut w = w_pred / (1.0 + dt * beta0 / m);
    for _ in 0..40 {
        let f = eval(w);
        if f.abs() <= 1e-13 * rhs {
            return w;
        }
        if f < 0.0 {
            lo = w;
        } else {
            hi = w;
        }
        if hi - lo <= 1e-14 * w_pred {
            return 0.5 * (lo + hi);
        }
        // Fixed-point / secant step clamped inside (lo, hi).
        let beta_w = phi_eff * law.beta_over_phi(eps_c, rho, mu, w) * scale_err;
        let w_fp = rhs / (m + dt * beta_w);
        w = if w_fp > lo && w_fp < hi {
            0.5 * (w_fp + 0.5 * (lo + hi))
        } else {
            0.5 * (lo + hi)
        };
    }
    0.5 * (lo + hi)
}

/// Solve the scalar point-implicit drag balance for a general monotone
/// [`GranularDragLaw`]:
///
/// ```text
///   (m_g_pred + dt * β(w*)) * w* = m_g_pred * w_pred,
/// ```
///
/// returning the post-drag relative speed `w* ∈ [0, w_pred]`.
#[inline]
#[allow(clippy::too_many_arguments)]
pub fn solve_point_implicit_granular_speed(
    law: GranularDragLaw,
    eps: f64,
    rho: f64,
    mu: f64,
    m_g_pred: f64,
    w_pred: f64,
    dt: f64,
    corrupt_eps_power: bool,
) -> f64 {
    let phi_eff = 1.0 - eps.clamp(1e-6, 1.0);
    solve_point_implicit_granular_speed_with_phi(
        law,
        eps,
        phi_eff,
        rho,
        mu,
        m_g_pred,
        w_pred,
        dt,
        corrupt_eps_power,
    )
}

/// Evaluate granular drag + `-V_p ∇p` on each SPH particle on a serial
/// [`UniformMesh`] with substage timestep `dt` \[s\], depositing the exact
/// equal-and-opposite drag sink into `state.rhs`.
#[allow(clippy::too_many_arguments)]
pub fn assemble_granular_exchange_with_dt(
    mesh: &UniformMesh,
    state: &mut CfdState,
    porosity: &PorosityField,
    eos: &dyn Eos,
    points: &[PeriPoint],
    drag_laws: &PointGranularDrag,
    porosity_cfg: PorosityConfig,
    drag_cfg: GranularDragConfig,
    dt: f64,
    out_forces: &mut Vec<PointForce>,
) -> DragExchangeTotals {
    let global = GlobalUniformGrid::from_serial_mesh(mesh);
    assemble_granular_exchange_global_with_dt(
        mesh,
        &global,
        state,
        porosity,
        eos,
        points,
        drag_laws,
        porosity_cfg,
        drag_cfg,
        dt,
        out_forces,
    )
}

/// Evaluate granular drag + `-V_p ∇p` on each SPH particle on a (possibly
/// MPI-decomposed) [`UniformMesh`] with substage timestep `dt` \[s\], using the
/// exact same conservative stencil weights `w_{p,c}` (`Σ_c w_{p,c} = 1`) from
/// [`peri_cfd::deposit::axis_stencil`].
#[allow(clippy::too_many_arguments)]
pub fn assemble_granular_exchange_global_with_dt(
    mesh: &UniformMesh,
    global: &GlobalUniformGrid,
    state: &mut CfdState,
    porosity: &PorosityField,
    eos: &dyn Eos,
    points: &[PeriPoint],
    drag_laws: &PointGranularDrag,
    porosity_cfg: PorosityConfig,
    drag_cfg: GranularDragConfig,
    dt: f64,
    out_forces: &mut Vec<PointForce>,
) -> DragExchangeTotals {
    let local_dims = mesh.dims();
    let ng = mesh.n_ghost();
    let offset = global.local_offset(mesh);
    let use_point_implicit = drag_cfg.integration == DragIntegration::PointImplicit && dt > 0.0;

    let mut drag_rhs = if use_point_implicit {
        vec![[0.0f64; 4]; state.rhs.len()]
    } else {
        Vec::new()
    };

    // Actual cell-level drag solid volume fraction `φ_drag[c] = Σ_p w_{p,c} V_p / V_c`
    // so point-implicit stabilization stays strictly contractive even when
    // `ε` is clamped at `eps_min`.
    let phi_drag = if use_point_implicit {
        let mut buf = vec![0.0f64; state.rhs.len()];
        for (idx, p) in points.iter().enumerate() {
            let volume = drag_laws.volume_for(idx, p.volume);
            if volume <= 0.0 {
                continue;
            }
            let sx = axis_stencil(
                p.pos[0],
                global.bounds_lo[0],
                global.bounds_hi[0],
                global.dims[0],
                porosity_cfg.wrap.periodic[0],
                porosity_cfg.kernel,
            );
            let sy = axis_stencil(
                p.pos[1],
                global.bounds_lo[1],
                global.bounds_hi[1],
                global.dims[1],
                porosity_cfg.wrap.periodic[1],
                porosity_cfg.kernel,
            );
            let sz = axis_stencil(
                p.pos[2],
                global.bounds_lo[2],
                global.bounds_hi[2],
                global.dims[2],
                porosity_cfg.wrap.periodic[2],
                porosity_cfg.kernel,
            );
            for &(gi, wx) in sx.as_slice() {
                if gi < offset[0] || gi >= offset[0] + local_dims[0] {
                    continue;
                }
                let li = gi - offset[0];
                for &(gj, wy) in sy.as_slice() {
                    if gj < offset[1] || gj >= offset[1] + local_dims[1] {
                        continue;
                    }
                    let lj = gj - offset[1];
                    let wxy = wx * wy;
                    for &(gk, wz) in sz.as_slice() {
                        if gk < offset[2] || gk >= offset[2] + local_dims[2] {
                            continue;
                        }
                        let lk = gk - offset[2];
                        let w = wxy * wz;
                        let c = mesh.idx_raw(li + ng, lj + ng, lk + ng);
                        buf[c] += w * volume / mesh.cell_volume(c);
                    }
                }
            }
        }
        buf
    } else {
        Vec::new()
    };

    out_forces.clear();
    out_forces.reserve(points.len());

    let mut totals = DragExchangeTotals::default();

    for (idx, p) in points.iter().enumerate() {
        let sx = axis_stencil(
            p.pos[0],
            global.bounds_lo[0],
            global.bounds_hi[0],
            global.dims[0],
            porosity_cfg.wrap.periodic[0],
            porosity_cfg.kernel,
        );
        let sy = axis_stencil(
            p.pos[1],
            global.bounds_lo[1],
            global.bounds_hi[1],
            global.dims[1],
            porosity_cfg.wrap.periodic[1],
            porosity_cfg.kernel,
        );
        let sz = axis_stencil(
            p.pos[2],
            global.bounds_lo[2],
            global.bounds_hi[2],
            global.dims[2],
            porosity_cfg.wrap.periodic[2],
            porosity_cfg.kernel,
        );

        let mut rho = 0.0;
        let mut u_g = [0.0; 3];
        let mut m_g_pred = 0.0;
        let mut u_g_pred = [0.0; 3];
        let mut phi_actual = 0.0;
        let mut eps = 0.0;
        let mut grad_p = [0.0; 3];
        let mut stencil_cells = [(0usize, 0.0f64); 27];
        let mut n_stencil = 0usize;

        for &(gi, wx) in sx.as_slice() {
            if gi < offset[0] || gi >= offset[0] + local_dims[0] {
                continue;
            }
            let li = gi - offset[0];
            for &(gj, wy) in sy.as_slice() {
                if gj < offset[1] || gj >= offset[1] + local_dims[1] {
                    continue;
                }
                let lj = gj - offset[1];
                let wxy = wx * wy;
                for &(gk, wz) in sz.as_slice() {
                    if gk < offset[2] || gk >= offset[2] + local_dims[2] {
                        continue;
                    }
                    let lk = gk - offset[2];
                    let w = wxy * wz;
                    let c = mesh.idx_raw(li + ng, lj + ng, lk + ng);
                    let ec = porosity.eps[c];
                    let u_intr = state.u[c] * (1.0 / ec);
                    let prim = eos.cons_to_prim(&u_intr);
                    let gp = cell_pressure_gradient(mesh, state, porosity, eos, li, lj, lk);

                    rho += w * prim.rho;
                    u_g[0] += w * prim.u;
                    u_g[1] += w * prim.v;
                    u_g[2] += w * prim.w;
                    eps += w * ec;
                    grad_p[0] += w * gp[0];
                    grad_p[1] += w * gp[1];
                    grad_p[2] += w * gp[2];

                    if use_point_implicit {
                        let m_pred_c = (state.u[c].rho + dt * state.rhs[c].rho).max(1e-30);
                        let inv_m = 1.0 / m_pred_c;
                        m_g_pred += w * m_pred_c;
                        u_g_pred[0] += w * (state.u[c].rho_u + dt * state.rhs[c].rho_u) * inv_m;
                        u_g_pred[1] += w * (state.u[c].rho_v + dt * state.rhs[c].rho_v) * inv_m;
                        u_g_pred[2] += w * (state.u[c].rho_w + dt * state.rhs[c].rho_w) * inv_m;
                        phi_actual += w * phi_drag[c];
                    }

                    stencil_cells[n_stencil] = (c, w);
                    n_stencil += 1;
                }
            }
        }

        if n_stencil == 0 {
            out_forces.push(PointForce::default());
            continue;
        }

        let law = drag_laws.law_for(idx);
        let volume = drag_laws.volume_for(idx, p.volume);
        let eps_c = eps.clamp(1e-6, 1.0);
        let fault_scale = if drag_cfg.corrupt_eps_power {
            1.0 / eps_c
        } else {
            1.0
        };

        let f_drag = if use_point_implicit {
            let u_rel_pred = [
                u_g_pred[0] - p.vel[0],
                u_g_pred[1] - p.vel[1],
                u_g_pred[2] - p.vel[2],
            ];
            let w_pred = (u_rel_pred[0] * u_rel_pred[0]
                + u_rel_pred[1] * u_rel_pred[1]
                + u_rel_pred[2] * u_rel_pred[2])
                .sqrt();
            if w_pred == 0.0 || matches!(law, GranularDragLaw::Zero) {
                [0.0; 3]
            } else {
                let phi_eff = (1.0 - eps_c).max(phi_actual);
                let w_new = solve_point_implicit_granular_speed_with_phi(
                    law,
                    eps_c,
                    phi_eff,
                    rho,
                    drag_cfg.viscosity,
                    m_g_pred,
                    w_pred,
                    dt,
                    drag_cfg.corrupt_eps_power,
                );
                let bop = law.beta_over_phi(eps_c, rho, drag_cfg.viscosity, w_new) * fault_scale;
                let coeff = volume * bop * (w_new / w_pred);
                [
                    coeff * u_rel_pred[0],
                    coeff * u_rel_pred[1],
                    coeff * u_rel_pred[2],
                ]
            }
        } else {
            let u_rel = [u_g[0] - p.vel[0], u_g[1] - p.vel[1], u_g[2] - p.vel[2]];
            let rel_speed =
                (u_rel[0] * u_rel[0] + u_rel[1] * u_rel[1] + u_rel[2] * u_rel[2]).sqrt();
            let bop = law.beta_over_phi(eps_c, rho, drag_cfg.viscosity, rel_speed) * fault_scale;
            let coeff = volume * bop;
            [coeff * u_rel[0], coeff * u_rel[1], coeff * u_rel[2]]
        };

        let f_pgrad = if drag_cfg.include_pressure_grad {
            [
                -p.volume * grad_p[0],
                -p.volume * grad_p[1],
                -p.volume * grad_p[2],
            ]
        } else {
            [0.0; 3]
        };

        let drag_work = if drag_cfg.include_drag_work {
            f_drag[0] * p.vel[0] + f_drag[1] * p.vel[1] + f_drag[2] * p.vel[2]
        } else {
            0.0
        };

        for &(c, w) in &stencil_cells[..n_stencil] {
            let w_inv_v = w / mesh.cell_volume(c);
            if use_point_implicit {
                drag_rhs[c][0] += f_drag[0] * w_inv_v;
                drag_rhs[c][1] += f_drag[1] * w_inv_v;
                drag_rhs[c][2] += f_drag[2] * w_inv_v;
                if drag_cfg.include_drag_work {
                    drag_rhs[c][3] += drag_work * w_inv_v;
                }
            } else {
                state.rhs[c].rho_u -= f_drag[0] * w_inv_v;
                state.rhs[c].rho_v -= f_drag[1] * w_inv_v;
                state.rhs[c].rho_w -= f_drag[2] * w_inv_v;
                if drag_cfg.include_drag_work {
                    state.rhs[c].rho_e -= drag_work * w_inv_v;
                }
            }
            totals.cfd_drag_sink[0] -= w * f_drag[0];
            totals.cfd_drag_sink[1] -= w * f_drag[1];
            totals.cfd_drag_sink[2] -= w * f_drag[2];
        }

        totals.pd_drag_force[0] += f_drag[0];
        totals.pd_drag_force[1] += f_drag[1];
        totals.pd_drag_force[2] += f_drag[2];
        totals.pd_pgrad_force[0] += f_pgrad[0];
        totals.pd_pgrad_force[1] += f_pgrad[1];
        totals.pd_pgrad_force[2] += f_pgrad[2];

        out_forces.push(PointForce {
            drag: f_drag,
            pressure_grad: f_pgrad,
        });
    }

    if use_point_implicit {
        for (rhs, d) in state.rhs.iter_mut().zip(drag_rhs.iter()) {
            rhs.rho_u -= d[0];
            rhs.rho_v -= d[1];
            rhs.rho_w -= d[2];
            rhs.rho_e -= d[3];
        }
    }

    totals
}

/// `PostFlux` system on the CFD sub-App: apply granular interphase drag sink
/// (and optional drag work) to `CfdState.rhs`, and accumulate stage-weighted
/// interphase forces (`drag` + `-V_p ∇p`) for export to the SPH sub-App.
#[allow(clippy::too_many_arguments)]
pub fn granular_drag_source_system(
    mesh: Res<UniformMesh>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    solver: Res<SolverState>,
    points: Res<PeriPointSet>,
    porosity_cfg: Res<PorosityConfig>,
    drag_laws: Res<PointGranularDrag>,
    drag_cfg: Res<GranularDragConfig>,
    mut forces: ResMut<InterphaseForceField>,
) {
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    let por = reg.expect::<PorosityField>("PorosityField not registered");

    let mut stage_forces = Vec::new();
    let totals = assemble_granular_exchange_with_dt(
        &mesh,
        &mut state,
        &por,
        &*eos.0,
        &points.points,
        &drag_laws,
        *porosity_cfg,
        *drag_cfg,
        solver.dt,
        &mut stage_forces,
    );

    let (w_stage, reset) = stage_weight_and_reset(drag_cfg.stage_weights, solver.rk_stage);
    if reset || forces.step_forces.len() != stage_forces.len() {
        forces.step_forces.clear();
        forces
            .step_forces
            .resize(stage_forces.len(), PointForce::default());
    }
    for (acc, f) in forces.step_forces.iter_mut().zip(stage_forces.iter()) {
        for d in 0..3 {
            acc.drag[d] += w_stage * f.drag[d];
            acc.pressure_grad[d] += w_stage * f.pressure_grad[d];
        }
    }

    forces.forces = stage_forces;
    forces.total_cfd_drag_sink = totals.cfd_drag_sink;
    forces.total_pd_drag_force = totals.pd_drag_force;
    forces.total_pd_pgrad_force = totals.pd_pgrad_force;
}

// ─── MPI-distributed granular drag exchange (`feature = "mpi-routing"`) ─────

#[cfg(feature = "mpi-routing")]
const GRANULAR_GATHER_STRIDE: usize = 13;
#[cfg(feature = "mpi-routing")]
const GRANULAR_SCATTER_STRIDE: usize = 4;

/// Reusable flat-SoA scratch buffers for MPI-distributed granular drag exchange
/// ([`granular_drag_source_mpi_system`],
/// [`assemble_granular_exchange_mpi_with_dt`]).
///
/// All bounding-box CSR routing tables, Cartesian rank-box lookup tables, and
/// sparse `reverse_reduce_f64` / `forward_exchange_closure` exchanges are
/// delegated directly to [`peri_cfd::seam::MpiCouplingBuffers`]. This struct
/// holds only the caller-side flat `Vec` staging slices so the four-pass hot
/// loop stays allocation-free once sized (zero `f64` atomics, zero per-particle
/// hash maps).
#[cfg(feature = "mpi-routing")]
#[derive(Clone, Debug, Default)]
pub struct GranularExchangeScratch {
    partial_soa: Vec<f64>,
    owned_reduced_soa: Vec<f64>,
    owned_closure_flat: Vec<f64>,
    routed_closure_flat: Vec<f64>,
    drag_rhs_scratch: Vec<[f64; 4]>,
    phi_drag_scratch: Vec<f64>,
    routed_volumes: Vec<f64>,
    stage_forces_scratch: Vec<PointForce>,
}

/// MPI-distributed granular drag + `-V_p ∇p` interphase momentum exchange on a
/// decomposed [`UniformMesh`] (`feature = "mpi-routing"`).
///
/// Mirrors [`peri_cfd::seam::assemble_darcy_forchheimer_exchange_mpi_with_dt`]
/// for all [`GranularDragLaw`] closures (`Ergun`, `MacDonald`, `WenYu`,
/// `Gidaspow`, `DiFelice`, `Zero`), reusing [`MpiCouplingBuffers`] directly
/// for bounding-box CSR routing and sparse four-pass exchange:
/// 1. CFD local stencil gather over `mpi_bufs.routed_points()` overlapping this
///    rank's box;
/// 2. Sparse reverse reduction via [`MpiCouplingBuffers::reverse_reduce_f64`]
///    to owning SPH ranks in deterministic rank order;
/// 3. Owner-side nonlinear granular drag closure + `-V_p ∇p` force evaluation;
/// 4. Sparse forward scatter via [`MpiCouplingBuffers::forward_exchange_closure`]
///    of `(F_drag, drag_work)` onto owned CFD cells.
///
/// Returns globally reduced [`DragExchangeTotals`] where
/// `cfd_drag_sink + pd_drag_force == 0` to machine round-off on every rank.
#[cfg(feature = "mpi-routing")]
#[allow(clippy::too_many_arguments)]
pub fn assemble_granular_exchange_mpi_with_dt(
    mesh: &UniformMesh,
    global: &GlobalUniformGrid,
    state: &mut CfdState,
    porosity: &PorosityField,
    eos: &dyn Eos,
    local_points: &[PeriPoint],
    drag_laws: &PointGranularDrag,
    porosity_cfg: PorosityConfig,
    drag_cfg: GranularDragConfig,
    dt: f64,
    comm: &dyn CommBackend,
    mpi_bufs: &mut MpiCouplingBuffers,
    scratch: &mut GranularExchangeScratch,
    sync_points: bool,
    out_forces: &mut Vec<PointForce>,
) -> DragExchangeTotals {
    if mpi_bufs.global_grid.is_none() {
        mpi_bufs.set_global_grid(global.clone());
    }
    if comm.size() <= 1 {
        return assemble_granular_exchange_global_with_dt(
            mesh,
            global,
            state,
            porosity,
            eos,
            local_points,
            drag_laws,
            porosity_cfg,
            drag_cfg,
            dt,
            out_forces,
        );
    }

    if sync_points
        || !mpi_bufs.is_points_synced()
        || mpi_bufs.local_point_count() != local_points.len()
    {
        mpi_bufs.configure_subdomain(mesh, global, porosity_cfg);
        mpi_bufs.sync_points(comm, local_points);
    } else {
        mpi_bufs.ensure_routing_matches(mesh, global, porosity_cfg, comm);
    }

    let local_dims = mesh.dims();
    let ng = mesh.n_ghost();
    let offset = global.local_offset(mesh);
    let use_point_implicit = drag_cfg.integration == DragIntegration::PointImplicit && dt > 0.0;
    let n_routed = mpi_bufs.routed_point_count();

    // Pass 0 (point-implicit): deposit actual cell-level drag solid volume fraction
    // `φ_drag[c] = Σ_p w_{p,c} V_p / V_c` across all routed parcels overlapping this rank.
    if use_point_implicit {
        scratch.phi_drag_scratch.resize(state.rhs.len(), 0.0);
        scratch.phi_drag_scratch.fill(0.0);
        if let Some(volumes) = &drag_laws.volumes {
            scratch.routed_volumes.resize(n_routed, 0.0);
            mpi_bufs.forward_exchange_closure(comm, 1, volumes, &mut scratch.routed_volumes);
        }
        for (idx, p) in mpi_bufs.routed_points().iter().enumerate() {
            let volume = match drag_laws.volumes {
                Some(_) => scratch.routed_volumes[idx],
                None => p.volume,
            };
            if volume <= 0.0 {
                continue;
            }
            let sx = axis_stencil(
                p.pos[0],
                global.bounds_lo[0],
                global.bounds_hi[0],
                global.dims[0],
                porosity_cfg.wrap.periodic[0],
                porosity_cfg.kernel,
            );
            let sy = axis_stencil(
                p.pos[1],
                global.bounds_lo[1],
                global.bounds_hi[1],
                global.dims[1],
                porosity_cfg.wrap.periodic[1],
                porosity_cfg.kernel,
            );
            let sz = axis_stencil(
                p.pos[2],
                global.bounds_lo[2],
                global.bounds_hi[2],
                global.dims[2],
                porosity_cfg.wrap.periodic[2],
                porosity_cfg.kernel,
            );
            for &(gi, wx) in sx.as_slice() {
                if gi < offset[0] || gi >= offset[0] + local_dims[0] {
                    continue;
                }
                let li = gi - offset[0];
                for &(gj, wy) in sy.as_slice() {
                    if gj < offset[1] || gj >= offset[1] + local_dims[1] {
                        continue;
                    }
                    let lj = gj - offset[1];
                    let wxy = wx * wy;
                    for &(gk, wz) in sz.as_slice() {
                        if gk < offset[2] || gk >= offset[2] + local_dims[2] {
                            continue;
                        }
                        let lk = gk - offset[2];
                        let w = wxy * wz;
                        let c = mesh.idx_raw(li + ng, lj + ng, lk + ng);
                        scratch.phi_drag_scratch[c] += w * volume / mesh.cell_volume(c);
                    }
                }
            }
        }
    }

    // Pass 1: CFD local weighted stencil gather over routed points only.
    scratch
        .partial_soa
        .resize(n_routed * GRANULAR_GATHER_STRIDE, 0.0);
    scratch.partial_soa.fill(0.0);

    for (idx, p) in mpi_bufs.routed_points().iter().enumerate() {
        let sx = axis_stencil(
            p.pos[0],
            global.bounds_lo[0],
            global.bounds_hi[0],
            global.dims[0],
            porosity_cfg.wrap.periodic[0],
            porosity_cfg.kernel,
        );
        let sy = axis_stencil(
            p.pos[1],
            global.bounds_lo[1],
            global.bounds_hi[1],
            global.dims[1],
            porosity_cfg.wrap.periodic[1],
            porosity_cfg.kernel,
        );
        let sz = axis_stencil(
            p.pos[2],
            global.bounds_lo[2],
            global.bounds_hi[2],
            global.dims[2],
            porosity_cfg.wrap.periodic[2],
            porosity_cfg.kernel,
        );

        let mut acc = [0.0f64; GRANULAR_GATHER_STRIDE];
        for &(gi, wx) in sx.as_slice() {
            if gi < offset[0] || gi >= offset[0] + local_dims[0] {
                continue;
            }
            let li = gi - offset[0];
            for &(gj, wy) in sy.as_slice() {
                if gj < offset[1] || gj >= offset[1] + local_dims[1] {
                    continue;
                }
                let lj = gj - offset[1];
                let wxy = wx * wy;
                for &(gk, wz) in sz.as_slice() {
                    if gk < offset[2] || gk >= offset[2] + local_dims[2] {
                        continue;
                    }
                    let lk = gk - offset[2];
                    let w = wxy * wz;
                    let c = mesh.idx_raw(li + ng, lj + ng, lk + ng);
                    let ec = porosity.eps[c];
                    let u_intr = state.u[c] * (1.0 / ec);
                    let prim = eos.cons_to_prim(&u_intr);
                    let gp = cell_pressure_gradient(mesh, state, porosity, eos, li, lj, lk);

                    acc[0] += w * prim.rho;
                    acc[1] += w * prim.u;
                    acc[2] += w * prim.v;
                    acc[3] += w * prim.w;
                    acc[4] += w * ec;
                    acc[5] += w * gp[0];
                    acc[6] += w * gp[1];
                    acc[7] += w * gp[2];

                    if use_point_implicit {
                        let m_pred_c = (state.u[c].rho + dt * state.rhs[c].rho).max(1e-30);
                        let inv_m = 1.0 / m_pred_c;
                        acc[8] += w * m_pred_c;
                        acc[9] += w * (state.u[c].rho_u + dt * state.rhs[c].rho_u) * inv_m;
                        acc[10] += w * (state.u[c].rho_v + dt * state.rhs[c].rho_v) * inv_m;
                        acc[11] += w * (state.u[c].rho_w + dt * state.rhs[c].rho_w) * inv_m;
                        acc[12] += w * scratch.phi_drag_scratch[c];
                    }
                }
            }
        }
        let b = idx * GRANULAR_GATHER_STRIDE;
        scratch.partial_soa[b..b + GRANULAR_GATHER_STRIDE].copy_from_slice(&acc);
    }

    // Pass 2: sparse reverse reduction to owning SPH ranks via `MpiCouplingBuffers`.
    let n_local = local_points.len();
    scratch
        .owned_reduced_soa
        .resize(n_local * GRANULAR_GATHER_STRIDE, 0.0);
    mpi_bufs.reverse_reduce_f64(
        comm,
        GRANULAR_GATHER_STRIDE,
        &scratch.partial_soa[..n_routed * GRANULAR_GATHER_STRIDE],
        &mut scratch.owned_reduced_soa[..n_local * GRANULAR_GATHER_STRIDE],
    );

    // Pass 3: owner-side nonlinear granular drag + `-V_p ∇p` evaluation.
    out_forces.clear();
    out_forces.reserve(n_local);
    scratch
        .owned_closure_flat
        .resize(n_local * GRANULAR_SCATTER_STRIDE, 0.0);

    let mut local_pd_drag_force = [0.0f64; 3];
    let mut local_pd_pgrad_force = [0.0f64; 3];

    for (k, p) in local_points.iter().enumerate() {
        let b = k * GRANULAR_GATHER_STRIDE;
        let s = &scratch.owned_reduced_soa[b..b + GRANULAR_GATHER_STRIDE];
        let rho = s[0];
        let u_g = [s[1], s[2], s[3]];
        let eps = s[4];
        let grad_p = [s[5], s[6], s[7]];

        if eps <= 0.0 {
            out_forces.push(PointForce::default());
            let ob = k * GRANULAR_SCATTER_STRIDE;
            scratch.owned_closure_flat[ob..ob + GRANULAR_SCATTER_STRIDE].fill(0.0);
            continue;
        }

        let law = drag_laws.law_for(k);
        let volume = drag_laws.volume_for(k, p.volume);
        let eps_c = eps.clamp(1e-6, 1.0);
        let fault_scale = if drag_cfg.corrupt_eps_power {
            1.0 / eps_c
        } else {
            1.0
        };

        let f_drag = if use_point_implicit {
            let m_g_pred = s[8];
            let u_rel_pred = [s[9] - p.vel[0], s[10] - p.vel[1], s[11] - p.vel[2]];
            let w_pred = (u_rel_pred[0] * u_rel_pred[0]
                + u_rel_pred[1] * u_rel_pred[1]
                + u_rel_pred[2] * u_rel_pred[2])
                .sqrt();
            if w_pred == 0.0 || matches!(law, GranularDragLaw::Zero) {
                [0.0; 3]
            } else {
                let phi_eff = (1.0 - eps_c).max(s[12]);
                let w_new = solve_point_implicit_granular_speed_with_phi(
                    law,
                    eps_c,
                    phi_eff,
                    rho,
                    drag_cfg.viscosity,
                    m_g_pred,
                    w_pred,
                    dt,
                    drag_cfg.corrupt_eps_power,
                );
                let bop = law.beta_over_phi(eps_c, rho, drag_cfg.viscosity, w_new) * fault_scale;
                let coeff = volume * bop * (w_new / w_pred);
                [
                    coeff * u_rel_pred[0],
                    coeff * u_rel_pred[1],
                    coeff * u_rel_pred[2],
                ]
            }
        } else {
            let u_rel = [u_g[0] - p.vel[0], u_g[1] - p.vel[1], u_g[2] - p.vel[2]];
            let rel_speed =
                (u_rel[0] * u_rel[0] + u_rel[1] * u_rel[1] + u_rel[2] * u_rel[2]).sqrt();
            let bop = law.beta_over_phi(eps_c, rho, drag_cfg.viscosity, rel_speed) * fault_scale;
            let coeff = volume * bop;
            [coeff * u_rel[0], coeff * u_rel[1], coeff * u_rel[2]]
        };

        let f_pgrad = if drag_cfg.include_pressure_grad {
            [
                -p.volume * grad_p[0],
                -p.volume * grad_p[1],
                -p.volume * grad_p[2],
            ]
        } else {
            [0.0; 3]
        };

        let drag_work = if drag_cfg.include_drag_work {
            f_drag[0] * p.vel[0] + f_drag[1] * p.vel[1] + f_drag[2] * p.vel[2]
        } else {
            0.0
        };

        out_forces.push(PointForce {
            drag: f_drag,
            pressure_grad: f_pgrad,
        });
        local_pd_drag_force[0] += f_drag[0];
        local_pd_drag_force[1] += f_drag[1];
        local_pd_drag_force[2] += f_drag[2];
        local_pd_pgrad_force[0] += f_pgrad[0];
        local_pd_pgrad_force[1] += f_pgrad[1];
        local_pd_pgrad_force[2] += f_pgrad[2];

        let ob = k * GRANULAR_SCATTER_STRIDE;
        scratch.owned_closure_flat[ob] = f_drag[0];
        scratch.owned_closure_flat[ob + 1] = f_drag[1];
        scratch.owned_closure_flat[ob + 2] = f_drag[2];
        scratch.owned_closure_flat[ob + 3] = drag_work;
    }

    // Pass 4: sparse forward exchange of `(f_drag, drag_work)` via `MpiCouplingBuffers`.
    scratch
        .routed_closure_flat
        .resize(n_routed * GRANULAR_SCATTER_STRIDE, 0.0);
    mpi_bufs.forward_exchange_closure(
        comm,
        GRANULAR_SCATTER_STRIDE,
        &scratch.owned_closure_flat[..n_local * GRANULAR_SCATTER_STRIDE],
        &mut scratch.routed_closure_flat[..n_routed * GRANULAR_SCATTER_STRIDE],
    );

    // Pass 5: scatter equal-and-opposite drag sink onto owned CFD cells.
    if use_point_implicit {
        scratch.drag_rhs_scratch.resize(state.rhs.len(), [0.0; 4]);
        scratch.drag_rhs_scratch.fill([0.0; 4]);
    }

    let routed_points = mpi_bufs.routed_points();
    let mut local_cfd_sink = [0.0f64; 3];
    for (idx, p) in routed_points.iter().enumerate() {
        let rb = idx * GRANULAR_SCATTER_STRIDE;
        let f_drag = [
            scratch.routed_closure_flat[rb],
            scratch.routed_closure_flat[rb + 1],
            scratch.routed_closure_flat[rb + 2],
        ];
        let drag_work = scratch.routed_closure_flat[rb + 3];

        let sx = axis_stencil(
            p.pos[0],
            global.bounds_lo[0],
            global.bounds_hi[0],
            global.dims[0],
            porosity_cfg.wrap.periodic[0],
            porosity_cfg.kernel,
        );
        let sy = axis_stencil(
            p.pos[1],
            global.bounds_lo[1],
            global.bounds_hi[1],
            global.dims[1],
            porosity_cfg.wrap.periodic[1],
            porosity_cfg.kernel,
        );
        let sz = axis_stencil(
            p.pos[2],
            global.bounds_lo[2],
            global.bounds_hi[2],
            global.dims[2],
            porosity_cfg.wrap.periodic[2],
            porosity_cfg.kernel,
        );

        for &(gi, wx) in sx.as_slice() {
            if gi < offset[0] || gi >= offset[0] + local_dims[0] {
                continue;
            }
            let li = gi - offset[0];
            for &(gj, wy) in sy.as_slice() {
                if gj < offset[1] || gj >= offset[1] + local_dims[1] {
                    continue;
                }
                let lj = gj - offset[1];
                let wxy = wx * wy;
                for &(gk, wz) in sz.as_slice() {
                    if gk < offset[2] || gk >= offset[2] + local_dims[2] {
                        continue;
                    }
                    let lk = gk - offset[2];
                    let w = wxy * wz;
                    let c = mesh.idx_raw(li + ng, lj + ng, lk + ng);
                    let w_inv_v = w / mesh.cell_volume(c);
                    if use_point_implicit {
                        scratch.drag_rhs_scratch[c][0] += f_drag[0] * w_inv_v;
                        scratch.drag_rhs_scratch[c][1] += f_drag[1] * w_inv_v;
                        scratch.drag_rhs_scratch[c][2] += f_drag[2] * w_inv_v;
                        if drag_cfg.include_drag_work {
                            scratch.drag_rhs_scratch[c][3] += drag_work * w_inv_v;
                        }
                    } else {
                        state.rhs[c].rho_u -= f_drag[0] * w_inv_v;
                        state.rhs[c].rho_v -= f_drag[1] * w_inv_v;
                        state.rhs[c].rho_w -= f_drag[2] * w_inv_v;
                        if drag_cfg.include_drag_work {
                            state.rhs[c].rho_e -= drag_work * w_inv_v;
                        }
                    }
                    local_cfd_sink[0] -= w * f_drag[0];
                    local_cfd_sink[1] -= w * f_drag[1];
                    local_cfd_sink[2] -= w * f_drag[2];
                }
            }
        }
    }

    if use_point_implicit {
        for (rhs, d) in state.rhs.iter_mut().zip(scratch.drag_rhs_scratch.iter()) {
            rhs.rho_u -= d[0];
            rhs.rho_v -= d[1];
            rhs.rho_w -= d[2];
            rhs.rho_e -= d[3];
        }
    }

    let cfd_drag_sink = [
        comm.all_reduce_sum_f64(local_cfd_sink[0]),
        comm.all_reduce_sum_f64(local_cfd_sink[1]),
        comm.all_reduce_sum_f64(local_cfd_sink[2]),
    ];
    let pd_drag_force = [
        comm.all_reduce_sum_f64(local_pd_drag_force[0]),
        comm.all_reduce_sum_f64(local_pd_drag_force[1]),
        comm.all_reduce_sum_f64(local_pd_drag_force[2]),
    ];
    let pd_pgrad_force = [
        comm.all_reduce_sum_f64(local_pd_pgrad_force[0]),
        comm.all_reduce_sum_f64(local_pd_pgrad_force[1]),
        comm.all_reduce_sum_f64(local_pd_pgrad_force[2]),
    ];

    DragExchangeTotals {
        cfd_drag_sink,
        pd_drag_force,
        pd_pgrad_force,
    }
}

/// Bundled runtime resource for [`granular_drag_source_mpi_system`], holding
/// [`GranularDragConfig`], [`PointGranularDrag`], and reusable
/// [`GranularExchangeScratch`] so the system fits within GRASS's 10-parameter
/// `IntoSystem` arity while preserving [`GranularDragConfig`] and
/// [`PointGranularDrag`] as standalone resources.
#[cfg(feature = "mpi-routing")]
#[derive(Clone, Debug, Default)]
pub struct GranularDragMpiRuntime {
    pub config: GranularDragConfig,
    pub laws: PointGranularDrag,
    pub scratch: GranularExchangeScratch,
}

/// `PostFlux` system (`feature = "mpi-routing"`): MPI-distributed granular
/// interphase drag sink (and optional drag work) on `CfdState.rhs`, reusing
/// [`MpiCouplingBuffers`] directly and accumulating stage-weighted interphase
/// forces (`drag` + `-V_p ∇p`) for each rank's owned SPH particles into
/// [`InterphaseForceField`].
#[cfg(feature = "mpi-routing")]
#[allow(clippy::too_many_arguments)]
pub fn granular_drag_source_mpi_system(
    mesh: Res<UniformMesh>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    solver: Res<SolverState>,
    points: Res<PeriPointSet>,
    porosity_cfg: Res<PorosityConfig>,
    comm: Option<Res<CommResource>>,
    mut mpi_bufs: ResMut<MpiCouplingBuffers>,
    mut runtime: ResMut<GranularDragMpiRuntime>,
    mut forces: ResMut<InterphaseForceField>,
) {
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    let por = reg.expect::<PorosityField>("PorosityField not registered");
    let global = mpi_bufs
        .global_grid
        .clone()
        .unwrap_or_else(|| GlobalUniformGrid::from_serial_mesh(&mesh));

    let drag_cfg = runtime.config;
    let GranularDragMpiRuntime {
        ref laws,
        ref mut scratch,
        ..
    } = *runtime;
    let mut stage_forces = std::mem::take(&mut scratch.stage_forces_scratch);
    let totals = if let Some(comm_res) = comm.as_deref() {
        assemble_granular_exchange_mpi_with_dt(
            &mesh,
            &global,
            &mut state,
            &por,
            &*eos.0,
            &points.points,
            laws,
            *porosity_cfg,
            drag_cfg,
            solver.dt,
            comm_res.0.as_ref(),
            &mut mpi_bufs,
            scratch,
            false,
            &mut stage_forces,
        )
    } else {
        assemble_granular_exchange_global_with_dt(
            &mesh,
            &global,
            &mut state,
            &por,
            &*eos.0,
            &points.points,
            laws,
            *porosity_cfg,
            drag_cfg,
            solver.dt,
            &mut stage_forces,
        )
    };

    let (w_stage, reset) = stage_weight_and_reset(drag_cfg.stage_weights, solver.rk_stage);
    if reset || forces.step_forces.len() != stage_forces.len() {
        forces.step_forces.clear();
        forces
            .step_forces
            .resize(stage_forces.len(), PointForce::default());
    }
    for (acc, f) in forces.step_forces.iter_mut().zip(stage_forces.iter()) {
        for d in 0..3 {
            acc.drag[d] += w_stage * f.drag[d];
            acc.pressure_grad[d] += w_stage * f.pressure_grad[d];
        }
    }

    forces.forces.clear();
    forces.forces.extend_from_slice(&stage_forces);
    forces.total_cfd_drag_sink = totals.cfd_drag_sink;
    forces.total_pd_drag_force = totals.pd_drag_force;
    forces.total_pd_pgrad_force = totals.pd_pgrad_force;
    scratch.stage_forces_scratch = stage_forces;
}

/// Plugin registering granular interphase drag + `-V_p ∇p` exchange in
/// `MeshScheduleSet::PostFlux` on the CFD sub-App.
pub struct GranularDragPlugin {
    /// Drag exchange configuration.
    pub config: GranularDragConfig,
    /// Per-point granular drag law storage.
    pub laws: PointGranularDrag,
}

impl GranularDragPlugin {
    /// Create a plugin with a uniform granular drag law for all SPH particles.
    pub fn uniform(config: GranularDragConfig, law: GranularDragLaw) -> Self {
        Self {
            config,
            laws: PointGranularDrag::uniform(law),
        }
    }
}

impl Plugin for GranularDragPlugin {
    fn build(&self, app: &mut App) {
        app.add_resource(self.config);
        app.add_resource(self.laws.clone());
        app.add_resource(InterphaseForceField::default());
        #[cfg(feature = "mpi-routing")]
        {
            if app.get_resource_ref::<MpiCouplingBuffers>().is_none() {
                app.add_resource(MpiCouplingBuffers::default());
            }
            app.add_resource(GranularDragMpiRuntime {
                config: self.config,
                laws: self.laws.clone(),
                scratch: GranularExchangeScratch::default(),
            });
            app.add_update_system(granular_drag_source_mpi_system, MeshScheduleSet::PostFlux);
        }
        #[cfg(not(feature = "mpi-routing"))]
        {
            app.add_update_system(granular_drag_source_system, MeshScheduleSet::PostFlux);
        }
    }
}

/// Resource on `SphNs` describing how free SPH particles map to solid volumes
/// across the volume-fraction seam.
#[derive(Clone, Copy, Debug)]
pub struct SphVolFracSpec {
    /// Solid grain material density `ρ_s` [kg/m³], so `V_p = m_p / ρ_s`.
    pub rho_s: f64,
    /// Whether exported volumes are the intact part `(1 - ξ_p) V_p` of each parcel.
    pub partial_erosion: bool,
}

/// Fraction of a parcel's solid volume still in the bed at erosion progress `ξ`.
#[inline]
pub fn intact_fraction(progress: f64) -> f64 {
    (1.0 - progress).clamp(0.0, 1.0)
}

/// Visit every free SPH parcel as `(row, point)`, with the volume the gas must see.
///
/// Every deposit, drag and pressure-gradient path takes its solid volume from here.
fn for_each_free_parcel(
    atoms: &Atom,
    reg: &AtomDataRegistry,
    rho_s: f64,
    partial_erosion: bool,
    mut visit: impl FnMut(usize, PeriPoint),
) {
    let sph = reg.expect::<SphAtom>("for_each_free_parcel: SphAtom not registered");
    let erosion = partial_erosion.then(|| {
        reg.expect::<SphSubgridErosionData>(
            "partial erosion needs the SphSubgridErosionData column",
        )
    });
    let inv_rho_s = 1.0 / rho_s;
    for i in 0..atoms.nlocal() as usize {
        if sph.is_boundary[i] > 0.5 {
            continue;
        }
        let parcel_volume = sph.particle_mass[i] * inv_rho_s;
        let volume = match &erosion {
            Some(e) => parcel_volume * intact_fraction(e.progress[i]),
            None => parcel_volume,
        };
        visit(
            i,
            PeriPoint {
                id: atoms.tag[i] as u64,
                pos: [atoms.pos[i][0], atoms.pos[i][1], atoms.pos[i][2]],
                vel: [atoms.vel[i][0], atoms.vel[i][1], atoms.vel[i][2]],
                volume,
            },
        );
    }
}

/// Resource on `SphNs` holding the fluid forces imported from `CfdNs`, paired
/// with the `Atom` row indices of the free SPH particles that produced them.
#[derive(Clone, Debug, Default)]
pub struct SphVolFracForces {
    /// `Atom` local row index for each free particle in `PeriPointSet` order.
    pub atom_indices: Vec<usize>,
    /// Fluid force (`drag + pressure_grad`) on each free particle \[N\].
    pub forces: Vec<PointForce>,
}

/// Parent `Export` system: write free SPH parcels into `PeriPointSet` on `CfdNs`,
/// recording their `Atom` rows for force import.
pub fn export_sph_points(
    atoms: MultiRes<Atom, SphNs>,
    reg: MultiRes<AtomDataRegistry, SphNs>,
    spec: MultiRes<SphVolFracSpec, SphNs>,
    mut sph_forces: MultiResMut<SphVolFracForces, SphNs>,
    mut dst: MultiResMut<PeriPointSet, CfdNs>,
) {
    dst.points.clear();
    sph_forces.atom_indices.clear();
    for_each_free_parcel(&atoms, &reg, spec.rho_s, spec.partial_erosion, |i, p| {
        dst.points.push(p);
        sph_forces.atom_indices.push(i);
    });
}

/// Parent `Export` system under partial erosion: write each free parcel's full solid
/// volume and erosion progress into [`SubgridShieldsSinkField`], in `PeriPointSet` order.
///
/// With [`SubgridShieldsSinkField::release_eroded`], a parcel at `ξ >= 1` is loose grains:
/// all of its volume feels drag. It displaces no gas, so it gets no `-V ∇p`, whose
/// reaction reaches the gas only through `ε`. With [`SubgridShieldsSinkField::blend_drag`]
/// the loose share of every parcel feels drag, so nothing jumps at `ξ = 1`.
pub fn export_parcel_erosion(
    atoms: MultiRes<Atom, SphNs>,
    reg: MultiRes<AtomDataRegistry, SphNs>,
    spec: MultiRes<SphVolFracSpec, SphNs>,
    mut sink: MultiResMut<SubgridShieldsSinkField, CfdNs>,
    #[cfg(not(feature = "mpi-routing"))] mut drag: MultiResMut<PointGranularDrag, CfdNs>,
    #[cfg(feature = "mpi-routing")] mut drag: MultiResMut<GranularDragMpiRuntime, CfdNs>,
) {
    let erosion = reg.expect::<SphSubgridErosionData>("export_parcel_erosion");
    let mut volumes = sink.parcel_volumes.take().unwrap_or_default();
    volumes.clear();
    sink.progress.clear();
    for_each_free_parcel(&atoms, &reg, spec.rho_s, false, |i, p| {
        volumes.push(p.volume);
        sink.progress.push(erosion.progress[i]);
    });
    #[cfg(not(feature = "mpi-routing"))]
    let laws = &mut *drag;
    #[cfg(feature = "mpi-routing")]
    let laws = &mut drag.laws;
    let blend = sink.blend_drag;
    laws.volumes = sink.release_eroded.then(|| {
        let mut feels_drag = laws.volumes.take().unwrap_or_default();
        feels_drag.clear();
        feels_drag.extend(volumes.iter().zip(&sink.progress).map(|(&volume, &xi)| {
            if xi >= 1.0 || blend {
                volume
            } else {
                volume * intact_fraction(xi)
            }
        }));
        feels_drag
    });
    sink.parcel_volumes = Some(volumes);
}

/// Migration-safe per-atom [`AtomData`] column carrying the imported CFD
/// interphase fluid force (`drag + pressure_grad`, \[N\]) for each SPH atom.
///
/// Registered on `SphNs` by [`couple_sph_cfd_volfrac`] so that SOIL's
/// `comm::exchange` (and spatial sorting) automatically packs, migrates, and
/// unpacks each particle's fluid force across MPI rank boundaries during
/// active SPH substepping (`sph_substeps > 0`).
#[derive(Clone, Debug, Default)]
pub struct SphVolFracForceData {
    /// Imported fluid force `[fx, fy, fz]` \[N\] per atom (`[0.0; 3]` for
    /// frozen boundary particles).
    pub force: Vec<[f64; 3]>,
}

impl soil_core::AtomData for SphVolFracForceData {
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }

    fn snapshot(&self) -> Box<dyn soil_core::AtomData> {
        Box::new(self.clone())
    }

    fn len(&self) -> usize {
        self.force.len()
    }

    unsafe fn push_default(&mut self) {
        self.force.push([0.0; 3]);
    }

    fn reserve(&mut self, additional: usize) {
        self.force.reserve(additional);
    }

    unsafe fn truncate(&mut self, n: usize) {
        self.force.truncate(n);
    }

    unsafe fn swap_remove(&mut self, i: usize) {
        self.force.swap_remove(i);
    }

    fn pack(&self, i: usize, buf: &mut Vec<f64>) {
        let f = self.force[i];
        buf.push(f[0]);
        buf.push(f[1]);
        buf.push(f[2]);
    }

    unsafe fn unpack(&mut self, buf: &[f64]) -> usize {
        self.force.push([buf[0], buf[1], buf[2]]);
        3
    }

    unsafe fn apply_permutation(&mut self, perm: &[usize], n: usize) {
        let mut visited = Vec::new();
        soil_core::apply_permutation_in_place(&mut self.force, perm, n, &mut visited);
    }

    unsafe fn apply_permutation_with_scratch(
        &mut self,
        perm: &[usize],
        n: usize,
        visited: &mut Vec<bool>,
    ) {
        soil_core::apply_permutation_in_place(&mut self.force, perm, n, visited);
    }
}

/// Parent resource checking that both sides of one exchange cover the same time.
#[derive(Clone, Copy, Debug, Default)]
pub struct ExchangeInterval {
    /// SPH ticks per exchange.
    pub sph_substeps: usize,
    /// Skip the check, accepting that gas and parcel impulses then differ.
    pub allow_unequal: bool,
    /// CFD time at the start of the exchange \[s\].
    pub cfd_start: f64,
}

/// Accept exchanges whose CFD and SPH intervals differ, giving up impulse balance.
///
/// Loops that tick the sub-Apps by hand must call this too, because
/// [`check_exchange_interval`] cannot see them. Prints `basis`, which states what each
/// side advances per exchange.
pub fn allow_unequal_exchange_intervals(parent: &mut App, basis: &str) {
    parent
        .get_mut_resource(TypeId::of::<ExchangeInterval>())
        .expect("the parent App was not built by couple_sph_cfd_volfrac")
        .borrow_mut()
        .downcast_mut::<ExchangeInterval>()
        .unwrap()
        .allow_unequal = true;
    if is_root_rank(parent) {
        println!("EXCHANGE unequal gas and SPH intervals, impulse not balanced: {basis}");
    }
}

#[cfg(not(feature = "mpi-routing"))]
fn is_root_rank(_parent: &App) -> bool {
    true
}

#[cfg(feature = "mpi-routing")]
fn is_root_rank(parent: &App) -> bool {
    let Some(subs) = parent.get_resource_ref::<SubApps>() else {
        return true;
    };
    let Some(cfd) = subs.find("cfd") else {
        return true;
    };
    let Some(cell) = cfd.resource_cell(TypeId::of::<CommResource>()) else {
        return true;
    };
    let comm = cell.borrow();
    comm.downcast_ref::<CommResource>()
        .is_none_or(|comm| comm.rank() == 0)
}

/// Time each side of a hand-driven loop has advanced since the first exchange.
#[derive(Clone, Copy, Debug, Default)]
pub struct ExchangeClock {
    /// Exchanges recorded.
    pub exchanges: usize,
    /// Gas time integrated \[s\], not the solver clock, which a driver may reset.
    pub gas: f64,
    /// SPH time integrated \[s\].
    pub sph: f64,
}

impl ExchangeClock {
    /// Add one exchange and print the intervals of the first one.
    pub fn record(&mut self, gas: f64, sph: f64) {
        self.exchanges += 1;
        self.gas += gas;
        self.sph += sph;
        if self.exchanges == 1 {
            println!("EXCHANGE first: {self}");
        }
    }
}

impl std::fmt::Display for ExchangeClock {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let n = self.exchanges.max(1) as f64;
        write!(
            f,
            "gas {:.3e} s and SPH {:.3e} s per exchange (SPH/gas = {:.1})",
            self.gas / n,
            self.sph / n,
            self.sph / self.gas
        )
    }
}

fn begin_exchange_interval(world: Multi, mut interval: ResMut<ExchangeInterval>) {
    if let Some(solver) = world.read::<SolverState>("cfd") {
        interval.cfd_start = solver.time;
    }
}

/// Parent `Import` system: stop when a nonzero fluid force would act on the parcels
/// for a different time than it acted on the gas.
///
/// The imported force is that of the last CFD step only, so the exchange must be one
/// CFD step that lasts as long as the SPH ticks.
pub fn check_exchange_interval(world: Multi, interval: Res<ExchangeInterval>) {
    let Some(solver) = world.read::<SolverState>("cfd") else {
        return;
    };
    let forces = world.expect_read::<InterphaseForceField>("cfd");
    if interval.allow_unequal || forces.step_forces.iter().all(|f| f.total() == [0.0; 3]) {
        return;
    }
    let sph_time = interval.sph_substeps as f64 * world.expect_read::<Atom>("sph").dt;
    let cfd_time = solver.time - interval.cfd_start;
    let tolerance = 1e-9 * sph_time + 4.0 * f64::EPSILON * solver.time.abs();
    assert!(
        (cfd_time - sph_time).abs() <= tolerance && (cfd_time - solver.dt).abs() <= tolerance,
        "one exchange advances CFD by {cfd_time:e} s in steps of {:e} s but SPH by \
         {sph_time:e} s: use one CFD step per exchange with equal durations, or call \
         allow_unequal_exchange_intervals to give up impulse balance",
        solver.dt
    );
}

/// Parent `Import` system: copy stage-averaged interphase forces
/// (`InterphaseForceField::step_forces`) from `CfdNs` into `SphVolFracForces`
/// and the migration-safe [`SphVolFracForceData`] column on `SphNs`.
pub fn import_sph_forces(
    src: MultiRes<InterphaseForceField, CfdNs>,
    reg: MultiRes<AtomDataRegistry, SphNs>,
    mut dst: MultiResMut<SphVolFracForces, SphNs>,
) {
    dst.forces.clear();
    dst.forces.extend_from_slice(&src.step_forces);
    if let Some(mut col) = reg.get_mut::<SphVolFracForceData>() {
        col.force.fill([0.0; 3]);
        for (&atom_idx, f) in dst.atom_indices.iter().zip(dst.forces.iter()) {
            if atom_idx < col.force.len() {
                col.force[atom_idx] = f.total();
            }
        }
    }
}

/// `Force` phase system on `SphNs`: add the imported fluid forces from the
/// [`SphVolFracForceData`] column, which follows row sorts and rank migration.
pub fn apply_sph_volfrac_forces_system(mut atoms: ResMut<Atom>, reg: Res<AtomDataRegistry>) {
    let col = reg.expect::<SphVolFracForceData>("apply_sph_volfrac_forces_system");
    for i in 0..atoms.nlocal() as usize {
        atoms.force[i][0] += col.force[i][0];
        atoms.force[i][1] += col.force[i][1];
        atoms.force[i][2] += col.force[i][2];
    }
}

/// Free SPH parcels of a standalone SPH sub-App, with the solid volume the gas must see.
pub fn extract_sph_peri_points(app: &App, rho_s: f64) -> Vec<PeriPoint> {
    let atoms = app.get_resource_ref::<Atom>().expect("Atom");
    let reg = app
        .get_resource_ref::<AtomDataRegistry>()
        .expect("AtomDataRegistry");
    let partial_erosion = app.get_resource_ref::<SphPartialErosion>().is_some();
    let mut pts = Vec::with_capacity(atoms.nlocal() as usize);
    for_each_free_parcel(&atoms, &reg, rho_s, partial_erosion, |_, p| pts.push(p));
    pts
}

/// Register the [`SphVolFracForceData`] column on an SPH sub-App if it is missing.
pub(crate) fn register_sph_force_column(sph_app: &mut App) {
    if sph_app.get_resource_ref::<AtomDataRegistry>().is_some() {
        let init_n = sph_app
            .get_resource_ref::<Atom>()
            .map(|a| a.len())
            .unwrap_or(0);
        let has_force_data = sph_app
            .get_resource_ref::<AtomDataRegistry>()
            .unwrap()
            .get::<SphVolFracForceData>()
            .is_some();
        if !has_force_data {
            soil_core::register_atom_data_in_app(
                sph_app,
                SphVolFracForceData {
                    force: vec![[0.0; 3]; init_n],
                },
            );
        }
    }
}

/// Wire a parent `grass_multi` [`App`] joining a granular SPH sub-App (`SphNs`)
/// and a volume-averaged compressible CFD sub-App (`CfdNs`).
///
/// Mirrors `peri_cfd::seam::couple_peri_cfd_momentum`:
/// - `Export`: `export_sph_points` (`SphNs` → `CfdNs`)
/// - `TickCfd`: advances `cfd` by `cfd_substeps` ticks (depositing solid
///   fraction in `PreFlux`, advancing volume-averaged Euler + granular drag)
/// - `Import`: `import_sph_forces` (`CfdNs` → `SphNs`)
/// - `TickSph`: advances `sph` by `sph_substeps` ticks
///
/// With both substep counts nonzero, each exchange must be one whole CFD step lasting
/// as long as the SPH ticks; see [`check_exchange_interval`].
///
/// With a zero count the caller ticks that side, and nothing here compares the
/// intervals. The imported force is the average over the last CFD step only. If the SPH
/// side holds it for longer than the gas lost momentum to it, the coupled impulse and
/// energy do not balance, and results are only valid where the gas is quasi-steady.
/// Such a driver must call [`allow_unequal_exchange_intervals`].
pub fn couple_sph_cfd_volfrac(
    mut sph_app: App,
    mut cfd_app: App,
    rho_s: f64,
    porosity_cfg: PorosityConfig,
    cfd_substeps: usize,
    sph_substeps: usize,
) -> App {
    let partial_erosion = sph_app.get_resource_ref::<SphPartialErosion>().is_some();
    sph_app.add_resource(SphVolFracSpec {
        rho_s,
        partial_erosion,
    });
    if sph_app
        .get_resource_ref::<SphVolFracForces>()
        .is_none()
    {
        sph_app.add_resource(SphVolFracForces::default());
    }
    register_sph_force_column(&mut sph_app);
    sph_app.add_update_system(apply_sph_volfrac_forces_system, ParticleSimScheduleSet::Force);

    cfd_app.add_resource(PeriPointSet::default());
    cfd_app.add_resource(porosity_cfg);
    cfd_app.add_resource(DepositionStats::default());
    cfd_app.add_resource(PorosityRateTracker::default());
    cfd_app.add_resource(InterpolatedGasField::default());
    if cfd_app
        .get_resource_ref::<InterphaseForceField>()
        .is_none()
    {
        cfd_app.add_resource(InterphaseForceField::default());
    }
    #[cfg(feature = "mpi-routing")]
    {
        if cfd_app.get_resource_ref::<MpiCouplingBuffers>().is_none() {
            cfd_app.add_resource(MpiCouplingBuffers::default());
        }
    }
    if partial_erosion {
        if cfd_app
            .get_resource_ref::<SubgridShieldsSinkField>()
            .is_none()
        {
            cfd_app.add_resource(SubgridShieldsSinkField::default());
        }
        #[cfg(not(feature = "mpi-routing"))]
        if cfd_app.get_resource_ref::<PointGranularDrag>().is_none() {
            cfd_app.add_resource(PointGranularDrag::default());
        }
        #[cfg(feature = "mpi-routing")]
        if cfd_app.get_resource_ref::<GranularDragMpiRuntime>().is_none() {
            cfd_app.add_resource(GranularDragMpiRuntime::default());
        }
    }
    cfd_app.add_update_system(deposit_points_system, MeshScheduleSet::PreHalo);
    cfd_app.add_update_system(interpolate_gas_system, MeshScheduleSet::Output);

    let mut parent = App::new();
    parent.add_subapp("sph", sph_app);
    parent.add_subapp("cfd", cfd_app);

    parent.add_update_system(export_sph_points, VolFracCouplePhase::Export);
    if partial_erosion {
        parent.add_update_system(export_parcel_erosion, VolFracCouplePhase::Export);
    }
    parent.add_resource(ExchangeInterval {
        sph_substeps,
        ..Default::default()
    });
    if cfd_substeps > 0 && sph_substeps > 0 {
        parent.add_update_system(begin_exchange_interval, VolFracCouplePhase::Export);
        parent.add_update_system(check_exchange_interval, VolFracCouplePhase::Import);
    }
    if cfd_substeps > 0 {
        parent.add_update_system(
            tick_n_times::<CfdNs>(cfd_substeps),
            VolFracCouplePhase::TickCfd,
        );
    }
    parent.add_update_system(import_sph_forces, VolFracCouplePhase::Import);
    if sph_substeps > 0 {
        parent.add_update_system(
            tick_n_times::<SphNs>(sph_substeps),
            VolFracCouplePhase::TickSph,
        );
    }
    parent.prepare();
    if let Some(cell) = parent.resource_cell(TypeId::of::<SubApps>()) {
        let mut br = cell.borrow_mut();
        if let Some(subs) = br.downcast_mut::<SubApps>() {
            subs.prepare("sph");
            subs.prepare("cfd");
        }
    }
    parent
}

/// Settle the `sph` sub-App inside a coupled parent `App` for `steps` ticks
/// without advancing CFD.
pub fn settle_sph_subapp(parent: &mut App, steps: usize) {
    let cell = parent.get_mut_resource(TypeId::of::<SubApps>()).unwrap();
    let mut gd = cell.borrow_mut();
    let subs = gd.downcast_mut::<SubApps>().unwrap();
    for _ in 0..steps {
        subs.tick("sph");
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use cfd_eos::IdealGas;
    use cfd_state::PrimVar;
    use field_core::UniformMeshConfig;

    #[test]
    fn granular_drag_laws_match_published_formulas_and_limits() {
        let (eps, rho, mu, d, u) = (0.42, 1.2, 1.8e-5, 5.0e-4, 0.8);
        let phi = 1.0 - eps;

        // Ergun matches peri_cfd::drag::PermeabilityLaw::Ergun identically.
        let b_erg = GranularDragLaw::Ergun { diameter: d }.beta(eps, rho, mu, u);
        let b_peri = PermeabilityLaw::Ergun { diameter: d }.beta_df(eps, rho, mu, u);
        assert!((b_erg - b_peri).abs() <= 1e-13 * b_peri);

        // Gidaspow switches cleanly at eps = 0.8.
        let b_gid_dense = GranularDragLaw::Gidaspow { diameter: d }.beta(0.6, rho, mu, u);
        let b_erg_dense = GranularDragLaw::Ergun { diameter: d }.beta(0.6, rho, mu, u);
        assert!((b_gid_dense - b_erg_dense).abs() <= 1e-13 * b_erg_dense);

        let b_gid_dilute = GranularDragLaw::Gidaspow { diameter: d }.beta(0.9, rho, mu, u);
        let b_wy_dilute = GranularDragLaw::WenYu { diameter: d }.beta(0.9, rho, mu, u);
        assert!((b_gid_dilute - b_wy_dilute).abs() <= 1e-13 * b_wy_dilute);

        // Dilute single-sphere limit (eps -> 1): beta_over_phi stays finite and
        // matches exact sphere drag force / V_p.
        let bop_wy = GranularDragLaw::WenYu { diameter: d }.beta_over_phi(1.0, rho, mu, u);
        let re = rho * u * d / mu;
        let cd = 24.0 / re * (1.0 + 0.15 * re.powf(0.687));
        let expected_wy = 0.75 * cd * rho * u / d;
        assert!((bop_wy - expected_wy).abs() <= 1e-12 * expected_wy);

        let bop_df = GranularDragLaw::DiFelice { diameter: d }.beta_over_phi(1.0, rho, mu, u);
        let cd0 = (0.63 + 4.8 / re.sqrt()).powi(2);
        let expected_df = 0.75 * cd0 * rho * u / d;
        assert!((bop_df - expected_df).abs() <= 1e-12 * expected_df);

        // Stokes limit (u -> 0) is finite and positive for all closures.
        for law in [
            GranularDragLaw::Ergun { diameter: d },
            GranularDragLaw::MacDonald { diameter: d },
            GranularDragLaw::WenYu { diameter: d },
            GranularDragLaw::Gidaspow { diameter: d },
            GranularDragLaw::DiFelice { diameter: d },
        ] {
            let bop0 = law.beta_over_phi(eps, rho, mu, 0.0);
            assert!(bop0.is_finite() && bop0 > 0.0, "Stokes limit failed for {law:?}");
            assert!((law.beta(eps, rho, mu, u) - phi * law.beta_over_phi(eps, rho, mu, u)).abs() <= 1e-12 * bop0.max(1.0));
        }
    }

    #[test]
    fn point_implicit_granular_solver_satisfies_exact_residual() {
        let (eps, rho, mu, d, w_pred) = (0.65, 1.2, 1.8e-5, 5.0e-4, 2.5);
        let m_g = eps * rho;
        for law in [
            GranularDragLaw::Ergun { diameter: d },
            GranularDragLaw::WenYu { diameter: d },
            GranularDragLaw::Gidaspow { diameter: d },
            GranularDragLaw::DiFelice { diameter: d },
        ] {
            for &dt in &[1e-6, 1e-3, 1.0] {
                let w_star = solve_point_implicit_granular_speed(
                    law, eps, rho, mu, m_g, w_pred, dt, false,
                );
                assert!(w_star >= 0.0 && w_star <= w_pred);
                let beta = law.beta(eps, rho, mu, w_star);
                let res = ((m_g + dt * beta) * w_star - m_g * w_pred).abs() / (m_g * w_pred);
                assert!(res < 1e-11, "law={law:?} dt={dt} res={res:.3e}");
            }
        }
    }

    #[test]
    fn granular_exchange_conserves_momentum_to_roundoff() {
        let cfg = UniformMeshConfig {
            nx: 6,
            ny: 6,
            nz: 6,
            ng: 1,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [0.06, 0.06, 0.06],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        };
        let mesh = UniformMesh::from_config(&cfg);
        let eos = IdealGas::air();
        let mut state = CfdState {
            u: vec![cfd_state::ConsVar::ZERO; mesh.n_cells_total()],
            u0: vec![cfd_state::ConsVar::ZERO; mesh.n_cells_total()],
            rhs: vec![cfd_state::ConsVar::ZERO; mesh.n_cells_total()],
        };
        let mut por = PorosityField::default();

        let pts = vec![
            PeriPoint {
                id: 1,
                pos: [0.013, 0.027, 0.041],
                vel: [0.2, -0.1, 0.3],
                volume: 4.0e-7,
            },
            PeriPoint {
                id: 2,
                pos: [0.049, 0.011, 0.022],
                vel: [-0.3, 0.4, -0.2],
                volume: 3.5e-7,
            },
        ];
        let pcfg = PorosityConfig {
            kernel: DepositionKernel::Trilinear,
            wrap: BoundaryWrap::ALL,
            eps_min: 1e-6,
        };
        deposit_solid_fraction(&mesh, &pts, &mut por, pcfg);

        let u0 = eos.prim_to_cons(&PrimVar::new(1.2, 1.5, -0.4, 0.8, 1.0e5, 1.0e5 / (1.2 * R_GAS)));
        for c in 0..mesh.n_cells_total() {
            state.u[c] = u0 * por.eps[c];
        }

        for law in [
            GranularDragLaw::Ergun { diameter: 5e-4 },
            GranularDragLaw::Gidaspow { diameter: 5e-4 },
            GranularDragLaw::DiFelice { diameter: 5e-4 },
        ] {
            for c in 0..state.rhs.len() {
                state.rhs[c] = cfd_state::ConsVar::ZERO;
            }
            let mut out = Vec::new();
            let totals = assemble_granular_exchange_with_dt(
                &mesh,
                &mut state,
                &por,
                &eos,
                &pts,
                &PointGranularDrag::uniform(law),
                pcfg,
                GranularDragConfig::default(),
                1e-4,
                &mut out,
            );
            let scale = (totals.pd_drag_force[0].powi(2)
                + totals.pd_drag_force[1].powi(2)
                + totals.pd_drag_force[2].powi(2))
            .sqrt()
            .max(1e-30);
            let err = ((totals.cfd_drag_sink[0] + totals.pd_drag_force[0]).powi(2)
                + (totals.cfd_drag_sink[1] + totals.pd_drag_force[1]).powi(2)
                + (totals.cfd_drag_sink[2] + totals.pd_drag_force[2]).powi(2))
            .sqrt()
                / scale;
            assert!(err < 1e-14, "momentum mismatch for {law:?}: {err:.3e}");
        }
    }

    #[test]
    fn lofted_parcels_partial_porosity_point_implicit_no_overshoot() {
        // Reproduces the deep-crater partial-porosity-erosion edge case:
        // lofted/eroded parcels (xi = 1.0) deposit zero intact solid volume into
        // `PorosityField` (so `eps = 1.0`, `1 - eps = 0.0` in the gas plume),
        // yet still exchange full drag `p.volume * beta_over_phi * u_rel` on a
        // Weiss-Smith pseudo-timestep `dt ~ 3.5e-5 s`. Without accounting for
        // actual parcel solid volume fraction `phi_drag = sum(w V_p / V_c)` in
        // the point-implicit solver, `beta(eps=1) = 0` collapses to explicit
        // drag and overshoots/reverses the gas velocity (driving negative
        // pressure / NaN under RK3 + Weiss-Smith preconditioning).
        let dx = 0.003125;
        let dz = 0.003436;
        let cfg = UniformMeshConfig {
            nx: 4,
            ny: 4,
            nz: 4,
            ng: 1,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [4.0 * dx, 4.0 * dx, 4.0 * dz],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        };
        let mesh = UniformMesh::from_config(&cfg);
        let eos = IdealGas::air();
        let n_cells = mesh.n_cells_total();
        let u0 = eos.prim_to_cons(&PrimVar::new(1.2, 30.0, 0.0, 0.0, 101_325.0, 293.0));
        let mut state = CfdState {
            u: vec![u0; n_cells],
            u0: vec![u0; n_cells],
            rhs: vec![cfd_state::ConsVar::ZERO; n_cells],
        };
        // Pure gas porosity (eps = 1.0) as produced by partial-porosity erosion
        // when all parcels in the cell have xi = 1.0.
        let por = PorosityField {
            eps: vec![1.0; n_cells],
            phi: vec![0.0; n_cells],
            solid_vol: vec![0.0; n_cells],
            deps_dt: vec![0.0; n_cells],
        };

        // 4 lofted sp = 2.5 mm parcels (V_p = 0.6 * sp^3) clustered at the
        // center of cell (1, 1, 1).
        let v_p = 0.6 * 0.0025_f64.powi(3);
        let cx = 1.5 * dx;
        let cy = 1.5 * dx;
        let cz = 1.5 * dz;
        let pts: Vec<PeriPoint> = (0..4)
            .map(|k| PeriPoint {
                id: k as u64 + 1,
                pos: [cx, cy, cz],
                vel: [0.0, 0.0, 0.0],
                volume: v_p,
            })
            .collect();

        let pcfg = PorosityConfig {
            kernel: DepositionKernel::Trilinear,
            wrap: BoundaryWrap {
                periodic: [false, false, false],
            },
            eps_min: 0.25,
        };
        let drag_cfg = GranularDragConfig {
            viscosity: 1.81e-5,
            include_pressure_grad: false,
            include_drag_work: true,
            stage_weights: StageWeightScheme::TvdRk3,
            integration: DragIntegration::PointImplicit,
            corrupt_eps_power: false,
        };
        let law = GranularDragLaw::DiFelice { diameter: 2.75e-4 };
        let dt = 3.5e-5; // typical Weiss-Smith pseudo-dt at U_jet = 30 m/s

        let mut out = Vec::new();
        let totals = assemble_granular_exchange_with_dt(
            &mesh,
            &mut state,
            &por,
            &eos,
            &pts,
            &PointGranularDrag::uniform(law),
            pcfg,
            drag_cfg,
            dt,
            &mut out,
        );

        // Exact Newton's 3rd law must still hold.
        let f_norm = totals.pd_drag_force[0].abs().max(1e-30);
        let mom_err = (totals.cfd_drag_sink[0] + totals.pd_drag_force[0]).abs() / f_norm;
        assert!(mom_err < 1e-13, "momentum conservation error {mom_err:.3e}");

        // Forward Euler stage update must NOT reverse gas velocity or violate positivity.
        let ng = mesh.n_ghost();
        let c = mesh.idx_raw(1 + ng, 1 + ng, 1 + ng);
        let u_new = state.u[c] + state.rhs[c] * dt;
        let prim_new = eos.cons_to_prim(&u_new);
        assert!(
            prim_new.u >= 0.0 && prim_new.u <= 30.0,
            "point-implicit drag overshot gas velocity: u_old=30.0 -> u_new={:.3} (rhs.rho_u={:.3e})",
            prim_new.u,
            state.rhs[c].rho_u
        );
        assert!(
            prim_new.rho > 0.0 && prim_new.p > 0.0 && prim_new.p.is_finite(),
            "post-drag state lost positivity: rho={:.3e}, p={:.3e}",
            prim_new.rho,
            prim_new.p
        );
    }
}
