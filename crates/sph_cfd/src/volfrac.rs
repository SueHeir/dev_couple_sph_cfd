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
use grass_mpi::{CommBackend, CommResource, SendRecvOp};
use grass_multi::{namespace, tick_n_times, MultiAppExt, MultiRes, MultiResMut, SubApps};
use grass_scheduler::prelude::*;
use grass_scheduler::{Res, ResMut};
use sph_core::prelude::*;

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
}

impl PointGranularDrag {
    /// Uniform granular drag law applied to every SPH particle.
    pub fn uniform(law: GranularDragLaw) -> Self {
        Self {
            laws: Vec::new(),
            default_law: law,
        }
    }

    /// Drag law for particle index `idx`.
    #[inline]
    pub fn law_for(&self, idx: usize) -> GranularDragLaw {
        self.laws.get(idx).copied().unwrap_or(self.default_law)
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
/// [`GranularDragLaw`]:
///
/// ```text
///   (m_g_pred + dt * β(w*)) * w* = m_g_pred * w_pred,
/// ```
///
/// returning the post-drag relative speed `w* ∈ [0, w_pred]`.
///
/// For `Ergun` and `MacDonald`, delegates directly to
/// [`peri_cfd::drag::point_implicit_darcy_forchheimer`]. For nonlinear closures
/// (`WenYu`, `Gidaspow`, `DiFelice`), solves the strictly monotone scalar
/// equation on `[0, w_pred]` via safeguarded bisection/secant to machine
/// tolerance.
#[inline]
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
    if w_pred <= 0.0 || dt <= 0.0 || matches!(law, GranularDragLaw::Zero) {
        return w_pred;
    }
    if !corrupt_eps_power {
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

    let eps_c = eps.clamp(1e-6, 1.0);
    let scale_err = if corrupt_eps_power { 1.0 / eps_c } else { 1.0 };
    let m = m_g_pred.max(1e-30);
    let rhs = m * w_pred;

    // g(w) = (m + dt * beta(w)) * w - m * w_pred is strictly increasing on [0, w_pred]
    // with g(0) = -m * w_pred < 0 and g(w_pred) = dt * beta(w_pred) * w_pred >= 0.
    let eval = |w: f64| -> f64 {
        let beta = law.beta(eps_c, rho, mu, w) * scale_err;
        (m + dt * beta) * w - rhs
    };

    let (mut lo, mut hi) = (0.0, w_pred);
    let mut w = w_pred / (1.0 + dt * law.beta(eps_c, rho, mu, w_pred) * scale_err / m);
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
        let beta_w = law.beta(eps_c, rho, mu, w) * scale_err;
        let w_fp = rhs / (m + dt * beta_w);
        w = if w_fp > lo && w_fp < hi {
            0.5 * (w_fp + 0.5 * (lo + hi))
        } else {
            0.5 * (lo + hi)
        };
    }
    0.5 * (lo + hi)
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
                let w_new = solve_point_implicit_granular_speed(
                    law,
                    eps_c,
                    rho,
                    drag_cfg.viscosity,
                    m_g_pred,
                    w_pred,
                    dt,
                    drag_cfg.corrupt_eps_power,
                );
                let bop = law.beta_over_phi(eps_c, rho, drag_cfg.viscosity, w_new) * fault_scale;
                let coeff = p.volume * bop * (w_new / w_pred);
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
            let coeff = p.volume * bop;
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
const GRANULAR_POINT_STRIDE: usize = 8;
#[cfg(feature = "mpi-routing")]
const GRANULAR_GATHER_STRIDE: usize = 12;
#[cfg(feature = "mpi-routing")]
const GRANULAR_SCATTER_STRIDE: usize = 4;

/// Reusable flat-SoA scratch and bounding-box-filtered CSR routing buffers for
/// MPI-distributed granular drag exchange ([`granular_drag_source_mpi_system`],
/// [`assemble_granular_exchange_mpi_with_dt`]).
///
/// Paired with [`MpiCouplingBuffers`] (which coordinates `global_grid` and
/// `deposit_points_system` point synchronization across ranks), this struct
/// holds the allocation-free flat `Vec` buffers used for the four-pass sparse
/// exchange:
/// 1. CFD local stencil gather over routed points overlapping this rank's box;
/// 2. Sparse reverse reduction to owning SPH ranks in deterministic rank order;
/// 3. Owner-side nonlinear [`GranularDragLaw`] + `-V_p ∇p` evaluation;
/// 4. Sparse forward scatter of `(F_drag, drag_work)` back to overlapping CFD
///    ranks.
///
/// Zero per-step heap allocations once sized, zero `f64` atomics, and zero
/// per-particle hash maps for future GPU compatibility.
#[cfg(feature = "mpi-routing")]
#[derive(Clone, Debug, Default)]
pub struct GranularMpiBuffers {
    boxes_cache_key: Option<(usize, [usize; 3], [usize; 3], [usize; 3])>,
    rank_boxes: Vec<[usize; 6]>,
    box_recv_flat: Vec<f64>,
    num_ranks: usize,
    local_rank: usize,
    local_count: usize,
    send_counts: Vec<usize>,
    send_displs: Vec<usize>,
    send_point_indices: Vec<usize>,
    send_write_cursor: Vec<usize>,
    recv_counts: Vec<usize>,
    recv_displs: Vec<usize>,
    meta_send_flat: Vec<f64>,
    meta_recv_flat: Vec<f64>,
    routed_points: Vec<PeriPoint>,
    partial_soa: Vec<f64>,
    owned_reduced_soa: Vec<f64>,
    owned_closure_flat: Vec<f64>,
    routed_closure_flat: Vec<f64>,
    send_flat: Vec<f64>,
    recv_flat: Vec<f64>,
    drag_rhs_scratch: Vec<[f64; 4]>,
    stage_forces_scratch: Vec<PointForce>,
    routing_synced: bool,
}

#[cfg(feature = "mpi-routing")]
impl GranularMpiBuffers {
    fn ensure_rank_boxes(
        &mut self,
        mesh: &UniformMesh,
        global: &GlobalUniformGrid,
        comm: &dyn CommBackend,
    ) {
        let size = comm.size().max(1) as usize;
        let rank = comm.rank().max(0) as usize;
        let local_offset = global.local_offset(mesh);
        let local_dims = mesh.dims();
        let key = (size, global.dims, local_offset, local_dims);
        if self.boxes_cache_key == Some(key) && self.rank_boxes.len() == size {
            return;
        }

        let my_box = [
            local_offset[0],
            local_offset[0] + local_dims[0],
            local_offset[1],
            local_offset[1] + local_dims[1],
            local_offset[2],
            local_offset[2] + local_dims[2],
        ];
        self.rank_boxes.resize(size, [0; 6]);
        self.rank_boxes[rank] = my_box;

        if size > 1 {
            let send_box = [
                my_box[0] as f64,
                my_box[1] as f64,
                my_box[2] as f64,
                my_box[3] as f64,
                my_box[4] as f64,
                my_box[5] as f64,
            ];
            self.box_recv_flat.resize(size * 6, 0.0);
            {
                let mut ops = Vec::with_capacity(size - 1);
                let mut rest = self.box_recv_flat.as_mut_slice();
                for r in 0..size {
                    let (seg, tail) = rest.split_at_mut(6);
                    rest = tail;
                    if r != rank {
                        ops.push(SendRecvOp {
                            dest: r as i32,
                            send_buf: &send_box,
                            source: r as i32,
                            recv_buf: seg,
                        });
                    }
                }
                comm.sendrecv_batch_f64_into(&mut ops);
            }
            for r in 0..size {
                if r == rank {
                    continue;
                }
                let b = r * 6;
                self.rank_boxes[r] = [
                    self.box_recv_flat[b] as usize,
                    self.box_recv_flat[b + 1] as usize,
                    self.box_recv_flat[b + 2] as usize,
                    self.box_recv_flat[b + 3] as usize,
                    self.box_recv_flat[b + 4] as usize,
                    self.box_recv_flat[b + 5] as usize,
                ];
            }
        }
        self.boxes_cache_key = Some(key);
    }

    #[inline]
    fn stencil_overlaps_box(
        sx: &[usize; 3],
        nx: usize,
        sy: &[usize; 3],
        ny: usize,
        sz: &[usize; 3],
        nz: usize,
        bx: &[usize; 6],
    ) -> bool {
        let ox = sx[..nx].iter().any(|&gi| gi >= bx[0] && gi < bx[1]);
        if !ox {
            return false;
        }
        let oy = sy[..ny].iter().any(|&gj| gj >= bx[2] && gj < bx[3]);
        if !oy {
            return false;
        }
        sz[..nz].iter().any(|&gk| gk >= bx[4] && gk < bx[5])
    }

    fn sync_routing(
        &mut self,
        mesh: &UniformMesh,
        global: &GlobalUniformGrid,
        porosity_cfg: PorosityConfig,
        local_points: &[PeriPoint],
        comm: &dyn CommBackend,
    ) {
        let size = comm.size().max(1) as usize;
        let rank = comm.rank().max(0) as usize;
        self.num_ranks = size;
        self.local_rank = rank;
        self.local_count = local_points.len();

        self.ensure_rank_boxes(mesh, global, comm);

        self.send_counts.resize(size, 0);
        self.send_counts.fill(0);
        self.send_displs.resize(size, 0);

        // Pass 1: count overlapping target CFD ranks per owned point.
        for p in local_points {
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
            let (mut ix, mut iy, mut iz) = ([0usize; 3], [0usize; 3], [0usize; 3]);
            let (nx, ny, nz) = (sx.as_slice().len(), sy.as_slice().len(), sz.as_slice().len());
            for (m, &(g, _)) in sx.as_slice().iter().enumerate() {
                ix[m] = g;
            }
            for (m, &(g, _)) in sy.as_slice().iter().enumerate() {
                iy[m] = g;
            }
            for (m, &(g, _)) in sz.as_slice().iter().enumerate() {
                iz[m] = g;
            }
            for r in 0..size {
                if Self::stencil_overlaps_box(&ix, nx, &iy, ny, &iz, nz, &self.rank_boxes[r]) {
                    self.send_counts[r] += 1;
                }
            }
        }

        let mut total_send = 0usize;
        for r in 0..size {
            self.send_displs[r] = total_send;
            total_send += self.send_counts[r];
        }

        // Pass 2: populate CSR `send_point_indices` preserving local order.
        self.send_point_indices.resize(total_send, 0);
        self.send_write_cursor.resize(size, 0);
        self.send_write_cursor.copy_from_slice(&self.send_displs);
        for (k, p) in local_points.iter().enumerate() {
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
            let (mut ix, mut iy, mut iz) = ([0usize; 3], [0usize; 3], [0usize; 3]);
            let (nx, ny, nz) = (sx.as_slice().len(), sy.as_slice().len(), sz.as_slice().len());
            for (m, &(g, _)) in sx.as_slice().iter().enumerate() {
                ix[m] = g;
            }
            for (m, &(g, _)) in sy.as_slice().iter().enumerate() {
                iy[m] = g;
            }
            for (m, &(g, _)) in sz.as_slice().iter().enumerate() {
                iz[m] = g;
            }
            for r in 0..size {
                if Self::stencil_overlaps_box(&ix, nx, &iy, ny, &iz, nz, &self.rank_boxes[r]) {
                    let slot = self.send_write_cursor[r];
                    self.send_point_indices[slot] = k;
                    self.send_write_cursor[r] = slot + 1;
                }
            }
        }

        // Exchange `send_counts` to obtain `recv_counts` and `recv_displs`.
        self.meta_send_flat.resize(size, 0.0);
        self.meta_recv_flat.resize(size, 0.0);
        for r in 0..size {
            self.meta_send_flat[r] = self.send_counts[r] as f64;
        }
        if size > 1 {
            let mut ops = Vec::with_capacity(size - 1);
            let mut recv_rest = self.meta_recv_flat.as_mut_slice();
            for r in 0..size {
                let (seg, tail) = recv_rest.split_at_mut(1);
                recv_rest = tail;
                if r != rank {
                    ops.push(SendRecvOp {
                        dest: r as i32,
                        send_buf: &self.meta_send_flat[r..r + 1],
                        source: r as i32,
                        recv_buf: seg,
                    });
                }
            }
            comm.sendrecv_batch_f64_into(&mut ops);
        }

        self.recv_counts.resize(size, 0);
        self.recv_displs.resize(size, 0);
        let mut n_routed = 0usize;
        for r in 0..size {
            self.recv_counts[r] = if r == rank {
                self.send_counts[r]
            } else {
                self.meta_recv_flat[r] as usize
            };
            self.recv_displs[r] = n_routed;
            n_routed += self.recv_counts[r];
        }

        // Forward-exchange routed `PeriPoint`s (8 f64s per point).
        self.owned_closure_flat
            .resize(local_points.len() * GRANULAR_POINT_STRIDE, 0.0);
        for (k, p) in local_points.iter().enumerate() {
            let b = k * GRANULAR_POINT_STRIDE;
            self.owned_closure_flat[b] = p.id as f64;
            self.owned_closure_flat[b + 1] = p.pos[0];
            self.owned_closure_flat[b + 2] = p.pos[1];
            self.owned_closure_flat[b + 3] = p.pos[2];
            self.owned_closure_flat[b + 4] = p.vel[0];
            self.owned_closure_flat[b + 5] = p.vel[1];
            self.owned_closure_flat[b + 6] = p.vel[2];
            self.owned_closure_flat[b + 7] = p.volume;
        }
        self.routed_points.resize(n_routed, PeriPoint::default());
        self.forward_exchange_f64(comm, GRANULAR_POINT_STRIDE);

        for (k, dst) in self.routed_points.iter_mut().enumerate() {
            let b = k * GRANULAR_POINT_STRIDE;
            *dst = PeriPoint {
                id: self.routed_closure_flat[b] as u64,
                pos: [
                    self.routed_closure_flat[b + 1],
                    self.routed_closure_flat[b + 2],
                    self.routed_closure_flat[b + 3],
                ],
                vel: [
                    self.routed_closure_flat[b + 4],
                    self.routed_closure_flat[b + 5],
                    self.routed_closure_flat[b + 6],
                ],
                volume: self.routed_closure_flat[b + 7],
            };
        }
        self.routing_synced = true;
    }

    fn forward_exchange_f64(&mut self, comm: &dyn CommBackend, stride: usize) {
        let size = self.num_ranks.max(1);
        let rank = self.local_rank;
        let n_routed = self.routed_points.len();
        self.routed_closure_flat.resize(n_routed * stride, 0.0);

        if size <= 1 {
            let n = self.local_count * stride;
            if n > 0 {
                self.routed_closure_flat[..n].copy_from_slice(&self.owned_closure_flat[..n]);
            }
            return;
        }

        let mut peer_send_total = 0usize;
        for r in 0..size {
            if r != rank {
                peer_send_total += self.send_counts[r];
            }
        }
        self.send_flat.resize(peer_send_total * stride, 0.0);
        let mut cursor = 0usize;
        for r in 0..size {
            if r == rank {
                continue;
            }
            let d = self.send_displs[r];
            let c = self.send_counts[r];
            for j in 0..c {
                let k = self.send_point_indices[d + j];
                let src_off = k * stride;
                self.send_flat[cursor..cursor + stride]
                    .copy_from_slice(&self.owned_closure_flat[src_off..src_off + stride]);
                cursor += stride;
            }
        }

        let mut ops = Vec::with_capacity(size.saturating_sub(1));
        let mut routed_rest = self.routed_closure_flat.as_mut_slice();
        let mut send_cursor = 0usize;
        for r in 0..size {
            let rc = self.recv_counts[r];
            let (seg, tail) = routed_rest.split_at_mut(rc * stride);
            routed_rest = tail;
            if r == rank {
                let d = self.send_displs[rank];
                let c = self.send_counts[rank];
                debug_assert_eq!(c, rc);
                for j in 0..c {
                    let k = self.send_point_indices[d + j];
                    let src_off = k * stride;
                    seg[j * stride..(j + 1) * stride]
                        .copy_from_slice(&self.owned_closure_flat[src_off..src_off + stride]);
                }
                continue;
            }
            let sc = self.send_counts[r];
            let send_slice = if sc > 0 {
                let s = &self.send_flat[send_cursor..send_cursor + sc * stride];
                send_cursor += sc * stride;
                s
            } else {
                &[]
            };
            if sc > 0 || rc > 0 {
                ops.push(SendRecvOp {
                    dest: if sc > 0 { r as i32 } else { -1 },
                    send_buf: send_slice,
                    source: if rc > 0 { r as i32 } else { -1 },
                    recv_buf: seg,
                });
            }
        }
        if !ops.is_empty() {
            comm.sendrecv_batch_f64_into(&mut ops);
        }
    }

    fn reverse_reduce_f64(&mut self, comm: &dyn CommBackend, stride: usize) {
        let size = self.num_ranks.max(1);
        let rank = self.local_rank;
        self.owned_reduced_soa.resize(self.local_count * stride, 0.0);
        self.owned_reduced_soa.fill(0.0);

        if size <= 1 {
            let n = self.local_count * stride;
            if n > 0 {
                self.owned_reduced_soa
                    .copy_from_slice(&self.partial_soa[..n]);
            }
            return;
        }

        let total_send = self.send_point_indices.len();
        self.recv_flat.resize(total_send * stride, 0.0);
        {
            let mut ops = Vec::with_capacity(size.saturating_sub(1));
            let mut recv_rest = self.recv_flat.as_mut_slice();
            for r in 0..size {
                let sc = self.send_counts[r];
                let rc = self.recv_counts[r];
                let (seg, tail) = recv_rest.split_at_mut(sc * stride);
                recv_rest = tail;
                let partial_off = self.recv_displs[r] * stride;
                if r == rank {
                    debug_assert_eq!(sc, rc);
                    if rc > 0 {
                        seg.copy_from_slice(
                            &self.partial_soa[partial_off..partial_off + rc * stride],
                        );
                    }
                    continue;
                }
                let send_slice = if rc > 0 {
                    &self.partial_soa[partial_off..partial_off + rc * stride]
                } else {
                    &[]
                };
                if rc > 0 || sc > 0 {
                    ops.push(SendRecvOp {
                        dest: if rc > 0 { r as i32 } else { -1 },
                        send_buf: send_slice,
                        source: if sc > 0 { r as i32 } else { -1 },
                        recv_buf: seg,
                    });
                }
            }
            if !ops.is_empty() {
                comm.sendrecv_batch_f64_into(&mut ops);
            }
        }

        // Sum contributions from overlapping CFD ranks in deterministic rank order.
        for r in 0..size {
            let d = self.send_displs[r];
            let c = self.send_counts[r];
            for j in 0..c {
                let k = self.send_point_indices[d + j];
                let src_off = (d + j) * stride;
                let dst_off = k * stride;
                for m in 0..stride {
                    self.owned_reduced_soa[dst_off + m] += self.recv_flat[src_off + m];
                }
            }
        }
    }
}

/// MPI-distributed granular drag + `-V_p ∇p` interphase momentum exchange on a
/// decomposed [`UniformMesh`] (`feature = "mpi-routing"`).
///
/// Mirrors [`peri_cfd::seam::assemble_darcy_forchheimer_exchange_mpi_with_dt`]
/// for all [`GranularDragLaw`] closures (`Ergun`, `MacDonald`, `WenYu`,
/// `Gidaspow`, `DiFelice`, `Zero`), reusing [`MpiCouplingBuffers`] for the
/// shared [`GlobalUniformGrid`] metadata and pairing it with
/// [`GranularMpiBuffers`] for allocation-free sparse four-pass routing:
/// 1. CFD local stencil gather over routed points overlapping this rank's box;
/// 2. Sparse reverse reduction to owning SPH ranks in deterministic rank order;
/// 3. Owner-side nonlinear granular drag closure + `-V_p ∇p` force evaluation;
/// 4. Sparse forward scatter of `(F_drag, drag_work)` onto owned CFD cells.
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
    granular_bufs: &mut GranularMpiBuffers,
    sync_points: bool,
    out_forces: &mut Vec<PointForce>,
) -> DragExchangeTotals {
    if mpi_bufs.global_grid.is_none() {
        mpi_bufs.set_global_grid(*global);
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

    if sync_points || !granular_bufs.routing_synced {
        granular_bufs.sync_routing(mesh, global, porosity_cfg, local_points, comm);
    }

    let local_dims = mesh.dims();
    let ng = mesh.n_ghost();
    let offset = global.local_offset(mesh);
    let use_point_implicit = drag_cfg.integration == DragIntegration::PointImplicit && dt > 0.0;
    let n_routed = granular_bufs.routed_points.len();

    // Pass 1: CFD local weighted stencil gather over routed points only.
    granular_bufs
        .partial_soa
        .resize(n_routed * GRANULAR_GATHER_STRIDE, 0.0);
    granular_bufs.partial_soa.fill(0.0);

    for (idx, p) in granular_bufs.routed_points.iter().enumerate() {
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
                    }
                }
            }
        }
        let b = idx * GRANULAR_GATHER_STRIDE;
        granular_bufs.partial_soa[b..b + GRANULAR_GATHER_STRIDE].copy_from_slice(&acc);
    }

    // Pass 2: sparse reverse reduction to owning SPH ranks.
    granular_bufs.reverse_reduce_f64(comm, GRANULAR_GATHER_STRIDE);

    // Pass 3: owner-side nonlinear granular drag + `-V_p ∇p` evaluation.
    out_forces.clear();
    out_forces.reserve(local_points.len());
    granular_bufs
        .owned_closure_flat
        .resize(local_points.len() * GRANULAR_SCATTER_STRIDE, 0.0);

    let mut local_pd_drag_force = [0.0f64; 3];
    let mut local_pd_pgrad_force = [0.0f64; 3];

    for (k, p) in local_points.iter().enumerate() {
        let b = k * GRANULAR_GATHER_STRIDE;
        let s = &granular_bufs.owned_reduced_soa[b..b + GRANULAR_GATHER_STRIDE];
        let rho = s[0];
        let u_g = [s[1], s[2], s[3]];
        let eps = s[4];
        let grad_p = [s[5], s[6], s[7]];

        if eps <= 0.0 {
            out_forces.push(PointForce::default());
            let ob = k * GRANULAR_SCATTER_STRIDE;
            granular_bufs.owned_closure_flat[ob..ob + GRANULAR_SCATTER_STRIDE].fill(0.0);
            continue;
        }

        let law = drag_laws.law_for(k);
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
                let w_new = solve_point_implicit_granular_speed(
                    law,
                    eps_c,
                    rho,
                    drag_cfg.viscosity,
                    m_g_pred,
                    w_pred,
                    dt,
                    drag_cfg.corrupt_eps_power,
                );
                let bop = law.beta_over_phi(eps_c, rho, drag_cfg.viscosity, w_new) * fault_scale;
                let coeff = p.volume * bop * (w_new / w_pred);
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
            let coeff = p.volume * bop;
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
        granular_bufs.owned_closure_flat[ob] = f_drag[0];
        granular_bufs.owned_closure_flat[ob + 1] = f_drag[1];
        granular_bufs.owned_closure_flat[ob + 2] = f_drag[2];
        granular_bufs.owned_closure_flat[ob + 3] = drag_work;
    }

    // Pass 4: sparse forward exchange of `(f_drag, drag_work)` to overlapping CFD ranks.
    granular_bufs.forward_exchange_f64(comm, GRANULAR_SCATTER_STRIDE);

    // Pass 5: scatter equal-and-opposite drag sink onto owned CFD cells.
    if use_point_implicit {
        granular_bufs.drag_rhs_scratch.resize(state.rhs.len(), [0.0; 4]);
        granular_bufs.drag_rhs_scratch.fill([0.0; 4]);
    }

    let mut local_cfd_sink = [0.0f64; 3];
    for idx in 0..n_routed {
        let p = granular_bufs.routed_points[idx];
        let rb = idx * GRANULAR_SCATTER_STRIDE;
        let f_drag = [
            granular_bufs.routed_closure_flat[rb],
            granular_bufs.routed_closure_flat[rb + 1],
            granular_bufs.routed_closure_flat[rb + 2],
        ];
        let drag_work = granular_bufs.routed_closure_flat[rb + 3];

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
                        granular_bufs.drag_rhs_scratch[c][0] += f_drag[0] * w_inv_v;
                        granular_bufs.drag_rhs_scratch[c][1] += f_drag[1] * w_inv_v;
                        granular_bufs.drag_rhs_scratch[c][2] += f_drag[2] * w_inv_v;
                        if drag_cfg.include_drag_work {
                            granular_bufs.drag_rhs_scratch[c][3] += drag_work * w_inv_v;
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
        for (rhs, d) in state.rhs.iter_mut().zip(granular_bufs.drag_rhs_scratch.iter()) {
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
/// [`GranularMpiBuffers`] so the system fits within GRASS's 10-parameter
/// `IntoSystem` arity while preserving [`GranularDragConfig`] and
/// [`PointGranularDrag`] as standalone resources.
#[cfg(feature = "mpi-routing")]
#[derive(Clone, Debug, Default)]
pub struct GranularDragMpiRuntime {
    pub config: GranularDragConfig,
    pub laws: PointGranularDrag,
    pub bufs: GranularMpiBuffers,
}

/// `PostFlux` system (`feature = "mpi-routing"`): MPI-distributed granular
/// interphase drag sink (and optional drag work) on `CfdState.rhs`, reusing
/// [`MpiCouplingBuffers`] and accumulating stage-weighted interphase forces
/// (`drag` + `-V_p ∇p`) for each rank's owned SPH particles into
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
        .unwrap_or_else(|| GlobalUniformGrid::from_serial_mesh(&mesh));

    let drag_cfg = runtime.config;
    let GranularDragMpiRuntime {
        ref laws,
        ref mut bufs,
        ..
    } = *runtime;
    let mut stage_forces = std::mem::take(&mut bufs.stage_forces_scratch);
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
            bufs,
            solver.rk_stage == RkStage::First,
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
    bufs.stage_forces_scratch = stage_forces;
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
                bufs: GranularMpiBuffers::default(),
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

/// Parent `Export` system: read free SPH particles (`sph.is_boundary[i] <= 0.5`)
/// from `SphNs` and write them as [`PeriPoint`]s (`volume = m_p / ρ_s`) into
/// `PeriPointSet` on `CfdNs`, recording their `Atom` indices for force import.
pub fn export_sph_points(
    atoms: MultiRes<Atom, SphNs>,
    reg: MultiRes<AtomDataRegistry, SphNs>,
    spec: MultiRes<SphVolFracSpec, SphNs>,
    mut sph_forces: MultiResMut<SphVolFracForces, SphNs>,
    mut dst: MultiResMut<PeriPointSet, CfdNs>,
) {
    let sph = reg.expect::<SphAtom>("export_sph_points: SphAtom not registered");
    let n = atoms.nlocal() as usize;
    let inv_rho_s = 1.0 / spec.rho_s;

    dst.points.clear();
    sph_forces.atom_indices.clear();
    for i in 0..n {
        if sph.is_boundary[i] > 0.5 {
            continue;
        }
        dst.points.push(PeriPoint {
            id: atoms.tag[i] as u64,
            pos: [atoms.pos[i][0], atoms.pos[i][1], atoms.pos[i][2]],
            vel: [atoms.vel[i][0], atoms.vel[i][1], atoms.vel[i][2]],
            volume: sph.particle_mass[i] * inv_rho_s,
        });
        sph_forces.atom_indices.push(i);
    }
}

/// Parent `Import` system: copy stage-averaged interphase forces
/// (`InterphaseForceField::step_forces`) from `CfdNs` into `SphVolFracForces`
/// on `SphNs`.
pub fn import_sph_forces(
    src: MultiRes<InterphaseForceField, CfdNs>,
    mut dst: MultiResMut<SphVolFracForces, SphNs>,
) {
    dst.forces.clear();
    dst.forces.extend_from_slice(&src.step_forces);
}

/// `Force` phase system on `SphNs`: apply imported interphase fluid forces
/// (`drag + pressure_grad`) to each free SPH particle.
pub fn apply_sph_volfrac_forces_system(
    mut atoms: ResMut<Atom>,
    ff: Res<SphVolFracForces>,
) {
    let nlocal = atoms.nlocal() as usize;
    for (&atom_idx, f) in ff.atom_indices.iter().zip(ff.forces.iter()) {
        if atom_idx >= nlocal {
            continue;
        }
        let tot = f.total();
        atoms.force[atom_idx][0] += tot[0];
        atoms.force[atom_idx][1] += tot[1];
        atoms.force[atom_idx][2] += tot[2];
    }
}

/// Helper: extract free SPH particles directly from an SPH sub-App as
/// [`PeriPoint`]s (`volume = m_p / ρ_s`), skipping frozen boundary particles.
pub fn extract_sph_peri_points(app: &App, rho_s: f64) -> Vec<PeriPoint> {
    let atoms = app.get_resource_ref::<Atom>().expect("Atom");
    let reg = app
        .get_resource_ref::<AtomDataRegistry>()
        .expect("AtomDataRegistry");
    let sph = reg.expect::<SphAtom>("extract_sph_peri_points: SphAtom");
    let n = atoms.nlocal() as usize;
    let inv_rho_s = 1.0 / rho_s;
    let mut pts = Vec::with_capacity(n);
    for i in 0..n {
        if sph.is_boundary[i] > 0.5 {
            continue;
        }
        pts.push(PeriPoint {
            id: atoms.tag[i] as u64,
            pos: [atoms.pos[i][0], atoms.pos[i][1], atoms.pos[i][2]],
            vel: [atoms.vel[i][0], atoms.vel[i][1], atoms.vel[i][2]],
            volume: sph.particle_mass[i] * inv_rho_s,
        });
    }
    pts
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
pub fn couple_sph_cfd_volfrac(
    mut sph_app: App,
    mut cfd_app: App,
    rho_s: f64,
    porosity_cfg: PorosityConfig,
    cfd_substeps: usize,
    sph_substeps: usize,
) -> App {
    sph_app.add_resource(SphVolFracSpec { rho_s });
    if sph_app
        .get_resource_ref::<SphVolFracForces>()
        .is_none()
    {
        sph_app.add_resource(SphVolFracForces::default());
    }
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
    cfd_app.add_update_system(deposit_points_system, MeshScheduleSet::PreHalo);
    cfd_app.add_update_system(interpolate_gas_system, MeshScheduleSet::Output);

    let mut parent = App::new();
    parent.add_subapp("sph", sph_app);
    parent.add_subapp("cfd", cfd_app);

    parent.add_update_system(export_sph_points, VolFracCouplePhase::Export);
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
}
