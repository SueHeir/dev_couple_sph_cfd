//! Sub-grid grain-scale Shields shear-stress surface-erosion closure for
//! continuum-regime granular SPH ↔ CFD coupling (`sph_cfd::volfrac`).
//!
//! ## Physical Motivation
//!
//! In continuum-regime granular SPH beds coupled to compressible CFD via
//! volume-fraction overlap (`sph_cfd::volfrac`), each SPH parcel typically
//! spans many physical grain diameters (`sp >> d_p`, e.g. `sp = 4 mm` vs.
//! `d_p = 275 µm`). A single parcel layer therefore has bulk weight per unit
//! area `ρ_b g sp`, giving a μ(I) continuum yield stress of `O(100–300 Pa)`
//! under Earth gravity — orders of magnitude above the grain-scale Shields
//! (1936) / Soulsby & Whitehouse (1997) saltation threshold (`τ_cr ~ 0.2–0.4 Pa`).
//!
//! This module bridges that scale gap **entirely within the continuum SPH
//! framework** (no discrete DEM grains) via a sub-grid surface-erosion closure:
//!
//! 1. **Interface detection**: Identifies exposed bed-surface SPH parcels from
//!    the volume-fraction field `ε` and its Green–Gauss gradient `∇ε`
//!    (outward unit bed normal `n̂ = ∇ε / |∇ε|`). Deep interior parcels and
//!    already-airborne dilute parcels are unaffected.
//! 2. **Rough-wall bed shear stress**: Evaluates the near-bed tangential gas
//!    velocity `u_t` at reference height `z_ref` above the surface along `n̂`,
//!    and computes `τ_b` from a smooth laminar + Nikuradse rough-wall log-law
//!    skin-friction closure (`k_s = c_ks d_p`, `κ = 0.41`).
//! 3. **Grain-scale Shields threshold**: Evaluates `τ_cr` using
//!    [`crate::reference::shields_threshold`] (Shields 1936; Soulsby &
//!    Whitehouse 1997), with optional Chiew & Parker (1994) / Soulsby (1997)
//!    bed-slope correction. Below `τ_cr`, erosion is identically zero.
//! 4. **Grain-scale erosion rate & parcel detachment**: Integrates dimensionless
//!    sub-grid erosion progress `ξ_i` (`dξ_i = (v_e / sp) dt_phys`) in a
//!    migration-safe [`soil_core::AtomData`] SoA column ([`SphSubgridErosionData`])
//!    using either Van Rijn (1984) sediment pick-up or a linear excess-shear
//!    (Partheniades/Roberts) law. Once a full parcel thickness has eroded
//!    (`ξ_i >= 1`), a momentum-conserving entrainment force `F_ero` detaches
//!    and lifts the parcel into the flow, depositing the exact equal-and-opposite
//!    reaction `-F_ero` into `CfdState.rhs` when enabled. Total solid mass is
//!    strictly conserved (no particles are created or destroyed).
//!
//! ## GPU-Ready SoA Design
//!
//! All hot loops operate on flat contiguous slices (`&[PeriPoint]`, `&mut [f64]`,
//! `&mut [[f64; 3]]`) with a reusable [`SubgridShieldsScratch`] buffer, zero
//! per-step heap allocations once warmed up, zero per-particle hash maps, and
//! zero `f64` atomics.
//!
//! ## Primary References
//!
//! - A. Shields, *Mitt. Preuß. Versuchsanst. Wasserbau Schiffbau* **26**, Berlin (1936).
//! - R. L. Soulsby & R. J. S. Whitehouse, *Proc. Pacific Coasts and Ports '97*,
//!   Christchurch, pp. 149–154 (1997).
//! - L. C. van Rijn, "Sediment Pick-Up Functions," *J. Hydraul. Eng.*
//!   **110**(10):1431–1456 (1984).
//! - Y.-M. Chiew & G. Parker, "Incipient sediment motion on non-horizontal slopes,"
//!   *J. Hydraul. Res.* **32**(5):649–660 (1994).

use std::any::TypeId;

use cfd_eos::{Eos, EosResource};
use cfd_solver::{RkStage, SolverState};
use cfd_state::CfdState;
use field_core::{FieldRegistry, FvMesh, MeshScheduleSet, StructuredMesh, UniformMesh};
use grass_app::prelude::*;
#[cfg(feature = "mpi-routing")]
use grass_mpi::{CommBackend, CommResource};
use grass_multi::SubApps;
use grass_scheduler::{Res, ResMut};
use sph_core::prelude::*;

use crate::reference::shields_threshold;

#[cfg(feature = "mpi-routing")]
use super::MpiCouplingBuffers;
use super::{
    axis_stencil, GlobalUniformGrid, PeriPoint, PeriPointSet, PorosityConfig, PorosityField,
    SphVolFracForceData, SphVolFracForces, StageWeightScheme,
};

/// Von Kármán constant `κ` for the rough-wall turbulent log-law.
pub const VON_KARMAN_KAPPA: f64 = 0.41;

/// Grain-scale surface erosion rate law mapping excess Shields shear stress
/// `(τ_b - τ_cr)_+` to macroscopic bed recession velocity `v_e` \[m/s\].
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum ShieldsErosionLaw {
    /// Van Rijn (1984) grain pick-up function (*J. Hydraul. Eng.* 110(10):1431–1456):
    ///
    /// ```text
    ///   E   = 0.00033 * ρ_s * sqrt((s - 1) g d_p) * D_*^0.3 * ((τ_b - τ_cr) / τ_cr)^1.5
    ///   v_e = E / ρ_b
    /// ```
    #[default]
    VanRijn1984,
    /// Linear excess-shear erosion law (Partheniades 1965 / Roberts 1963 form):
    ///
    /// ```text
    ///   v_e = erodibility * (τ_b - τ_cr)_+ / (ρ_b * sqrt((s - 1) g d_p))
    /// ```
    LinearExcessShear {
        /// Dimensionless erodibility coefficient `k_e >= 0`.
        erodibility: f64,
    },
}

/// Configuration for the sub-grid grain-scale Shields surface-erosion closure.
#[derive(Clone, Copy, Debug)]
pub struct SubgridShieldsConfig {
    /// Master enable switch. When `false`, the closure is an exact no-op
    /// (zero force, zero progress update).
    pub enabled: bool,
    /// Physical grain diameter `d_p` \[m\].
    pub grain_diameter: f64,
    /// Solid grain material density `ρ_s` \[kg/m³\].
    pub grain_density: f64,
    /// Initial/reference bulk bed density `ρ_b = (1 - ε_0) ρ_s` \[kg/m³\].
    pub bulk_density: f64,
    /// Continuum SPH parcel spacing `sp` \[m\].
    pub parcel_spacing: f64,
    /// Gas dynamic viscosity `μ_g` \[Pa·s\].
    pub gas_viscosity: f64,
    /// Gravitational acceleration vector `g` \[m/s²\] (e.g. `[0.0, 0.0, -9.81]`).
    pub gravity: [f64; 3],
    /// Static Coulomb friction coefficient `μ_s = tan(φ)` used in slope correction.
    pub static_friction: f64,
    /// Enable Chiew & Parker (1994) / Soulsby (1997) bed-slope adjustment to `τ_cr`.
    pub enable_slope_correction: bool,
    /// Grain-scale erosion rate law.
    pub law: ShieldsErosionLaw,
    /// Dimensionless rate multiplier (default `1.0`; keep at `1.0` for uncalibrated runs).
    pub rate_scale: f64,
    /// Nikuradse sand-grain roughness factor `c_ks` in `k_s = c_ks * d_p` (default `2.5`).
    pub roughness_factor: f64,
    /// Wall-normal sampling distance `z_ref = z_ref_factor * h_cell` above the
    /// bed surface parcel along `n̂` (default `1.0`).
    pub z_ref_factor: f64,
    /// Lower porosity bound for the exposed bed-surface interface band (default `0.20`).
    /// Surface selectivity relies primarily on `|∇ε| * h_cell >= grad_eps_cell_min`
    /// and `n̂ · (-ĝ) >= min_normal_up` so dense top-layer parcels (`ε ≈ 0.35–0.42`)
    /// are never missed.
    pub eps_bed_min: f64,
    /// Upper porosity bound for the exposed bed-surface interface band (default `0.92`).
    pub eps_surf_max: f64,
    /// Dimensionless porosity-gradient threshold `|∇ε| * h_cell >= grad_eps_cell_min`
    /// required to classify a parcel as lying on the gas–bed interface (default `0.05`).
    pub grad_eps_cell_min: f64,
    /// Minimum upward normal projection `n̂ · (-ĝ) >= min_normal_up` to exclude
    /// bottom-floor interfaces (default `0.0`).
    pub min_normal_up: f64,
    /// Saltation ejection angle `ψ` \[rad\] above the local bed tangent (default `35°`).
    pub eject_angle_rad: f64,
    /// Parcel-weight multiplier applied once `ξ_i >= 1` to overcome coarse-parcel
    /// continuum μ(I) interlocking during detachment (default `4.0`).
    pub lift_weight_factor: f64,
    /// Saltation velocity factor `u_salt = min(factor * u_*, max_saltation_speed, |u_t|)`
    /// (default `2.0`).
    pub saltation_speed_factor: f64,
    /// Upper cap on target saltation speed `u_salt` \[m/s\] (default `6.0`).
    pub max_saltation_speed: f64,
    /// Acceleration timescale `τ_detach` \[s\] for detaching parcels (default `0.04`).
    pub detach_time_s: f64,
    /// Deposit exact equal-and-opposite reaction `-F_ero` into `CfdState.rhs`
    /// using the parcel's deposition stencil weights (default `true`).
    pub apply_cfd_reaction: bool,
    /// Enable continuous partial-parcel porosity erosion:
    ///
    /// - Surface parcels with `0 < ξ_i < 1` deposit only their remaining intact
    ///   bed volume `(1 - ξ_i) V_p` into `PorosityField` (via
    ///   `refresh_porosity_preserve_intrinsic_partial_erosion`), removing the
    ///   discrete `sp / v_e` incubation lag.
    /// - During `0 <= ξ_i < 1`, a continuous grain-scale saltation momentum-exchange
    ///   force `F_salt = ṁ_ero (u_salt d̂ - v_p)` with `ṁ_ero = m_p (v_e / sp)`
    ///   acts between gas and bed, ramping smoothly into full parcel detachment
    ///   over `ξ_i ∈ [0.85, 1.0]` instead of an all-at-once parcel-layer burst.
    /// - `SphAtom::particle_mass` is never modified (bit-exact mass conservation).
    ///
    /// Default: `false` (preserves legacy discrete parcel-layer detachment).
    pub partial_porosity_erosion: bool,
    /// When `partial_porosity_erosion` is `true`, decouple fully eroded
    /// (`ξ_i >= 1`) top-layer parcels from the `-F_detach` momentum sink so
    /// pinned top-layer parcels (`|v| <= 0.2 m/s`, intact volume `= 0`) do not
    /// choke the near-bed wall jet over newly exposed un-eroded lower layers
    /// (`ξ_j < 1`).
    ///
    /// Specifically, when both `partial_porosity_erosion` and
    /// `decouple_pinned_detach_sink` are `true`:
    /// - Actively eroding parcels (`0 <= ξ_i < 1`) exchange only the physical
    ///   grain-scale saltation momentum rate `F_salt = ṁ_ero (u_salt d̂ - v_p)`
    ///   with exact equal-and-opposite `-F_salt` deposited into `CfdState.rhs`
    ///   (preserving exact Newton's 3rd law and `∫_0^1 F_salt dt = m_p Δv`).
    /// - Fully eroded parcels (`ξ_i >= 1`) whose intact porosity volume is
    ///   already zero exert zero Shields force and zero CFD momentum sink
    ///   (resetting `ξ_i -> 0` only once swept into dilute airborne motion
    ///   `ε > eps_surf_max && |v| > 0.2 m/s`).
    ///
    /// Default: `false` (preserves prior `F_salt + F_detach` behavior).
    pub decouple_pinned_detach_sink: bool,
}

impl Default for SubgridShieldsConfig {
    fn default() -> Self {
        Self {
            enabled: true,
            grain_diameter: 2.75e-4,
            grain_density: 2650.0,
            bulk_density: 1590.0,
            parcel_spacing: 0.004,
            gas_viscosity: 1.81e-5,
            gravity: [0.0, 0.0, -9.81],
            static_friction: 0.65,
            enable_slope_correction: true,
            law: ShieldsErosionLaw::VanRijn1984,
            rate_scale: 1.0,
            roughness_factor: 2.5,
            z_ref_factor: 1.0,
            eps_bed_min: 0.20,
            eps_surf_max: 0.92,
            grad_eps_cell_min: 0.05,
            min_normal_up: 0.0,
            eject_angle_rad: 35.0_f64.to_radians(),
            lift_weight_factor: 4.0,
            saltation_speed_factor: 2.0,
            max_saltation_speed: 6.0,
            detach_time_s: 0.04,
            apply_cfd_reaction: true,
            partial_porosity_erosion: false,
            decouple_pinned_detach_sink: false,
        }
    }
}

/// Reusable scratch buffers for allocation-free evaluation of
/// [`evaluate_subgrid_shields_erosion`], [`assemble_subgrid_shields_sink_global_with_dt`],
/// and MPI-distributed RK-stage sink assembly.
#[derive(Clone, Debug, Default)]
pub struct SubgridShieldsScratch {
    /// Cell-centered porosity gradient `∇ε` \[1/m\].
    pub grad_eps: Vec<[f64; 3]>,
    /// Reusable per-free-particle erosion progress staging buffer.
    pub progress_buf: Vec<f64>,
    /// Reusable per-free-particle erosion force staging buffer.
    pub force_buf: Vec<[f64; 3]>,
    /// Reusable per-cell buffered momentum+energy sink `[rho_u, rho_v, rho_w, rho_e]`
    /// subtracted into `CfdState.rhs` after the particle loop so particle ordering
    /// never affects `u_g_pred`.
    pub sink_rhs_buf: Vec<[f64; 4]>,
    #[cfg(feature = "mpi-routing")]
    partial_soa: Vec<f64>,
    #[cfg(feature = "mpi-routing")]
    owned_reduced_soa: Vec<f64>,
    #[cfg(feature = "mpi-routing")]
    cand_indices: Vec<usize>,
    #[cfg(feature = "mpi-routing")]
    cand_normals: Vec<[f64; 3]>,
    #[cfg(feature = "mpi-routing")]
    cand_ref_points: Vec<PeriPoint>,
    #[cfg(feature = "mpi-routing")]
    ref_partial_soa: Vec<f64>,
    #[cfg(feature = "mpi-routing")]
    ref_reduced_soa: Vec<f64>,
    #[cfg(feature = "mpi-routing")]
    owned_closure_flat: Vec<f64>,
    #[cfg(feature = "mpi-routing")]
    routed_closure_flat: Vec<f64>,
    #[cfg(feature = "mpi-routing")]
    stage_forces_scratch: Vec<[f64; 3]>,
    /// Per-cell collective positivity-guard scale (MPI path).
    #[cfg(feature = "mpi-routing")]
    cell_scale: Vec<f64>,
    /// Routed per-rank `(flag, alpha)` slot pairs for the guard min-reduction.
    #[cfg(feature = "mpi-routing")]
    alpha_partial: Vec<f64>,
    /// Owner-side reduced `(flag, alpha)` slot pairs for the guard.
    #[cfg(feature = "mpi-routing")]
    alpha_owned: Vec<f64>,
}

/// CFD-side resource holding per-parcel sub-grid erosion progress (`ξ_i` synced
/// from `SphNs`) and the RK-stage-weighted entrainment forces exchanged with
/// `CfdState.rhs` inside `MeshScheduleSet::PostFlux`.
#[derive(Clone, Debug)]
pub struct SubgridShieldsSinkField {
    /// Per-local-free-parcel erosion progress `ξ_i` aligned with `PeriPointSet::points`.
    pub progress: Vec<f64>,
    /// Entrainment force `F_ero` \[N\] from the latest RK stage.
    pub stage_forces: Vec<[f64; 3]>,
    /// Stage-weighted entrainment force `F_ero` \[N\] accumulated across RK stages.
    pub step_forces: Vec<[f64; 3]>,
    /// Diagnostics from the latest RK stage.
    pub last_diag: SubgridShieldsDiagnostics,
    /// Stage-weight scheme matching the CFD time integrator (default: `TvdRk3`).
    pub stage_weights: StageWeightScheme,
    /// Deposit reaction work `-F_ero · u_p` into `CfdState.rhs.rho_e` (default: `true`).
    pub include_work: bool,
    /// Apply point-implicit tangential momentum limiting so stiff sinks never
    /// reverse gas velocity in a single RK substep while recovering the exact
    /// physical `-F_ero` at steady state and `dt -> 0` (default: `true`).
    pub point_implicit: bool,
}

impl Default for SubgridShieldsSinkField {
    fn default() -> Self {
        Self {
            progress: Vec::new(),
            stage_forces: Vec::new(),
            step_forces: Vec::new(),
            last_diag: SubgridShieldsDiagnostics::default(),
            stage_weights: StageWeightScheme::TvdRk3,
            include_work: true,
            point_implicit: true,
        }
    }
}

/// Summary diagnostics from one evaluation of the sub-grid Shields surface-erosion
/// closure.
#[derive(Clone, Copy, Debug, Default)]
pub struct SubgridShieldsDiagnostics {
    /// Number of free SPH parcels classified as exposed bed-surface parcels.
    pub n_surface: usize,
    /// Number of surface parcels currently above the local Shields threshold (`τ_b > τ_cr`).
    pub n_eroding: usize,
    /// Number of surface parcels actively detaching (`ξ_i >= 1` and `τ_b > τ_cr`).
    pub n_detaching: usize,
    /// Maximum bed shear stress `τ_b` \[Pa\] observed on surface parcels.
    pub max_tau_b: f64,
    /// Minimum local critical Shields stress `τ_cr` \[Pa\] among surface parcels (`0.0` if none).
    pub min_tau_cr: f64,
    /// Maximum grain-scale recession velocity `v_e` \[m/s\] observed on surface parcels.
    pub max_v_e: f64,
    /// Sum of all sub-grid erosion forces applied to SPH parcels \[N\].
    pub total_sph_force: [f64; 3],
    /// Sum of all equal-and-opposite reaction forces deposited into CFD `state.rhs` \[N\].
    pub total_cfd_sink: [f64; 3],
    /// Number of CFD cells (global across ranks) where the collective
    /// point-implicit momentum positivity guard rescaled the summed sink
    /// (`dt * |S_mom| > 0.9 * |p_pred|` before rescaling). `0` when the guard
    /// is inactive (`point_implicit = false` or `dt <= 0`).
    pub n_guard_clamped_cells: usize,
}

/// Migration-safe per-atom [`soil_core::AtomData`] SoA column storing each SPH
/// parcel's dimensionless sub-grid erosion progress `ξ_i ∈ [0, 1+]`.
///
/// Registering this column on `SphNs` ensures SOIL's spatial sorting and MPI
/// `comm::exchange` automatically permute and migrate erosion progress with
/// each particle (no per-particle hash maps).
#[derive(Clone, Debug, Default)]
pub struct SphSubgridErosionData {
    /// Dimensionless sub-grid erosion progress `ξ_i` (`0.0` = intact, `>= 1.0` = ready to detach).
    pub progress: Vec<f64>,
}

impl soil_core::AtomData for SphSubgridErosionData {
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
        self.progress.len()
    }

    unsafe fn push_default(&mut self) {
        self.progress.push(0.0);
    }

    fn reserve(&mut self, additional: usize) {
        self.progress.reserve(additional);
    }

    unsafe fn truncate(&mut self, n: usize) {
        self.progress.truncate(n);
    }

    unsafe fn swap_remove(&mut self, i: usize) {
        self.progress.swap_remove(i);
    }

    fn pack(&self, i: usize, buf: &mut Vec<f64>) {
        buf.push(self.progress[i]);
    }

    unsafe fn unpack(&mut self, buf: &[f64]) -> usize {
        self.progress.push(buf[0]);
        1
    }

    unsafe fn apply_permutation(&mut self, perm: &[usize], n: usize) {
        let mut visited = Vec::new();
        soil_core::apply_permutation_in_place(&mut self.progress, perm, n, &mut visited);
    }

    unsafe fn apply_permutation_with_scratch(
        &mut self,
        perm: &[usize],
        n: usize,
        visited: &mut Vec<bool>,
    ) {
        soil_core::apply_permutation_in_place(&mut self.progress, perm, n, visited);
    }
}

/// Smooth laminar + Nikuradse rough-wall turbulent log-law bed shear stress
/// `τ_b` \[Pa\] from tangential gas speed `u_tan` \[m/s\] at reference height
/// `z_ref` \[m\] over roughness height `k_s` \[m\]:
///
/// ```text
///   τ_visc = μ_g * u_tan / z_ref
///   u_*    = κ * u_tan / ln(1 + 30 * z_ref / k_s)
///   τ_turb = ρ_g * u_*^2
///   τ_b    = sqrt(τ_visc^2 + τ_turb^2)
/// ```
#[inline]
pub fn bed_shear_stress_rough_wall(
    rho_g: f64,
    mu_g: f64,
    u_tan: f64,
    z_ref: f64,
    k_s: f64,
) -> f64 {
    if u_tan <= 0.0 || z_ref <= 0.0 {
        return 0.0;
    }
    let tau_visc = mu_g.max(0.0) * u_tan / z_ref;
    let ks_safe = k_s.max(1e-12);
    let denom = (1.0 + 30.0 * z_ref / ks_safe).ln().max(1e-6);
    let u_star = VON_KARMAN_KAPPA * u_tan / denom;
    let tau_turb = rho_g.max(0.0) * u_star * u_star;
    (tau_visc * tau_visc + tau_turb * tau_turb).sqrt()
}

/// Chiew & Parker (1994) / Soulsby (1997) slope-adjusted critical Shields shear
/// stress `τ_cr(α)` \[Pa\] for a cohesionless granular bed with static friction
/// `μ_s = tan(φ)`:
///
/// ```text
///   τ_cr(α) = τ_cr,0 * max(0, cos(α) - (sin(α) / μ_s) * cos(β))
/// ```
///
/// where `cos(α) = n̂ · (-ĝ) ∈ [0, 1]` is the cosine of the bed slope angle and
/// `cos(β) ∈ [-1, 1]` is the alignment of the tangential shear direction `t̂`
/// with the steepest downslope unit vector (`+1` = purely downhill, `-1` =
/// purely uphill, `0` = cross-slope). On a flat bed (`cos(α) = 1`), returns
/// `tau_cr_flat` exactly.
#[inline]
pub fn slope_adjusted_shields_tau_cr(
    tau_cr_flat: f64,
    normal_up_cos: f64,
    tan_downslope_cos: f64,
    mu_s: f64,
) -> f64 {
    if tau_cr_flat <= 0.0 {
        return 0.0;
    }
    let cos_a = normal_up_cos.clamp(0.0, 1.0);
    let sin_a = (1.0 - cos_a * cos_a).max(0.0).sqrt();
    if sin_a <= 1e-12 || mu_s <= 1e-12 {
        return tau_cr_flat * cos_a;
    }
    let factor = cos_a - (sin_a / mu_s) * tan_downslope_cos.clamp(-1.0, 1.0);
    tau_cr_flat * factor.max(0.0)
}

/// Grain-scale surface recession velocity `v_e = E / ρ_b` \[m/s\] from excess
/// Shields shear stress `(τ_b - τ_cr)_+`.
///
/// Returns `0.0` identically whenever `τ_b <= τ_cr`.
#[inline]
#[allow(clippy::too_many_arguments)]
pub fn grain_scale_recession_velocity(
    law: ShieldsErosionLaw,
    tau_b: f64,
    tau_cr: f64,
    rho_g: f64,
    rho_s: f64,
    rho_b: f64,
    g_mag: f64,
    d_grain: f64,
    d_star: f64,
    rate_scale: f64,
) -> f64 {
    if tau_b <= tau_cr
        || tau_cr <= 0.0
        || rho_b <= 0.0
        || rho_g <= 0.0
        || rho_s <= rho_g
        || g_mag <= 0.0
        || d_grain <= 0.0
        || rate_scale <= 0.0
    {
        return 0.0;
    }
    let s_minus_1 = (rho_s / rho_g - 1.0).max(0.0);
    let u_grav = (s_minus_1 * g_mag * d_grain).sqrt();
    if u_grav <= 0.0 {
        return 0.0;
    }
    match law {
        ShieldsErosionLaw::VanRijn1984 => {
            let t_stage = (tau_b - tau_cr) / tau_cr;
            let e_mass = 0.00033 * rho_s * u_grav * d_star.max(1e-12).powf(0.3) * t_stage.powf(1.5);
            rate_scale * e_mass / rho_b
        }
        ShieldsErosionLaw::LinearExcessShear { erodibility } => {
            if erodibility <= 0.0 {
                return 0.0;
            }
            rate_scale * erodibility * (tau_b - tau_cr) / (rho_b * u_grav)
        }
    }
}

/// Compute cell-centered Green–Gauss porosity gradient `∇ε` \[1/m\] on a
/// [`UniformMesh`], reusing `out` without heap allocations once sized.
pub fn compute_porosity_gradient(
    mesh: &UniformMesh,
    porosity: &PorosityField,
    out: &mut Vec<[f64; 3]>,
) {
    let n_total = mesh.n_cells_total();
    if out.len() != n_total {
        out.resize(n_total, [0.0; 3]);
    } else {
        out.fill([0.0; 3]);
    }
    mesh.for_each_face(&mut |f| {
        let an = f.area_normal;
        let area = (an[0] * an[0] + an[1] * an[1] + an[2] * an[2]).sqrt();
        if area == 0.0 {
            return;
        }
        let nhat = [an[0] / area, an[1] / area, an[2] / area];
        let eps_f = 0.5 * (porosity.eps[f.owner] + porosity.eps[f.other]);
        let inv_vo = area / mesh.cell_volume(f.owner);
        out[f.owner][0] += eps_f * inv_vo * nhat[0];
        out[f.owner][1] += eps_f * inv_vo * nhat[1];
        out[f.owner][2] += eps_f * inv_vo * nhat[2];
        if f.patch.is_none() && mesh.is_local_cell(f.other) {
            let inv_vr = area / mesh.cell_volume(f.other);
            out[f.other][0] -= eps_f * inv_vr * nhat[0];
            out[f.other][1] -= eps_f * inv_vr * nhat[1];
            out[f.other][2] -= eps_f * inv_vr * nhat[2];
        }
    });
}

#[inline]
fn sample_gas_at_pos(
    mesh: &UniformMesh,
    global: &GlobalUniformGrid,
    state: &CfdState,
    porosity: &PorosityField,
    eos: &dyn Eos,
    porosity_cfg: PorosityConfig,
    pos: [f64; 3],
) -> Option<(f64, [f64; 3])> {
    let local_dims = mesh.dims();
    let ng = mesh.n_ghost();
    let offset = global.local_offset(mesh);

    let sx = axis_stencil(
        pos[0],
        global.bounds_lo[0],
        global.bounds_hi[0],
        global.dims[0],
        porosity_cfg.wrap.periodic[0],
        porosity_cfg.kernel,
    );
    let sy = axis_stencil(
        pos[1],
        global.bounds_lo[1],
        global.bounds_hi[1],
        global.dims[1],
        porosity_cfg.wrap.periodic[1],
        porosity_cfg.kernel,
    );
    let sz = axis_stencil(
        pos[2],
        global.bounds_lo[2],
        global.bounds_hi[2],
        global.dims[2],
        porosity_cfg.wrap.periodic[2],
        porosity_cfg.kernel,
    );

    let mut w_sum = 0.0;
    let mut rho = 0.0;
    let mut u_g = [0.0; 3];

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
                let ec = porosity.eps[c].clamp(1e-6, 1.0);
                let prim = eos.cons_to_prim(&(state.u[c] * (1.0 / ec)));
                w_sum += w;
                rho += w * prim.rho;
                u_g[0] += w * prim.u;
                u_g[1] += w * prim.v;
                u_g[2] += w * prim.w;
            }
        }
    }

    if w_sum <= 1e-15 {
        None
    } else {
        let inv_w = 1.0 / w_sum;
        Some((rho * inv_w, [u_g[0] * inv_w, u_g[1] * inv_w, u_g[2] * inv_w]))
    }
}

/// Evaluate the sub-grid grain-scale Shields surface-erosion closure on a serial
/// [`UniformMesh`] over physical coupling interval `dt_phys` \[s\].
///
/// Updates `progress[idx]` (`ξ_i`) in-place, writes the per-parcel sub-grid
/// entrainment force `F_ero` \[N\] into `out_forces`, and (when
/// `cfg.apply_cfd_reaction` is `true`) deposits the exact equal-and-opposite
/// momentum sink `-F_ero` into `state.rhs` using the same conservative stencil
/// weights `w_{p,c}` (`Σ_c w_{p,c} = 1`).
#[allow(clippy::too_many_arguments)]
pub fn evaluate_subgrid_shields_erosion(
    mesh: &UniformMesh,
    state: &mut CfdState,
    porosity: &PorosityField,
    eos: &dyn Eos,
    points: &[PeriPoint],
    porosity_cfg: PorosityConfig,
    cfg: &SubgridShieldsConfig,
    dt_phys: f64,
    progress: &mut [f64],
    scratch: &mut SubgridShieldsScratch,
    out_forces: &mut Vec<[f64; 3]>,
) -> SubgridShieldsDiagnostics {
    out_forces.clear();
    out_forces.resize(points.len(), [0.0; 3]);

    let mut diag = SubgridShieldsDiagnostics::default();
    if !cfg.enabled || dt_phys < 0.0 || points.is_empty() {
        return diag;
    }

    let g_vec = cfg.gravity;
    let g_mag = (g_vec[0] * g_vec[0] + g_vec[1] * g_vec[1] + g_vec[2] * g_vec[2]).sqrt();
    if g_mag <= 0.0 || cfg.parcel_spacing <= 0.0 || cfg.grain_diameter <= 0.0 {
        return diag;
    }
    let up_hat = [-g_vec[0] / g_mag, -g_vec[1] / g_mag, -g_vec[2] / g_mag];

    let global = GlobalUniformGrid::from_serial_mesh(mesh);
    let local_dims = mesh.dims();
    let ng = mesh.n_ghost();
    let offset = global.local_offset(mesh);

    let dx = (global.bounds_hi[0] - global.bounds_lo[0]) / (global.dims[0].max(1) as f64);
    let dy = (global.bounds_hi[1] - global.bounds_lo[1]) / (global.dims[1].max(1) as f64);
    let dz = (global.bounds_hi[2] - global.bounds_lo[2]) / (global.dims[2].max(1) as f64);
    let h_cell = (dx * dy * dz).cbrt();
    let z_ref = (cfg.z_ref_factor * h_cell).max(1e-6);
    let k_s = (cfg.roughness_factor * cfg.grain_diameter).max(1e-9);
    let grad_eps_min = cfg.grad_eps_cell_min / h_cell.max(1e-12);
    let cos_psi = cfg.eject_angle_rad.cos();
    let sin_psi = cfg.eject_angle_rad.sin();

    compute_porosity_gradient(mesh, porosity, &mut scratch.grad_eps);

    let mut min_tau_cr = f64::INFINITY;
    let decouple_detach = cfg.partial_porosity_erosion && cfg.decouple_pinned_detach_sink;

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

        let mut eps = 0.0;
        let mut grad_eps = [0.0; 3];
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
                    eps += w * porosity.eps[c];
                    let ge = scratch.grad_eps[c];
                    grad_eps[0] += w * ge[0];
                    grad_eps[1] += w * ge[1];
                    grad_eps[2] += w * ge[2];
                    stencil_cells[n_stencil] = (c, w);
                    n_stencil += 1;
                }
            }
        }

        if n_stencil == 0 {
            continue;
        }

        let v_mag = (p.vel[0] * p.vel[0] + p.vel[1] * p.vel[1] + p.vel[2] * p.vel[2]).sqrt();
        let xi_cur = progress.get(idx).copied().unwrap_or(0.0);

        // Airborne dilute parcels reset erosion progress so re-deposited parcels start intact.
        // Under continuous partial-parcel porosity erosion, a fully eroded parcel (`ξ >= 1`)
        // whose own intact porosity dropped to 0 only resets once it has actually been swept
        // into motion (`|v| > 0.2 m/s`), preventing stationary oscillation.
        if eps > cfg.eps_surf_max
            && (!cfg.partial_porosity_erosion || xi_cur < 1.0 || v_mag > 0.2)
        {
            if idx < progress.len() {
                progress[idx] = 0.0;
            }
            continue;
        }

        // Decoupled pinned-detach sink: once a parcel's intact sub-grid thickness
        // is fully eroded (`ξ_i >= 1`), it must not continue injecting `-F_detach`
        // (or double-counted `-F_salt`) into the coarse wall-jet cell over newly
        // exposed lower layers (`ξ_j < 1`).
        if decouple_detach && xi_cur >= 1.0 {
            continue;
        }

        // Deep interior bed parcels are shielded from surface shear.
        if eps < cfg.eps_bed_min {
            continue;
        }

        let ge_mag =
            (grad_eps[0] * grad_eps[0] + grad_eps[1] * grad_eps[1] + grad_eps[2] * grad_eps[2])
                .sqrt();
        let n_hat = if ge_mag < grad_eps_min {
            if cfg.partial_porosity_erosion && xi_cur >= 1.0 {
                up_hat
            } else {
                continue;
            }
        } else {
            [
                grad_eps[0] / ge_mag,
                grad_eps[1] / ge_mag,
                grad_eps[2] / ge_mag,
            ]
        };
        let normal_up_cos = n_hat[0] * up_hat[0] + n_hat[1] * up_hat[1] + n_hat[2] * up_hat[2];
        if normal_up_cos < cfg.min_normal_up {
            continue;
        }

        diag.n_surface += 1;

        // Sample near-bed gas velocity at reference height z_ref above the bed surface.
        let pos_ref = [
            (p.pos[0] + z_ref * n_hat[0]).clamp(global.bounds_lo[0], global.bounds_hi[0]),
            (p.pos[1] + z_ref * n_hat[1]).clamp(global.bounds_lo[1], global.bounds_hi[1]),
            (p.pos[2] + z_ref * n_hat[2]).clamp(global.bounds_lo[2], global.bounds_hi[2]),
        ];
        let Some((rho_g, u_g)) =
            sample_gas_at_pos(mesh, &global, state, porosity, eos, porosity_cfg, pos_ref)
        else {
            continue;
        };

        let u_rel = [u_g[0] - p.vel[0], u_g[1] - p.vel[1], u_g[2] - p.vel[2]];
        let u_n = u_rel[0] * n_hat[0] + u_rel[1] * n_hat[1] + u_rel[2] * n_hat[2];
        let u_t = [
            u_rel[0] - u_n * n_hat[0],
            u_rel[1] - u_n * n_hat[1],
            u_rel[2] - u_n * n_hat[2],
        ];
        let u_t_mag = (u_t[0] * u_t[0] + u_t[1] * u_t[1] + u_t[2] * u_t[2]).sqrt();

        let tau_b = bed_shear_stress_rough_wall(rho_g, cfg.gas_viscosity, u_t_mag, z_ref, k_s);
        if tau_b > diag.max_tau_b {
            diag.max_tau_b = tau_b;
        }

        let (_theta_cr, tau_cr_flat, _u_star_cr, d_star) = shields_threshold(
            rho_g,
            cfg.grain_density,
            g_mag,
            cfg.grain_diameter,
            cfg.gas_viscosity,
        );

        let tau_cr = if cfg.enable_slope_correction && u_t_mag > 1e-12 {
            let t_hat = [u_t[0] / u_t_mag, u_t[1] / u_t_mag, u_t[2] / u_t_mag];
            // Downslope projection of gravity onto the surface tangent plane:
            // g_tan = g_hat - (g_hat · n_hat) n_hat
            let g_hat = [-up_hat[0], -up_hat[1], -up_hat[2]];
            let g_dot_n = g_hat[0] * n_hat[0] + g_hat[1] * n_hat[1] + g_hat[2] * n_hat[2];
            let g_tan = [
                g_hat[0] - g_dot_n * n_hat[0],
                g_hat[1] - g_dot_n * n_hat[1],
                g_hat[2] - g_dot_n * n_hat[2],
            ];
            let g_tan_mag =
                (g_tan[0] * g_tan[0] + g_tan[1] * g_tan[1] + g_tan[2] * g_tan[2]).sqrt();
            let tan_downslope_cos = if g_tan_mag > 1e-12 {
                (t_hat[0] * g_tan[0] + t_hat[1] * g_tan[1] + t_hat[2] * g_tan[2]) / g_tan_mag
            } else {
                0.0
            };
            let tau_cr_slope = slope_adjusted_shields_tau_cr(
                tau_cr_flat,
                normal_up_cos,
                tan_downslope_cos,
                cfg.static_friction,
            );
            // Floor at 0.15 * tau_cr_flat so steep crater walls (already governed by
            // SPH mu(I) avalanching) never trigger zero-threshold erosion or blow up
            // Van Rijn's T = (tau_b - tau_cr) / tau_cr_flat.
            tau_cr_slope.max(0.15 * tau_cr_flat)
        } else {
            tau_cr_flat
        };
        if tau_cr < min_tau_cr {
            min_tau_cr = tau_cr;
        }

        if tau_b <= tau_cr {
            continue;
        }

        diag.n_eroding += 1;

        let v_e = grain_scale_recession_velocity(
            cfg.law,
            tau_b,
            tau_cr,
            rho_g,
            cfg.grain_density,
            cfg.bulk_density,
            g_mag,
            cfg.grain_diameter,
            d_star,
            cfg.rate_scale,
        );
        if v_e > diag.max_v_e {
            diag.max_v_e = v_e;
        }

        let xi = if idx < progress.len() {
            let next = (progress[idx] + (v_e / cfg.parcel_spacing) * dt_phys).min(2.0);
            progress[idx] = next;
            next
        } else {
            (v_e / cfg.parcel_spacing) * dt_phys
        };

        if (!cfg.partial_porosity_erosion && xi < 1.0) || u_t_mag <= 1e-12 {
            continue;
        }

        if !decouple_detach && xi >= 1.0 {
            diag.n_detaching += 1;
        }

        let t_hat = [u_t[0] / u_t_mag, u_t[1] / u_t_mag, u_t[2] / u_t_mag];
        let dir_raw = [
            cos_psi * t_hat[0] + sin_psi * n_hat[0],
            cos_psi * t_hat[1] + sin_psi * n_hat[1],
            cos_psi * t_hat[2] + sin_psi * n_hat[2],
        ];
        let dir_mag = (dir_raw[0] * dir_raw[0] + dir_raw[1] * dir_raw[1] + dir_raw[2] * dir_raw[2])
            .sqrt()
            .max(1e-12);
        let d_hat = [
            dir_raw[0] / dir_mag,
            dir_raw[1] / dir_mag,
            dir_raw[2] / dir_mag,
        ];

        let m_p = p.volume * cfg.grain_density;
        let w_p = m_p * g_mag;
        let u_star = (tau_b / rho_g.max(1e-30)).sqrt();
        let u_salt = (cfg.saltation_speed_factor * u_star)
            .min(cfg.max_saltation_speed)
            .min(u_t_mag);
        let v_along = p.vel[0] * d_hat[0] + p.vel[1] * d_hat[1] + p.vel[2] * d_hat[2];
        let dv_needed = (u_salt - v_along).max(0.0);
        let f_mag = if cfg.partial_porosity_erosion {
            let m_dot_ero = m_p * (v_e / cfg.parcel_spacing.max(1e-12));
            let f_salt = m_dot_ero * dv_needed;
            if cfg.decouple_pinned_detach_sink {
                f_salt
            } else {
                let ramp = ((xi - 0.85) / 0.15).clamp(0.0, 1.0);
                let f_detach = ramp
                    * (cfg.lift_weight_factor * w_p
                        + m_p * dv_needed / cfg.detach_time_s.max(1e-6));
                f_salt + f_detach
            }
        } else {
            cfg.lift_weight_factor * w_p + m_p * dv_needed / cfg.detach_time_s.max(1e-6)
        };

        let f_ero = [f_mag * d_hat[0], f_mag * d_hat[1], f_mag * d_hat[2]];
        out_forces[idx] = f_ero;
        diag.total_sph_force[0] += f_ero[0];
        diag.total_sph_force[1] += f_ero[1];
        diag.total_sph_force[2] += f_ero[2];

        if cfg.apply_cfd_reaction {
            for &(c, w) in &stencil_cells[..n_stencil] {
                let w_inv_v = w / mesh.cell_volume(c);
                state.rhs[c].rho_u -= f_ero[0] * w_inv_v;
                state.rhs[c].rho_v -= f_ero[1] * w_inv_v;
                state.rhs[c].rho_w -= f_ero[2] * w_inv_v;
                diag.total_cfd_sink[0] -= w * f_ero[0];
                diag.total_cfd_sink[1] -= w * f_ero[1];
                diag.total_cfd_sink[2] -= w * f_ero[2];
            }
        }
    }

    if min_tau_cr.is_finite() {
        diag.min_tau_cr = min_tau_cr;
    }

    diag
}

/// Helper mapping `(StageWeightScheme, RkStage)` to `(weight, reset_accumulator)`,
/// matching [`super::GranularDragPlugin`].
#[inline]
fn shields_stage_weight_and_reset(scheme: StageWeightScheme, stage: RkStage) -> (f64, bool) {
    match scheme {
        StageWeightScheme::ForwardEuler => (1.0, true),
        StageWeightScheme::TvdRk3 => match stage {
            RkStage::First => (1.0 / 6.0, true),
            RkStage::Second => (1.0 / 6.0, false),
            RkStage::Third => (2.0 / 3.0, false),
        },
    }
}

/// Evaluate the per-parcel sub-grid Shields entrainment force `F_ero` \[N\] for a
/// detaching surface parcel (`ξ_i >= 1.0`), optionally applying point-implicit
/// tangential momentum limiting so stiff sinks never reverse gas velocity in a
/// single RK substep while recovering the exact physical `-F_ero` at steady state
/// and `dt -> 0`.
///
/// Returns `(tau_b, tau_cr, Option<f_applied>)`.
#[inline]
#[allow(clippy::too_many_arguments)]
fn compute_parcel_shields_reaction_force(
    p: &PeriPoint,
    xi: f64,
    n_hat: [f64; 3],
    normal_up_cos: f64,
    up_hat: [f64; 3],
    g_mag: f64,
    z_ref: f64,
    k_s: f64,
    cos_psi: f64,
    sin_psi: f64,
    cfg: &SubgridShieldsConfig,
    rho_g: f64,
    u_g: [f64; 3],
    u_g_stencil: [f64; 3],
    m_g_stencil: f64,
    u_g_pred: [f64; 3],
    dt: f64,
    point_implicit: bool,
) -> (f64, f64, Option<[f64; 3]>) {
    let u_rel = [u_g[0] - p.vel[0], u_g[1] - p.vel[1], u_g[2] - p.vel[2]];
    let u_n = u_rel[0] * n_hat[0] + u_rel[1] * n_hat[1] + u_rel[2] * n_hat[2];
    let u_t = [
        u_rel[0] - u_n * n_hat[0],
        u_rel[1] - u_n * n_hat[1],
        u_rel[2] - u_n * n_hat[2],
    ];
    let u_t_mag = (u_t[0] * u_t[0] + u_t[1] * u_t[1] + u_t[2] * u_t[2]).sqrt();

    let tau_b = bed_shear_stress_rough_wall(rho_g, cfg.gas_viscosity, u_t_mag, z_ref, k_s);
    let (_theta_cr, tau_cr_flat, _u_star_cr, d_star) = shields_threshold(
        rho_g,
        cfg.grain_density,
        g_mag,
        cfg.grain_diameter,
        cfg.gas_viscosity,
    );

    let tau_cr = if cfg.enable_slope_correction && u_t_mag > 1e-12 {
        let t_hat = [u_t[0] / u_t_mag, u_t[1] / u_t_mag, u_t[2] / u_t_mag];
        let g_hat = [-up_hat[0], -up_hat[1], -up_hat[2]];
        let g_dot_n = g_hat[0] * n_hat[0] + g_hat[1] * n_hat[1] + g_hat[2] * n_hat[2];
        let g_tan = [
            g_hat[0] - g_dot_n * n_hat[0],
            g_hat[1] - g_dot_n * n_hat[1],
            g_hat[2] - g_dot_n * n_hat[2],
        ];
        let g_tan_mag =
            (g_tan[0] * g_tan[0] + g_tan[1] * g_tan[1] + g_tan[2] * g_tan[2]).sqrt();
        let tan_downslope_cos = if g_tan_mag > 1e-12 {
            (t_hat[0] * g_tan[0] + t_hat[1] * g_tan[1] + t_hat[2] * g_tan[2]) / g_tan_mag
        } else {
            0.0
        };
        let tau_cr_slope = slope_adjusted_shields_tau_cr(
            tau_cr_flat,
            normal_up_cos,
            tan_downslope_cos,
            cfg.static_friction,
        );
        tau_cr_slope.max(0.15 * tau_cr_flat)
    } else {
        tau_cr_flat
    };

    if tau_b <= tau_cr || u_t_mag <= 1e-12 {
        return (tau_b, tau_cr, None);
    }
    if cfg.partial_porosity_erosion && cfg.decouple_pinned_detach_sink && xi >= 1.0 {
        return (tau_b, tau_cr, None);
    }

    let t_hat = [u_t[0] / u_t_mag, u_t[1] / u_t_mag, u_t[2] / u_t_mag];
    let dir_raw = [
        cos_psi * t_hat[0] + sin_psi * n_hat[0],
        cos_psi * t_hat[1] + sin_psi * n_hat[1],
        cos_psi * t_hat[2] + sin_psi * n_hat[2],
    ];
    let dir_mag = (dir_raw[0] * dir_raw[0] + dir_raw[1] * dir_raw[1] + dir_raw[2] * dir_raw[2])
        .sqrt()
        .max(1e-12);
    let d_hat = [
        dir_raw[0] / dir_mag,
        dir_raw[1] / dir_mag,
        dir_raw[2] / dir_mag,
    ];

    let m_p = p.volume * cfg.grain_density;
    let w_p = m_p * g_mag;
    let u_star = (tau_b / rho_g.max(1e-30)).sqrt();
    let u_salt = (cfg.saltation_speed_factor * u_star)
        .min(cfg.max_saltation_speed)
        .min(u_t_mag);
    let v_along = p.vel[0] * d_hat[0] + p.vel[1] * d_hat[1] + p.vel[2] * d_hat[2];
    let dv_needed = (u_salt - v_along).max(0.0);
    let f_mag = if cfg.partial_porosity_erosion {
        let v_e = grain_scale_recession_velocity(
            cfg.law,
            tau_b,
            tau_cr,
            rho_g,
            cfg.grain_density,
            cfg.bulk_density,
            g_mag,
            cfg.grain_diameter,
            d_star,
            cfg.rate_scale,
        );
        let m_dot_ero = m_p * (v_e / cfg.parcel_spacing.max(1e-12));
        let f_salt = m_dot_ero * dv_needed;
        if cfg.decouple_pinned_detach_sink {
            f_salt
        } else {
            let ramp = ((xi - 0.85) / 0.15).clamp(0.0, 1.0);
            let f_detach = ramp
                * (cfg.lift_weight_factor * w_p + m_p * dv_needed / cfg.detach_time_s.max(1e-6));
            f_salt + f_detach
        }
    } else {
        cfg.lift_weight_factor * w_p + m_p * dv_needed / cfg.detach_time_s.max(1e-6)
    };

    let scale = if point_implicit && dt > 0.0 && m_g_stencil > 1e-30 {
        let u_t_stencil_along = ((u_g_stencil[0] - p.vel[0]) * t_hat[0]
            + (u_g_stencil[1] - p.vel[1]) * t_hat[1]
            + (u_g_stencil[2] - p.vel[2]) * t_hat[2])
            .max(1e-6);
        let u_t_pred_along = ((u_g_pred[0] - p.vel[0]) * t_hat[0]
            + (u_g_pred[1] - p.vel[1]) * t_hat[1]
            + (u_g_pred[2] - p.vel[2]) * t_hat[2])
            .max(0.0);
        let f_tan = (cos_psi * f_mag).max(0.0);
        (u_t_pred_along / (u_t_stencil_along + dt * f_tan / m_g_stencil)).clamp(0.0, 1.0)
    } else {
        1.0
    };

    let f_eff = scale * f_mag;
    let f_ero = [f_eff * d_hat[0], f_eff * d_hat[1], f_eff * d_hat[2]];
    (tau_b, tau_cr, Some(f_ero))
}

/// Evaluate the `PostFlux` RK-stage Shields momentum sink on a serial (or
/// single-rank) [`UniformMesh`] using read-only erosion progress `progress`
/// (`ξ_i`), depositing the exact equal-and-opposite reaction `-F_ero` (and
/// optional work `-F_ero · u_p`) into `state.rhs` via a buffered scatter so
/// particle ordering never perturbs `u_g_pred`.
#[allow(clippy::too_many_arguments)]
pub fn assemble_subgrid_shields_sink_global_with_dt(
    mesh: &UniformMesh,
    global: &GlobalUniformGrid,
    state: &mut CfdState,
    porosity: &PorosityField,
    eos: &dyn Eos,
    points: &[PeriPoint],
    progress: &[f64],
    porosity_cfg: PorosityConfig,
    cfg: &SubgridShieldsConfig,
    dt: f64,
    include_work: bool,
    point_implicit: bool,
    scratch: &mut SubgridShieldsScratch,
    out_forces: &mut Vec<[f64; 3]>,
) -> SubgridShieldsDiagnostics {
    out_forces.clear();
    out_forces.resize(points.len(), [0.0; 3]);

    let mut diag = SubgridShieldsDiagnostics::default();
    if !cfg.enabled || !cfg.apply_cfd_reaction || points.is_empty() {
        return diag;
    }

    if !cfg.partial_porosity_erosion {
        let any_ready = progress.iter().take(points.len()).any(|&xi| xi >= 1.0);
        if !any_ready {
            return diag;
        }
    }

    let g_vec = cfg.gravity;
    let g_mag = (g_vec[0] * g_vec[0] + g_vec[1] * g_vec[1] + g_vec[2] * g_vec[2]).sqrt();
    if g_mag <= 0.0 || cfg.parcel_spacing <= 0.0 || cfg.grain_diameter <= 0.0 {
        return diag;
    }
    let up_hat = [-g_vec[0] / g_mag, -g_vec[1] / g_mag, -g_vec[2] / g_mag];

    let local_dims = mesh.dims();
    let ng = mesh.n_ghost();
    let offset = global.local_offset(mesh);

    let dx = (global.bounds_hi[0] - global.bounds_lo[0]) / (global.dims[0].max(1) as f64);
    let dy = (global.bounds_hi[1] - global.bounds_lo[1]) / (global.dims[1].max(1) as f64);
    let dz = (global.bounds_hi[2] - global.bounds_lo[2]) / (global.dims[2].max(1) as f64);
    let h_cell = (dx * dy * dz).cbrt();
    let z_ref = (cfg.z_ref_factor * h_cell).max(1e-6);
    let k_s = (cfg.roughness_factor * cfg.grain_diameter).max(1e-9);
    let grad_eps_min = cfg.grad_eps_cell_min / h_cell.max(1e-12);
    let cos_psi = cfg.eject_angle_rad.cos();
    let sin_psi = cfg.eject_angle_rad.sin();

    compute_porosity_gradient(mesh, porosity, &mut scratch.grad_eps);

    if scratch.sink_rhs_buf.len() != state.rhs.len() {
        scratch.sink_rhs_buf.resize(state.rhs.len(), [0.0; 4]);
    } else {
        scratch.sink_rhs_buf.fill([0.0; 4]);
    }

    let use_pi = point_implicit && dt > 0.0;
    let mut min_tau_cr = f64::INFINITY;
    let decouple_detach = cfg.partial_porosity_erosion && cfg.decouple_pinned_detach_sink;

    for (idx, p) in points.iter().enumerate() {
        let xi = progress.get(idx).copied().unwrap_or(0.0);
        if (!cfg.partial_porosity_erosion && xi < 1.0) || (decouple_detach && xi >= 1.0) {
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

        let mut eps = 0.0;
        let mut grad_eps = [0.0; 3];
        let mut u_g_stencil = [0.0; 3];
        let mut m_g_stencil = 0.0;
        let mut u_g_pred = [0.0; 3];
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
                    let ec = porosity.eps[c].clamp(1e-6, 1.0);
                    eps += w * porosity.eps[c];
                    let ge = scratch.grad_eps[c];
                    grad_eps[0] += w * ge[0];
                    grad_eps[1] += w * ge[1];
                    grad_eps[2] += w * ge[2];
                    if use_pi {
                        let prim = eos.cons_to_prim(&(state.u[c] * (1.0 / ec)));
                        u_g_stencil[0] += w * prim.u;
                        u_g_stencil[1] += w * prim.v;
                        u_g_stencil[2] += w * prim.w;
                        let m_pred_c = (state.u[c].rho + dt * state.rhs[c].rho).max(1e-30);
                        let inv_m = 1.0 / m_pred_c;
                        m_g_stencil += w * mesh.cell_volume(c) * m_pred_c;
                        u_g_pred[0] += w * (state.u[c].rho_u + dt * state.rhs[c].rho_u) * inv_m;
                        u_g_pred[1] += w * (state.u[c].rho_v + dt * state.rhs[c].rho_v) * inv_m;
                        u_g_pred[2] += w * (state.u[c].rho_w + dt * state.rhs[c].rho_w) * inv_m;
                    }
                    stencil_cells[n_stencil] = (c, w);
                    n_stencil += 1;
                }
            }
        }

        let v_mag = (p.vel[0] * p.vel[0] + p.vel[1] * p.vel[1] + p.vel[2] * p.vel[2]).sqrt();
        if n_stencil == 0 || eps < cfg.eps_bed_min {
            continue;
        }
        if eps > cfg.eps_surf_max && (!cfg.partial_porosity_erosion || xi < 1.0 || v_mag > 0.2) {
            continue;
        }

        let ge_mag =
            (grad_eps[0] * grad_eps[0] + grad_eps[1] * grad_eps[1] + grad_eps[2] * grad_eps[2])
                .sqrt();
        let n_hat = if ge_mag < grad_eps_min {
            if cfg.partial_porosity_erosion && xi >= 1.0 {
                up_hat
            } else {
                continue;
            }
        } else {
            [
                grad_eps[0] / ge_mag,
                grad_eps[1] / ge_mag,
                grad_eps[2] / ge_mag,
            ]
        };
        let normal_up_cos = n_hat[0] * up_hat[0] + n_hat[1] * up_hat[1] + n_hat[2] * up_hat[2];
        if normal_up_cos < cfg.min_normal_up {
            continue;
        }

        diag.n_surface += 1;

        let pos_ref = [
            (p.pos[0] + z_ref * n_hat[0]).clamp(global.bounds_lo[0], global.bounds_hi[0]),
            (p.pos[1] + z_ref * n_hat[1]).clamp(global.bounds_lo[1], global.bounds_hi[1]),
            (p.pos[2] + z_ref * n_hat[2]).clamp(global.bounds_lo[2], global.bounds_hi[2]),
        ];
        let Some((rho_g, u_g)) =
            sample_gas_at_pos(mesh, global, state, porosity, eos, porosity_cfg, pos_ref)
        else {
            continue;
        };

        let (tau_b, tau_cr, f_opt) = compute_parcel_shields_reaction_force(
            p,
            xi,
            n_hat,
            normal_up_cos,
            up_hat,
            g_mag,
            z_ref,
            k_s,
            cos_psi,
            sin_psi,
            cfg,
            rho_g,
            u_g,
            u_g_stencil,
            m_g_stencil,
            u_g_pred,
            dt,
            use_pi,
        );
        if tau_b > diag.max_tau_b {
            diag.max_tau_b = tau_b;
        }
        if tau_cr < min_tau_cr {
            min_tau_cr = tau_cr;
        }
        let Some(f_ero) = f_opt else {
            continue;
        };

        diag.n_eroding += 1;
        if !decouple_detach && xi >= 1.0 {
            diag.n_detaching += 1;
        }
        out_forces[idx] = f_ero;
        diag.total_sph_force[0] += f_ero[0];
        diag.total_sph_force[1] += f_ero[1];
        diag.total_sph_force[2] += f_ero[2];

        let work = if include_work {
            f_ero[0] * p.vel[0] + f_ero[1] * p.vel[1] + f_ero[2] * p.vel[2]
        } else {
            0.0
        };
        for &(c, w) in &stencil_cells[..n_stencil] {
            let w_inv_v = w / mesh.cell_volume(c);
            scratch.sink_rhs_buf[c][0] += f_ero[0] * w_inv_v;
            scratch.sink_rhs_buf[c][1] += f_ero[1] * w_inv_v;
            scratch.sink_rhs_buf[c][2] += f_ero[2] * w_inv_v;
            if include_work {
                scratch.sink_rhs_buf[c][3] += work * w_inv_v;
            }
            diag.total_cfd_sink[0] -= w * f_ero[0];
            diag.total_cfd_sink[1] -= w * f_ero[1];
            diag.total_cfd_sink[2] -= w * f_ero[2];
        }
    }

    if use_pi {
        // Collective cell-level momentum positivity guard: when multiple
        // eroding parcels share a cell, their summed reaction sink must not
        // overshoot the predicted cell momentum (`dt * |S_mom| <= 0.9 * |p_pred|`).
        // If any cell exceeds this bound, conservatively rescale every parcel
        // overlapping that cell by `min_{c in stencil} cell_scale[c]` and
        // rebuild `sink_rhs_buf` so Newton's 3rd law remains exact to round-off.
        let mut any_clamped = false;
        let mut cell_scale = Vec::new();
        for (c, s) in scratch.sink_rhs_buf.iter().enumerate() {
            let s_mag = (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt();
            if s_mag <= 0.0 {
                continue;
            }
            let px = state.u[c].rho_u + dt * state.rhs[c].rho_u;
            let py = state.u[c].rho_v + dt * state.rhs[c].rho_v;
            let pz = state.u[c].rho_w + dt * state.rhs[c].rho_w;
            let p_mag = (px * px + py * py + pz * pz).sqrt();
            let max_rate = 0.9 * p_mag / dt;
            if s_mag > max_rate {
                if !any_clamped {
                    cell_scale.resize(state.rhs.len(), 1.0f64);
                    any_clamped = true;
                }
                cell_scale[c] = (max_rate / s_mag).clamp(0.0, 1.0);
                diag.n_guard_clamped_cells += 1;
            }
        }
        if any_clamped {
            scratch.sink_rhs_buf.fill([0.0; 4]);
            diag.total_sph_force = [0.0; 3];
            diag.total_cfd_sink = [0.0; 3];
            for (idx, p) in points.iter().enumerate() {
                let f = out_forces[idx];
                if f[0] == 0.0 && f[1] == 0.0 && f[2] == 0.0 {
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
                let mut alpha = 1.0f64;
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
                            alpha = alpha.min(cell_scale[c]);
                            stencil_cells[n_stencil] = (c, w);
                            n_stencil += 1;
                        }
                    }
                }
                let f_scaled = [alpha * f[0], alpha * f[1], alpha * f[2]];
                out_forces[idx] = f_scaled;
                diag.total_sph_force[0] += f_scaled[0];
                diag.total_sph_force[1] += f_scaled[1];
                diag.total_sph_force[2] += f_scaled[2];
                let work = if include_work {
                    f_scaled[0] * p.vel[0] + f_scaled[1] * p.vel[1] + f_scaled[2] * p.vel[2]
                } else {
                    0.0
                };
                for &(c, w) in &stencil_cells[..n_stencil] {
                    let w_inv_v = w / mesh.cell_volume(c);
                    scratch.sink_rhs_buf[c][0] += f_scaled[0] * w_inv_v;
                    scratch.sink_rhs_buf[c][1] += f_scaled[1] * w_inv_v;
                    scratch.sink_rhs_buf[c][2] += f_scaled[2] * w_inv_v;
                    if include_work {
                        scratch.sink_rhs_buf[c][3] += work * w_inv_v;
                    }
                    diag.total_cfd_sink[0] -= w * f_scaled[0];
                    diag.total_cfd_sink[1] -= w * f_scaled[1];
                    diag.total_cfd_sink[2] -= w * f_scaled[2];
                }
            }
        }
    }

    for (rhs, s) in state.rhs.iter_mut().zip(scratch.sink_rhs_buf.iter()) {
        rhs.rho_u -= s[0];
        rhs.rho_v -= s[1];
        rhs.rho_w -= s[2];
        rhs.rho_e -= s[3];
    }

    if min_tau_cr.is_finite() {
        diag.min_tau_cr = min_tau_cr;
    }

    diag
}

/// `PostFlux` system on the CFD sub-App (serial): apply the sub-grid Shields
/// two-way momentum reaction sink `-F_ero` (and optional work `-F_ero · u_p`)
/// onto `CfdState.rhs` on every RK stage, accumulating stage-weighted forces
/// into [`SubgridShieldsSinkField::step_forces`].
#[allow(clippy::too_many_arguments)]
pub fn subgrid_shields_sink_system(
    mesh: Res<UniformMesh>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    solver: Res<SolverState>,
    points: Res<PeriPointSet>,
    porosity_cfg: Res<PorosityConfig>,
    cfg: Res<SubgridShieldsConfig>,
    mut sink: ResMut<SubgridShieldsSinkField>,
    mut scratch: ResMut<SubgridShieldsScratch>,
) {
    let n_pts = points.points.len();
    if !cfg.enabled || !cfg.apply_cfd_reaction || n_pts == 0 {
        sink.stage_forces.clear();
        sink.stage_forces.resize(n_pts, [0.0; 3]);
        sink.step_forces.clear();
        sink.step_forces.resize(n_pts, [0.0; 3]);
        sink.last_diag = SubgridShieldsDiagnostics::default();
        return;
    }

    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    let por = reg.expect::<PorosityField>("PorosityField not registered");
    let global = GlobalUniformGrid::from_serial_mesh(&mesh);

    let mut stage_forces = std::mem::take(&mut sink.stage_forces);
    let diag = assemble_subgrid_shields_sink_global_with_dt(
        &mesh,
        &global,
        &mut state,
        &por,
        eos.0.as_ref(),
        &points.points,
        &sink.progress,
        *porosity_cfg,
        &cfg,
        solver.dt,
        sink.include_work,
        sink.point_implicit,
        &mut scratch,
        &mut stage_forces,
    );

    let (w_stage, reset) = shields_stage_weight_and_reset(sink.stage_weights, solver.rk_stage);
    if reset || sink.step_forces.len() != stage_forces.len() {
        sink.step_forces.clear();
        sink.step_forces.resize(stage_forces.len(), [0.0; 3]);
    }
    for (acc, f) in sink.step_forces.iter_mut().zip(stage_forces.iter()) {
        acc[0] += w_stage * f[0];
        acc[1] += w_stage * f[1];
        acc[2] += w_stage * f[2];
    }

    sink.stage_forces = stage_forces;
    sink.last_diag = diag;
}

// ─── MPI-distributed PostFlux Shields momentum sink (`feature = "mpi-routing"`) ─

#[cfg(feature = "mpi-routing")]
const SHIELDS_GATHER_STRIDE: usize = 11;
#[cfg(feature = "mpi-routing")]
const SHIELDS_REF_GATHER_STRIDE: usize = 5;
#[cfg(feature = "mpi-routing")]
const SHIELDS_SCATTER_STRIDE: usize = 4;

/// Buffered scatter of routed `(f_ero, work)` closures onto this rank's owned
/// CFD cells as the equal-and-opposite reaction sink, returning the rank-local
/// `-Σ w F_ero` momentum total for the Newton's-3rd-law diagnostic.
#[cfg(feature = "mpi-routing")]
fn scatter_routed_shields_closure_sink(
    mesh: &UniformMesh,
    global: &GlobalUniformGrid,
    porosity_cfg: PorosityConfig,
    routed_points: &[PeriPoint],
    routed_closure: &[f64],
    include_work: bool,
    sink_rhs_buf: &mut [[f64; 4]],
) -> [f64; 3] {
    let local_dims = mesh.dims();
    let ng = mesh.n_ghost();
    let offset = global.local_offset(mesh);
    let mut local_cfd_sink = [0.0f64; 3];
    for (idx, p) in routed_points.iter().enumerate() {
        let rb = idx * SHIELDS_SCATTER_STRIDE;
        let f_ero = [
            routed_closure[rb],
            routed_closure[rb + 1],
            routed_closure[rb + 2],
        ];
        let work = routed_closure[rb + 3];
        if f_ero[0] == 0.0 && f_ero[1] == 0.0 && f_ero[2] == 0.0 && work == 0.0 {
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
                    let w_inv_v = w / mesh.cell_volume(c);
                    sink_rhs_buf[c][0] += f_ero[0] * w_inv_v;
                    sink_rhs_buf[c][1] += f_ero[1] * w_inv_v;
                    sink_rhs_buf[c][2] += f_ero[2] * w_inv_v;
                    if include_work {
                        sink_rhs_buf[c][3] += work * w_inv_v;
                    }
                    local_cfd_sink[0] -= w * f_ero[0];
                    local_cfd_sink[1] -= w * f_ero[1];
                    local_cfd_sink[2] -= w * f_ero[2];
                }
            }
        }
    }
    local_cfd_sink
}

/// MPI-distributed `PostFlux` RK-stage sub-grid Shields momentum sink on a
/// decomposed [`UniformMesh`] (`feature = "mpi-routing"`).
///
/// Reuses [`MpiCouplingBuffers`] for deterministic sparse gather/reduce/scatter
/// of both the parcel-location stencil (`p.pos`) and the wall-normal reference
/// gas sample (`pos_ref = p.pos + z_ref n̂`), preserving exact global Newton's
/// 3rd law (`|Σ_c V_c S_mom,c + Σ_p F_ero,p| / |Σ_p F_ero,p| <= 1e-13`) and
/// 1/2/4/8-rank decomposition invariance.
///
/// With `point_implicit && dt > 0` it applies the same collective cell-level
/// momentum positivity guard as [`assemble_subgrid_shields_sink_global_with_dt`]
/// (`dt * |S_mom,c| <= 0.9 * |p_pred,c|`, every parcel rescaled by the minimum
/// cell scale over its stencil, taken across all ranks the stencil spans), so
/// the clamped sinks match the serial path to round-off on any decomposition.
#[cfg(feature = "mpi-routing")]
#[allow(clippy::too_many_arguments)]
pub fn assemble_subgrid_shields_sink_mpi_with_dt(
    mesh: &UniformMesh,
    global: &GlobalUniformGrid,
    state: &mut CfdState,
    porosity: &PorosityField,
    eos: &dyn Eos,
    local_points: &[PeriPoint],
    local_progress: &[f64],
    porosity_cfg: PorosityConfig,
    cfg: &SubgridShieldsConfig,
    dt: f64,
    include_work: bool,
    point_implicit: bool,
    comm: &dyn CommBackend,
    mpi_bufs: &mut MpiCouplingBuffers,
    ref_mpi_bufs: &mut MpiCouplingBuffers,
    scratch: &mut SubgridShieldsScratch,
    sync_points: bool,
    out_forces: &mut Vec<[f64; 3]>,
) -> SubgridShieldsDiagnostics {
    if mpi_bufs.global_grid.is_none() {
        mpi_bufs.set_global_grid(global.clone());
    }
    if ref_mpi_bufs.global_grid.is_none() {
        ref_mpi_bufs.set_global_grid(global.clone());
    }
    if comm.size() <= 1 {
        return assemble_subgrid_shields_sink_global_with_dt(
            mesh,
            global,
            state,
            porosity,
            eos,
            local_points,
            local_progress,
            porosity_cfg,
            cfg,
            dt,
            include_work,
            point_implicit,
            scratch,
            out_forces,
        );
    }

    let n_local = local_points.len();
    out_forces.clear();
    out_forces.resize(n_local, [0.0; 3]);

    let mut diag = SubgridShieldsDiagnostics::default();
    if !cfg.enabled || !cfg.apply_cfd_reaction {
        return diag;
    }

    if !cfg.partial_porosity_erosion {
        let local_ready = local_progress
            .iter()
            .take(n_local)
            .filter(|&&xi| xi >= 1.0)
            .count();
        if comm.all_reduce_sum_f64(local_ready as f64) <= 0.0 {
            return diag;
        }
    }

    let g_vec = cfg.gravity;
    let g_mag = (g_vec[0] * g_vec[0] + g_vec[1] * g_vec[1] + g_vec[2] * g_vec[2]).sqrt();
    if g_mag <= 0.0 || cfg.parcel_spacing <= 0.0 || cfg.grain_diameter <= 0.0 {
        return diag;
    }
    let up_hat = [-g_vec[0] / g_mag, -g_vec[1] / g_mag, -g_vec[2] / g_mag];

    if sync_points
        || !mpi_bufs.is_points_synced()
        || mpi_bufs.local_point_count() != n_local
    {
        mpi_bufs.configure_subdomain(mesh, global, porosity_cfg);
        mpi_bufs.sync_points(comm, local_points);
    } else {
        mpi_bufs.ensure_routing_matches(mesh, global, porosity_cfg, comm);
    }

    let local_dims = mesh.dims();
    let ng = mesh.n_ghost();
    let offset = global.local_offset(mesh);
    let dx = (global.bounds_hi[0] - global.bounds_lo[0]) / (global.dims[0].max(1) as f64);
    let dy = (global.bounds_hi[1] - global.bounds_lo[1]) / (global.dims[1].max(1) as f64);
    let dz = (global.bounds_hi[2] - global.bounds_lo[2]) / (global.dims[2].max(1) as f64);
    let h_cell = (dx * dy * dz).cbrt();
    let z_ref = (cfg.z_ref_factor * h_cell).max(1e-6);
    let k_s = (cfg.roughness_factor * cfg.grain_diameter).max(1e-9);
    let grad_eps_min = cfg.grad_eps_cell_min / h_cell.max(1e-12);
    let cos_psi = cfg.eject_angle_rad.cos();
    let sin_psi = cfg.eject_angle_rad.sin();
    let use_pi = point_implicit && dt > 0.0;

    compute_porosity_gradient(mesh, porosity, &mut scratch.grad_eps);

    // Pass 1: CFD local stencil gather at `p.pos` over routed points.
    let n_routed = mpi_bufs.routed_point_count();
    scratch
        .partial_soa
        .resize(n_routed * SHIELDS_GATHER_STRIDE, 0.0);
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

        let mut acc = [0.0f64; SHIELDS_GATHER_STRIDE];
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
                    let ec = porosity.eps[c].clamp(1e-6, 1.0);
                    let ge = scratch.grad_eps[c];
                    acc[0] += w * porosity.eps[c];
                    acc[1] += w * ge[0];
                    acc[2] += w * ge[1];
                    acc[3] += w * ge[2];
                    if use_pi {
                        let prim = eos.cons_to_prim(&(state.u[c] * (1.0 / ec)));
                        acc[4] += w * prim.u;
                        acc[5] += w * prim.v;
                        acc[6] += w * prim.w;
                        let m_pred_c = (state.u[c].rho + dt * state.rhs[c].rho).max(1e-30);
                        let inv_m = 1.0 / m_pred_c;
                        acc[7] += w * mesh.cell_volume(c) * m_pred_c;
                        acc[8] += w * (state.u[c].rho_u + dt * state.rhs[c].rho_u) * inv_m;
                        acc[9] += w * (state.u[c].rho_v + dt * state.rhs[c].rho_v) * inv_m;
                        acc[10] += w * (state.u[c].rho_w + dt * state.rhs[c].rho_w) * inv_m;
                    }
                }
            }
        }
        let b = idx * SHIELDS_GATHER_STRIDE;
        scratch.partial_soa[b..b + SHIELDS_GATHER_STRIDE].copy_from_slice(&acc);
    }

    // Pass 2: sparse reverse reduction to owning ranks in deterministic rank order.
    scratch
        .owned_reduced_soa
        .resize(n_local * SHIELDS_GATHER_STRIDE, 0.0);
    mpi_bufs.reverse_reduce_f64(
        comm,
        SHIELDS_GATHER_STRIDE,
        &scratch.partial_soa[..n_routed * SHIELDS_GATHER_STRIDE],
        &mut scratch.owned_reduced_soa[..n_local * SHIELDS_GATHER_STRIDE],
    );

    // Pass 3a: owner-side surface classification for ready parcels (`ξ_i >= 1`).
    scratch.cand_indices.clear();
    scratch.cand_normals.clear();
    scratch.cand_ref_points.clear();

    let decouple_detach = cfg.partial_porosity_erosion && cfg.decouple_pinned_detach_sink;

    for (k, p) in local_points.iter().enumerate() {
        let xi = local_progress.get(k).copied().unwrap_or(0.0);
        if (!cfg.partial_porosity_erosion && xi < 1.0) || (decouple_detach && xi >= 1.0) {
            continue;
        }
        let v_mag = (p.vel[0] * p.vel[0] + p.vel[1] * p.vel[1] + p.vel[2] * p.vel[2]).sqrt();
        let b = k * SHIELDS_GATHER_STRIDE;
        let s = &scratch.owned_reduced_soa[b..b + SHIELDS_GATHER_STRIDE];
        let eps = s[0];
        if eps < cfg.eps_bed_min {
            continue;
        }
        if eps > cfg.eps_surf_max && (!cfg.partial_porosity_erosion || xi < 1.0 || v_mag > 0.2) {
            continue;
        }
        let ge_mag = (s[1] * s[1] + s[2] * s[2] + s[3] * s[3]).sqrt();
        let n_hat = if ge_mag < grad_eps_min {
            if cfg.partial_porosity_erosion && xi >= 1.0 {
                up_hat
            } else {
                continue;
            }
        } else {
            [s[1] / ge_mag, s[2] / ge_mag, s[3] / ge_mag]
        };
        let normal_up_cos = n_hat[0] * up_hat[0] + n_hat[1] * up_hat[1] + n_hat[2] * up_hat[2];
        if normal_up_cos < cfg.min_normal_up {
            continue;
        }
        let pos_ref = [
            (p.pos[0] + z_ref * n_hat[0]).clamp(global.bounds_lo[0], global.bounds_hi[0]),
            (p.pos[1] + z_ref * n_hat[1]).clamp(global.bounds_lo[1], global.bounds_hi[1]),
            (p.pos[2] + z_ref * n_hat[2]).clamp(global.bounds_lo[2], global.bounds_hi[2]),
        ];
        scratch.cand_indices.push(k);
        scratch.cand_normals.push(n_hat);
        scratch.cand_ref_points.push(PeriPoint {
            id: p.id,
            pos: pos_ref,
            vel: [0.0; 3],
            volume: 0.0,
        });
    }

    let n_cand_local = scratch.cand_indices.len();
    let total_cand = comm.all_reduce_sum_f64(n_cand_local as f64);
    if total_cand <= 0.0 {
        return diag;
    }

    // Pass 3b: sparse distributed gas sampling at `pos_ref` via `ref_mpi_bufs`.
    ref_mpi_bufs.configure_subdomain(mesh, global, porosity_cfg);
    ref_mpi_bufs.sync_points(comm, &scratch.cand_ref_points);
    let n_ref_routed = ref_mpi_bufs.routed_point_count();
    scratch
        .ref_partial_soa
        .resize(n_ref_routed * SHIELDS_REF_GATHER_STRIDE, 0.0);
    scratch.ref_partial_soa.fill(0.0);

    for (idx, rp) in ref_mpi_bufs.routed_points().iter().enumerate() {
        let sx = axis_stencil(
            rp.pos[0],
            global.bounds_lo[0],
            global.bounds_hi[0],
            global.dims[0],
            porosity_cfg.wrap.periodic[0],
            porosity_cfg.kernel,
        );
        let sy = axis_stencil(
            rp.pos[1],
            global.bounds_lo[1],
            global.bounds_hi[1],
            global.dims[1],
            porosity_cfg.wrap.periodic[1],
            porosity_cfg.kernel,
        );
        let sz = axis_stencil(
            rp.pos[2],
            global.bounds_lo[2],
            global.bounds_hi[2],
            global.dims[2],
            porosity_cfg.wrap.periodic[2],
            porosity_cfg.kernel,
        );

        let mut acc = [0.0f64; SHIELDS_REF_GATHER_STRIDE];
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
                    let ec = porosity.eps[c].clamp(1e-6, 1.0);
                    let prim = eos.cons_to_prim(&(state.u[c] * (1.0 / ec)));
                    acc[0] += w;
                    acc[1] += w * prim.rho;
                    acc[2] += w * prim.u;
                    acc[3] += w * prim.v;
                    acc[4] += w * prim.w;
                }
            }
        }
        let b = idx * SHIELDS_REF_GATHER_STRIDE;
        scratch.ref_partial_soa[b..b + SHIELDS_REF_GATHER_STRIDE].copy_from_slice(&acc);
    }

    scratch
        .ref_reduced_soa
        .resize(n_cand_local * SHIELDS_REF_GATHER_STRIDE, 0.0);
    ref_mpi_bufs.reverse_reduce_f64(
        comm,
        SHIELDS_REF_GATHER_STRIDE,
        &scratch.ref_partial_soa[..n_ref_routed * SHIELDS_REF_GATHER_STRIDE],
        &mut scratch.ref_reduced_soa[..n_cand_local * SHIELDS_REF_GATHER_STRIDE],
    );

    // Pass 3c: owner-side Shields reaction force evaluation.
    scratch
        .owned_closure_flat
        .resize(n_local * SHIELDS_SCATTER_STRIDE, 0.0);
    scratch.owned_closure_flat.fill(0.0);

    let mut local_n_eroding = 0usize;
    let mut local_n_detaching = 0usize;
    let mut local_max_tau_b = 0.0f64;
    let mut local_min_tau_cr = f64::INFINITY;
    let mut local_sph_force = [0.0f64; 3];

    for c_idx in 0..n_cand_local {
        let k = scratch.cand_indices[c_idx];
        let n_hat = scratch.cand_normals[c_idx];
        let normal_up_cos = n_hat[0] * up_hat[0] + n_hat[1] * up_hat[1] + n_hat[2] * up_hat[2];
        let rb = c_idx * SHIELDS_REF_GATHER_STRIDE;
        let w_sum = scratch.ref_reduced_soa[rb];
        if w_sum <= 1e-15 {
            continue;
        }
        let inv_w = 1.0 / w_sum;
        let rho_g = scratch.ref_reduced_soa[rb + 1] * inv_w;
        let u_g = [
            scratch.ref_reduced_soa[rb + 2] * inv_w,
            scratch.ref_reduced_soa[rb + 3] * inv_w,
            scratch.ref_reduced_soa[rb + 4] * inv_w,
        ];

        let sb = k * SHIELDS_GATHER_STRIDE;
        let u_g_stencil = [
            scratch.owned_reduced_soa[sb + 4],
            scratch.owned_reduced_soa[sb + 5],
            scratch.owned_reduced_soa[sb + 6],
        ];
        let m_g_stencil = scratch.owned_reduced_soa[sb + 7];
        let u_g_pred = [
            scratch.owned_reduced_soa[sb + 8],
            scratch.owned_reduced_soa[sb + 9],
            scratch.owned_reduced_soa[sb + 10],
        ];

        let p = &local_points[k];
        let xi = local_progress.get(k).copied().unwrap_or(0.0);
        let (tau_b, tau_cr, f_opt) = compute_parcel_shields_reaction_force(
            p,
            xi,
            n_hat,
            normal_up_cos,
            up_hat,
            g_mag,
            z_ref,
            k_s,
            cos_psi,
            sin_psi,
            cfg,
            rho_g,
            u_g,
            u_g_stencil,
            m_g_stencil,
            u_g_pred,
            dt,
            use_pi,
        );
        if tau_b > local_max_tau_b {
            local_max_tau_b = tau_b;
        }
        if tau_cr < local_min_tau_cr {
            local_min_tau_cr = tau_cr;
        }
        let Some(f_ero) = f_opt else {
            continue;
        };

        local_n_eroding += 1;
        if xi >= 1.0 {
            local_n_detaching += 1;
        }
        out_forces[k] = f_ero;
        local_sph_force[0] += f_ero[0];
        local_sph_force[1] += f_ero[1];
        local_sph_force[2] += f_ero[2];

        let work = if include_work {
            f_ero[0] * p.vel[0] + f_ero[1] * p.vel[1] + f_ero[2] * p.vel[2]
        } else {
            0.0
        };
        let ob = k * SHIELDS_SCATTER_STRIDE;
        scratch.owned_closure_flat[ob] = f_ero[0];
        scratch.owned_closure_flat[ob + 1] = f_ero[1];
        scratch.owned_closure_flat[ob + 2] = f_ero[2];
        scratch.owned_closure_flat[ob + 3] = work;
    }

    // Pass 4: sparse forward exchange of `(f_ero, work)` to overlapping CFD ranks.
    scratch
        .routed_closure_flat
        .resize(n_routed * SHIELDS_SCATTER_STRIDE, 0.0);
    mpi_bufs.forward_exchange_closure(
        comm,
        SHIELDS_SCATTER_STRIDE,
        &scratch.owned_closure_flat[..n_local * SHIELDS_SCATTER_STRIDE],
        &mut scratch.routed_closure_flat[..n_routed * SHIELDS_SCATTER_STRIDE],
    );

    // Pass 5: buffered scatter of equal-and-opposite reaction sink onto owned CFD cells.
    if scratch.sink_rhs_buf.len() != state.rhs.len() {
        scratch.sink_rhs_buf.resize(state.rhs.len(), [0.0; 4]);
    } else {
        scratch.sink_rhs_buf.fill([0.0; 4]);
    }

    let mut local_cfd_sink = scatter_routed_shields_closure_sink(
        mesh,
        global,
        porosity_cfg,
        mpi_bufs.routed_points(),
        &scratch.routed_closure_flat[..n_routed * SHIELDS_SCATTER_STRIDE],
        include_work,
        &mut scratch.sink_rhs_buf,
    );

    if use_pi {
        // Collective cell-level momentum positivity guard (MPI parity with
        // `assemble_subgrid_shields_sink_global_with_dt`): when multiple
        // eroding parcels share a cell, their summed reaction sink must not
        // overshoot the predicted cell momentum (`dt * |S_mom| <= 0.9 * |p_pred|`).
        // Every owned cell now holds its complete sink (all routed parcels
        // whose stencil touches it), so `cell_scale` is evaluated rank-locally
        // exactly as in serial. Each parcel's scale `alpha_p = min_{c in
        // stencil} cell_scale[c]` spans cells on several ranks, so the
        // per-rank partial minima are returned to the owning rank and the
        // rescaled `(f_ero, work)` closure is re-exchanged, keeping Newton's
        // 3rd law exact to round-off.
        let mut local_any_clamped = false;
        let mut local_n_clamped = 0usize;
        for (c, s) in scratch.sink_rhs_buf.iter().enumerate() {
            let s_mag = (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt();
            if s_mag <= 0.0 {
                continue;
            }
            let px = state.u[c].rho_u + dt * state.rhs[c].rho_u;
            let py = state.u[c].rho_v + dt * state.rhs[c].rho_v;
            let pz = state.u[c].rho_w + dt * state.rhs[c].rho_w;
            let p_mag = (px * px + py * py + pz * pz).sqrt();
            let max_rate = 0.9 * p_mag / dt;
            if s_mag > max_rate {
                if !local_any_clamped {
                    scratch.cell_scale.clear();
                    scratch.cell_scale.resize(state.rhs.len(), 1.0f64);
                    local_any_clamped = true;
                }
                scratch.cell_scale[c] = (max_rate / s_mag).clamp(0.0, 1.0);
                local_n_clamped += 1;
            }
        }
        let n_clamped = comm.all_reduce_sum_f64(local_n_clamped as f64).round() as usize;
        diag.n_guard_clamped_cells = n_clamped;
        if n_clamped > 0 {
            // Sparse reverse min-reduction of per-rank stencil minima. The
            // routing layer only offers deterministic sums, so each rank
            // writes `(1.0, alpha_local)` into its own slot pair of a
            // `2 * n_ranks` stride; all other slots are zero, so the sum is
            // exact and the owner recovers every contribution bit-for-bit.
            let n_ranks = comm.size().max(1) as usize;
            let my_rank = comm.rank().max(0) as usize;
            let a_stride = 2 * n_ranks;
            scratch.alpha_partial.clear();
            scratch.alpha_partial.resize(n_routed * a_stride, 0.0);
            for (idx, p) in mpi_bufs.routed_points().iter().enumerate() {
                let mut alpha_local = 1.0f64;
                if local_any_clamped {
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
                    for &(gi, _) in sx.as_slice() {
                        if gi < offset[0] || gi >= offset[0] + local_dims[0] {
                            continue;
                        }
                        let li = gi - offset[0];
                        for &(gj, _) in sy.as_slice() {
                            if gj < offset[1] || gj >= offset[1] + local_dims[1] {
                                continue;
                            }
                            let lj = gj - offset[1];
                            for &(gk, _) in sz.as_slice() {
                                if gk < offset[2] || gk >= offset[2] + local_dims[2] {
                                    continue;
                                }
                                let lk = gk - offset[2];
                                let c = mesh.idx_raw(li + ng, lj + ng, lk + ng);
                                alpha_local = alpha_local.min(scratch.cell_scale[c]);
                            }
                        }
                    }
                }
                let b = idx * a_stride + 2 * my_rank;
                scratch.alpha_partial[b] = 1.0;
                scratch.alpha_partial[b + 1] = alpha_local;
            }
            scratch.alpha_owned.clear();
            scratch.alpha_owned.resize(n_local * a_stride, 0.0);
            mpi_bufs.reverse_reduce_f64(
                comm,
                a_stride,
                &scratch.alpha_partial[..n_routed * a_stride],
                &mut scratch.alpha_owned[..n_local * a_stride],
            );

            local_sph_force = [0.0; 3];
            for (k, p) in local_points.iter().enumerate() {
                let f = out_forces[k];
                if f[0] == 0.0 && f[1] == 0.0 && f[2] == 0.0 {
                    continue;
                }
                let b = k * a_stride;
                let mut alpha = 1.0f64;
                for r in 0..n_ranks {
                    if scratch.alpha_owned[b + 2 * r] > 0.5 {
                        alpha = alpha.min(scratch.alpha_owned[b + 2 * r + 1]);
                    }
                }
                let f_scaled = [alpha * f[0], alpha * f[1], alpha * f[2]];
                out_forces[k] = f_scaled;
                local_sph_force[0] += f_scaled[0];
                local_sph_force[1] += f_scaled[1];
                local_sph_force[2] += f_scaled[2];
                let work = if include_work {
                    f_scaled[0] * p.vel[0] + f_scaled[1] * p.vel[1] + f_scaled[2] * p.vel[2]
                } else {
                    0.0
                };
                let ob = k * SHIELDS_SCATTER_STRIDE;
                scratch.owned_closure_flat[ob] = f_scaled[0];
                scratch.owned_closure_flat[ob + 1] = f_scaled[1];
                scratch.owned_closure_flat[ob + 2] = f_scaled[2];
                scratch.owned_closure_flat[ob + 3] = work;
            }

            mpi_bufs.forward_exchange_closure(
                comm,
                SHIELDS_SCATTER_STRIDE,
                &scratch.owned_closure_flat[..n_local * SHIELDS_SCATTER_STRIDE],
                &mut scratch.routed_closure_flat[..n_routed * SHIELDS_SCATTER_STRIDE],
            );
            scratch.sink_rhs_buf.fill([0.0; 4]);
            local_cfd_sink = scatter_routed_shields_closure_sink(
                mesh,
                global,
                porosity_cfg,
                mpi_bufs.routed_points(),
                &scratch.routed_closure_flat[..n_routed * SHIELDS_SCATTER_STRIDE],
                include_work,
                &mut scratch.sink_rhs_buf,
            );
        }
    }

    for (rhs, s) in state.rhs.iter_mut().zip(scratch.sink_rhs_buf.iter()) {
        rhs.rho_u -= s[0];
        rhs.rho_v -= s[1];
        rhs.rho_w -= s[2];
        rhs.rho_e -= s[3];
    }

    diag.n_surface = total_cand.round() as usize;
    diag.n_eroding = comm.all_reduce_sum_f64(local_n_eroding as f64).round() as usize;
    diag.n_detaching = comm.all_reduce_sum_f64(local_n_detaching as f64).round() as usize;
    diag.max_tau_b = -comm.all_reduce_min_f64(-local_max_tau_b);
    let global_min_tau_cr = comm.all_reduce_min_f64(local_min_tau_cr);
    if global_min_tau_cr.is_finite() {
        diag.min_tau_cr = global_min_tau_cr;
    }
    diag.total_sph_force = [
        comm.all_reduce_sum_f64(local_sph_force[0]),
        comm.all_reduce_sum_f64(local_sph_force[1]),
        comm.all_reduce_sum_f64(local_sph_force[2]),
    ];
    diag.total_cfd_sink = [
        comm.all_reduce_sum_f64(local_cfd_sink[0]),
        comm.all_reduce_sum_f64(local_cfd_sink[1]),
        comm.all_reduce_sum_f64(local_cfd_sink[2]),
    ];
    diag
}

/// MPI-distributed evaluation of sub-grid Shields surface erosion progress
/// (`ξ_i`) and entrainment forces (`F_ero`) on a decomposed [`UniformMesh`]
/// (`feature = "mpi-routing"`).
///
/// Computes the same per-parcel `ξ_i`, `F_ero` and CFD momentum sink as
/// [`evaluate_subgrid_shields_erosion`], reusing [`MpiCouplingBuffers`] and
/// [`SubgridShieldsScratch`] for allocation-free SoA gather/reduce at `p.pos`
/// and `pos_ref = p.pos + z_ref n̂`. With `comm.size() <= 1` it calls the serial
/// function directly. With more ranks the stencil partials are summed in a
/// different order, so results agree with serial to round-off, **not**
/// bit-for-bit; `tests/mpi_shields_erosion_eval.rs` checks per-parcel `ξ`,
/// force and per-cell sink against serial to `1e-12` relative on 1/2/4/8 ranks.
/// Threshold decisions (`τ_b > τ_cr`, `ε` surface classification) can flip on
/// a round-off difference, so coupled long runs are not expected to stay
/// identical across rank counts.
#[cfg(feature = "mpi-routing")]
#[allow(clippy::too_many_arguments)]
pub fn evaluate_subgrid_shields_erosion_mpi(
    mesh: &UniformMesh,
    global: &GlobalUniformGrid,
    state: &mut CfdState,
    porosity: &PorosityField,
    eos: &dyn Eos,
    local_points: &[PeriPoint],
    porosity_cfg: PorosityConfig,
    cfg: &SubgridShieldsConfig,
    dt_phys: f64,
    progress: &mut [f64],
    comm: &dyn CommBackend,
    mpi_bufs: &mut MpiCouplingBuffers,
    ref_mpi_bufs: &mut MpiCouplingBuffers,
    scratch: &mut SubgridShieldsScratch,
    out_forces: &mut Vec<[f64; 3]>,
) -> SubgridShieldsDiagnostics {
    if mpi_bufs.global_grid.is_none() {
        mpi_bufs.set_global_grid(global.clone());
    }
    if ref_mpi_bufs.global_grid.is_none() {
        ref_mpi_bufs.set_global_grid(global.clone());
    }
    if comm.size() <= 1 {
        return evaluate_subgrid_shields_erosion(
            mesh,
            state,
            porosity,
            eos,
            local_points,
            porosity_cfg,
            cfg,
            dt_phys,
            progress,
            scratch,
            out_forces,
        );
    }

    let n_local = local_points.len();
    out_forces.clear();
    out_forces.resize(n_local, [0.0; 3]);

    let mut diag = SubgridShieldsDiagnostics::default();
    if !cfg.enabled {
        return diag;
    }

    let g_vec = cfg.gravity;
    let g_mag = (g_vec[0] * g_vec[0] + g_vec[1] * g_vec[1] + g_vec[2] * g_vec[2]).sqrt();
    if g_mag <= 0.0 || cfg.parcel_spacing <= 0.0 || cfg.grain_diameter <= 0.0 {
        return diag;
    }
    let up_hat = [-g_vec[0] / g_mag, -g_vec[1] / g_mag, -g_vec[2] / g_mag];

    if !mpi_bufs.is_points_synced() || mpi_bufs.local_point_count() != n_local {
        mpi_bufs.configure_subdomain(mesh, global, porosity_cfg);
        mpi_bufs.sync_points(comm, local_points);
    } else {
        mpi_bufs.ensure_routing_matches(mesh, global, porosity_cfg, comm);
    }

    let local_dims = mesh.dims();
    let ng = mesh.n_ghost();
    let offset = global.local_offset(mesh);
    let dx = (global.bounds_hi[0] - global.bounds_lo[0]) / (global.dims[0].max(1) as f64);
    let dy = (global.bounds_hi[1] - global.bounds_lo[1]) / (global.dims[1].max(1) as f64);
    let dz = (global.bounds_hi[2] - global.bounds_lo[2]) / (global.dims[2].max(1) as f64);
    let h_cell = (dx * dy * dz).cbrt();
    let z_ref = (cfg.z_ref_factor * h_cell).max(1e-6);
    let k_s = (cfg.roughness_factor * cfg.grain_diameter).max(1e-9);
    let grad_eps_min = cfg.grad_eps_cell_min / h_cell.max(1e-12);
    let cos_psi = cfg.eject_angle_rad.cos();
    let sin_psi = cfg.eject_angle_rad.sin();

    compute_porosity_gradient(mesh, porosity, &mut scratch.grad_eps);

    // Pass 1: CFD local stencil gather of `[w_sum, eps, grad_eps_x, grad_eps_y, grad_eps_z]`
    // at `p.pos` over routed points.
    const EVAL_POS_STRIDE: usize = 5;
    let n_routed = mpi_bufs.routed_point_count();
    scratch.partial_soa.resize(n_routed * EVAL_POS_STRIDE, 0.0);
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

        let mut acc = [0.0f64; EVAL_POS_STRIDE];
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
                    let ge = scratch.grad_eps[c];
                    acc[0] += w;
                    acc[1] += w * porosity.eps[c];
                    acc[2] += w * ge[0];
                    acc[3] += w * ge[1];
                    acc[4] += w * ge[2];
                }
            }
        }
        let b = idx * EVAL_POS_STRIDE;
        scratch.partial_soa[b..b + EVAL_POS_STRIDE].copy_from_slice(&acc);
    }

    scratch
        .owned_reduced_soa
        .resize(n_local * EVAL_POS_STRIDE, 0.0);
    mpi_bufs.reverse_reduce_f64(
        comm,
        EVAL_POS_STRIDE,
        &scratch.partial_soa[..n_routed * EVAL_POS_STRIDE],
        &mut scratch.owned_reduced_soa[..n_local * EVAL_POS_STRIDE],
    );

    // Pass 2a: owner-side surface classification & airborne progress reset.
    scratch.cand_indices.clear();
    scratch.cand_normals.clear();
    scratch.cand_ref_points.clear();

    for (k, p) in local_points.iter().enumerate() {
        let b = k * EVAL_POS_STRIDE;
        let w_sum = scratch.owned_reduced_soa[b];
        if w_sum <= 1e-15 {
            continue;
        }
        let eps = scratch.owned_reduced_soa[b + 1];
        let grad_eps = [
            scratch.owned_reduced_soa[b + 2],
            scratch.owned_reduced_soa[b + 3],
            scratch.owned_reduced_soa[b + 4],
        ];
        let v_mag = (p.vel[0] * p.vel[0] + p.vel[1] * p.vel[1] + p.vel[2] * p.vel[2]).sqrt();
        let xi_cur = progress.get(k).copied().unwrap_or(0.0);

        if eps > cfg.eps_surf_max
            && (!cfg.partial_porosity_erosion || xi_cur < 1.0 || v_mag > 0.2)
        {
            if k < progress.len() {
                progress[k] = 0.0;
            }
            continue;
        }
        if eps < cfg.eps_bed_min {
            continue;
        }

        let ge_mag =
            (grad_eps[0] * grad_eps[0] + grad_eps[1] * grad_eps[1] + grad_eps[2] * grad_eps[2])
                .sqrt();
        let n_hat = if ge_mag < grad_eps_min {
            if cfg.partial_porosity_erosion && xi_cur >= 1.0 {
                up_hat
            } else {
                continue;
            }
        } else {
            [
                grad_eps[0] / ge_mag,
                grad_eps[1] / ge_mag,
                grad_eps[2] / ge_mag,
            ]
        };
        let normal_up_cos = n_hat[0] * up_hat[0] + n_hat[1] * up_hat[1] + n_hat[2] * up_hat[2];
        if normal_up_cos < cfg.min_normal_up {
            continue;
        }

        let pos_ref = [
            (p.pos[0] + z_ref * n_hat[0]).clamp(global.bounds_lo[0], global.bounds_hi[0]),
            (p.pos[1] + z_ref * n_hat[1]).clamp(global.bounds_lo[1], global.bounds_hi[1]),
            (p.pos[2] + z_ref * n_hat[2]).clamp(global.bounds_lo[2], global.bounds_hi[2]),
        ];
        scratch.cand_indices.push(k);
        scratch.cand_normals.push(n_hat);
        scratch.cand_ref_points.push(PeriPoint {
            id: p.id,
            pos: pos_ref,
            vel: [0.0; 3],
            volume: 0.0,
        });
    }

    let n_cand_local = scratch.cand_indices.len();
    let total_cand = comm.all_reduce_sum_f64(n_cand_local as f64);
    diag.n_surface = total_cand.round() as usize;
    if total_cand <= 0.0 {
        return diag;
    }

    // Pass 2b: distributed gas sampling at `pos_ref` via `ref_mpi_bufs`.
    ref_mpi_bufs.configure_subdomain(mesh, global, porosity_cfg);
    ref_mpi_bufs.sync_points(comm, &scratch.cand_ref_points);
    let n_ref_routed = ref_mpi_bufs.routed_point_count();
    scratch
        .ref_partial_soa
        .resize(n_ref_routed * SHIELDS_REF_GATHER_STRIDE, 0.0);
    scratch.ref_partial_soa.fill(0.0);

    for (idx, rp) in ref_mpi_bufs.routed_points().iter().enumerate() {
        let sx = axis_stencil(
            rp.pos[0],
            global.bounds_lo[0],
            global.bounds_hi[0],
            global.dims[0],
            porosity_cfg.wrap.periodic[0],
            porosity_cfg.kernel,
        );
        let sy = axis_stencil(
            rp.pos[1],
            global.bounds_lo[1],
            global.bounds_hi[1],
            global.dims[1],
            porosity_cfg.wrap.periodic[1],
            porosity_cfg.kernel,
        );
        let sz = axis_stencil(
            rp.pos[2],
            global.bounds_lo[2],
            global.bounds_hi[2],
            global.dims[2],
            porosity_cfg.wrap.periodic[2],
            porosity_cfg.kernel,
        );

        let mut acc = [0.0f64; SHIELDS_REF_GATHER_STRIDE];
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
                    let ec = porosity.eps[c].clamp(1e-6, 1.0);
                    let prim = eos.cons_to_prim(&(state.u[c] * (1.0 / ec)));
                    acc[0] += w;
                    acc[1] += w * prim.rho;
                    acc[2] += w * prim.u;
                    acc[3] += w * prim.v;
                    acc[4] += w * prim.w;
                }
            }
        }
        let b = idx * SHIELDS_REF_GATHER_STRIDE;
        scratch.ref_partial_soa[b..b + SHIELDS_REF_GATHER_STRIDE].copy_from_slice(&acc);
    }

    scratch
        .ref_reduced_soa
        .resize(n_cand_local * SHIELDS_REF_GATHER_STRIDE, 0.0);
    ref_mpi_bufs.reverse_reduce_f64(
        comm,
        SHIELDS_REF_GATHER_STRIDE,
        &scratch.ref_partial_soa[..n_ref_routed * SHIELDS_REF_GATHER_STRIDE],
        &mut scratch.ref_reduced_soa[..n_cand_local * SHIELDS_REF_GATHER_STRIDE],
    );

    // Pass 3: owner-side Shields progress update and entrainment force evaluation.
    let mut local_n_eroding = 0usize;
    let mut local_n_detaching = 0usize;
    let mut local_max_tau_b = 0.0f64;
    let mut local_min_tau_cr = f64::INFINITY;
    let mut local_max_v_e = 0.0f64;
    let mut local_sph_force = [0.0f64; 3];

    for c_idx in 0..n_cand_local {
        let k = scratch.cand_indices[c_idx];
        let n_hat = scratch.cand_normals[c_idx];
        let normal_up_cos = n_hat[0] * up_hat[0] + n_hat[1] * up_hat[1] + n_hat[2] * up_hat[2];
        let rb = c_idx * SHIELDS_REF_GATHER_STRIDE;
        let w_sum = scratch.ref_reduced_soa[rb];
        if w_sum <= 1e-15 {
            continue;
        }
        let inv_w = 1.0 / w_sum;
        let rho_g = scratch.ref_reduced_soa[rb + 1] * inv_w;
        let u_g = [
            scratch.ref_reduced_soa[rb + 2] * inv_w,
            scratch.ref_reduced_soa[rb + 3] * inv_w,
            scratch.ref_reduced_soa[rb + 4] * inv_w,
        ];

        let p = &local_points[k];
        let u_rel = [u_g[0] - p.vel[0], u_g[1] - p.vel[1], u_g[2] - p.vel[2]];
        let u_n = u_rel[0] * n_hat[0] + u_rel[1] * n_hat[1] + u_rel[2] * n_hat[2];
        let u_t = [
            u_rel[0] - u_n * n_hat[0],
            u_rel[1] - u_n * n_hat[1],
            u_rel[2] - u_n * n_hat[2],
        ];
        let u_t_mag = (u_t[0] * u_t[0] + u_t[1] * u_t[1] + u_t[2] * u_t[2]).sqrt();

        let tau_b = bed_shear_stress_rough_wall(rho_g, cfg.gas_viscosity, u_t_mag, z_ref, k_s);
        if tau_b > local_max_tau_b {
            local_max_tau_b = tau_b;
        }

        let (_theta_cr, tau_cr_flat, _u_star_cr, d_star) = shields_threshold(
            rho_g,
            cfg.grain_density,
            g_mag,
            cfg.grain_diameter,
            cfg.gas_viscosity,
        );

        let tau_cr = if cfg.enable_slope_correction && u_t_mag > 1e-12 {
            let t_hat = [u_t[0] / u_t_mag, u_t[1] / u_t_mag, u_t[2] / u_t_mag];
            let g_hat = [-up_hat[0], -up_hat[1], -up_hat[2]];
            let g_dot_n = g_hat[0] * n_hat[0] + g_hat[1] * n_hat[1] + g_hat[2] * n_hat[2];
            let g_tan = [
                g_hat[0] - g_dot_n * n_hat[0],
                g_hat[1] - g_dot_n * n_hat[1],
                g_hat[2] - g_dot_n * n_hat[2],
            ];
            let g_tan_mag =
                (g_tan[0] * g_tan[0] + g_tan[1] * g_tan[1] + g_tan[2] * g_tan[2]).sqrt();
            let tan_downslope_cos = if g_tan_mag > 1e-12 {
                (t_hat[0] * g_tan[0] + t_hat[1] * g_tan[1] + t_hat[2] * g_tan[2]) / g_tan_mag
            } else {
                0.0
            };
            let tau_cr_slope = slope_adjusted_shields_tau_cr(
                tau_cr_flat,
                normal_up_cos,
                tan_downslope_cos,
                cfg.static_friction,
            );
            tau_cr_slope.max(0.15 * tau_cr_flat)
        } else {
            tau_cr_flat
        };
        if tau_cr < local_min_tau_cr {
            local_min_tau_cr = tau_cr;
        }

        if tau_b <= tau_cr {
            continue;
        }

        local_n_eroding += 1;

        let v_e = grain_scale_recession_velocity(
            cfg.law,
            tau_b,
            tau_cr,
            rho_g,
            cfg.grain_density,
            cfg.bulk_density,
            g_mag,
            cfg.grain_diameter,
            d_star,
            cfg.rate_scale,
        );
        if v_e > local_max_v_e {
            local_max_v_e = v_e;
        }

        let xi = if k < progress.len() {
            let next = (progress[k] + (v_e / cfg.parcel_spacing) * dt_phys).min(2.0);
            progress[k] = next;
            next
        } else {
            (v_e / cfg.parcel_spacing) * dt_phys
        };

        if (!cfg.partial_porosity_erosion && xi < 1.0) || u_t_mag <= 1e-12 {
            continue;
        }

        if xi >= 1.0 {
            local_n_detaching += 1;
        }

        let t_hat = [u_t[0] / u_t_mag, u_t[1] / u_t_mag, u_t[2] / u_t_mag];
        let dir_raw = [
            cos_psi * t_hat[0] + sin_psi * n_hat[0],
            cos_psi * t_hat[1] + sin_psi * n_hat[1],
            cos_psi * t_hat[2] + sin_psi * n_hat[2],
        ];
        let dir_mag = (dir_raw[0] * dir_raw[0] + dir_raw[1] * dir_raw[1] + dir_raw[2] * dir_raw[2])
            .sqrt()
            .max(1e-12);
        let d_hat = [
            dir_raw[0] / dir_mag,
            dir_raw[1] / dir_mag,
            dir_raw[2] / dir_mag,
        ];

        let m_p = p.volume * cfg.grain_density;
        let w_p = m_p * g_mag;
        let u_star = (tau_b / rho_g.max(1e-30)).sqrt();
        let u_salt = (cfg.saltation_speed_factor * u_star)
            .min(cfg.max_saltation_speed)
            .min(u_t_mag);
        let v_along = p.vel[0] * d_hat[0] + p.vel[1] * d_hat[1] + p.vel[2] * d_hat[2];
        let dv_needed = (u_salt - v_along).max(0.0);
        let f_mag = if cfg.partial_porosity_erosion {
            let m_dot_ero = m_p * (v_e / cfg.parcel_spacing.max(1e-12));
            let f_salt = m_dot_ero * dv_needed;
            let ramp = ((xi - 0.85) / 0.15).clamp(0.0, 1.0);
            let f_detach = ramp
                * (cfg.lift_weight_factor * w_p + m_p * dv_needed / cfg.detach_time_s.max(1e-6));
            f_salt + f_detach
        } else {
            cfg.lift_weight_factor * w_p + m_p * dv_needed / cfg.detach_time_s.max(1e-6)
        };

        let f_ero = [f_mag * d_hat[0], f_mag * d_hat[1], f_mag * d_hat[2]];
        out_forces[k] = f_ero;
        local_sph_force[0] += f_ero[0];
        local_sph_force[1] += f_ero[1];
        local_sph_force[2] += f_ero[2];
    }

    diag.n_eroding = comm.all_reduce_sum_f64(local_n_eroding as f64).round() as usize;
    diag.n_detaching = comm.all_reduce_sum_f64(local_n_detaching as f64).round() as usize;
    diag.max_tau_b = -comm.all_reduce_min_f64(-local_max_tau_b);
    let global_min_tau_cr = comm.all_reduce_min_f64(local_min_tau_cr);
    if global_min_tau_cr.is_finite() {
        diag.min_tau_cr = global_min_tau_cr;
    }
    diag.max_v_e = -comm.all_reduce_min_f64(-local_max_v_e);
    diag.total_sph_force = [
        comm.all_reduce_sum_f64(local_sph_force[0]),
        comm.all_reduce_sum_f64(local_sph_force[1]),
        comm.all_reduce_sum_f64(local_sph_force[2]),
    ];
    diag
}

/// Bundled runtime resource for [`subgrid_shields_sink_mpi_system`], keeping
/// the system within GRASS's 10-parameter `IntoSystem` arity.
#[cfg(feature = "mpi-routing")]
#[derive(Clone, Debug, Default)]
pub struct SubgridShieldsMpiRuntime {
    pub config: SubgridShieldsConfig,
    pub scratch: SubgridShieldsScratch,
    pub ref_mpi_bufs: MpiCouplingBuffers,
}

/// `PostFlux` system (`feature = "mpi-routing"`): MPI-distributed sub-grid
/// Shields momentum reaction sink `-F_ero` on `CfdState.rhs`, accumulating
/// stage-weighted forces into [`SubgridShieldsSinkField::step_forces`].
#[cfg(feature = "mpi-routing")]
#[allow(clippy::too_many_arguments)]
pub fn subgrid_shields_sink_mpi_system(
    mesh: Res<UniformMesh>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    solver: Res<SolverState>,
    points: Res<PeriPointSet>,
    porosity_cfg: Res<PorosityConfig>,
    comm: Option<Res<CommResource>>,
    mut mpi_bufs: ResMut<MpiCouplingBuffers>,
    mut runtime: ResMut<SubgridShieldsMpiRuntime>,
    mut sink: ResMut<SubgridShieldsSinkField>,
) {
    let n_pts = points.points.len();
    let cfg = runtime.config;
    if !cfg.enabled || !cfg.apply_cfd_reaction || (n_pts == 0 && comm.is_none()) {
        sink.stage_forces.clear();
        sink.stage_forces.resize(n_pts, [0.0; 3]);
        sink.step_forces.clear();
        sink.step_forces.resize(n_pts, [0.0; 3]);
        sink.last_diag = SubgridShieldsDiagnostics::default();
        return;
    }

    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    let por = reg.expect::<PorosityField>("PorosityField not registered");
    let global = mpi_bufs
        .global_grid
        .clone()
        .unwrap_or_else(|| GlobalUniformGrid::from_serial_mesh(&mesh));

    let SubgridShieldsMpiRuntime {
        ref mut scratch,
        ref mut ref_mpi_bufs,
        ..
    } = *runtime;
    let mut stage_forces = std::mem::take(&mut scratch.stage_forces_scratch);
    let diag = if let Some(comm_res) = comm.as_deref() {
        assemble_subgrid_shields_sink_mpi_with_dt(
            &mesh,
            &global,
            &mut state,
            &por,
            eos.0.as_ref(),
            &points.points,
            &sink.progress,
            *porosity_cfg,
            &cfg,
            solver.dt,
            sink.include_work,
            sink.point_implicit,
            comm_res.0.as_ref(),
            &mut mpi_bufs,
            ref_mpi_bufs,
            scratch,
            false,
            &mut stage_forces,
        )
    } else {
        assemble_subgrid_shields_sink_global_with_dt(
            &mesh,
            &global,
            &mut state,
            &por,
            eos.0.as_ref(),
            &points.points,
            &sink.progress,
            *porosity_cfg,
            &cfg,
            solver.dt,
            sink.include_work,
            sink.point_implicit,
            scratch,
            &mut stage_forces,
        )
    };

    let (w_stage, reset) = shields_stage_weight_and_reset(sink.stage_weights, solver.rk_stage);
    if reset || sink.step_forces.len() != stage_forces.len() {
        sink.step_forces.clear();
        sink.step_forces.resize(stage_forces.len(), [0.0; 3]);
    }
    for (acc, f) in sink.step_forces.iter_mut().zip(stage_forces.iter()) {
        acc[0] += w_stage * f[0];
        acc[1] += w_stage * f[1];
        acc[2] += w_stage * f[2];
    }

    sink.stage_forces.clear();
    sink.stage_forces.extend_from_slice(&stage_forces);
    sink.last_diag = diag;
    scratch.stage_forces_scratch = stage_forces;
}

/// Plugin registering the sub-grid Shields two-way momentum-reaction sink in
/// `MeshScheduleSet::PostFlux` on the CFD sub-App (serial and MPI-distributed).
///
/// Register this plugin **after** [`super::GranularDragPlugin`] so that the
/// point-implicit velocity predictor `u_g_pred` sees fluxes plus granular drag.
pub struct SubgridShieldsSinkPlugin {
    /// Sub-grid Shields closure configuration (`apply_cfd_reaction` controls the sink).
    pub config: SubgridShieldsConfig,
    /// Stage-weight scheme matching the CFD time integrator (default: `TvdRk3`).
    pub stage_weights: StageWeightScheme,
    /// Deposit reaction work `-F_ero · u_p` into `CfdState.rhs.rho_e` (default: `true`).
    pub include_work: bool,
    /// Use point-implicit tangential momentum limiting (default: `true`).
    pub point_implicit: bool,
}

impl SubgridShieldsSinkPlugin {
    /// Create a plugin with default TVD-RK3 stage weights, energy work, and
    /// point-implicit stabilization.
    pub fn new(config: SubgridShieldsConfig) -> Self {
        Self {
            config,
            stage_weights: StageWeightScheme::TvdRk3,
            include_work: true,
            point_implicit: true,
        }
    }
}

impl Plugin for SubgridShieldsSinkPlugin {
    fn build(&self, app: &mut App) {
        app.add_resource(self.config);
        app.add_resource(SubgridShieldsSinkField {
            stage_weights: self.stage_weights,
            include_work: self.include_work,
            point_implicit: self.point_implicit,
            ..SubgridShieldsSinkField::default()
        });
        #[cfg(feature = "mpi-routing")]
        {
            if app.get_resource_ref::<MpiCouplingBuffers>().is_none() {
                app.add_resource(MpiCouplingBuffers::default());
            }
            app.add_resource(SubgridShieldsMpiRuntime {
                config: self.config,
                scratch: SubgridShieldsScratch::default(),
                ref_mpi_bufs: MpiCouplingBuffers::default(),
            });
            app.add_update_system(subgrid_shields_sink_mpi_system, MeshScheduleSet::PostFlux);
        }
        #[cfg(not(feature = "mpi-routing"))]
        {
            app.add_resource(SubgridShieldsScratch::default());
            app.add_update_system(subgrid_shields_sink_system, MeshScheduleSet::PostFlux);
        }
    }
}

/// Sync each free SPH parcel's sub-grid erosion progress (`ξ_i`) from `SphNs`'s
/// [`SphSubgridErosionData`] into `CfdNs`'s [`SubgridShieldsSinkField::progress`]
/// (aligned with `PeriPointSet::points`).
///
/// Call this after `Export` and before advancing the CFD sub-App when
/// [`SubgridShieldsSinkPlugin`] is registered on `CfdNs`. No-op if either
/// resource is not registered.
pub fn sync_subgrid_shields_progress_to_cfd(parent: &App) {
    let subs = parent
        .get_resource_ref::<SubApps>()
        .expect("SubApps not registered");
    let sph_sub = subs.find("sph").expect("sph sub-App");
    let cfd_sub = subs.find("cfd").expect("cfd sub-App");

    let Some(sink_cell) = cfd_sub.resource_cell(TypeId::of::<SubgridShieldsSinkField>()) else {
        return;
    };
    let sph_ff_cell = sph_sub
        .resource_cell(TypeId::of::<SphVolFracForces>())
        .expect("SphVolFracForces");
    let sph_ff = sph_ff_cell.borrow();
    let ff = sph_ff.downcast_ref::<SphVolFracForces>().unwrap();

    let sph_reg_cell = sph_sub
        .resource_cell(TypeId::of::<AtomDataRegistry>())
        .expect("AtomDataRegistry");
    let sph_reg_b = sph_reg_cell.borrow();
    let sph_reg = sph_reg_b.downcast_ref::<AtomDataRegistry>().unwrap();

    let mut sink_b = sink_cell.borrow_mut();
    let sink = sink_b.downcast_mut::<SubgridShieldsSinkField>().unwrap();
    sink.progress.clear();
    sink.progress.resize(ff.atom_indices.len(), 0.0);
    if let Some(col) = sph_reg.get::<SphSubgridErosionData>() {
        for (k, &atom_idx) in ff.atom_indices.iter().enumerate() {
            if atom_idx < col.progress.len() {
                sink.progress[k] = col.progress[atom_idx];
            }
        }
    };
}

/// Register the migration-safe [`SphSubgridErosionData`] `AtomData` column on
/// an SPH sub-App before passing it to [`super::couple_sph_cfd_volfrac`].
pub fn register_sph_subgrid_erosion_data(sph_app: &mut App) {
    if sph_app.get_resource_ref::<AtomDataRegistry>().is_some() {
        let init_n = sph_app
            .get_resource_ref::<Atom>()
            .map(|a| a.len())
            .unwrap_or(0);
        let has_col = sph_app
            .get_resource_ref::<AtomDataRegistry>()
            .unwrap()
            .get::<SphSubgridErosionData>()
            .is_some();
        if !has_col {
            soil_core::register_atom_data_in_app(
                sph_app,
                SphSubgridErosionData {
                    progress: vec![0.0; init_n],
                },
            );
        }
    }
}

/// Execute one physical coupling step of the sub-grid Shields surface-erosion
/// closure on a coupled parent [`App`] (created by [`super::couple_sph_cfd_volfrac`]).
///
/// Call this after CFD has advanced and `Import` has populated
/// [`SphVolFracForces`] / [`SphVolFracForceData`], and before advancing the SPH
/// sub-App. Reads the converged CFD gas field, updates [`SphSubgridErosionData`]
/// progress over `dt_phys`, and adds the resulting sub-grid entrainment forces
/// `F_ero` onto each free SPH parcel's imported fluid force.
///
/// When `cfg.apply_cfd_reaction` is `true` and [`SubgridShieldsSinkPlugin`] is
/// registered on `CfdNs`, the entrainment forces added to SPH are taken directly
/// from [`SubgridShieldsSinkField::step_forces`] (the exact RK-stage-weighted
/// forces whose equal-and-opposite reaction `-F_ero` was extracted from CFD
/// `state.rhs` in `PostFlux`), guaranteeing exact two-way momentum conservation
/// without mutating `state.rhs` outside RK stages.
pub fn apply_subgrid_shields_step(
    parent: &mut App,
    cfg: &SubgridShieldsConfig,
    dt_phys: f64,
    scratch: &mut SubgridShieldsScratch,
) -> SubgridShieldsDiagnostics {
    if !cfg.enabled {
        return SubgridShieldsDiagnostics::default();
    }

    let subs = parent
        .get_resource_ref::<SubApps>()
        .expect("SubApps not registered");
    let sph_sub = subs.find("sph").expect("sph sub-App");
    let cfd_sub = subs.find("cfd").expect("cfd sub-App");

    // 1. Gather erosion progress aligned with `SphVolFracForces::atom_indices`.
    let sph_ff_cell = sph_sub
        .resource_cell(TypeId::of::<SphVolFracForces>())
        .expect("SphVolFracForces");
    let sph_ff = sph_ff_cell.borrow();
    let ff = sph_ff.downcast_ref::<SphVolFracForces>().unwrap();

    let sph_reg_cell = sph_sub
        .resource_cell(TypeId::of::<AtomDataRegistry>())
        .expect("AtomDataRegistry");
    let sph_reg_b = sph_reg_cell.borrow();
    let sph_reg = sph_reg_b.downcast_ref::<AtomDataRegistry>().unwrap();

    let n_pts = ff.atom_indices.len();
    scratch.progress_buf.clear();
    scratch.progress_buf.resize(n_pts, 0.0);
    if let Some(col) = sph_reg.get::<SphSubgridErosionData>() {
        for (k, &atom_idx) in ff.atom_indices.iter().enumerate() {
            if atom_idx < col.progress.len() {
                scratch.progress_buf[k] = col.progress[atom_idx];
            }
        }
    }

    // 2. Evaluate sub-grid Shields progress update against the converged CFD state.
    let mesh_c = cfd_sub
        .resource_cell(TypeId::of::<UniformMesh>())
        .expect("UniformMesh")
        .borrow();
    let reg_c = cfd_sub
        .resource_cell(TypeId::of::<FieldRegistry>())
        .expect("FieldRegistry")
        .borrow();
    let eos_c = cfd_sub
        .resource_cell(TypeId::of::<EosResource>())
        .expect("EosResource")
        .borrow();
    let pts_c = cfd_sub
        .resource_cell(TypeId::of::<PeriPointSet>())
        .expect("PeriPointSet")
        .borrow();
    let pcfg_c = cfd_sub
        .resource_cell(TypeId::of::<PorosityConfig>())
        .expect("PorosityConfig")
        .borrow();

    let mesh = mesh_c.downcast_ref::<UniformMesh>().unwrap();
    let reg = reg_c.downcast_ref::<FieldRegistry>().unwrap();
    let eos = eos_c.downcast_ref::<EosResource>().unwrap();
    let pts = pts_c.downcast_ref::<PeriPointSet>().unwrap();
    let pcfg = *pcfg_c.downcast_ref::<PorosityConfig>().unwrap();

    let sink_cell = cfd_sub.resource_cell(TypeId::of::<SubgridShieldsSinkField>());
    let use_rk_sink_forces = cfg.apply_cfd_reaction && sink_cell.is_some();

    let mut state = reg.expect_mut::<CfdState>("CfdState");
    let por = reg.expect::<PorosityField>("PorosityField");

    let eval_cfg = if use_rk_sink_forces {
        SubgridShieldsConfig {
            apply_cfd_reaction: false,
            ..*cfg
        }
    } else {
        *cfg
    };

    let mut progress_local = std::mem::take(&mut scratch.progress_buf);
    let mut forces_local = std::mem::take(&mut scratch.force_buf);
    #[cfg(feature = "mpi-routing")]
    let mut diag = {
        if let Some(comm_cell) = cfd_sub.resource_cell(TypeId::of::<CommResource>()) {
            let comm_b = comm_cell.borrow();
            let comm = comm_b
                .downcast_ref::<CommResource>()
                .expect("CommResource downcast failed");
            if comm.0.size() > 1 {
                let bufs_cell = cfd_sub
                    .resource_cell(TypeId::of::<MpiCouplingBuffers>())
                    .expect("MpiCouplingBuffers");
                let mut bufs_b = bufs_cell.borrow_mut();
                let mpi_bufs = bufs_b
                    .downcast_mut::<MpiCouplingBuffers>()
                    .expect("MpiCouplingBuffers downcast failed");
                let global = mpi_bufs
                    .global_grid
                    .clone()
                    .unwrap_or_else(|| GlobalUniformGrid::from_serial_mesh(mesh));
                if let Some(rt_cell) = cfd_sub.resource_cell(TypeId::of::<SubgridShieldsMpiRuntime>())
                {
                    let mut rt_b = rt_cell.borrow_mut();
                    let rt = rt_b
                        .downcast_mut::<SubgridShieldsMpiRuntime>()
                        .expect("SubgridShieldsMpiRuntime downcast failed");
                    evaluate_subgrid_shields_erosion_mpi(
                        mesh,
                        &global,
                        &mut state,
                        &por,
                        eos.0.as_ref(),
                        &pts.points,
                        pcfg,
                        &eval_cfg,
                        dt_phys,
                        &mut progress_local,
                        comm.0.as_ref(),
                        mpi_bufs,
                        &mut rt.ref_mpi_bufs,
                        scratch,
                        &mut forces_local,
                    )
                } else {
                    let mut ref_bufs = MpiCouplingBuffers::default();
                    ref_bufs.set_global_grid(global.clone());
                    evaluate_subgrid_shields_erosion_mpi(
                        mesh,
                        &global,
                        &mut state,
                        &por,
                        eos.0.as_ref(),
                        &pts.points,
                        pcfg,
                        &eval_cfg,
                        dt_phys,
                        &mut progress_local,
                        comm.0.as_ref(),
                        mpi_bufs,
                        &mut ref_bufs,
                        scratch,
                        &mut forces_local,
                    )
                }
            } else {
                evaluate_subgrid_shields_erosion(
                    mesh,
                    &mut state,
                    &por,
                    eos.0.as_ref(),
                    &pts.points,
                    pcfg,
                    &eval_cfg,
                    dt_phys,
                    &mut progress_local,
                    scratch,
                    &mut forces_local,
                )
            }
        } else {
            evaluate_subgrid_shields_erosion(
                mesh,
                &mut state,
                &por,
                eos.0.as_ref(),
                &pts.points,
                pcfg,
                &eval_cfg,
                dt_phys,
                &mut progress_local,
                scratch,
                &mut forces_local,
            )
        }
    };
    #[cfg(not(feature = "mpi-routing"))]
    let mut diag = evaluate_subgrid_shields_erosion(
        mesh,
        &mut state,
        &por,
        eos.0.as_ref(),
        &pts.points,
        pcfg,
        &eval_cfg,
        dt_phys,
        &mut progress_local,
        scratch,
        &mut forces_local,
    );

    // 3. Scatter updated progress and add entrainment forces onto SPH force column.
    if let Some(mut col) = sph_reg.get_mut::<SphSubgridErosionData>() {
        for (k, &atom_idx) in ff.atom_indices.iter().enumerate() {
            if atom_idx < col.progress.len() && k < progress_local.len() {
                col.progress[atom_idx] = progress_local[k];
            }
        }
    }

    if use_rk_sink_forces {
        let sink_b = sink_cell.unwrap().borrow();
        let sink = sink_b.downcast_ref::<SubgridShieldsSinkField>().unwrap();
        if let Some(mut fcol) = sph_reg.get_mut::<SphVolFracForceData>() {
            for (k, &atom_idx) in ff.atom_indices.iter().enumerate() {
                if atom_idx < fcol.force.len() && k < sink.step_forces.len() {
                    fcol.force[atom_idx][0] += sink.step_forces[k][0];
                    fcol.force[atom_idx][1] += sink.step_forces[k][1];
                    fcol.force[atom_idx][2] += sink.step_forces[k][2];
                }
            }
        }
        diag.n_detaching = sink.last_diag.n_detaching;
        diag.total_sph_force = sink.last_diag.total_sph_force;
        diag.total_cfd_sink = sink.last_diag.total_cfd_sink;
    } else if let Some(mut fcol) = sph_reg.get_mut::<SphVolFracForceData>() {
        for (k, &atom_idx) in ff.atom_indices.iter().enumerate() {
            if atom_idx < fcol.force.len() && k < forces_local.len() {
                fcol.force[atom_idx][0] += forces_local[k][0];
                fcol.force[atom_idx][1] += forces_local[k][1];
                fcol.force[atom_idx][2] += forces_local[k][2];
            }
        }
    }

    scratch.progress_buf = progress_local;
    scratch.force_buf = forces_local;
    diag
}

#[cfg(test)]
mod tests {
    use super::*;
    use cfd_eos::IdealGas;
    use cfd_state::PrimVar;
    use field_core::UniformMeshConfig;

    use crate::volfrac::{deposit_solid_fraction, BoundaryWrap, DepositionKernel};

    #[test]
    fn analytical_shields_threshold_quartz_sand_275um_1g() {
        // 275 um quartz sand (rho_s = 2650) in 293 K air (rho_g = 1.205, mu = 1.81e-5) at 1 g.
        let (theta_cr, tau_cr, u_star_cr, d_star) =
            shields_threshold(1.205, 2650.0, 9.81, 2.75e-4, 1.81e-5);
        // Soulsby & Whitehouse (1997): D_* ≈ 12.57, theta_cr ≈ 0.0309, tau_cr ≈ 0.221 Pa.
        assert!((d_star - 12.573).abs() < 0.05, "d_star={d_star}");
        assert!((theta_cr - 0.0309).abs() < 5e-4, "theta_cr={theta_cr}");
        assert!((tau_cr - 0.221).abs() < 0.005, "tau_cr={tau_cr}");
        assert!((u_star_cr - (tau_cr / 1.205).sqrt()).abs() < 1e-12);
        // Orders of magnitude below coarse 4 mm parcel continuum yield (~200-300 Pa).
        assert!(tau_cr > 0.15 && tau_cr < 0.50);
    }

    #[test]
    fn zero_recession_at_and_below_shields_threshold_positive_above() {
        let rho_g = 1.205;
        let rho_s = 2650.0;
        let rho_b = 1590.0;
        let g = 9.81;
        let d_p = 2.75e-4;
        let mu = 1.81e-5;
        let (_theta_cr, tau_cr, _u_star_cr, d_star) =
            shields_threshold(rho_g, rho_s, g, d_p, mu);

        for law in [
            ShieldsErosionLaw::VanRijn1984,
            ShieldsErosionLaw::LinearExcessShear { erodibility: 0.01 },
        ] {
            // Strictly zero below and at threshold.
            assert_eq!(
                grain_scale_recession_velocity(
                    law,
                    0.0,
                    tau_cr,
                    rho_g,
                    rho_s,
                    rho_b,
                    g,
                    d_p,
                    d_star,
                    1.0
                ),
                0.0
            );
            assert_eq!(
                grain_scale_recession_velocity(
                    law,
                    0.99 * tau_cr,
                    tau_cr,
                    rho_g,
                    rho_s,
                    rho_b,
                    g,
                    d_p,
                    d_star,
                    1.0
                ),
                0.0
            );
            assert_eq!(
                grain_scale_recession_velocity(
                    law,
                    tau_cr,
                    tau_cr,
                    rho_g,
                    rho_s,
                    rho_b,
                    g,
                    d_p,
                    d_star,
                    1.0
                ),
                0.0
            );

            // Strictly positive and monotonically increasing above threshold.
            let v1 = grain_scale_recession_velocity(
                law,
                1.1 * tau_cr,
                tau_cr,
                rho_g,
                rho_s,
                rho_b,
                g,
                d_p,
                d_star,
                1.0,
            );
            let v2 = grain_scale_recession_velocity(
                law,
                2.0 * tau_cr,
                tau_cr,
                rho_g,
                rho_s,
                rho_b,
                g,
                d_p,
                d_star,
                1.0,
            );
            let v3 = grain_scale_recession_velocity(
                law,
                5.0 * tau_cr,
                tau_cr,
                rho_g,
                rho_s,
                rho_b,
                g,
                d_p,
                d_star,
                1.0,
            );
            assert!(v1 > 0.0 && v2 > v1 && v3 > v2, "v1={v1} v2={v2} v3={v3}");
        }
    }

    #[test]
    fn van_rijn_gravity_scaling_matches_analytical_exponent() {
        // At fixed tau_b >> tau_cr, Van Rijn gives v_e ~ g^(-0.9) (weakly modified by D_*(g)).
        let rho_g = 1.205;
        let rho_s = 2650.0;
        let rho_b = 1590.0;
        let d_p = 2.75e-4;
        let mu = 1.81e-5;
        let tau_b = 5.0; // >> tau_cr across Lunar..Earth

        let gs = [1.67, 3.73, 9.81];
        let vs: Vec<f64> = gs
            .iter()
            .map(|&g| {
                let (_, tau_cr, _, d_star) = shields_threshold(rho_g, rho_s, g, d_p, mu);
                grain_scale_recession_velocity(
                    ShieldsErosionLaw::VanRijn1984,
                    tau_b,
                    tau_cr,
                    rho_g,
                    rho_s,
                    rho_b,
                    g,
                    d_p,
                    d_star,
                    1.0,
                )
            })
            .collect();
        assert!(vs[0] > vs[1] && vs[1] > vs[2], "vs={vs:?}");
        let p = (vs[2] / vs[0]).ln() / (gs[2] / gs[0]).ln();
        assert!(
            p > -1.25 && p < -0.55,
            "expected Van Rijn gravity exponent in [-1.25, -0.55], got p={p:.3}"
        );
    }

    #[test]
    fn rough_wall_shear_stress_limits_and_monotonicity() {
        let rho = 1.205;
        let mu = 1.81e-5;
        let z_ref = 0.003;
        let k_s = 2.5 * 2.75e-4;

        assert_eq!(bed_shear_stress_rough_wall(rho, mu, 0.0, z_ref, k_s), 0.0);
        // Ultra-low speed -> laminar limit tau_b ≈ mu * u / z_ref.
        let u_tiny = 1e-5;
        let tau_tiny = bed_shear_stress_rough_wall(rho, mu, u_tiny, z_ref, k_s);
        let tau_lam = mu * u_tiny / z_ref;
        assert!((tau_tiny - tau_lam).abs() / tau_lam < 1e-4);

        // High speed -> turbulent rough-wall log-law limit tau_b ≈ rho * (kappa u / ln(1 + 30 z/ks))^2.
        let u_hi = 15.0;
        let tau_hi = bed_shear_stress_rough_wall(rho, mu, u_hi, z_ref, k_s);
        let u_star = VON_KARMAN_KAPPA * u_hi / (1.0 + 30.0 * z_ref / k_s).ln();
        let tau_log = rho * u_star * u_star;
        assert!((tau_hi - tau_log).abs() / tau_log < 1e-2);
    }

    #[test]
    fn slope_correction_exact_flat_repose_and_uphill_downhill() {
        let tau0 = 0.25;
        let mu_s = 0.65;
        // Flat bed: exact identity.
        assert!((slope_adjusted_shields_tau_cr(tau0, 1.0, 0.0, mu_s) - tau0).abs() < 1e-15);
        assert!((slope_adjusted_shields_tau_cr(tau0, 1.0, 1.0, mu_s) - tau0).abs() < 1e-15);
        // At angle of repose (tan alpha = mu_s), downhill threshold drops to zero.
        let alpha_rep = mu_s.atan();
        assert!(
            slope_adjusted_shields_tau_cr(tau0, alpha_rep.cos(), 1.0, mu_s).abs() < 1e-12
        );
        // Moderate slope: downhill < flat < uphill.
        let cos_20 = 20.0_f64.to_radians().cos();
        let t_down = slope_adjusted_shields_tau_cr(tau0, cos_20, 1.0, mu_s);
        let t_up = slope_adjusted_shields_tau_cr(tau0, cos_20, -1.0, mu_s);
        assert!(t_down < tau0 && t_up > tau0);
    }

    /// Build a flat 3-D bed slab (`z < 0`) under uniform tangential gas flow `u_x`
    /// to test surface selectivity, sub-threshold silence, super-threshold onset,
    /// disabled control, and exact momentum conservation.
    fn make_slab_case(u_x: f64) -> (UniformMesh, CfdState, PorosityField, IdealGas, Vec<PeriPoint>, PorosityConfig) {
        let mesh = UniformMesh::from_config(&UniformMeshConfig {
            nx: 8,
            ny: 8,
            nz: 12,
            ng: 2,
            bounds_lo: [0.0, 0.0, -0.024],
            bounds_hi: [0.032, 0.032, 0.024],
            ..Default::default()
        });
        let pcfg = PorosityConfig {
            kernel: DepositionKernel::Trilinear,
            wrap: BoundaryWrap {
                periodic: [true, true, false],
            },
            eps_min: 0.25,
        };
        let sp = 0.004;
        let v_solid = 0.60 * sp * sp * sp;
        let mut points = Vec::new();
        let mut id = 1u64;
        for iz in 0..6 {
            let z = -0.022 + (iz as f64) * sp;
            for iy in 0..8 {
                let y = 0.002 + (iy as f64) * sp;
                for ix in 0..8 {
                    let x = 0.002 + (ix as f64) * sp;
                    points.push(PeriPoint {
                        id,
                        pos: [x, y, z],
                        vel: [0.0; 3],
                        volume: v_solid,
                    });
                    id += 1;
                }
            }
        }
        let n_cells = mesh.n_cells_total();
        let mut por = PorosityField {
            eps: vec![1.0; n_cells],
            ..PorosityField::default()
        };
        let _ = deposit_solid_fraction(&mesh, &points, &mut por, pcfg);
        // Mirror periodic x/y and zero-gradient z ghost cells (matching porosity_boundary_system).
        let [nx, ny, nz] = mesh.dims();
        let ng = mesh.n_ghost();
        for iz in 0..nz {
            for iy in 0..ny {
                for g in 0..ng {
                    let c_lo = mesh.idx_raw(g, iy + ng, iz + ng);
                    let c_src_lo = mesh.idx_raw(nx + g, iy + ng, iz + ng);
                    por.eps[c_lo] = por.eps[c_src_lo];
                    let c_hi = mesh.idx_raw(nx + ng + g, iy + ng, iz + ng);
                    let c_src_hi = mesh.idx_raw(ng + g, iy + ng, iz + ng);
                    por.eps[c_hi] = por.eps[c_src_hi];
                }
            }
        }
        for iz in 0..nz {
            for ix in 0..(nx + 2 * ng) {
                for g in 0..ng {
                    let c_lo = mesh.idx_raw(ix, g, iz + ng);
                    let c_src_lo = mesh.idx_raw(ix, ny + g, iz + ng);
                    por.eps[c_lo] = por.eps[c_src_lo];
                    let c_hi = mesh.idx_raw(ix, ny + ng + g, iz + ng);
                    let c_src_hi = mesh.idx_raw(ix, ng + g, iz + ng);
                    por.eps[c_hi] = por.eps[c_src_hi];
                }
            }
        }
        for iy in 0..(ny + 2 * ng) {
            for ix in 0..(nx + 2 * ng) {
                let c_bot = mesh.idx_raw(ix, iy, ng);
                let c_top = mesh.idx_raw(ix, iy, nz + ng - 1);
                for g in 0..ng {
                    let c_lo = mesh.idx_raw(ix, iy, g);
                    por.eps[c_lo] = por.eps[c_bot];
                    let c_hi = mesh.idx_raw(ix, iy, nz + ng + g);
                    por.eps[c_hi] = por.eps[c_top];
                }
            }
        }

        let eos = IdealGas::air();
        let mut state = CfdState {
            u: vec![cfd_state::ConsVar::default(); n_cells],
            rhs: vec![cfd_state::ConsVar::default(); n_cells],
            ..CfdState::default()
        };
        let prim = PrimVar::new(1.205, u_x, 0.0, 0.0, 101_325.0, 293.0);
        let u_intr = eos.prim_to_cons(&prim);
        for c in 0..mesh.n_cells_total() {
            state.u[c] = u_intr * por.eps[c];
        }
        (mesh, state, por, eos, points, pcfg)
    }

    #[test]
    fn slab_subthreshold_silent_superthreshold_selective_and_momentum_conserving() {
        let cfg = SubgridShieldsConfig::default();

        // 1. Sub-threshold tangential flow (u_x = 1.0 m/s -> tau_b ~ 0.01 Pa << 0.22 Pa).
        {
            let (mesh, mut state, por, eos, points, pcfg) = make_slab_case(1.0);
            let mut progress = vec![0.0; points.len()];
            let mut scratch = SubgridShieldsScratch::default();
            let mut forces = Vec::new();
            let diag = evaluate_subgrid_shields_erosion(
                &mesh,
                &mut state,
                &por,
                &eos,
                &points,
                pcfg,
                &cfg,
                0.05,
                &mut progress,
                &mut scratch,
                &mut forces,
            );
            assert!(diag.n_surface > 0, "surface parcels must be detected");
            assert_eq!(diag.n_eroding, 0, "sub-threshold flow must not erode");
            assert_eq!(diag.n_detaching, 0);
            assert!(progress.iter().all(|&x| x == 0.0));
            assert!(forces.iter().all(|f| *f == [0.0; 3]));
        }

        // 2. Super-threshold tangential flow (u_x = 15.0 m/s -> tau_b ~ 1.7 Pa >> 0.22 Pa).
        {
            let (mesh, mut state, por, eos, points, pcfg) = make_slab_case(15.0);
            let mut progress = vec![0.0; points.len()];
            let mut scratch = SubgridShieldsScratch::default();
            let mut forces = Vec::new();

            // Advance enough physical time for surface layer to reach xi >= 1 and detach.
            let diag = evaluate_subgrid_shields_erosion(
                &mesh,
                &mut state,
                &por,
                &eos,
                &points,
                pcfg,
                &cfg,
                0.20,
                &mut progress,
                &mut scratch,
                &mut forces,
            );
            assert!(diag.n_surface > 0);
            assert_eq!(diag.n_eroding, diag.n_surface);
            assert_eq!(diag.n_detaching, diag.n_surface);

            // Deep interior parcels (z <= -0.014) must receive ZERO progress and ZERO force.
            for (idx, p) in points.iter().enumerate() {
                if p.pos[2] <= -0.014 {
                    assert_eq!(progress[idx], 0.0, "deep parcel {idx} should not erode");
                    assert_eq!(forces[idx], [0.0; 3], "deep parcel {idx} should have zero force");
                }
            }

            // Newton's 3rd law: exact momentum conservation between SPH force and CFD rhs sink.
            let mut rhs_mom = [0.0; 3];
            for (c, rhs) in state.rhs.iter().enumerate().take(mesh.n_cells_total()) {
                if !mesh.is_local_cell(c) {
                    continue;
                }
                let vol = mesh.cell_volume(c);
                rhs_mom[0] += vol * rhs.rho_u;
                rhs_mom[1] += vol * rhs.rho_v;
                rhs_mom[2] += vol * rhs.rho_w;
            }
            for d in 0..3 {
                let err = (rhs_mom[d] + diag.total_sph_force[d]).abs();
                let scale = diag.total_sph_force[d].abs().max(1e-12);
                assert!(
                    err / scale < 1e-13,
                    "momentum mismatch dim {d}: rhs={:.6e} sph={:.6e} err={:.3e}",
                    rhs_mom[d],
                    diag.total_sph_force[d],
                    err
                );
            }
            // Entrainment force must push in +x (flow direction) and +z (outward bed normal).
            assert!(diag.total_sph_force[0] > 0.0);
            assert!(diag.total_sph_force[2] > 0.0);
        }

        // 3. Disabled negative control: exact zero force and zero progress even at 15 m/s.
        {
            let (mesh, mut state, por, eos, points, pcfg) = make_slab_case(15.0);
            let mut progress = vec![0.0; points.len()];
            let mut scratch = SubgridShieldsScratch::default();
            let mut forces = Vec::new();
            let disabled = SubgridShieldsConfig {
                enabled: false,
                ..cfg
            };
            let diag = evaluate_subgrid_shields_erosion(
                &mesh,
                &mut state,
                &por,
                &eos,
                &points,
                pcfg,
                &disabled,
                0.20,
                &mut progress,
                &mut scratch,
                &mut forces,
            );
            assert_eq!(diag.n_surface, 0);
            assert_eq!(diag.n_detaching, 0);
            assert!(progress.iter().all(|&x| x == 0.0));
            assert!(forces.iter().all(|f| *f == [0.0; 3]));
        }
    }

    #[test]
    fn parcel_spacing_invariance_and_airborne_progress_reset() {
        // Macroscopic erosion rate dz_eroded/dt = sp * (dxi/dt) must be invariant to `sp`.
        let (mesh, mut state, por, eos, points, pcfg) = make_slab_case(12.0);
        let cfg_coarse = SubgridShieldsConfig {
            parcel_spacing: 0.004,
            ..SubgridShieldsConfig::default()
        };
        let cfg_fine = SubgridShieldsConfig {
            parcel_spacing: 0.002,
            ..SubgridShieldsConfig::default()
        };
        let mut p_coarse = vec![0.0; points.len()];
        let mut p_fine = vec![0.0; points.len()];
        let mut scratch = SubgridShieldsScratch::default();
        let mut forces = Vec::new();
        let dt = 0.005;

        evaluate_subgrid_shields_erosion(
            &mesh,
            &mut state,
            &por,
            &eos,
            &points,
            pcfg,
            &cfg_coarse,
            dt,
            &mut p_coarse,
            &mut scratch,
            &mut forces,
        );
        evaluate_subgrid_shields_erosion(
            &mesh,
            &mut state,
            &por,
            &eos,
            &points,
            pcfg,
            &cfg_fine,
            dt,
            &mut p_fine,
            &mut scratch,
            &mut forces,
        );

        let mut checked = 0usize;
        for (xc, xf) in p_coarse.iter().zip(p_fine.iter()) {
            if *xc > 0.0 {
                let dz_c = xc * cfg_coarse.parcel_spacing;
                let dz_f = xf * cfg_fine.parcel_spacing;
                assert!(
                    (dz_c - dz_f).abs() / dz_c < 1e-12,
                    "eroded thickness must be spacing-invariant: dz_c={dz_c} dz_f={dz_f}"
                );
                checked += 1;
            }
        }
        assert!(checked > 0);

        // An airborne dilute parcel (in pure gas z = +0.016, eps = 1.0) must reset progress to 0.
        let airborne = vec![PeriPoint {
            id: 9999,
            pos: [0.016, 0.016, 0.016],
            vel: [2.0, 0.0, 1.0],
            volume: 0.60 * 0.004_f64.powi(3),
        }];
        let mut p_air = vec![1.25];
        let diag = evaluate_subgrid_shields_erosion(
            &mesh,
            &mut state,
            &por,
            &eos,
            &airborne,
            pcfg,
            &cfg_coarse,
            dt,
            &mut p_air,
            &mut scratch,
            &mut forces,
        );
        assert_eq!(diag.n_surface, 0);
        assert_eq!(p_air[0], 0.0);
        assert_eq!(forces[0], [0.0; 3]);
    }

    #[test]
    fn point_implicit_sink_never_reverses_flow_and_conserves_momentum() {
        let (mesh, mut state, por, eos, points, pcfg) = make_slab_case(15.0);
        let global = GlobalUniformGrid::from_serial_mesh(&mesh);
        let cfg = SubgridShieldsConfig::default();
        let progress = vec![1.0; points.len()];
        let mut scratch = SubgridShieldsScratch::default();
        let mut forces = Vec::new();

        // Stiff timestep dt = 1e-3 s >> deceleration time (~3e-5 s):
        // point-implicit limiting must prevent gas tangential momentum reversal
        // while preserving exact Newton's 3rd law (< 1e-13).
        let dt_stiff = 1e-3;
        let diag = assemble_subgrid_shields_sink_global_with_dt(
            &mesh,
            &global,
            &mut state,
            &por,
            &eos,
            &points,
            &progress,
            pcfg,
            &cfg,
            dt_stiff,
            true,
            true,
            &mut scratch,
            &mut forces,
        );
        assert!(diag.n_detaching > 0);
        assert!(diag.total_sph_force[0] > 0.0);

        // Exact Newton's 3rd law between SPH force and CFD rhs sink.
        let mut rhs_mom = [0.0; 3];
        for c in 0..mesh.n_cells_total() {
            if !mesh.is_local_cell(c) {
                continue;
            }
            let vol = mesh.cell_volume(c);
            rhs_mom[0] += vol * state.rhs[c].rho_u;
            rhs_mom[1] += vol * state.rhs[c].rho_v;
            rhs_mom[2] += vol * state.rhs[c].rho_w;
            // Tangential (x) momentum after explicit update must remain >= 0 (no reversal).
            let rho_u_next = state.u[c].rho_u + dt_stiff * state.rhs[c].rho_u;
            assert!(
                rho_u_next >= -1e-12,
                "stiff point-implicit sink reversed x-momentum in cell {c}: {rho_u_next:.3e}"
            );
        }
        for d in 0..3 {
            let err = (rhs_mom[d] + diag.total_sph_force[d]).abs();
            let scale = diag.total_sph_force[d].abs().max(1e-12);
            assert!(
                err / scale < 1e-13,
                "RK sink Newton-3rd mismatch dim {d}: rhs={:.6e} sph={:.6e} err={:.3e}",
                rhs_mom[d],
                diag.total_sph_force[d],
                err
            );
        }

        // Steady-state exactness check: when dt -> 0, point-implicit matches explicit exactly.
        let (_, mut state_exp, _, _, _, _) = make_slab_case(15.0);
        let (_, mut state_imp, _, _, _, _) = make_slab_case(15.0);
        let mut f_exp = Vec::new();
        let mut f_imp = Vec::new();
        let d_exp = assemble_subgrid_shields_sink_global_with_dt(
            &mesh,
            &global,
            &mut state_exp,
            &por,
            &eos,
            &points,
            &progress,
            pcfg,
            &cfg,
            1e-9,
            true,
            false,
            &mut scratch,
            &mut f_exp,
        );
        let d_imp = assemble_subgrid_shields_sink_global_with_dt(
            &mesh,
            &global,
            &mut state_imp,
            &por,
            &eos,
            &points,
            &progress,
            pcfg,
            &cfg,
            1e-9,
            true,
            true,
            &mut scratch,
            &mut f_imp,
        );
        let rel_diff = (d_imp.total_sph_force[0] - d_exp.total_sph_force[0]).abs()
            / d_exp.total_sph_force[0].abs().max(1e-12);
        assert!(
            rel_diff < 1e-3,
            "small-dt point-implicit must recover explicit sink: rel_diff={rel_diff:.3e}"
        );
    }

    #[test]
    fn postflux_rk3_sink_plugin_extracts_wall_jet_momentum_and_respects_flag() {
        use cfd_boundary::{BoundaryRegistry, Periodic, SlipWall};
        use cfd_riemann::Hllc;
        use cfd_solver::{
            CfdStatePlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin,
        };
        use field_core::{BoundarySide, FieldDefaultPlugins, Vec3};

        use crate::volfrac::{
            GranularDragConfig, GranularDragLaw, GranularDragPlugin, PorosityPlugin,
            VolumeAveragedBoundaryPlugin, VolumeAveragedMusclPlugin, IntrinsicLimiter,
        };

        let run_case = |apply_reaction: bool| -> (f64, SubgridShieldsDiagnostics, Vec<[f64; 3]>) {
            let cfg_mesh = UniformMeshConfig {
                nx: 8,
                ny: 8,
                nz: 12,
                ng: 2,
                bounds_lo: [0.0, 0.0, -0.024],
                bounds_hi: [0.032, 0.032, 0.024],
                ..Default::default()
            };
            let pcfg = PorosityConfig {
                kernel: DepositionKernel::Trilinear,
                wrap: BoundaryWrap {
                    periodic: [true, true, false],
                },
                eps_min: 0.25,
            };
            let (_, _, _, _, points, _) = make_slab_case(15.0);

            let mut bcs = BoundaryRegistry::default();
            bcs.set(BoundarySide::XLo, Periodic);
            bcs.set(BoundarySide::XHi, Periodic);
            bcs.set(BoundarySide::YLo, Periodic);
            bcs.set(BoundarySide::YHi, Periodic);
            bcs.set(BoundarySide::ZLo, SlipWall);
            bcs.set(BoundarySide::ZHi, SlipWall);

            let init_gas = |_x: Vec3| {
                let eos = IdealGas::air();
                eos.prim_to_cons(&PrimVar::new(1.205, 15.0, 0.0, 0.0, 101_325.0, 293.0))
            };

            let shields_cfg = SubgridShieldsConfig {
                apply_cfd_reaction: apply_reaction,
                ..SubgridShieldsConfig::default()
            };

            let mut app = App::new();
            app.add_plugins(FieldDefaultPlugins { mesh: cfg_mesh })
                .add_plugins(CfdStatePlugin::new(init_gas))
                .add_plugins(IdealGasPlugin)
                .add_plugins(PorosityPlugin::pure_gas())
                .add_plugins(VolumeAveragedBoundaryPlugin::<UniformMesh>::new(bcs))
                .add_plugins(IntegratorPlugin::rk3())
                .add_plugins(VolumeAveragedMusclPlugin::<UniformMesh>::new(
                    Hllc,
                    IntrinsicLimiter::Minmod,
                ))
                .add_plugins(GranularDragPlugin::uniform(
                    GranularDragConfig::default(),
                    GranularDragLaw::Zero,
                ))
                .add_plugins(SubgridShieldsSinkPlugin::new(shields_cfg))
                .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
                    cfl: 0.4,
                    fixed_dt: Some(5e-6),
                    viscous: false,
                }));

            app.add_resource(pcfg);
            app.add_resource(PeriPointSet {
                points: points.clone(),
            });
            app.prepare();

            // Pre-deposit porosity and scale U_eps = eps * U_intr, and set progress = 1.0.
            {
                let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
                let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
                let mut por = reg.expect_mut::<PorosityField>("PorosityField");
                let _ = deposit_solid_fraction(&mesh, &points, &mut por, pcfg);
                let mut state = reg.expect_mut::<CfdState>("CfdState");
                for c in 0..mesh.n_cells_total() {
                    state.u[c] = state.u[c] * por.eps[c];
                }
            }
            {
                let sink_cell = app
                    .get_mut_resource(TypeId::of::<SubgridShieldsSinkField>())
                    .unwrap();
                let mut sb = sink_cell.borrow_mut();
                let sink = sb.downcast_mut::<SubgridShieldsSinkField>().unwrap();
                sink.progress = vec![1.0; points.len()];
            }

            // Advance 5 full TVD-RK3 steps (15 RK stages).
            for _ in 0..5 {
                app.run();
            }

            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.expect::<CfdState>("CfdState");
            let mut total_px = 0.0;
            for (c, u) in state.u.iter().enumerate().take(mesh.n_cells_total()) {
                if mesh.is_local_cell(c) {
                    total_px += mesh.cell_volume(c) * u.rho_u;
                }
            }
            let sink = app.get_resource_ref::<SubgridShieldsSinkField>().unwrap();
            (total_px, sink.last_diag, sink.step_forces.clone())
        };

        let (px_off, diag_off, forces_off) = run_case(false);
        let (px_on, diag_on, forces_on) = run_case(true);

        assert_eq!(diag_off.n_detaching, 0);
        assert!(forces_off.iter().all(|f| *f == [0.0; 3]));
        assert!(diag_on.n_detaching > 0);
        assert!(
            px_on < px_off,
            "two-way PostFlux sink must extract x-momentum from gas: px_on={px_on:.6e} px_off={px_off:.6e}"
        );
        let step_fx: f64 = forces_on.iter().map(|f| f[0]).sum();
        assert!(step_fx > 0.0, "stage-weighted step_forces must be positive");
        for d in 0..3 {
            let err = (diag_on.total_cfd_sink[d] + diag_on.total_sph_force[d]).abs();
            let scale = diag_on.total_sph_force[d].abs().max(1e-12);
            assert!(err / scale < 1e-13, "Newton 3rd law mismatch dim {d}: err={err:.3e}");
        }
    }

    #[test]
    fn partial_porosity_erosion_continuous_saltation_without_incubation_lag() {
        let (mesh, mut state, por, eos, points, pcfg) = make_slab_case(15.0);
        let cfg_discrete = SubgridShieldsConfig {
            partial_porosity_erosion: false,
            apply_cfd_reaction: true,
            ..SubgridShieldsConfig::default()
        };
        let cfg_partial = SubgridShieldsConfig {
            partial_porosity_erosion: true,
            apply_cfd_reaction: true,
            ..SubgridShieldsConfig::default()
        };

        // At xi = 0.25 (below 1.0): discrete mode has zero force (incubation lag),
        // while partial_porosity_erosion delivers continuous saltation momentum exchange
        // with exact Newton 3rd law reaction and gentler magnitude than full detachment.
        let mut scratch = SubgridShieldsScratch::default();
        let mut prog_d = vec![0.25; points.len()];
        let mut forces_d = Vec::new();
        let diag_d = evaluate_subgrid_shields_erosion(
            &mesh,
            &mut state,
            &por,
            &eos,
            &points,
            pcfg,
            &cfg_discrete,
            1e-3,
            &mut prog_d,
            &mut scratch,
            &mut forces_d,
        );
        assert_eq!(diag_d.n_detaching, 0);
        assert!(forces_d.iter().all(|f| *f == [0.0; 3]));

        let (mesh_p, mut state_p, por_p, eos_p, points_p, pcfg_p) = make_slab_case(15.0);
        let mut prog_p = vec![0.25; points_p.len()];
        let mut forces_p = Vec::new();
        let diag_p = evaluate_subgrid_shields_erosion(
            &mesh_p,
            &mut state_p,
            &por_p,
            &eos_p,
            &points_p,
            pcfg_p,
            &cfg_partial,
            1e-3,
            &mut prog_p,
            &mut scratch,
            &mut forces_p,
        );
        assert!(diag_p.n_eroding > 0);
        assert_eq!(diag_p.n_detaching, 0);
        let fx_partial: f64 = forces_p.iter().map(|f| f[0]).sum();
        assert!(
            fx_partial > 0.0,
            "partial_porosity_erosion must exert continuous saltation force for 0 < xi < 1"
        );
        for d in 0..3 {
            let err = (diag_p.total_cfd_sink[d] + diag_p.total_sph_force[d]).abs();
            let scale = diag_p.total_sph_force[d].abs().max(1e-12);
            assert!(
                err / scale < 1e-13,
                "Newton 3rd law mismatch dim {d} in partial erosion: err={err:.3e}"
            );
        }

        // Compare against full detachment at xi = 1.0: partial saltation force must be strictly gentler.
        let (mesh_f, mut state_full, por_f, eos_f, points_f, pcfg_f) = make_slab_case(15.0);
        let mut prog_full = vec![1.0; points_f.len()];
        let mut forces_full = Vec::new();
        let _diag_full = evaluate_subgrid_shields_erosion(
            &mesh_f,
            &mut state_full,
            &por_f,
            &eos_f,
            &points_f,
            pcfg_f,
            &cfg_partial,
            1e-3,
            &mut prog_full,
            &mut scratch,
            &mut forces_full,
        );
        let fx_full: f64 = forces_full.iter().map(|f| f[0]).sum();
        assert!(
            fx_partial < fx_full,
            "partial saltation force ({fx_partial:.4e}) must be gentler than full detachment ({fx_full:.4e})"
        );

        // Zero-flow negative control: exact zero force and zero progress.
        let (mesh0, mut state0, por0, eos0, points0, pcfg0) = make_slab_case(0.0);
        let mut prog0 = vec![0.0; points0.len()];
        let mut forces0 = Vec::new();
        let diag0 = evaluate_subgrid_shields_erosion(
            &mesh0,
            &mut state0,
            &por0,
            &eos0,
            &points0,
            pcfg0,
            &cfg_partial,
            1e-3,
            &mut prog0,
            &mut scratch,
            &mut forces0,
        );
        assert_eq!(diag0.n_eroding, 0);
        assert!(forces0.iter().all(|f| *f == [0.0; 3]));
        assert!(prog0.iter().all(|&x| x == 0.0));
    }

    #[test]
    fn rk_sink_global_partial_porosity_erosion_active_below_unit_progress() {
        // Verify `assemble_subgrid_shields_sink_global_with_dt` does NOT early-return
        // zero when `partial_porosity_erosion: true` and all parcels have `xi < 1.0`,
        // preserving exact two-way Newton's 3rd law (`-F_salt` on CFD, `+F_salt` on SPH).
        let (mesh, mut state_d, por, eos, points, pcfg) = make_slab_case(15.0);
        let global = GlobalUniformGrid::from_serial_mesh(&mesh);
        let cfg_discrete = SubgridShieldsConfig {
            partial_porosity_erosion: false,
            apply_cfd_reaction: true,
            ..SubgridShieldsConfig::default()
        };
        let cfg_partial = SubgridShieldsConfig {
            partial_porosity_erosion: true,
            apply_cfd_reaction: true,
            ..SubgridShieldsConfig::default()
        };

        let progress_sub = vec![0.25; points.len()];
        let mut scratch = SubgridShieldsScratch::default();
        let mut forces_d = Vec::new();
        let diag_d = assemble_subgrid_shields_sink_global_with_dt(
            &mesh,
            &global,
            &mut state_d,
            &por,
            &eos,
            &points,
            &progress_sub,
            pcfg,
            &cfg_discrete,
            5e-6,
            true,
            true,
            &mut scratch,
            &mut forces_d,
        );
        assert_eq!(diag_d.n_eroding, 0);
        assert_eq!(diag_d.n_detaching, 0);
        assert!(forces_d.iter().all(|f| *f == [0.0; 3]));

        // Both xi = 0.0 and xi = 0.25 must produce active continuous -F_salt reaction
        // when `partial_porosity_erosion: true`.
        for xi_init in [0.0_f64, 0.25_f64] {
            let (mesh_p, mut state_p, por_p, eos_p, points_p, pcfg_p) = make_slab_case(15.0);
            let global_p = GlobalUniformGrid::from_serial_mesh(&mesh_p);
            let progress_p = vec![xi_init; points_p.len()];
            let mut forces_p = Vec::new();
            let diag_p = assemble_subgrid_shields_sink_global_with_dt(
                &mesh_p,
                &global_p,
                &mut state_p,
                &por_p,
                &eos_p,
                &points_p,
                &progress_p,
                pcfg_p,
                &cfg_partial,
                5e-6,
                true,
                true,
                &mut scratch,
                &mut forces_p,
            );
            assert!(
                diag_p.n_eroding > 0,
                "xi={xi_init}: partial_porosity_erosion RK sink must erode below xi=1"
            );
            assert_eq!(
                diag_p.n_detaching, 0,
                "xi={xi_init}: no parcel should be detaching below xi=1"
            );
            assert!(
                diag_p.total_sph_force[0] > 0.0,
                "xi={xi_init}: continuous F_salt must be positive in +x"
            );
            assert!(
                diag_p.total_cfd_sink[0] < 0.0,
                "xi={xi_init}: continuous CFD reaction -F_salt must be negative in x"
            );

            let mut rhs_mom = [0.0; 3];
            for (c, rhs) in state_p
                .rhs
                .iter()
                .enumerate()
                .take(mesh_p.n_cells_total())
            {
                if !mesh_p.is_local_cell(c) {
                    continue;
                }
                let vol = mesh_p.cell_volume(c);
                rhs_mom[0] += vol * rhs.rho_u;
                rhs_mom[1] += vol * rhs.rho_v;
                rhs_mom[2] += vol * rhs.rho_w;
            }
            for d in 0..3 {
                let err = (rhs_mom[d] + diag_p.total_sph_force[d]).abs();
                let scale = diag_p.total_sph_force[d].abs().max(1e-12);
                assert!(
                    err / scale < 1e-13,
                    "xi={xi_init} dim {d}: RK sink Newton-3rd mismatch rhs={:.6e} sph={:.6e} err={:.3e}",
                    rhs_mom[d],
                    diag_p.total_sph_force[d],
                    err
                );
            }
        }
    }

    #[test]
    fn decouple_pinned_detach_sink_frees_lower_layer_and_preserves_newton3_and_zero_alloc() {
        // Construct a 3-D bed slab where the top layer (iz = 5, z = -0.002) is
        // already fully eroded (`xi = 1.0`, intact porosity volume = 0) and pinned
        // (`|v| = 0`), exposing the un-eroded second layer (iz = 4, z = -0.006, `xi = 0.25`).
        let (mesh, _, _, eos, points, pcfg) = make_slab_case(15.0);
        let global = GlobalUniformGrid::from_serial_mesh(&mesh);

        let progress_mixed: Vec<f64> = points
            .iter()
            .map(|p| {
                if p.pos[2] > -0.004 {
                    1.0
                } else if p.pos[2] > -0.008 {
                    0.25
                } else {
                    0.0
                }
            })
            .collect();

        // Deposit partial-erosion porosity (top layer contributes 0 intact volume).
        let scaled_pts: Vec<PeriPoint> = points
            .iter()
            .zip(progress_mixed.iter())
            .map(|(p, &xi)| PeriPoint {
                volume: p.volume * (1.0 - xi).clamp(0.0, 1.0),
                ..*p
            })
            .collect();
        let n_cells = mesh.n_cells_total();
        let mut por = PorosityField {
            eps: vec![1.0; n_cells],
            ..PorosityField::default()
        };
        let _ = deposit_solid_fraction(&mesh, &scaled_pts, &mut por, pcfg);
        let [nx, ny, nz] = mesh.dims();
        let ng = mesh.n_ghost();
        for iz in 0..nz {
            for iy in 0..ny {
                for g in 0..ng {
                    let c_lo = mesh.idx_raw(g, iy + ng, iz + ng);
                    let c_src_lo = mesh.idx_raw(nx + g, iy + ng, iz + ng);
                    por.eps[c_lo] = por.eps[c_src_lo];
                    let c_hi = mesh.idx_raw(nx + ng + g, iy + ng, iz + ng);
                    let c_src_hi = mesh.idx_raw(ng + g, iy + ng, iz + ng);
                    por.eps[c_hi] = por.eps[c_src_hi];
                }
            }
        }
        for iz in 0..nz {
            for ix in 0..(nx + 2 * ng) {
                for g in 0..ng {
                    let c_lo = mesh.idx_raw(ix, g, iz + ng);
                    let c_src_lo = mesh.idx_raw(ix, ny + g, iz + ng);
                    por.eps[c_lo] = por.eps[c_src_lo];
                    let c_hi = mesh.idx_raw(ix, ny + ng + g, iz + ng);
                    let c_src_hi = mesh.idx_raw(ix, ng + g, iz + ng);
                    por.eps[c_hi] = por.eps[c_src_hi];
                }
            }
        }
        for iy in 0..(ny + 2 * ng) {
            for ix in 0..(nx + 2 * ng) {
                let c_bot = mesh.idx_raw(ix, iy, ng);
                let c_top = mesh.idx_raw(ix, iy, nz + ng - 1);
                for g in 0..ng {
                    let c_lo = mesh.idx_raw(ix, iy, g);
                    por.eps[c_lo] = por.eps[c_bot];
                    let c_hi = mesh.idx_raw(ix, iy, nz + ng + g);
                    por.eps[c_hi] = por.eps[c_top];
                }
            }
        }

        let make_state = || {
            let mut st = CfdState {
                u: vec![cfd_state::ConsVar::default(); n_cells],
                rhs: vec![cfd_state::ConsVar::default(); n_cells],
                ..CfdState::default()
            };
            let u_intr = eos.prim_to_cons(&PrimVar::new(1.205, 15.0, 0.0, 0.0, 101_325.0, 293.0));
            for c in 0..n_cells {
                st.u[c] = u_intr * por.eps[c];
            }
            st
        };

        let cfg_coupled = SubgridShieldsConfig {
            partial_porosity_erosion: true,
            decouple_pinned_detach_sink: false,
            apply_cfd_reaction: true,
            ..SubgridShieldsConfig::default()
        };
        let cfg_decoupled = SubgridShieldsConfig {
            partial_porosity_erosion: true,
            decouple_pinned_detach_sink: true,
            apply_cfd_reaction: true,
            ..SubgridShieldsConfig::default()
        };

        let mut scratch = SubgridShieldsScratch::default();
        let mut state_c = make_state();
        let mut forces_c = Vec::new();
        let diag_c = assemble_subgrid_shields_sink_global_with_dt(
            &mesh,
            &global,
            &mut state_c,
            &por,
            &eos,
            &points,
            &progress_mixed,
            pcfg,
            &cfg_coupled,
            5e-6,
            true,
            true,
            &mut scratch,
            &mut forces_c,
        );

        let mut state_d = make_state();
        let mut forces_d = Vec::new();
        let diag_d = assemble_subgrid_shields_sink_global_with_dt(
            &mesh,
            &global,
            &mut state_d,
            &por,
            &eos,
            &points,
            &progress_mixed,
            pcfg,
            &cfg_decoupled,
            5e-6,
            true,
            true,
            &mut scratch,
            &mut forces_d,
        );

        // 1. Coupled mode has pinned top-layer detaching sink; decoupled mode eliminates it.
        assert!(diag_c.n_detaching > 0);
        assert_eq!(diag_d.n_detaching, 0);
        assert!(
            diag_d.n_eroding > 0,
            "newly exposed second layer must erode under decoupled sink"
        );
        assert!(
            diag_d.total_cfd_sink[0].abs() < 0.50 * diag_c.total_cfd_sink[0].abs(),
            "decoupling pinned -F_detach must strongly reduce spurious wall-jet sink: decoupled={:.4e} coupled={:.4e}",
            diag_d.total_cfd_sink[0],
            diag_c.total_cfd_sink[0]
        );

        // 2. Every pinned top-layer parcel (xi >= 1) receives exact zero force;
        //    exposed second-layer parcels (xi = 0.25) receive positive +x F_salt.
        let mut second_layer_active = 0usize;
        for (idx, p) in points.iter().enumerate() {
            if p.pos[2] > -0.004 {
                assert_eq!(
                    forces_d[idx], [0.0; 3],
                    "pinned top-layer parcel {idx} must have exact zero decoupled force"
                );
            } else if p.pos[2] > -0.008 && forces_d[idx][0] > 0.0 {
                second_layer_active += 1;
            }
        }
        assert!(
            second_layer_active > 0,
            "un-eroded second layer must receive active continuous saltation force"
        );

        // 3. Exact Newton's 3rd law (< 1e-13) on the decoupled RK sink.
        let mut rhs_mom = [0.0; 3];
        for (c, rhs) in state_d.rhs.iter().enumerate().take(n_cells) {
            if !mesh.is_local_cell(c) {
                continue;
            }
            let vol = mesh.cell_volume(c);
            rhs_mom[0] += vol * rhs.rho_u;
            rhs_mom[1] += vol * rhs.rho_v;
            rhs_mom[2] += vol * rhs.rho_w;
        }
        for d in 0..3 {
            let err = (rhs_mom[d] + diag_d.total_sph_force[d]).abs();
            let scale = diag_d.total_sph_force[d].abs().max(1e-12);
            assert!(
                err / scale < 1e-13,
                "decoupled RK sink Newton-3rd mismatch dim {d}: err={err:.3e}"
            );
        }

        // 4. Progress update: pinned top-layer parcels stay at xi = 1.0 (no reset/oscillation),
        //    while exposed second-layer parcels advance progress, with zero scratch reallocations.
        let cap_grad = scratch.grad_eps.capacity();
        let cap_sink = scratch.sink_rhs_buf.capacity();
        let mut state_eval = make_state();
        let mut prog_eval = progress_mixed.clone();
        let mut forces_eval = Vec::with_capacity(points.len());
        let diag_eval = evaluate_subgrid_shields_erosion(
            &mesh,
            &mut state_eval,
            &por,
            &eos,
            &points,
            pcfg,
            &cfg_decoupled,
            0.005,
            &mut prog_eval,
            &mut scratch,
            &mut forces_eval,
        );
        assert_eq!(diag_eval.n_detaching, 0);
        assert!(diag_eval.n_eroding > 0);
        assert_eq!(scratch.grad_eps.capacity(), cap_grad);
        assert_eq!(scratch.sink_rhs_buf.capacity(), cap_sink);
        for (idx, p) in points.iter().enumerate() {
            if p.pos[2] > -0.004 {
                assert_eq!(
                    prog_eval[idx], 1.0,
                    "pinned top-layer parcel must keep xi=1.0 without stationary oscillation"
                );
                assert_eq!(forces_eval[idx], [0.0; 3]);
            } else if p.pos[2] > -0.008 {
                assert!(
                    prog_eval[idx] > 0.25,
                    "exposed second-layer parcel must advance erosion progress"
                );
            }
        }
    }
}
