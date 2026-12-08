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
use cfd_state::CfdState;
use field_core::{FieldRegistry, FvMesh, StructuredMesh, UniformMesh};
use grass_app::prelude::*;
use grass_multi::SubApps;
use sph_core::prelude::*;

use crate::reference::shields_threshold;

use super::{
    axis_stencil, GlobalUniformGrid, PeriPoint, PeriPointSet, PorosityConfig, PorosityField,
    SphVolFracForceData, SphVolFracForces,
};

/// Von Kármán constant `κ` for the rough-wall turbulent log-law.
pub const VON_KARMAN_KAPPA: f64 = 0.41;

/// Grain-scale surface erosion rate law mapping excess Shields shear stress
/// `(τ_b - τ_cr)_+` to macroscopic bed recession velocity `v_e` \[m/s\].
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ShieldsErosionLaw {
    /// Van Rijn (1984) grain pick-up function (*J. Hydraul. Eng.* 110(10):1431–1456):
    ///
    /// ```text
    ///   E   = 0.00033 * ρ_s * sqrt((s - 1) g d_p) * D_*^0.3 * ((τ_b - τ_cr) / τ_cr)^1.5
    ///   v_e = E / ρ_b
    /// ```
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

impl Default for ShieldsErosionLaw {
    fn default() -> Self {
        Self::VanRijn1984
    }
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
        }
    }
}

/// Reusable scratch buffers for allocation-free evaluation of
/// [`evaluate_subgrid_shields_erosion`].
#[derive(Clone, Debug, Default)]
pub struct SubgridShieldsScratch {
    /// Cell-centered porosity gradient `∇ε` \[1/m\].
    pub grad_eps: Vec<[f64; 3]>,
    /// Reusable per-free-particle erosion progress staging buffer.
    pub progress_buf: Vec<f64>,
    /// Reusable per-free-particle erosion force staging buffer.
    pub force_buf: Vec<[f64; 3]>,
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

        // Airborne dilute parcels reset erosion progress so re-deposited parcels start intact.
        if eps > cfg.eps_surf_max {
            if idx < progress.len() {
                progress[idx] = 0.0;
            }
            continue;
        }

        // Deep interior bed parcels are shielded from surface shear.
        if eps < cfg.eps_bed_min {
            continue;
        }

        let ge_mag =
            (grad_eps[0] * grad_eps[0] + grad_eps[1] * grad_eps[1] + grad_eps[2] * grad_eps[2])
                .sqrt();
        if ge_mag < grad_eps_min {
            continue;
        }

        let n_hat = [
            grad_eps[0] / ge_mag,
            grad_eps[1] / ge_mag,
            grad_eps[2] / ge_mag,
        ];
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

        if xi < 1.0 || u_t_mag <= 1e-12 {
            continue;
        }

        diag.n_detaching += 1;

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
        let f_mag = cfg.lift_weight_factor * w_p + m_p * dv_needed / cfg.detach_time_s.max(1e-6);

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

    // 2. Evaluate sub-grid Shields closure against the CFD sub-App state.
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

    let mut state = reg.expect_mut::<CfdState>("CfdState");
    let por = reg.expect::<PorosityField>("PorosityField");

    let mut progress_local = std::mem::take(&mut scratch.progress_buf);
    let mut forces_local = std::mem::take(&mut scratch.force_buf);
    let diag = evaluate_subgrid_shields_erosion(
        mesh,
        &mut state,
        &por,
        eos.0.as_ref(),
        &pts.points,
        pcfg,
        cfg,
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
    if let Some(mut fcol) = sph_reg.get_mut::<SphVolFracForceData>() {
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
            for c in 0..mesh.n_cells_total() {
                if !mesh.is_local_cell(c) {
                    continue;
                }
                let vol = mesh.cell_volume(c);
                rhs_mom[0] += vol * state.rhs[c].rho_u;
                rhs_mom[1] += vol * state.rhs[c].rho_v;
                rhs_mom[2] += vol * state.rhs[c].rho_w;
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
}
