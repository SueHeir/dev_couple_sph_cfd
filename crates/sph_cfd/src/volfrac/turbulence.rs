//! Volume-averaged viscous and RANS turbulence systems for porous-overlap
//! compressible CFD (`sph_cfd::volfrac`).
//!
//! Provides three reusable, application-neutral GRASS systems and a convenience
//! [`VolumeAveragedTurbulencePlugin`]:
//!
//! 1. [`volume_averaged_turb_viscous_system`] (`Flux`):
//!    Assembles the volume-averaged laminar/turbulent viscous flux divergence
//!    `∇·(f_ε τ_eff)` and `∇·(f_ε (τ_eff · u - q_eff))` using arithmetic-mean
//!    face porosity `f_ε = 0.5 * (ε_lo + ε_hi)`. When [`EddyViscosity`] is
//!    registered (e.g., by [`cfd_turbulence::SstPlugin`]), uses
//!    `μ_eff = μ_lam + μ_t` and `κ_eff = c_p (μ_lam / Pr + μ_t / Pr_t)`.
//!    Uses [`cfd_solver::ViscousScratch`] SoA buffers for **zero heap
//!    allocations** in hot loops after warmup.
//! 2. [`volume_averaged_turb_cfl_clamp_system`] (`PreFlux`):
//!    Enforces laminar pore-scale flow inside dense porous regions
//!    (`ε < bed_eps_threshold`, where `Re_pore ~ O(1)`) by zeroing macroscopic
//!    `μ_t` and `k` on every RK stage, and clamps `SolverState::dt` on
//!    `RkStage::First` to `diffusive_cfl / λ_diff_max` so explicit RK schemes
//!    remain stable when `μ_t >> μ_lam`.
//! 3. [`porous_bed_sst_damping_system`] (`PostUpdate`):
//!    Damps [`cfd_turbulence::SstState`] `(ρk, ρω)` back to laminarized ambient
//!    values `(ε ρ k_amb, ε ρ ω_amb)` inside dense porous regions
//!    (`ε < bed_eps_threshold`) after `sst_update_system`.
//!
//! ## GPU-Ready SoA Design
//!
//! All three hot loops operate on flat contiguous Structure-of-Arrays (SoA)
//! cell buffers (`CfdState`, `PorosityField`, `EddyViscosity`, `SstState`,
//! `ViscousScratch`), perform zero per-step heap allocations once warmed up,
//! write disjoint cells per iteration, and require no `f64` atomics.

use std::marker::PhantomData;

use cfd_eos::{thermal_conductivity_cp, Eos, IdealGas, Prandtl, TransportModel, Viscosity};
use cfd_solver::{
    diffusive_lambda_turbulent, viscous_face_flux, RkStage, SolverState, ViscousScratch,
};
use cfd_state::{CfdState, ConsVar, EddyViscosity, TurbulentPrandtl};
use cfd_turbulence::SstState;
use field_core::{FieldRegistry, MeshScheduleSet, StructuredMesh};
use grass_app::prelude::*;
#[cfg(feature = "mpi-routing")]
use grass_mpi::CommResource;
use grass_scheduler::{Res, ResMut};

use super::PorosityField;

/// Default porosity threshold below which a cell is treated as inside the dense
/// porous bed (`ε < 0.90`, laminar pore-scale regime `Re_pore ~ O(1)`).
pub const DEFAULT_BED_EPS_THRESHOLD: f64 = 0.90;

/// Default conservative diffusive CFL number (`dt_diff = 0.35 / λ_diff_max`).
pub const DEFAULT_DIFFUSIVE_CFL: f64 = 0.35;

/// Default ambient turbulent kinetic energy `k_amb` \[m²/s²\] inside dense
/// porous-bed cells.
pub const DEFAULT_POROUS_K_AMB: f64 = 1.0e-4;

/// Default ambient specific dissipation rate `ω_amb` \[1/s\] inside dense
/// porous-bed cells.
pub const DEFAULT_POROUS_OMEGA_AMB: f64 = 100.0;

/// Configuration resource for volume-averaged viscous/turbulent flux,
/// diffusive CFL clamping, and porous-bed SST turbulence damping.
#[derive(Clone, Copy, Debug)]
pub struct VolumeAveragedTurbulenceConfig {
    /// Porosity threshold below which a cell is treated as inside a dense
    /// porous bed (`ε < bed_eps_threshold`):
    /// - [`volume_averaged_turb_cfl_clamp_system`] zeroes macroscopic `μ_t`
    ///   and `k` in [`EddyViscosity`] on every RK stage;
    /// - [`porous_bed_sst_damping_system`] clamps [`SstState`] `(ρk, ρω)` to
    ///   `(ε ρ k_amb, ε ρ ω_amb)` after `sst_update_system`.
    ///
    /// Set to `0.0` (or negative) to disable porous-bed turbulence damping.
    pub bed_eps_threshold: f64,
    /// Conservative diffusive CFL cap for explicit RK integration:
    /// `dt_diff = diffusive_cfl / λ_diff_max`.
    pub diffusive_cfl: f64,
    /// Ambient / laminarized turbulent kinetic energy `k_amb` \[m²/s²\]
    /// enforced inside dense porous cells (`ε < bed_eps_threshold`).
    pub k_amb: f64,
    /// Ambient specific dissipation rate `ω_amb` \[1/s\] enforced inside dense
    /// porous cells (`ε < bed_eps_threshold`).
    pub omega_amb: f64,
}

impl Default for VolumeAveragedTurbulenceConfig {
    fn default() -> Self {
        Self {
            bed_eps_threshold: DEFAULT_BED_EPS_THRESHOLD,
            diffusive_cfl: DEFAULT_DIFFUSIVE_CFL,
            k_amb: DEFAULT_POROUS_K_AMB,
            omega_amb: DEFAULT_POROUS_OMEGA_AMB,
        }
    }
}

impl VolumeAveragedTurbulenceConfig {
    /// Override the dense porous-bed porosity threshold `bed_eps_threshold`.
    #[inline]
    pub const fn with_bed_eps_threshold(mut self, eps: f64) -> Self {
        self.bed_eps_threshold = eps;
        self
    }

    /// Override the diffusive CFL number `diffusive_cfl`.
    #[inline]
    pub const fn with_diffusive_cfl(mut self, cfl: f64) -> Self {
        self.diffusive_cfl = cfl;
        self
    }

    /// Override the laminarized ambient `(k_amb, omega_amb)` values enforced
    /// inside dense porous-bed cells.
    #[inline]
    pub const fn with_ambient(mut self, k_amb: f64, omega_amb: f64) -> Self {
        self.k_amb = k_amb;
        self.omega_amb = omega_amb;
        self
    }
}

/// Allocation-free SoA assembly of the volume-averaged laminar/turbulent
/// viscous RHS contribution (`∇·(f_ε τ_eff)` and `∇·(f_ε (τ_eff · u - q_eff))`)
/// with arithmetic-mean face porosity `f_ε = 0.5 * (ε_lo + ε_hi)`.
///
/// Reuses `scratch` across calls so subsequent invocations perform **zero heap
/// allocations**. Produces bit-identical results to the AoS
/// `cfd_solver::viscous_cell_states_pr` / `viscous_cell_states_pr_turb` path on
/// all physical states (`rho > 0`).
#[allow(clippy::too_many_arguments)]
pub fn assemble_volume_averaged_viscous_soa<M: StructuredMesh>(
    mesh: &M,
    state: &mut CfdState,
    por: &PorosityField,
    eddy: Option<&EddyViscosity>,
    gas: &IdealGas,
    model: TransportModel,
    pr_t: TurbulentPrandtl,
    scratch: &mut ViscousScratch,
) {
    scratch.populate(mesh, &state.u, None, gas, model);
    if let Some(ev) = eddy {
        let cp = gas.cp_const();
        let pr_t_wrap = Prandtl(pr_t.0);
        let n = state.u.len();
        for c in 0..n {
            let mu_t = ev.mu_t[c];
            scratch.mu[c] += mu_t;
            scratch.kappa[c] += thermal_conductivity_cp(mu_t, cp, pr_t_wrap);
        }
    }

    let [ni, nj, nk] = mesh.dims();
    let ng = mesh.n_ghost();

    for k in 0..nk {
        for j in 0..nj {
            for i in 0..ni {
                let interior = [i, j, k];
                let raw = [i + ng, j + ng, k + ng];
                let c = mesh.idx_raw(raw[0], raw[1], raw[2]);
                let sc = scratch.cell_state(c);
                let eps_c = por.eps[c];
                let mut d = ConsVar::ZERO;

                for axis in 0..3 {
                    let mut lo_raw = raw;
                    let mut hi_raw = raw;
                    lo_raw[axis] -= 1;
                    hi_raw[axis] += 1;
                    let c_lo = mesh.idx_raw(lo_raw[0], lo_raw[1], lo_raw[2]);
                    let c_hi = mesh.idx_raw(hi_raw[0], hi_raw[1], hi_raw[2]);

                    let s_lo = scratch.cell_state(c_lo);
                    let s_hi = scratch.cell_state(c_hi);
                    let r = raw[axis];
                    let h_lo = scratch.coord[axis][r] - scratch.coord[axis][r - 1];
                    let h_hi = scratch.coord[axis][r + 1] - scratch.coord[axis][r];
                    let f_lo = viscous_face_flux(axis, &s_lo, &sc, h_lo);
                    let f_hi = viscous_face_flux(axis, &sc, &s_hi, h_hi);

                    let ef_lo = 0.5 * (por.eps[c_lo] + eps_c);
                    let ef_hi = 0.5 * (eps_c + por.eps[c_hi]);

                    let inv_w = 1.0 / mesh.spacing(axis, interior[axis]);
                    d.rho_u += (ef_hi * f_hi.stress[0] - ef_lo * f_lo.stress[0]) * inv_w;
                    d.rho_v += (ef_hi * f_hi.stress[1] - ef_lo * f_lo.stress[1]) * inv_w;
                    d.rho_w += (ef_hi * f_hi.stress[2] - ef_lo * f_lo.stress[2]) * inv_w;
                    d.rho_e += (ef_hi * f_hi.energy - ef_lo * f_lo.energy) * inv_w;
                }
                state.rhs[c] += d;
            }
        }
    }
}

/// `Flux` system: volume-averaged turbulent/laminar viscous flux operator
/// (`∇·(f_ε τ_eff)` and `∇·(f_ε (τ_eff · u - q_eff))`) with arithmetic-mean
/// face porosity `f_ε = 0.5 * (ε_lo + ε_hi)`.
///
/// When [`EddyViscosity`] is registered (e.g., by [`cfd_turbulence::SstPlugin`]),
/// uses `μ_eff = μ_lam + μ_t` and `κ_eff = c_p (μ_lam / Pr + μ_t / Pr_t)`.
/// Uses [`ViscousScratch`] when registered as a GRASS resource for
/// allocation-free execution after the first substep.
#[allow(clippy::too_many_arguments)]
pub fn volume_averaged_turb_viscous_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    gas: Res<IdealGas>,
    visc: Res<Viscosity>,
    prandtl: Option<Res<Prandtl>>,
    pr_t: Option<Res<TurbulentPrandtl>>,
    scratch: Option<ResMut<ViscousScratch>>,
) {
    let por = reg.expect::<PorosityField>("PorosityField not registered");
    let eddy = reg.get::<EddyViscosity>();
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    let pr = prandtl.as_deref().copied().unwrap_or(Prandtl::AIR);
    let pr_t_val = pr_t.as_deref().copied().unwrap_or(TurbulentPrandtl::AIR);
    let model = TransportModel::from_resources(*visc, pr);

    match scratch {
        Some(mut sc) => assemble_volume_averaged_viscous_soa(
            &*mesh,
            &mut state,
            &por,
            eddy.as_deref(),
            &gas,
            model,
            pr_t_val,
            &mut sc,
        ),
        None => {
            let mut local_scratch = ViscousScratch::default();
            assemble_volume_averaged_viscous_soa(
                &*mesh,
                &mut state,
                &por,
                eddy.as_deref(),
                &gas,
                model,
                pr_t_val,
                &mut local_scratch,
            );
        }
    }
}

/// Zero macroscopic turbulent eddy viscosity `μ_t` and kinetic energy `k` in
/// every cell whose porosity satisfies `ε < bed_eps_threshold`.
///
/// Allocation-free SoA pass with disjoint per-cell writes.
#[inline]
pub fn clamp_porous_bed_eddy_viscosity(
    por: &PorosityField,
    eddy: &mut EddyViscosity,
    bed_eps_threshold: f64,
) {
    if bed_eps_threshold <= 0.0 {
        return;
    }
    let n = por.eps.len().min(eddy.mu_t.len()).min(eddy.k.len());
    for c in 0..n {
        if por.eps[c] < bed_eps_threshold {
            eddy.mu_t[c] = 0.0;
            eddy.k[c] = 0.0;
        }
    }
}

/// Compute the maximum diffusive spectral radius `λ_diff_max` \[1/s\] across
/// all owned interior cells for volume-averaged conserved state `U_ε = ε U_intr`.
///
/// Allocation-free SoA reduction with no atomics.
#[allow(clippy::too_many_arguments)]
pub fn max_volume_averaged_diffusive_lambda<M: StructuredMesh>(
    mesh: &M,
    state: &CfdState,
    por: &PorosityField,
    eddy: Option<&EddyViscosity>,
    gas: &IdealGas,
    visc: Viscosity,
    pr: Prandtl,
    pr_t: TurbulentPrandtl,
) -> f64 {
    let [ni, nj, nk] = mesh.dims();
    let ng = mesh.n_ghost();

    let mut lam_diff_max = 0.0f64;
    for k in 0..nk {
        let hz = mesh.spacing(2, k);
        for j in 0..nj {
            let hy = mesh.spacing(1, j);
            for i in 0..ni {
                let hx = mesh.spacing(0, i);
                let raw = [i + ng, j + ng, k + ng];
                let c = mesh.idx_raw(raw[0], raw[1], raw[2]);
                let eps_c = por.eps[c].max(1e-6);
                let u_intr = state.u[c] * (1.0 / eps_c);
                let p = gas.cons_to_prim(&u_intr);
                let rho = p.rho.max(1e-30);
                let mu = visc.mu(p.t);
                let mu_t_c = eddy.map_or(0.0, |ev| ev.mu_t[c].max(0.0));
                let mut mu_t_eff = mu_t_c;
                let mut eps_ratio_max = 1.0f64;
                for axis in 0..3 {
                    let mut lo_raw = raw;
                    let mut hi_raw = raw;
                    lo_raw[axis] -= 1;
                    hi_raw[axis] += 1;
                    let c_lo = mesh.idx_raw(lo_raw[0], lo_raw[1], lo_raw[2]);
                    let c_hi = mesh.idx_raw(hi_raw[0], hi_raw[1], hi_raw[2]);
                    if let Some(ev) = eddy {
                        let mt_lo = 0.5 * (mu_t_c + ev.mu_t[c_lo].max(0.0));
                        let mt_hi = 0.5 * (mu_t_c + ev.mu_t[c_hi].max(0.0));
                        mu_t_eff = mu_t_eff.max(mt_lo).max(mt_hi);
                    }
                    let ef_lo = 0.5 * (por.eps[c_lo].max(1e-6) + eps_c);
                    let ef_hi = 0.5 * (eps_c + por.eps[c_hi].max(1e-6));
                    eps_ratio_max = eps_ratio_max.max(ef_lo / eps_c).max(ef_hi / eps_c);
                }
                let lam = eps_ratio_max
                    * diffusive_lambda_turbulent(
                        mu,
                        mu_t_eff,
                        rho,
                        gas.gamma,
                        pr,
                        pr_t,
                        [hx, hy, hz],
                    );
                if lam > lam_diff_max {
                    lam_diff_max = lam;
                }
            }
        }
    }
    lam_diff_max
}

/// `PreFlux` diffusive CFL clamp and dense-bed eddy-viscosity limiter.
///
/// Runs after `precond_cfl_system` (`PreHalo`) and `sst_prepare_system`
/// (`PreFlux`):
/// 1. On **every** RK stage (before [`volume_averaged_turb_viscous_system`]
///    reads `μ_t`), zeroes macroscopic `μ_t` and `k` inside dense porous cells
///    (`ε < cfg.bed_eps_threshold`) so free-shear turbulence cannot accumulate
///    unphysically inside a laminar-pore-scale bed.
/// 2. On `RkStage::First`, computes `λ_diff_max` using the intrinsic gas state
///    `U_intr = U_ε / ε` and clamps `solver.dt = solver.dt.min(cfg.diffusive_cfl / λ_diff_max)`.
#[allow(clippy::too_many_arguments)]
pub fn volume_averaged_turb_cfl_clamp_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    gas: Res<IdealGas>,
    visc: Res<Viscosity>,
    prandtl: Option<Res<Prandtl>>,
    pr_t: Option<Res<TurbulentPrandtl>>,
    cfg: Option<Res<VolumeAveragedTurbulenceConfig>>,
    #[cfg(feature = "mpi-routing")] comm: Option<Res<CommResource>>,
    mut solver: ResMut<SolverState>,
) {
    let cfg = cfg.as_deref().copied().unwrap_or_default();
    let state = reg.expect::<CfdState>("CfdState not registered");
    let por = reg.expect::<PorosityField>("PorosityField not registered");

    if let Some(mut eddy_mut) = reg.get_mut::<EddyViscosity>() {
        clamp_porous_bed_eddy_viscosity(&por, &mut eddy_mut, cfg.bed_eps_threshold);
        #[cfg(feature = "mpi-routing")]
        if let Some(comm_res) = comm.as_deref() {
            if comm_res.0.size() > 1 {
                field_core::halo_exchange_forward(
                    mesh.halo_plan(),
                    &mut *eddy_mut,
                    comm_res.0.as_ref(),
                );
            }
        }
    }
    if solver.rk_stage != RkStage::First {
        return;
    }

    let eddy = reg.get::<EddyViscosity>();
    let pr = prandtl.as_deref().copied().unwrap_or(Prandtl::AIR);
    let pr_t_val = pr_t.as_deref().copied().unwrap_or(TurbulentPrandtl::AIR);
    let lam_diff_max = max_volume_averaged_diffusive_lambda(
        &*mesh,
        &state,
        &por,
        eddy.as_deref(),
        &gas,
        *visc,
        pr,
        pr_t_val,
    );
    if lam_diff_max > 0.0 && lam_diff_max.is_finite() {
        let dt_diff = cfg.diffusive_cfl / lam_diff_max;
        if dt_diff < solver.dt {
            solver.dt = dt_diff;
        }
    }
    #[cfg(feature = "mpi-routing")]
    if let Some(comm_res) = comm.as_deref() {
        if comm_res.0.size() > 1 {
            solver.dt = comm_res.0.all_reduce_min_f64(solver.dt);
        }
    }
}

/// Reset [`SstState`] `(ρk, ρω)` to `(ε ρ k_amb, ε ρ ω_amb)` in every cell
/// whose porosity satisfies `ε < bed_eps_threshold`.
///
/// Allocation-free SoA pass with disjoint per-cell writes.
#[inline]
pub fn damp_porous_bed_sst_state(
    por: &PorosityField,
    state: &CfdState,
    sst: &mut SstState,
    bed_eps_threshold: f64,
    k_amb: f64,
    omega_amb: f64,
) {
    if bed_eps_threshold <= 0.0 {
        return;
    }
    let n = por.eps.len().min(state.u.len()).min(sst.q.len());
    for c in 0..n {
        if por.eps[c] < bed_eps_threshold {
            let eps_rho = state.u[c].rho.max(1e-30);
            sst.q[c].rho_k = eps_rho * k_amb;
            sst.q[c].rho_omega = eps_rho * omega_amb;
        }
    }
}

/// `PostUpdate` porous-bed SST turbulence sink: inside dense porous cells
/// (`ε < cfg.bed_eps_threshold`), macroscopic eddies are dissipated at the
/// pore/grain scale, so clamp [`SstState`] `(ρk, ρω)` back to
/// `(ε ρ k_amb, ε ρ ω_amb)` after `sst_update_system`.
pub fn porous_bed_sst_damping_system<M: StructuredMesh>(
    _mesh: Res<M>,
    reg: Res<FieldRegistry>,
    cfg: Option<Res<VolumeAveragedTurbulenceConfig>>,
) {
    let cfg = cfg.as_deref().copied().unwrap_or_default();
    let por = reg.expect::<PorosityField>("PorosityField not registered");
    let state = reg.expect::<CfdState>("CfdState not registered");
    let Some(mut sst) = reg.get_mut::<SstState>() else {
        return;
    };
    damp_porous_bed_sst_state(
        &por,
        &state,
        &mut sst,
        cfg.bed_eps_threshold,
        cfg.k_amb,
        cfg.omega_amb,
    );
}

/// Convenience GRASS plugin wiring the volume-averaged viscous/turbulent
/// systems and reusable [`ViscousScratch`] buffer onto a CFD [`App`].
///
/// Add this plugin **after** [`cfd_turbulence::SstPlugin`] (when using RANS
/// SST) so that:
/// - [`volume_averaged_turb_cfl_clamp_system`] runs in `PreFlux` after
///   `sst_prepare_system` (and after `PreHalo` CFL/preconditioning systems);
/// - [`volume_averaged_turb_viscous_system`] runs in `Flux` after the
///   volume-averaged inviscid flux system;
/// - [`porous_bed_sst_damping_system`] (when `enable_sst_damping = true`) runs
///   in `PostUpdate` after `sst_update_system`.
pub struct VolumeAveragedTurbulencePlugin<M: StructuredMesh> {
    /// Configuration resource registered onto the app.
    pub config: VolumeAveragedTurbulenceConfig,
    /// Whether to register [`porous_bed_sst_damping_system`] in `PostUpdate`.
    pub enable_sst_damping: bool,
    _marker: PhantomData<M>,
}

impl<M: StructuredMesh> VolumeAveragedTurbulencePlugin<M> {
    /// Create a plugin with explicit [`VolumeAveragedTurbulenceConfig`] and
    /// SST porous-bed damping toggle.
    pub fn new(config: VolumeAveragedTurbulenceConfig, enable_sst_damping: bool) -> Self {
        Self {
            config,
            enable_sst_damping,
            _marker: PhantomData,
        }
    }

    /// Create a plugin configured for laminar volume-averaged viscous flow
    /// (registers CFL clamp + viscous flux + [`ViscousScratch`], without SST
    /// porous-bed damping).
    pub fn laminar(config: VolumeAveragedTurbulenceConfig) -> Self {
        Self::new(config, false)
    }

    /// Create a plugin configured for RANS SST volume-averaged turbulent flow
    /// (registers CFL clamp + viscous flux + porous-bed SST damping +
    /// [`ViscousScratch`]).
    pub fn sst(config: VolumeAveragedTurbulenceConfig) -> Self {
        Self::new(config, true)
    }
}

impl<M: StructuredMesh> Plugin for VolumeAveragedTurbulencePlugin<M> {
    fn build(&self, app: &mut App) {
        app.add_resource(self.config);
        app.add_resource(ViscousScratch::default());
        app.add_update_system(
            volume_averaged_turb_cfl_clamp_system::<M>,
            MeshScheduleSet::PreFlux,
        );
        app.add_update_system(
            volume_averaged_turb_viscous_system::<M>,
            MeshScheduleSet::Flux,
        );
        if self.enable_sst_damping {
            app.add_update_system(
                porous_bed_sst_damping_system::<M>,
                MeshScheduleSet::PostUpdate,
            );
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use std::any::TypeId;

    use cfd_boundary::{BoundaryRegistry, SlipWall};
    use cfd_riemann::Hllc;
    use cfd_solver::{
        assemble_viscous_soa, axis_centre_coords, viscous_cell_states_pr,
        viscous_cell_states_pr_turb, CfdStatePlugin, IdealGasPlugin, IntegratorPlugin,
        SolverConfig, SolverPlugin,
    };
    use cfd_state::{PrimVar, SolidWallThermal};
    use cfd_turbulence::{SstBc, SstBoundaryRegistry, SstConfig, SstPlugin, WallDistanceSpec};
    use field_core::{
        BoundarySide, FieldData, FieldDefaultPlugins, FvMesh, UniformMesh, UniformMeshConfig, Vec3,
    };
    use peri_cfd::boundary::VolumeAveragedBoundaryPlugin;
    use peri_cfd::euler_porous::{PorosityPlugin, VolumeAveragedFluxPlugin};

    fn clone_cfd_state(s: &CfdState) -> CfdState {
        CfdState {
            u: s.u.clone(),
            u0: s.u0.clone(),
            rhs: s.rhs.clone(),
        }
    }

    fn clone_porosity(p: &PorosityField) -> PorosityField {
        PorosityField {
            eps: p.eps.clone(),
            ..PorosityField::default()
        }
    }

    fn test_mesh(nx: usize, ny: usize, nz: usize) -> UniformMesh {
        UniformMesh::from_config(&UniformMeshConfig {
            nx,
            ny,
            nz,
            ng: 2,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [0.1, 0.1, 0.1],
            ..Default::default()
        })
    }

    fn build_nonuniform_fields(
        mesh: &UniformMesh,
        gas: &IdealGas,
    ) -> (CfdState, PorosityField, EddyViscosity) {
        let n = mesh.n_cells_total();
        let mut state = CfdState::default();
        state.resize(n);
        let mut por = PorosityField::default();
        por.resize(n);
        let mut eddy = EddyViscosity::default();
        eddy.resize(n);

        for c in 0..n {
            let p = mesh.cell_centroid(c);
            let x = p[0];
            let y = p[1];
            let z = p[2];
            let eps = 0.45 + 0.55 * (z / 0.1).clamp(0.0, 1.0);
            por.eps[c] = eps;

            let rho_intr = 1.2 + 0.15 * (10.0 * x).sin();
            let u = 12.0 * (20.0 * y).sin() + 4.0 * z / 0.1;
            let v = -6.0 * (15.0 * z).cos() + 2.0 * x / 0.1;
            let w = -18.0 * (12.0 * x).cos() * (12.0 * y).cos();
            let temp = 290.0 + 35.0 * (10.0 * x + 5.0 * z).sin();
            let pres = rho_intr * gas.r_gas * temp;
            let u_intr = gas.prim_to_cons(&PrimVar::new(rho_intr, u, v, w, pres, temp));
            state.u[c] = u_intr * eps;

            eddy.mu_t[c] = if eps >= 0.90 {
                2.5e-3 * (1.0 + (10.0 * x).cos())
            } else {
                0.0
            };
            eddy.k[c] = if eps >= 0.90 { 1.5 } else { 0.0 };
        }
        (state, por, eddy)
    }

    /// Reference AoS volume-averaged viscous assembly matching the original
    /// `bench_metzger_scour` implementation verbatim.
    #[allow(clippy::too_many_arguments)]
    fn assemble_volume_averaged_viscous_aos_reference(
        mesh: &UniformMesh,
        state: &mut CfdState,
        por: &PorosityField,
        eddy: Option<&EddyViscosity>,
        gas: &IdealGas,
        visc: Viscosity,
        pr: Prandtl,
        pr_t: TurbulentPrandtl,
    ) {
        let model = TransportModel::from_resources(visc, pr);
        let cells = if let Some(ev) = eddy {
            viscous_cell_states_pr_turb(mesh, &state.u, None, ev, gas, model, pr_t)
        } else {
            viscous_cell_states_pr(mesh, &state.u, None, gas, &visc, pr)
        };
        let coord = axis_centre_coords(mesh);
        let [ni, nj, nk] = mesh.dims();
        let ng = mesh.n_ghost();

        for k in 0..nk {
            for j in 0..nj {
                for i in 0..ni {
                    let interior = [i, j, k];
                    let raw = [i + ng, j + ng, k + ng];
                    let c = mesh.idx_raw(raw[0], raw[1], raw[2]);
                    let sc = cells[c];
                    let eps_c = por.eps[c];
                    let mut d = ConsVar::ZERO;

                    for axis in 0..3 {
                        let mut lo_raw = raw;
                        let mut hi_raw = raw;
                        lo_raw[axis] -= 1;
                        hi_raw[axis] += 1;
                        let c_lo = mesh.idx_raw(lo_raw[0], lo_raw[1], lo_raw[2]);
                        let c_hi = mesh.idx_raw(hi_raw[0], hi_raw[1], hi_raw[2]);

                        let r = raw[axis];
                        let h_lo = coord[axis][r] - coord[axis][r - 1];
                        let h_hi = coord[axis][r + 1] - coord[axis][r];
                        let f_lo = viscous_face_flux(axis, &cells[c_lo], &sc, h_lo);
                        let f_hi = viscous_face_flux(axis, &sc, &cells[c_hi], h_hi);

                        let ef_lo = 0.5 * (por.eps[c_lo] + eps_c);
                        let ef_hi = 0.5 * (eps_c + por.eps[c_hi]);

                        let inv_w = 1.0 / mesh.spacing(axis, interior[axis]);
                        d.rho_u += (ef_hi * f_hi.stress[0] - ef_lo * f_lo.stress[0]) * inv_w;
                        d.rho_v += (ef_hi * f_hi.stress[1] - ef_lo * f_lo.stress[1]) * inv_w;
                        d.rho_w += (ef_hi * f_hi.stress[2] - ef_lo * f_lo.stress[2]) * inv_w;
                        d.rho_e += (ef_hi * f_hi.energy - ef_lo * f_lo.energy) * inv_w;
                    }
                    state.rhs[c] += d;
                }
            }
        }
    }

    #[test]
    fn soa_viscous_matches_aos_reference_bit_for_bit_laminar_and_turbulent() {
        let mesh = test_mesh(6, 6, 6);
        let gas = IdealGas::air();
        let visc = Viscosity::Constant(1.81e-5);
        let pr = Prandtl::AIR;
        let pr_t = TurbulentPrandtl::AIR;
        let model = TransportModel::from_resources(visc, pr);
        let (base_state, por, eddy) = build_nonuniform_fields(&mesh, &gas);
        let mut scratch = ViscousScratch::default();

        // 1. Laminar (eddy = None)
        let mut s_ref = clone_cfd_state(&base_state);
        let mut s_soa = clone_cfd_state(&base_state);
        assemble_volume_averaged_viscous_aos_reference(
            &mesh, &mut s_ref, &por, None, &gas, visc, pr, pr_t,
        );
        assemble_volume_averaged_viscous_soa(
            &mesh,
            &mut s_soa,
            &por,
            None,
            &gas,
            model,
            pr_t,
            &mut scratch,
        );
        let mut any_nonzero = false;
        for c in 0..mesh.n_cells_total() {
            assert_eq!(s_soa.rhs[c].rho.to_bits(), s_ref.rhs[c].rho.to_bits());
            assert_eq!(s_soa.rhs[c].rho_u.to_bits(), s_ref.rhs[c].rho_u.to_bits());
            assert_eq!(s_soa.rhs[c].rho_v.to_bits(), s_ref.rhs[c].rho_v.to_bits());
            assert_eq!(s_soa.rhs[c].rho_w.to_bits(), s_ref.rhs[c].rho_w.to_bits());
            assert_eq!(s_soa.rhs[c].rho_e.to_bits(), s_ref.rhs[c].rho_e.to_bits());
            if s_soa.rhs[c].rho_u.abs() > 0.0 {
                any_nonzero = true;
            }
        }
        assert!(any_nonzero, "expected non-trivial laminar viscous RHS");

        // 2. Turbulent (eddy = Some(&eddy)) — reuse warmed-up scratch
        let cap_before = (
            scratch.vel_u.capacity(),
            scratch.mu.capacity(),
            scratch.kappa.capacity(),
            scratch.grad[0].capacity(),
            scratch.coord[0].capacity(),
        );
        let ptr_before = (
            scratch.vel_u.as_ptr(),
            scratch.mu.as_ptr(),
            scratch.kappa.as_ptr(),
        );

        let mut s_ref_t = clone_cfd_state(&base_state);
        let mut s_soa_t = base_state;
        assemble_volume_averaged_viscous_aos_reference(
            &mesh,
            &mut s_ref_t,
            &por,
            Some(&eddy),
            &gas,
            visc,
            pr,
            pr_t,
        );
        assemble_volume_averaged_viscous_soa(
            &mesh,
            &mut s_soa_t,
            &por,
            Some(&eddy),
            &gas,
            model,
            pr_t,
            &mut scratch,
        );
        for c in 0..mesh.n_cells_total() {
            assert_eq!(s_soa_t.rhs[c].rho.to_bits(), s_ref_t.rhs[c].rho.to_bits());
            assert_eq!(
                s_soa_t.rhs[c].rho_u.to_bits(),
                s_ref_t.rhs[c].rho_u.to_bits()
            );
            assert_eq!(
                s_soa_t.rhs[c].rho_v.to_bits(),
                s_ref_t.rhs[c].rho_v.to_bits()
            );
            assert_eq!(
                s_soa_t.rhs[c].rho_w.to_bits(),
                s_ref_t.rhs[c].rho_w.to_bits()
            );
            assert_eq!(
                s_soa_t.rhs[c].rho_e.to_bits(),
                s_ref_t.rhs[c].rho_e.to_bits()
            );
        }

        // Verify scratch buffers did not reallocate on reuse.
        assert_eq!(
            (
                scratch.vel_u.capacity(),
                scratch.mu.capacity(),
                scratch.kappa.capacity(),
                scratch.grad[0].capacity(),
                scratch.coord[0].capacity(),
            ),
            cap_before
        );
        assert_eq!(
            (
                scratch.vel_u.as_ptr(),
                scratch.mu.as_ptr(),
                scratch.kappa.as_ptr(),
            ),
            ptr_before
        );
    }

    #[test]
    fn pure_gas_matches_standard_viscous_soa_and_uniform_state_gives_zero_rhs() {
        let mesh = test_mesh(5, 5, 5);
        let gas = IdealGas::air();
        let visc = Viscosity::Constant(1.81e-5);
        let pr = Prandtl::AIR;
        let model = TransportModel::from_resources(visc, pr);

        // Pure gas (eps = 1 everywhere) must match cfd_solver::assemble_viscous_soa bit-for-bit.
        let (base_state, mut por, _) = build_nonuniform_fields(&mesh, &gas);
        por.eps.fill(1.0);
        let mut s_std = clone_cfd_state(&base_state);
        let mut s_vf = base_state;
        let mut sc1 = ViscousScratch::default();
        let mut sc2 = ViscousScratch::default();
        assemble_viscous_soa(
            &mesh,
            &mut s_std,
            None,
            &gas,
            model,
            SolidWallThermal::Adiabatic,
            &mut sc1,
        );
        assemble_volume_averaged_viscous_soa(
            &mesh,
            &mut s_vf,
            &por,
            None,
            &gas,
            model,
            TurbulentPrandtl::AIR,
            &mut sc2,
        );
        for c in 0..mesh.n_cells_total() {
            assert_eq!(s_vf.rhs[c].rho_u.to_bits(), s_std.rhs[c].rho_u.to_bits());
            assert_eq!(s_vf.rhs[c].rho_v.to_bits(), s_std.rhs[c].rho_v.to_bits());
            assert_eq!(s_vf.rhs[c].rho_w.to_bits(), s_std.rhs[c].rho_w.to_bits());
            assert_eq!(s_vf.rhs[c].rho_e.to_bits(), s_std.rhs[c].rho_e.to_bits());
        }

        // Uniform velocity and temperature with spatially varying porosity must produce zero RHS.
        let n = mesh.n_cells_total();
        let mut u_state = CfdState::default();
        u_state.resize(n);
        let mut por_var = PorosityField::default();
        por_var.resize(n);
        let u_intr = gas.prim_to_cons(&PrimVar::new(1.2, 5.0, -3.0, 2.0, 101_325.0, 293.0));
        for c in 0..n {
            let p = mesh.cell_centroid(c);
            por_var.eps[c] = 0.4 + 0.6 * (p[2] / 0.1).clamp(0.0, 1.0);
            u_state.u[c] = u_intr * por_var.eps[c];
        }
        assemble_volume_averaged_viscous_soa(
            &mesh,
            &mut u_state,
            &por_var,
            None,
            &gas,
            model,
            TurbulentPrandtl::AIR,
            &mut sc2,
        );
        for rhs in u_state.rhs.iter().take(n) {
            assert!(rhs.rho_u.abs() < 1e-12);
            assert!(rhs.rho_v.abs() < 1e-12);
            assert!(rhs.rho_w.abs() < 1e-12);
            assert!(rhs.rho_e.abs() < 1e-10);
        }
    }

    #[test]
    fn cfl_clamp_zeroes_dense_bed_mu_t_every_stage_and_clamps_dt_first_stage_only() {
        let mesh = test_mesh(4, 4, 4);
        let gas = IdealGas::air();
        let visc = Viscosity::Constant(1.81e-5);
        let (state, por, mut eddy) = build_nonuniform_fields(&mesh, &gas);
        // Set non-zero mu_t everywhere to verify bed cells get zeroed while free cells survive.
        eddy.mu_t.fill(1.0e-2);
        eddy.k.fill(2.5);

        let bed_thresh = 0.90;
        clamp_porous_bed_eddy_viscosity(&por, &mut eddy, bed_thresh);
        let mut n_bed = 0usize;
        let mut n_free = 0usize;
        for c in 0..mesh.n_cells_total() {
            if por.eps[c] < bed_thresh {
                assert_eq!(eddy.mu_t[c], 0.0);
                assert_eq!(eddy.k[c], 0.0);
                n_bed += 1;
            } else {
                assert_eq!(eddy.mu_t[c], 1.0e-2);
                assert_eq!(eddy.k[c], 2.5);
                n_free += 1;
            }
        }
        assert!(n_bed > 0 && n_free > 0);

        // Diffusive lambda with mu_t > 0 must strictly exceed laminar diffusive lambda.
        let lam_lam = max_volume_averaged_diffusive_lambda(
            &mesh,
            &state,
            &por,
            None,
            &gas,
            visc,
            Prandtl::AIR,
            TurbulentPrandtl::AIR,
        );
        let lam_turb = max_volume_averaged_diffusive_lambda(
            &mesh,
            &state,
            &por,
            Some(&eddy),
            &gas,
            visc,
            Prandtl::AIR,
            TurbulentPrandtl::AIR,
        );
        assert!(lam_lam > 0.0 && lam_turb > 10.0 * lam_lam);

        // Verify full system behavior across RK stages in an App.
        let mut app = App::new();
        let cfg_mesh = UniformMeshConfig {
            nx: 4,
            ny: 4,
            nz: 4,
            ng: 2,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [0.1, 0.1, 0.1],
            ..Default::default()
        };
        app.add_plugins(FieldDefaultPlugins { mesh: cfg_mesh })
            .add_plugins(IdealGasPlugin);
        app.add_resource(visc);
        app.add_resource(VolumeAveragedTurbulenceConfig::default());
        app.add_resource(SolverState {
            dt: 1.0,
            rk_stage: RkStage::First,
            ..SolverState::default()
        });
        {
            let cell = app
                .get_mut_resource(TypeId::of::<FieldRegistry>())
                .unwrap();
            let mut gd = cell.borrow_mut();
            let reg = gd.downcast_mut::<FieldRegistry>().unwrap();
            reg.register(clone_cfd_state(&state));
            reg.register(clone_porosity(&por));
            let mut ev = EddyViscosity::default();
            ev.resize(mesh.n_cells_total());
            ev.mu_t.fill(1.0e-2);
            ev.k.fill(2.5);
            reg.register(ev);
        }
        app.add_update_system(
            volume_averaged_turb_cfl_clamp_system::<UniformMesh>,
            MeshScheduleSet::PreFlux,
        );
        app.prepare();

        // First stage: both bed mu_t zeroing AND dt clamp happen.
        app.run();
        let expected_dt = DEFAULT_DIFFUSIVE_CFL / lam_turb;
        {
            let solver = app.get_resource_ref::<SolverState>().unwrap();
            assert!((solver.dt - expected_dt).abs() <= 1e-15 * expected_dt);
        }

        // Second stage: bed mu_t is re-zeroed, but dt is NOT modified.
        {
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let mut ev = reg.expect_mut::<EddyViscosity>("EddyViscosity");
            ev.mu_t.fill(1.0e-2);
            ev.k.fill(2.5);
        }
        {
            let cell = app.get_mut_resource(TypeId::of::<SolverState>()).unwrap();
            let mut gd = cell.borrow_mut();
            let solver = gd.downcast_mut::<SolverState>().unwrap();
            solver.rk_stage = RkStage::Second;
            solver.dt = 1.0;
        }
        app.run();
        {
            let solver = app.get_resource_ref::<SolverState>().unwrap();
            assert_eq!(solver.dt, 1.0);
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let ev = reg.expect::<EddyViscosity>("EddyViscosity");
            for c in 0..mesh.n_cells_total() {
                if por.eps[c] < bed_thresh {
                    assert_eq!(ev.mu_t[c], 0.0);
                    assert_eq!(ev.k[c], 0.0);
                }
            }
        }
    }

    #[test]
    fn porous_bed_sst_damping_clamps_dense_cells_only() {
        let mesh = test_mesh(4, 4, 4);
        let gas = IdealGas::air();
        let (state, por, _) = build_nonuniform_fields(&mesh, &gas);
        let n = mesh.n_cells_total();
        let mut sst = SstState::default();
        sst.resize(n);
        for q in sst.q.iter_mut().take(n) {
            q.rho_k = 42.0;
            q.rho_omega = 9999.0;
        }

        let k_amb = 1.0e-4;
        let omega_amb = 3157.8947;
        let bed_thresh = 0.90;
        damp_porous_bed_sst_state(&por, &state, &mut sst, bed_thresh, k_amb, omega_amb);

        let mut n_bed = 0usize;
        let mut n_free = 0usize;
        for c in 0..n {
            if por.eps[c] < bed_thresh {
                let eps_rho = state.u[c].rho.max(1e-30);
                assert_eq!(sst.q[c].rho_k, eps_rho * k_amb);
                assert_eq!(sst.q[c].rho_omega, eps_rho * omega_amb);
                n_bed += 1;
            } else {
                assert_eq!(sst.q[c].rho_k, 42.0);
                assert_eq!(sst.q[c].rho_omega, 9999.0);
                n_free += 1;
            }
        }
        assert!(n_bed > 0 && n_free > 0);
    }

    #[test]
    fn volume_averaged_turbulence_plugin_runs_end_to_end_with_sst() {
        let cfg_mesh = UniformMeshConfig {
            nx: 4,
            ny: 4,
            nz: 4,
            ng: 2,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [0.1, 0.1, 0.1],
            ..Default::default()
        };
        let init_gas = |_x: Vec3| {
            let eos = IdealGas::air();
            eos.prim_to_cons(&PrimVar::new(1.2, 10.0, 0.0, -5.0, 101_325.0, 293.0))
        };
        let sst_bcs = SstBoundaryRegistry::default()
            .with(BoundarySide::XLo, SstBc::Outflow)
            .with(BoundarySide::XHi, SstBc::Outflow)
            .with(BoundarySide::YLo, SstBc::Outflow)
            .with(BoundarySide::YHi, SstBc::Outflow)
            .with(BoundarySide::ZLo, SstBc::Outflow)
            .with(BoundarySide::ZHi, SstBc::Outflow);

        let mut bcs = BoundaryRegistry::default();
        for side in [
            BoundarySide::XLo,
            BoundarySide::XHi,
            BoundarySide::YLo,
            BoundarySide::YHi,
            BoundarySide::ZLo,
            BoundarySide::ZHi,
        ] {
            bcs.set(side, SlipWall);
        }

        let k_amb = 1.0e-4;
        let omega_amb = 500.0;
        let mut app = App::new();
        app.add_plugins(FieldDefaultPlugins { mesh: cfg_mesh })
            .add_plugins(CfdStatePlugin::new(init_gas))
            .add_plugins(IdealGasPlugin)
            .add_plugins(PorosityPlugin::pure_gas())
            .add_plugins(VolumeAveragedBoundaryPlugin::<UniformMesh>::new(bcs))
            .add_plugins(IntegratorPlugin::rk3())
            .add_plugins(VolumeAveragedFluxPlugin::<UniformMesh>::new(Hllc))
            .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
                cfl: 0.45,
                fixed_dt: None,
                viscous: false,
            }))
            .add_plugins(
                SstPlugin::<UniformMesh>::new(SstConfig::default(), k_amb, omega_amb, sst_bcs)
                    .with_wall_distance(WallDistanceSpec::None),
            )
            .add_plugins(VolumeAveragedTurbulencePlugin::<UniformMesh>::sst(
                VolumeAveragedTurbulenceConfig::default().with_ambient(k_amb, omega_amb),
            ));
        app.add_resource(Viscosity::Constant(1.81e-5));

        // Prepare schedules & run Startup so FieldRegistry buffers are allocated,
        // then set the bottom half of the domain to a dense porous bed (eps = 0.45).
        app.prepare();
        {
            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let mut por = reg.expect_mut::<PorosityField>("PorosityField");
            let mut state = reg.expect_mut::<CfdState>("CfdState");
            let mut sst = reg.expect_mut::<SstState>("SstState");
            for c in 0..mesh.n_cells_total() {
                if mesh.cell_centroid(c)[2] < 0.05 {
                    por.eps[c] = 0.45;
                    state.u[c] = state.u[c] * 0.45;
                    sst.q[c] = sst.q[c] * 0.45;
                }
            }
        }

        // Run 3 full RK3 ticks and confirm finite state and bed damping.
        for _ in 0..3 {
            app.run();
        }
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let por = reg.expect::<PorosityField>("PorosityField");
        let state = reg.expect::<CfdState>("CfdState");
        let eddy = reg.expect::<EddyViscosity>("EddyViscosity");
        let sst = reg.expect::<SstState>("SstState");
        for c in 0..mesh.n_cells_total() {
            assert!(state.u[c].rho.is_finite() && state.u[c].rho > 0.0);
            assert!(sst.q[c].rho_k.is_finite() && sst.q[c].rho_omega.is_finite());
            if por.eps[c] < DEFAULT_BED_EPS_THRESHOLD {
                assert_eq!(eddy.mu_t[c], 0.0);
                assert_eq!(eddy.k[c], 0.0);
                let eps_rho = state.u[c].rho.max(1e-30);
                assert!((sst.q[c].rho_k - eps_rho * k_amb).abs() <= 1e-15 * eps_rho.max(1.0));
                assert!(
                    (sst.q[c].rho_omega - eps_rho * omega_amb).abs()
                        <= 1e-12 * (eps_rho * omega_amb).max(1.0)
                );
            }
        }
    }

    #[test]
    fn diffusive_lambda_accounts_for_porous_interface_face_mu_t() {
        let mesh = UniformMesh::from_config(&UniformMeshConfig {
            nx: 4,
            ny: 4,
            nz: 4,
            ng: 1,
            bounds_lo: [0.0; 3],
            bounds_hi: [0.04; 3],
            ..Default::default()
        });
        let gas = IdealGas::air();
        let visc = Viscosity::Constant(1.81e-5);
        let n = mesh.n_cells_total();
        let u0 = gas.prim_to_cons(&PrimVar::new(1.2, 0.0, 0.0, 0.0, 101_325.0, 293.0));
        let mut por = PorosityField {
            eps: vec![1.0; n],
            phi: vec![0.0; n],
            solid_vol: vec![0.0; n],
            deps_dt: vec![0.0; n],
        };
        let mut eddy = EddyViscosity {
            mu_t: vec![0.0; n],
            k: vec![0.0; n],
        };
        let mut state = CfdState {
            u: vec![u0; n],
            u0: vec![u0; n],
            rhs: vec![ConsVar::ZERO; n],
        };

        // Dense porous cell (eps=0.25, mu_t=0) adjacent to turbulent free-gas cell (eps=1.0, mu_t=500*mu).
        let ng = mesh.n_ghost();
        let c_por = mesh.idx_raw(1 + ng, 1 + ng, 1 + ng);
        let c_gas = mesh.idx_raw(2 + ng, 1 + ng, 1 + ng);
        por.eps[c_por] = 0.25;
        por.phi[c_por] = 0.75;
        state.u[c_por] = u0 * 0.25;
        eddy.mu_t[c_gas] = 500.0 * 1.81e-5;

        let lam = max_volume_averaged_diffusive_lambda(
            &mesh,
            &state,
            &por,
            Some(&eddy),
            &gas,
            visc,
            Prandtl::AIR,
            TurbulentPrandtl::AIR,
        );
        // At c_por, face porosity ratio is 0.5*(1 + 1/0.25) = 2.5 and face mu_t = 250*mu,
        // giving effective 625*mu > 500*mu in the free-gas cell.
        let lam_gas_only = diffusive_lambda_turbulent(
            1.81e-5,
            eddy.mu_t[c_gas],
            1.2,
            gas.gamma,
            Prandtl::AIR,
            TurbulentPrandtl::AIR,
            [0.01; 3],
        );
        assert!(
            lam > lam_gas_only * 1.2,
            "expected porous-interface face diffusivity to exceed free-gas cell lambda: lam={lam:.3e} vs lam_gas={lam_gas_only:.3e}"
        );
    }
}
