//! Reusable RK3 stage-weighted volumetric source budget tracker for
//! volume-averaged compressible CFD (`sph_cfd::volfrac`).
//!
//! Accumulates the exact discrete volumetric source terms integrated on fluid
//! cells during each TVD-RK3 stage:
//!
//! - Porous nozzle pressure work `p ∇ε` (momentum source)
//! - Interphase granular drag momentum sink
//! - Interphase granular drag work `-Σ_p F_drag,p · v_p`
//! - Porosity compaction work `-p ∂ε/∂t`
//!
//! Together with boundary and immersed-boundary flux budgets (such as
//! `cfd_ibm::IbmBudget`), this enables machine-precision global conservation
//! checks for mass, momentum, and total energy.
//!
//! ## GPU-Aware Design
//!
//! [`BudgetSourceTracker`] reuses an internal `grad_eps_scratch` buffer across
//! RK3 stages so [`accumulate_volfrac_budget_sources`] performs zero heap
//! allocations in the steady-state hot loop.

use cfd_eos::EosResource;
use cfd_solver::{RkStage, SolverState};
use cfd_state::{CfdState, ConsVar, SolidMask};
use field_core::{FieldRegistry, FvMesh, MeshScheduleSet, UniformMesh};
use grass_app::prelude::*;
use grass_scheduler::{Res, ResMut};

use super::{InterphaseForceField, PeriPoint, PeriPointSet, PorosityField};

/// Accumulator for exact TVD-RK3 stage-weighted volumetric porous and
/// interphase sources on fluid cells.
#[derive(Clone, Debug, Default)]
pub struct BudgetSourceTracker {
    /// Time-integrated porous pressure-gradient momentum source `∫ V p ∇ε dt` \[N·s\].
    pub p_gradeps_mom: [f64; 3],
    /// Time-integrated interphase drag momentum sink on the gas phase \[N·s\].
    pub drag_mom_sink: [f64; 3],
    /// Time-integrated interphase drag work sink `-∫ Σ_p F_drag,p · v_p dt` \[J\].
    pub drag_work_sink: f64,
    /// Time-integrated porosity compaction work `-∫ V p ∂ε/∂t dt` \[J\].
    pub compaction_work: f64,
    /// Reusable per-cell scratch buffer for discrete `∇ε` (allocation-free hot loop).
    grad_eps_scratch: Vec<[f64; 3]>,
}

impl BudgetSourceTracker {
    /// Construct a zero-initialized [`BudgetSourceTracker`].
    pub fn new() -> Self {
        Self::default()
    }

    /// Zero all accumulated budgets while retaining scratch capacity.
    pub fn reset(&mut self) {
        self.p_gradeps_mom = [0.0; 3];
        self.drag_mom_sink = [0.0; 3];
        self.drag_work_sink = 0.0;
        self.compaction_work = 0.0;
    }

    /// Total accumulated conserved-variable source vector `(0, Δ(ρu), Δ(ρv), Δ(ρw), Δ(ρE))`.
    pub fn total_cons_source(&self) -> ConsVar {
        ConsVar {
            rho: 0.0,
            rho_u: self.p_gradeps_mom[0] + self.drag_mom_sink[0],
            rho_v: self.p_gradeps_mom[1] + self.drag_mom_sink[1],
            rho_w: self.p_gradeps_mom[2] + self.drag_mom_sink[2],
            rho_e: self.drag_work_sink + self.compaction_work,
        }
    }

    /// Accumulate one TVD-RK3 stage of volumetric porous and interphase sources.
    ///
    /// When `mask` is `Some`, cells with `mask.solid[c] == true` are excluded
    /// from the fluid volume integral. When `mask` is `None`, all local cells
    /// are integrated.
    #[allow(clippy::too_many_arguments)]
    pub fn accumulate_stage(
        &mut self,
        mesh: &UniformMesh,
        state: &CfdState,
        por: &PorosityField,
        mask: Option<&SolidMask>,
        eos: &dyn cfd_eos::Eos,
        points: &[PeriPoint],
        iff: &InterphaseForceField,
        rk_stage: RkStage,
        dt: f64,
    ) {
        let w_stage = match rk_stage {
            RkStage::First => 1.0 / 6.0,
            RkStage::Second => 1.0 / 6.0,
            RkStage::Third => 2.0 / 3.0,
        };
        let w_dt = w_stage * dt;
        let n_total = mesh.n_cells_total();

        // Compute exact discrete `grad_eps` identically to `VolumeAveragedFluxPlugin`.
        if self.grad_eps_scratch.len() != n_total {
            self.grad_eps_scratch.resize(n_total, [0.0; 3]);
        } else {
            self.grad_eps_scratch.fill([0.0; 3]);
        }
        let grad_eps = &mut self.grad_eps_scratch;
        mesh.for_each_face(&mut |f| {
            let an = f.area_normal;
            let area = (an[0] * an[0] + an[1] * an[1] + an[2] * an[2]).sqrt();
            if area == 0.0 {
                return;
            }
            let nhat = [an[0] / area, an[1] / area, an[2] / area];
            let eps_f = 0.5 * (por.eps[f.owner] + por.eps[f.other]);
            let inv_vo = area / mesh.cell_volume(f.owner);
            grad_eps[f.owner][0] += eps_f * inv_vo * nhat[0];
            grad_eps[f.owner][1] += eps_f * inv_vo * nhat[1];
            grad_eps[f.owner][2] += eps_f * inv_vo * nhat[2];
            if f.patch.is_none() && mesh.is_local_cell(f.other) {
                let inv_vr = area / mesh.cell_volume(f.other);
                grad_eps[f.other][0] -= eps_f * inv_vr * nhat[0];
                grad_eps[f.other][1] -= eps_f * inv_vr * nhat[1];
                grad_eps[f.other][2] -= eps_f * inv_vr * nhat[2];
            }
        });

        let has_deps_dt = por.deps_dt.len() >= n_total;
        let mut pg_mom = [0.0; 3];
        let mut comp_w = 0.0;
        for (c, ge) in grad_eps.iter().enumerate() {
            if !mesh.is_local_cell(c) || mask.is_some_and(|m| m.solid[c]) {
                continue;
            }
            let vol = mesh.cell_volume(c);
            let u_intr = state.u[c] * (1.0 / por.eps[c]);
            let p = eos.pressure(&u_intr);
            pg_mom[0] += vol * p * ge[0];
            pg_mom[1] += vol * p * ge[1];
            pg_mom[2] += vol * p * ge[2];
            if has_deps_dt {
                comp_w -= vol * p * por.deps_dt[c];
            }
        }

        let mut drag_w = 0.0;
        for (f, pt) in iff.forces.iter().zip(points.iter()) {
            drag_w -= f.drag[0] * pt.vel[0] + f.drag[1] * pt.vel[1] + f.drag[2] * pt.vel[2];
        }

        for (d, pg) in pg_mom.iter().enumerate() {
            self.p_gradeps_mom[d] += w_dt * pg;
            self.drag_mom_sink[d] += w_dt * iff.total_cfd_drag_sink[d];
        }
        self.drag_work_sink += w_dt * drag_w;
        self.compaction_work += w_dt * comp_w;
    }
}

/// [`MeshScheduleSet::PostFlux`] observer system that accumulates exact TVD-RK3
/// stage-weighted volumetric porous and interphase sources (`p ∇ε`, interphase
/// drag momentum sink, interphase drag work, and `-p ∂ε/∂t` compaction work)
/// over all fluid cells into [`BudgetSourceTracker`].
#[allow(clippy::too_many_arguments)]
pub fn accumulate_volfrac_budget_sources(
    mesh: Res<UniformMesh>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    solver: Res<SolverState>,
    points: Res<PeriPointSet>,
    iff: Res<InterphaseForceField>,
    mut tracker: ResMut<BudgetSourceTracker>,
) {
    let state = reg.expect::<CfdState>("CfdState");
    let por = reg.expect::<PorosityField>("PorosityField");
    let mask = reg.get::<SolidMask>();
    tracker.accumulate_stage(
        &mesh,
        &state,
        &por,
        mask.as_deref(),
        eos.0.as_ref(),
        &points.points,
        &iff,
        solver.rk_stage,
        solver.dt,
    );
}

/// GRASS [`Plugin`] that registers [`BudgetSourceTracker`] and schedules
/// [`accumulate_volfrac_budget_sources`] in [`MeshScheduleSet::PostFlux`].
#[derive(Clone, Copy, Debug, Default)]
pub struct VolFracBudgetPlugin;

impl Plugin for VolFracBudgetPlugin {
    fn build(&self, app: &mut App) {
        app.add_resource(BudgetSourceTracker::default());
        app.add_update_system(accumulate_volfrac_budget_sources, MeshScheduleSet::PostFlux);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use cfd_eos::{Eos, IdealGas};
    use cfd_state::PrimVar;
    use field_core::{StructuredMesh, UniformMeshConfig};

    use crate::volfrac::{PointForce, R_GAS};

    fn make_unit_mesh(nx: usize, ny: usize, nz: usize) -> UniformMesh {
        UniformMesh::from_config(&UniformMeshConfig {
            nx,
            ny,
            nz,
            ng: 1,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [1.0, 1.0, 1.0],
            ..Default::default()
        })
    }

    #[test]
    fn rk3_weights_sum_to_one_for_constant_sources() {
        let mesh = make_unit_mesh(4, 4, 4);
        let n_tot = mesh.n_cells_total();
        let eos = IdealGas::air();
        let p0 = 100_000.0;
        let t0 = 300.0;
        let rho0 = p0 / (R_GAS * t0);
        let u_intr = eos.prim_to_cons(&PrimVar::new(rho0, 0.0, 0.0, 0.0, p0, t0));

        // Linear porosity gradient along x: eps(x) = 0.6 + 0.2 * x -> d(eps)/dx = 0.2.
        // Uniform compaction rate deps_dt = -0.5 s^-1.
        let mut por = PorosityField {
            eps: vec![1.0; n_tot],
            phi: vec![0.0; n_tot],
            deps_dt: vec![-0.5; n_tot],
            ..PorosityField::default()
        };
        let mut state = CfdState {
            u: vec![u_intr; n_tot],
            u0: vec![u_intr; n_tot],
            rhs: vec![ConsVar::ZERO; n_tot],
        };
        for c in 0..n_tot {
            let ctr = mesh.cell_centroid(c);
            let eps = 0.6 + 0.2 * ctr[0];
            por.eps[c] = eps;
            por.phi[c] = 1.0 - eps;
            state.u[c] = u_intr * eps;
        }

        let pts = vec![
            PeriPoint {
                id: 1,
                pos: [0.25, 0.5, 0.5],
                vel: [2.0, -1.0, 0.5],
                volume: 1e-4,
            },
            PeriPoint {
                id: 2,
                pos: [0.75, 0.5, 0.5],
                vel: [-0.5, 3.0, -2.0],
                volume: 1e-4,
            },
        ];
        let mut iff = InterphaseForceField::default();
        iff.forces = vec![
            PointForce {
                drag: [10.0, -4.0, 2.0],
                pressure_grad: [0.0; 3],
            },
            PointForce {
                drag: [-6.0, 2.0, 8.0],
                pressure_grad: [0.0; 3],
            },
        ];
        iff.total_cfd_drag_sink = [-4.0, 2.0, -10.0];

        let dt = 0.01;
        let mut tracker = BudgetSourceTracker::new();
        for stage in [RkStage::First, RkStage::Second, RkStage::Third] {
            tracker.accumulate_stage(&mesh, &state, &por, None, &eos, &pts, &iff, stage, dt);
        }

        // Exact analytic expectations over unit cube V = 1.0 m^3:
        // p * d(eps)/dx * V * dt = 100_000 * 0.2 * 1.0 * 0.01 = 200.0 N*s
        let expected_pg = [p0 * 0.2 * 1.0 * dt, 0.0, 0.0];
        let expected_drag_mom = [-4.0 * dt, 2.0 * dt, -10.0 * dt];
        // drag_w = -( (10*2 + (-4)*(-1) + 2*0.5) + ((-6)*(-0.5) + 2*3 + 8*(-2)) )
        //        = -( (20 + 4 + 1) + (3 + 6 - 16) ) = -(25 - 7) = -18.0 W
        let expected_drag_w = -18.0 * dt;
        // compaction_work = -p * deps_dt * V * dt = -100_000 * (-0.5) * 1.0 * 0.01 = +500.0 J
        let expected_comp_w = -p0 * (-0.5) * 1.0 * dt;

        for d in 0..3 {
            assert!(
                (tracker.p_gradeps_mom[d] - expected_pg[d]).abs() < 1e-10,
                "p_gradeps_mom[{d}]={} vs {}",
                tracker.p_gradeps_mom[d],
                expected_pg[d]
            );
            assert!(
                (tracker.drag_mom_sink[d] - expected_drag_mom[d]).abs() < 1e-14,
                "drag_mom_sink[{d}]={} vs {}",
                tracker.drag_mom_sink[d],
                expected_drag_mom[d]
            );
        }
        assert!((tracker.drag_work_sink - expected_drag_w).abs() < 1e-14);
        assert!((tracker.compaction_work - expected_comp_w).abs() < 1e-10);

        let tot = tracker.total_cons_source();
        assert_eq!(tot.rho, 0.0);
        assert!((tot.rho_u - (expected_pg[0] + expected_drag_mom[0])).abs() < 1e-10);
        assert!((tot.rho_v - (expected_pg[1] + expected_drag_mom[1])).abs() < 1e-10);
        assert!((tot.rho_w - (expected_pg[2] + expected_drag_mom[2])).abs() < 1e-10);
        assert!((tot.rho_e - (expected_drag_w + expected_comp_w)).abs() < 1e-10);

        tracker.reset();
        assert_eq!(tracker.total_cons_source(), ConsVar::ZERO);
    }

    #[test]
    fn solid_mask_excludes_covered_cells() {
        let mesh = make_unit_mesh(4, 4, 4);
        let n_tot = mesh.n_cells_total();
        let eos = IdealGas::air();
        let p0 = 50_000.0;
        let t0 = 300.0;
        let u_intr = eos.prim_to_cons(&PrimVar::new(p0 / (R_GAS * t0), 0.0, 0.0, 0.0, p0, t0));

        let por = PorosityField {
            eps: vec![1.0; n_tot],
            phi: vec![0.0; n_tot],
            deps_dt: vec![-1.0; n_tot],
            ..PorosityField::default()
        };
        let state = CfdState {
            u: vec![u_intr; n_tot],
            u0: vec![u_intr; n_tot],
            rhs: vec![ConsVar::ZERO; n_tot],
        };
        let mut mask = SolidMask {
            solid: vec![false; n_tot],
        };
        let ng = mesh.n_ghost();
        // Mark half of the interior cells (ix < 2) as solid.
        for iz in 0..4 {
            for iy in 0..4 {
                for ix in 0..2 {
                    let c = mesh.idx_raw(ix + ng, iy + ng, iz + ng);
                    mask.solid[c] = true;
                }
            }
        }

        let iff = InterphaseForceField::default();
        let mut tracker = BudgetSourceTracker::new();
        for stage in [RkStage::First, RkStage::Second, RkStage::Third] {
            tracker.accumulate_stage(&mesh, &state, &por, Some(&mask), &eos, &[], &iff, stage, 1.0);
        }

        // Only half the unit cube (V_fluid = 0.5) contributes to compaction work.
        let expected = -p0 * (-1.0) * 0.5;
        assert!(
            (tracker.compaction_work - expected).abs() < 1e-9,
            "compaction_work={} vs {expected}",
            tracker.compaction_work
        );
    }
}
