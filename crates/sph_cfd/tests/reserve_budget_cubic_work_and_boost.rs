use cfd_eos::{Eos, IdealGas};
use cfd_solver::RkStage;
use cfd_state::{CfdState, ConsVar, PrimVar};
use field_core::{FvMesh, UniformMesh, UniformMeshConfig};
use sph_cfd::volfrac::{
    BudgetSourceTracker, InterphaseForceField, PeriPoint, PointForce, PorosityField, R_GAS,
};

const STAGES: [(RkStage, f64); 3] = [
    (RkStage::First, 0.0),
    (RkStage::Second, 1.0),
    (RkStage::Third, 0.5),
];

fn unit_cube() -> (UniformMesh, CfdState, PorosityField, IdealGas) {
    let mesh = UniformMesh::from_config(&UniformMeshConfig {
        nx: 4,
        ny: 4,
        nz: 4,
        ng: 1,
        bounds_lo: [0.0; 3],
        bounds_hi: [1.0; 3],
        ..Default::default()
    });
    let n = mesh.n_cells_total();
    let eos = IdealGas::air();
    let eps = 0.5;
    let intrinsic = eos.prim_to_cons(&PrimVar::new(
        8.0 / (R_GAS * 300.0),
        0.0,
        0.0,
        0.0,
        8.0,
        300.0,
    ));
    let state = CfdState {
        u: vec![intrinsic * eps; n],
        u0: vec![intrinsic * eps; n],
        rhs: vec![ConsVar::ZERO; n],
    };
    let por = PorosityField {
        eps: vec![eps; n],
        phi: vec![1.0 - eps; n],
        deps_dt: vec![0.0; n],
        ..Default::default()
    };
    (mesh, state, por, eos)
}

#[track_caller]
fn close(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 1e-12,
        "expected {expected}, got {actual}"
    );
}

#[test]
fn cubic_compaction_integrates_to_one_quarter() {
    let (mesh, state, mut por, eos) = unit_cube();
    let forces = InterphaseForceField::default();
    let mut budget = BudgetSourceTracker::new();
    for (stage, t) in STAGES {
        por.deps_dt.fill(-t.powi(3) / 8.0);
        budget.accumulate_stage(&mesh, &state, &por, None, &eos, &[], &forces, stage, 1.0);
    }
    let total = budget.total_cons_source();
    close(budget.compaction_work, 0.25);
    close(total.rho_e, 0.25);
    close(total.rho_u, 0.0);
    close(total.rho_v, 0.0);
    close(total.rho_w, 0.0);
}

fn drag_budget(boost: [f64; 3]) -> BudgetSourceTracker {
    let (mesh, state, por, eos) = unit_cube();
    let mut budget = BudgetSourceTracker::new();
    for (stage, t) in STAGES {
        let point = PeriPoint {
            id: 1,
            pos: [0.5; 3],
            vel: [t * t + boost[0], 1.0 + boost[1], boost[2]],
            volume: 1e-4,
        };
        let mut forces = InterphaseForceField::default();
        forces.forces.push(PointForce {
            drag: [t, 2.0, 0.0],
            pressure_grad: [0.0; 3],
        });
        forces.total_cfd_drag_sink = [-t, -2.0, 0.0];
        budget.accumulate_stage(
            &mesh,
            &state,
            &por,
            None,
            &eos,
            &[point],
            &forces,
            stage,
            1.0,
        );
    }
    budget
}

#[test]
fn velocity_boost_adds_boost_dot_impulse_to_cubic_drag_work() {
    let base = drag_budget([0.0; 3]);
    let boosted = drag_budget([2.0, -3.0, 4.0]);
    for budget in [&base, &boosted] {
        let total = budget.total_cons_source();
        close(total.rho_u, -0.5);
        close(total.rho_v, -2.0);
        close(total.rho_w, 0.0);
        for (actual, expected) in budget.drag_mom_sink.into_iter().zip([-0.5, -2.0, 0.0]) {
            close(actual, expected);
        }
    }
    close(base.drag_work_sink, -2.25);
    close(base.total_cons_source().rho_e, -2.25);
    close(boosted.drag_work_sink - base.drag_work_sink, 5.0);
    close(
        boosted.total_cons_source().rho_e - base.total_cons_source().rho_e,
        5.0,
    );
}
