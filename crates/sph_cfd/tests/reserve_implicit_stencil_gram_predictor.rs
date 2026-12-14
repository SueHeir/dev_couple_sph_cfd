use cfd_eos::{Eos, IdealGas};
use cfd_state::{CfdState, ConsVar, PrimVar};
use field_core::{FvMesh, StructuredMesh, UniformMesh, UniformMeshConfig};
use sph_cfd::volfrac::{
    assemble_granular_exchange_with_dt, DepositionKernel, DragIntegration, GranularDragConfig,
    GranularDragLaw, PeriPoint, PointGranularDrag, PorosityConfig, PorosityField, R_GAS,
};

#[track_caller]
fn check(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 1e-11,
        "expected {expected}, got {actual}"
    );
}

fn force(s: f64, m: f64, q: f64, volume: f64) -> f64 {
    let w = 2.0 * s / (1.0 + (1.0 + 7.0 * q * s / m).sqrt());
    1.75 * volume * w * w
}

fn parcel(id: u64, x: f64, volume: f64) -> PeriPoint {
    PeriPoint {
        id,
        pos: [x, 2.5, 2.5],
        vel: [0.0; 3],
        volume,
    }
}

fn check_exchange(
    gas_x: f64,
    points: &[PeriPoint],
    mass_rhs: [f64; 2],
    momentum_rhs: [f64; 2],
    expected_forces: &[f64],
    expected_sinks: [f64; 2],
) {
    let mesh = UniformMesh::from_config(&UniformMeshConfig {
        nx: 6,
        ny: 6,
        nz: 6,
        ng: 1,
        bounds_lo: [0.0; 3],
        bounds_hi: [6.0; 3],
        ..Default::default()
    });
    let n = mesh.n_cells_total();
    let eos = IdealGas::air();
    let gas = eos.prim_to_cons(&PrimVar::new(1.0, gas_x, 0.0, 0.0, 1e5, 1e5 / R_GAS));
    let mut state = CfdState {
        u: vec![gas; n],
        u0: vec![gas; n],
        rhs: vec![ConsVar::ZERO; n],
    };
    let base = mesh.n_ghost() + 2;
    let cells = [base, base + 1].map(|i| mesh.idx_raw(i, base, base));
    for (i, c) in cells.into_iter().enumerate() {
        state.rhs[c].rho = mass_rhs[i];
        state.rhs[c].rho_u = momentum_rhs[i];
    }
    let mut forces = Vec::new();
    assemble_granular_exchange_with_dt(
        &mesh,
        &mut state,
        &PorosityField {
            eps: vec![1.0; n],
            ..Default::default()
        },
        &eos,
        points,
        &PointGranularDrag::uniform(GranularDragLaw::Ergun { diameter: 1.0 }),
        PorosityConfig {
            kernel: DepositionKernel::Trilinear,
            ..Default::default()
        },
        GranularDragConfig {
            viscosity: 0.01,
            include_pressure_grad: false,
            include_drag_work: false,
            integration: DragIntegration::PointImplicit,
            corrupt_eps_power: false,
            ..Default::default()
        },
        1.0,
        &mut forces,
    );

    assert_eq!(forces.len(), expected_forces.len());
    for (f, &expected) in forces.iter().zip(expected_forces) {
        check(f.drag[0], expected);
        check(f.drag[1], 0.0);
        check(f.drag[2], 0.0);
    }
    for (i, c) in cells.into_iter().enumerate() {
        check(state.rhs[c].rho, mass_rhs[i]);
        check(state.rhs[c].rho_u - momentum_rhs[i], expected_sinks[i]);
    }
}

#[test]
fn overlapping_stencils_use_gram_fractions_in_either_order() {
    let mut points = [parcel(1, 2.75, 0.25), parcel(2, 3.25, 0.5)];
    // The weight rows have squared norm 5/8 and mutual dot product 3/8.
    let a = force(2.0, 1.0, 11.0 / 32.0, 0.25);
    let b = force(2.0, 1.0, 13.0 / 32.0, 0.5);
    let sinks = [-(0.75 * a + 0.25 * b), -(0.25 * a + 0.75 * b)];
    check_exchange(2.0, &points, [0.0; 2], [0.0; 2], &[a, b], sinks);
    points.reverse();
    check_exchange(2.0, &points, [0.0; 2], [0.0; 2], &[b, a], sinks);
}

#[test]
fn equal_gathered_mass_and_momentum_can_predict_different_speeds() {
    let points = [parcel(1, 2.75, 0.5)];
    // Predicted cell masses (1, 3) give velocity pairs (4, 0) and (2, 2).
    for (momentum, speed) in [([4.0, 0.0], 3.0), ([2.0, 6.0], 2.0)] {
        let f = force(speed, 1.5, 5.0 / 16.0, 0.5);
        check_exchange(
            0.0,
            &points,
            [0.0, 2.0],
            momentum,
            &[f],
            [-0.75 * f, -0.25 * f],
        );
    }
}
