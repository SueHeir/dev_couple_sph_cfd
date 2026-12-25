use cfd_eos::{Eos, IdealGas};
use cfd_state::{CfdState, ConsVar, PrimVar};
use field_core::{FvMesh, StructuredMesh, UniformMesh, UniformMeshConfig};
use sph_cfd::volfrac::{
    assemble_granular_exchange_with_dt, DepositionKernel, DragIntegration, GranularDragConfig,
    GranularDragLaw, PeriPoint, PointGranularDrag, PorosityConfig, PorosityField, R_GAS,
};

fn check(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 1e-12,
        "expected {expected}, got {actual}"
    );
}

fn exchange(gas_x: f64, parcels: &[(f64, f64, f64)]) -> (Vec<f64>, ConsVar) {
    let mesh = UniformMesh::from_config(&UniformMeshConfig {
        nx: 3,
        ny: 3,
        nz: 3,
        ng: 1,
        bounds_lo: [0.0; 3],
        bounds_hi: [3.0; 3],
        ..Default::default()
    });
    let n = mesh.n_cells_total();
    let eps = 0.5;
    let eos = IdealGas::air();
    let gas = eos.prim_to_cons(&PrimVar::new(
        0.2,
        gas_x,
        0.0,
        0.0,
        1e5,
        1e5 / (0.2 * R_GAS),
    )) * eps;
    let mut state = CfdState {
        u: vec![gas; n],
        u0: vec![gas; n],
        rhs: vec![ConsVar::ZERO; n],
    };
    let porosity = PorosityField {
        eps: vec![eps; n],
        ..Default::default()
    };
    let mut points = Vec::new();
    let mut laws = Vec::new();
    for (i, &(diameter, volume, velocity_x)) in parcels.iter().enumerate() {
        points.push(PeriPoint {
            id: i as u64 + 1,
            pos: [1.5; 3],
            vel: [velocity_x, 0.0, 0.0],
            volume,
        });
        laws.push(GranularDragLaw::Ergun { diameter });
    }
    let mut forces = Vec::new();
    assemble_granular_exchange_with_dt(
        &mesh,
        &mut state,
        &porosity,
        &eos,
        &points,
        &PointGranularDrag {
            laws,
            default_law: GranularDragLaw::Zero,
            ..Default::default()
        },
        PorosityConfig {
            kernel: DepositionKernel::Trilinear,
            ..Default::default()
        },
        GranularDragConfig {
            viscosity: 0.0001,
            include_pressure_grad: false,
            include_drag_work: true,
            integration: DragIntegration::Explicit,
            ..Default::default()
        },
        0.01,
        &mut forces,
    );
    assert_eq!(forces.len(), parcels.len());
    let center = mesh.n_ghost() + 1;
    let cell = mesh.idx_raw(center, center, center);
    (forces.iter().map(|f| f.drag[0]).collect(), state.rhs[cell])
}

#[test]
fn equal_sauter_diameter_does_not_fix_ergun_drag() {
    let (mono, _) = exchange(1.0, &[(0.1, 0.5, 0.0)]);
    let (mixture, _) = exchange(1.0, &[(0.2, 0.25, 0.0), (1.0 / 15.0, 0.25, 0.0)]);
    // Mean inverse diameter is 10 in both cases; mean inverse square rises from 100 to 125.
    let total: f64 = mixture.iter().sum();
    check(mono[0], 5.0 / 2.0);
    check(total, 43.0 / 16.0);
    check(total - mono[0], 3.0 / 16.0);
}

#[test]
fn opposing_drags_cancel_momentum_but_add_gas_energy() {
    let (drag, rhs) = exchange(0.0, &[(0.1, 17.0 / 114.0, -1.0), (0.2, 40.0 / 114.0, 1.0)]);
    check(drag[0], 85.0 / 114.0);
    check(drag[1], -85.0 / 114.0);
    for momentum in [rhs.rho_u, rhs.rho_v, rhs.rho_w] {
        check(momentum, 0.0);
    }
    check(rhs.rho_e, 85.0 / 57.0);
}
