use cfd_eos::{Eos, IdealGas, Prandtl, Viscosity};
use cfd_solver::diffusive_lambda_turbulent;
use cfd_state::{CfdState, ConsVar, EddyViscosity, PrimVar, TurbulentPrandtl};
use field_core::{FvMesh, StructuredMesh, UniformMesh, UniformMeshConfig};
use sph_cfd::volfrac::{max_volume_averaged_diffusive_lambda, PorosityField};

const MU: f64 = 1.81e-5;
const RHO: f64 = 1.2;

fn lambda(mu_t: f64) -> f64 {
    diffusive_lambda_turbulent(
        MU,
        mu_t,
        RHO,
        IdealGas::air().gamma,
        Prandtl::AIR,
        TurbulentPrandtl::AIR,
        [1.0, 2.0, 4.0],
    )
}

fn measured_max([i, j, k]: [usize; 3]) -> f64 {
    let mesh = UniformMesh::from_config(&UniformMeshConfig {
        nx: 4,
        ny: 4,
        nz: 4,
        ng: 1,
        bounds_lo: [0.0; 3],
        bounds_hi: [4.0, 8.0, 16.0],
        ..Default::default()
    });
    let n = mesh.n_cells_total();
    let gas = IdealGas::air();
    let intrinsic = gas.prim_to_cons(&PrimVar::new(RHO, 0.0, 0.0, 0.0, 101_325.0, 293.0));
    let mut eps = vec![0.25; n];
    eps[mesh.idx_raw(0, 1, 1)] = 1.0;
    let u: Vec<_> = eps.iter().map(|&e| intrinsic * e).collect();
    let state = CfdState {
        u0: u.clone(),
        u,
        rhs: vec![ConsVar::ZERO; n],
    };
    let por = PorosityField {
        phi: eps.iter().map(|&e| 1.0 - e).collect(),
        eps,
        solid_vol: vec![0.0; n],
        deps_dt: vec![0.0; n],
    };
    let mut eddy = EddyViscosity {
        mu_t: vec![0.0; n],
        k: vec![0.0; n],
    };
    eddy.mu_t[mesh.idx_raw(i, j, k)] = 8.0 * MU;

    max_volume_averaged_diffusive_lambda(
        &mesh,
        &state,
        &por,
        Some(&eddy),
        &gas,
        Viscosity::Constant(MU),
        Prandtl::AIR,
        TurbulentPrandtl::AIR,
    )
}

fn assert_relative(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 1e-13 * expected.abs(),
        "actual={actual:.17e}, expected={expected:.17e}"
    );
}

#[test]
fn distinct_faces_of_one_cell_combine_extrema() {
    assert_relative(measured_max([1, 0, 1]), 2.5 * lambda(4.0 * MU));
}

#[test]
fn different_cells_keep_face_extrema_separate() {
    let actual = measured_max([5, 4, 4]);
    let turbulent = lambda(4.0 * MU);
    assert_relative(actual, (2.5 * lambda(0.0)).max(turbulent));
    assert!(actual < 2.5 * turbulent);
}
