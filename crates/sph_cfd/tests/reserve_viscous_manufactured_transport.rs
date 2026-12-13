use cfd_eos::{Eos, IdealGas, Prandtl, TransportModel, Viscosity};
use cfd_solver::ViscousScratch;
use cfd_state::{CfdState, ConsVar, EddyViscosity, PrimVar, TurbulentPrandtl};
use field_core::{FieldData, FvMesh, StructuredMesh, UniformMesh, UniformMeshConfig};
use sph_cfd::volfrac::{turbulence::assemble_volume_averaged_viscous_soa, PorosityField};

fn mesh() -> UniformMesh {
    UniformMesh::from_config(&UniformMeshConfig {
        nx: 5,
        ny: 5,
        nz: 5,
        ng: 2,
        bounds_lo: [-2.5; 3],
        bounds_hi: [2.5; 3],
        ..Default::default()
    })
}

fn assemble(
    mesh: &UniformMesh,
    gas: &IdealGas,
    eddy: Option<&EddyViscosity>,
    field: impl Fn(f64, f64) -> (f64, f64, f64),
) -> CfdState {
    let n = mesh.n_cells_total();
    let mut state = CfdState::default();
    state.resize(n);
    state.rhs.fill(ConsVar::ZERO);
    let mut por = PorosityField::default();
    por.resize(n);
    for c in 0..n {
        let point = mesh.cell_centroid(c);
        let (eps, u, temp) = field(point[0], point[1]);
        let prim = PrimVar::new(1.0, u, 0.0, 0.0, gas.r_gas * temp, temp);
        por.eps[c] = eps;
        state.u[c] = gas.prim_to_cons(&prim) * eps;
    }
    assemble_volume_averaged_viscous_soa(
        mesh,
        &mut state,
        &por,
        eddy,
        gas,
        TransportModel::from_resources(Viscosity::Constant(0.125), Prandtl(0.5)),
        TurbulentPrandtl(1.0),
        &mut ViscousScratch::default(),
    );
    state
}

fn check_center(mesh: &UniformMesh, state: &CfdState, expected: impl Fn(f64) -> (f64, f64)) {
    let ng = mesh.n_ghost();
    for k in 1..=3 {
        for j in 1..=3 {
            for i in 1..=3 {
                let c = mesh.idx_raw(i + ng, j + ng, k + ng);
                let rhs = &state.rhs[c];
                let (momentum, energy) = expected(mesh.cell_centroid(c)[1]);
                for (name, actual, want, tol) in [
                    ("rho", rhs.rho, 0.0, 1e-12),
                    ("rho_u", rhs.rho_u, momentum, 1e-12),
                    ("rho_v", rhs.rho_v, 0.0, 1e-12),
                    ("rho_w", rhs.rho_w, 0.0, 1e-12),
                    ("rho_e", rhs.rho_e, energy, 1e-8),
                ] {
                    assert!(
                        (actual - want).abs() <= tol,
                        "{name} at ({i}, {j}, {k}): got {actual}, expected {want} within {tol}"
                    );
                }
            }
        }
    }
}

#[test]
fn linear_shear_with_porosity_gradient_transports_momentum_and_work() {
    let mesh = mesh();
    let gas = IdealGas::air();
    let state = assemble(&mesh, &gas, None, |_, y| {
        (0.5 + y / 32.0, 2.0 + 3.0 * y, 300.0)
    });

    check_center(&mesh, &state, |y| {
        let eps = 0.5 + y / 32.0;
        let momentum = 3.0 / 256.0;
        let work = 9.0 * eps / 8.0 + momentum * (2.0 + 3.0 * y);
        (momentum, work)
    });
}

#[test]
fn quadratic_temperature_conducts_heat_with_molecular_and_eddy_viscosity() {
    let mesh = mesh();
    let gas = IdealGas::air();
    let mut eddy = EddyViscosity::default();
    eddy.resize(mesh.n_cells_total());
    eddy.mu_t.fill(0.25);
    eddy.k.fill(0.0);
    let state = assemble(&mesh, &gas, Some(&eddy), |x, _| {
        (0.625, 0.0, 300.0 + 2.0 * x * x)
    });

    let cp = gas.gamma * gas.r_gas / (gas.gamma - 1.0);
    check_center(&mesh, &state, |_| (0.0, 1.25 * cp));
}
