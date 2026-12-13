use cfd_eos::{Eos, IdealGas, Prandtl, TransportModel, Viscosity};
use cfd_solver::ViscousScratch;
use cfd_state::{CfdState, ConsVar, PrimVar, TurbulentPrandtl};
use field_core::{FieldData, FvMesh, StructuredMesh, UniformMesh, UniformMeshConfig};
use sph_cfd::volfrac::{turbulence::assemble_volume_averaged_viscous_soa, PorosityField};

const N: usize = 4;
const NG: usize = 2;
const C: [f64; N] = [1.0, 0.0, -1.0, 0.0];
const P: [f64; N] = [1.0, -1.0, 1.0, -1.0];
const TOL: f64 = 1e-12;

fn check_shear(porosity_mode: [f64; N], velocity: [f64; N], expected: impl Fn(usize) -> f64) {
    let mesh = UniformMesh::from_config(&UniformMeshConfig {
        nx: N,
        ny: N,
        nz: N,
        ng: NG,
        bounds_lo: [0.0; 3],
        bounds_hi: [N as f64; 3],
        ..Default::default()
    });
    let gas = IdealGas::air();
    let mut state = CfdState::default();
    let mut por = PorosityField::default();
    state.resize(mesh.n_cells_total());
    state.rhs.fill(ConsVar::ZERO);
    por.resize(mesh.n_cells_total());

    let raw = 0..N + 2 * NG;
    for x in raw.clone() {
        let i = (x + N - NG) % N;
        let eps = 0.5 + porosity_mode[i] / 4.0;
        let prim = PrimVar::new(1.0, 0.0, velocity[i], 0.0, gas.r_gas * 300.0, 300.0);
        let conserved = gas.prim_to_cons(&prim) * eps;
        for y in raw.clone() {
            for z in raw.clone() {
                let cell = mesh.idx_raw(x, y, z);
                por.eps[cell] = eps;
                state.u[cell] = conserved;
            }
        }
    }

    assemble_volume_averaged_viscous_soa(
        &mesh,
        &mut state,
        &por,
        None,
        &gas,
        TransportModel::from_resources(Viscosity::Constant(0.125), Prandtl::AIR),
        TurbulentPrandtl::AIR,
        &mut ViscousScratch::default(),
    );

    let mut sum = 0.0;
    for k in 0..N {
        for j in 0..N {
            for i in 0..N {
                let rhs = state.rhs[mesh.idx_raw(i + NG, j + NG, k + NG)];
                for (name, actual, want) in [
                    ("rho", rhs.rho, 0.0),
                    ("rho_u", rhs.rho_u, 0.0),
                    ("rho_v", rhs.rho_v, expected(i)),
                    ("rho_w", rhs.rho_w, 0.0),
                ] {
                    assert!(
                        (actual - want).abs() <= TOL,
                        "{name} RHS at ({i}, {j}, {k}): got {actual}, expected {want}"
                    );
                }
                sum += rhs.rho_v;
            }
        }
    }
    assert!(sum.abs() <= TOL, "interior rho_v RHS sum: {sum}");
}

#[test]
fn nyquist_porosity_cancels_at_faces_for_quarter_wave_shear() {
    check_shear(P, C, |i| -C[i] / 8.0);
}

#[test]
fn quarter_wave_porosity_adds_a_sideband_to_nyquist_shear() {
    check_shear(C, P, |i| -P[i] / 4.0 - C[i] / 16.0);
}
