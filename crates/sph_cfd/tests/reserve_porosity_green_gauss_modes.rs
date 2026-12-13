use field_core::{FvMesh, StructuredMesh, UniformMesh, UniformMeshConfig};
use sph_cfd::volfrac::{compute_porosity_gradient, PorosityField};
use std::f64::consts::{FRAC_1_SQRT_2, PI};

fn fixture() -> (UniformMesh, PorosityField) {
    let mesh = UniformMesh::from_config(&UniformMeshConfig {
        nx: 8,
        ny: 6,
        nz: 4,
        ng: 1,
        bounds_lo: [0.0; 3],
        bounds_hi: [8.0, 12.0, 16.0],
        ..Default::default()
    });
    let mut porosity = PorosityField::default();
    porosity.eps.resize(mesh.n_cells_total(), 0.5);
    (mesh, porosity)
}

fn check_owned(
    mesh: &UniformMesh,
    porosity: &PorosityField,
    tolerance: f64,
    expected: impl Fn(usize, usize, usize) -> [f64; 3],
) {
    let mut gradient = vec![[f64::NAN; 3]; mesh.n_cells_total()];
    compute_porosity_gradient(mesh, porosity, &mut gradient);
    for k in 1..=4 {
        for j in 1..=6 {
            for i in 1..=8 {
                let actual = gradient[mesh.idx_raw(i, j, k)];
                let target = expected(i, j, k);
                for axis in 0..3 {
                    assert!(
                        (actual[axis] - target[axis]).abs() <= tolerance,
                        "raw ({i},{j},{k}), axis {axis}: got {actual:?}, expected {target:?}"
                    );
                }
            }
        }
    }
}

#[test]
fn sinusoidal_mode_matches_discrete_gradient_on_anisotropic_cells() {
    let (mesh, mut porosity) = fixture();
    let phase = |i: usize, j: usize, k: usize| {
        PI * i as f64 / 4.0 + PI * j as f64 / 3.0 + PI * k as f64 / 2.0
    };
    for k in 0..6 {
        for j in 0..8 {
            for i in 0..10 {
                porosity.eps[mesh.idx_raw(i, j, k)] = 0.5 + 0.125 * phase(i, j, k).sin();
            }
        }
    }

    check_owned(&mesh, &porosity, 1e-13, |i, j, k| {
        let scale = 0.125 * phase(i, j, k).cos();
        [
            scale * FRAC_1_SQRT_2,
            scale * 3.0_f64.sqrt() / 4.0,
            scale / 4.0,
        ]
    });
}

#[test]
fn low_y_ghost_changes_only_the_adjacent_owned_y_gradient() {
    let (mesh, mut porosity) = fixture();
    porosity.eps[mesh.idx_raw(3, 0, 2)] = 0.75;

    check_owned(&mesh, &porosity, 1e-14, |i, j, k| {
        if (i, j, k) == (3, 1, 2) {
            [0.0, -1.0 / 16.0, 0.0]
        } else {
            [0.0; 3]
        }
    });
}
