use std::f64::consts::{PI, TAU};

use field_core::{FvMesh, StructuredMesh, UniformMesh, UniformMeshConfig};
use sph_cfd::bed::{deposit_bed_void_fraction, Parcel};

const NG: usize = 2;

fn unit_mesh() -> UniformMesh {
    UniformMesh::from_config(&UniformMeshConfig {
        nx: 16,
        ny: 3,
        nz: 3,
        ng: NG,
        bounds_lo: [0.0; 3],
        bounds_hi: [16.0, 3.0, 3.0],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    })
}

fn parcel(x: f64, v_solid: f64) -> Parcel {
    Parcel {
        center: [x, 1.5, 1.5],
        v_solid,
    }
}

fn assert_close(label: &str, actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-12,
        "{label}: actual={actual}, expected={expected}, absolute error={error:e}"
    );
}

#[test]
fn midpoint_sampling_aliases_mode_19_to_cell_centered_mode_3() {
    let mesh = unit_mesh();
    let parcels: Vec<_> = (0..128)
        .map(|j| {
            let x = (f64::from(j) + 0.5) / 8.0;
            parcel(x, (0.2 + 0.1 * (TAU * 19.0 * x / 16.0).cos()) / 8.0)
        })
        .collect();
    let (eps, _) = deposit_bed_void_fraction(&mesh, &parcels);

    let (mut cosine, mut sine) = (0.0, 0.0);
    for i in 0..16 {
        let solid = 1.0 - eps[mesh.idx_raw(i + NG, NG + 1, NG + 1)];
        let phase = TAU * 3.0 * (i as f64 + 0.5) / 16.0;
        cosine += solid * phase.cos();
        sine += solid * phase.sin();
    }

    // Eight symmetric midpoint phases spaced by d average to sin(8d/2)/(8 sin(d/2)).
    // At i + 1/2, mode 19 adds 2πi + π to mode 3, reversing its sign.
    let half_step = 19.0 * PI / 128.0;
    let window = (8.0 * half_step).sin() / (8.0 * half_step.sin());
    assert_close("mode 3 cosine", (2.0 / 16.0) * cosine, -0.1 * window);
    assert_close("mode 3 sine", (2.0 / 16.0) * sine, 0.0);
}

#[test]
fn translation_averaged_squared_solid_fraction_matches_co_occupancy() {
    let mesh = unit_mesh();
    let (a, b) = (0.125, 0.25);
    let mut total = 0.0;
    for j in 0..64 {
        let t = (f64::from(j) + 0.5) / 64.0;
        let parcels = [parcel(5.0 + t, a), parcel(5.0 + t + 3.0 / 8.0, b)];
        let (eps, _) = deposit_bed_void_fraction(&mesh, &parcels);
        for (cell, void) in eps.into_iter().enumerate() {
            if mesh.is_local_cell(cell) {
                total += (1.0 - void).powi(2);
            }
        }
    }

    // The cross term occurs only for t < 1 - 3/8, exactly 5/8 of the midpoint grid.
    let expected = a * a + b * b + 2.0 * a * b * (5.0 / 8.0);
    assert_close("mean squared-fraction sum", total / 64.0, expected);
}
