use field_core::{UniformMesh, UniformMeshConfig};
use sph_cfd::volfrac::{PipeJetNozzleBc, PipeJetNozzleConfig};
use std::f64::consts::PI;

const AREA: f64 = 49.0 * PI / 64.0;

fn nozzle(center_x: f64, max_vel_scale: f64) -> PipeJetNozzleBc {
    let mesh = UniformMesh::from_config(&UniformMeshConfig {
        nx: 5,
        ny: 5,
        nz: 2,
        ng: 1,
        bounds_lo: [-2.5, -2.5, 0.0],
        bounds_hi: [2.5, 2.5, 2.0],
        ..Default::default()
    });
    let cfg = PipeJetNozzleConfig {
        center_xy: [center_x, 0.0],
        subcell_samples: 2,
        max_vel_scale,
        ..PipeJetNozzleConfig::subsonic(20.0, 7.0 / 8.0, 293.0, 101_325.0, false)
    };
    PipeJetNozzleBc::new(&mesh, 1.0, 1.0, cfg)
}

fn check(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 1e-13,
        "expected {expected}, got {actual}"
    );
}

#[test]
fn centered_cap_reduces_momentum_area_and_clips_only_the_center() {
    let bc = nozzle(0.0, 1.0);
    let q = (AREA / 2.0).sqrt();
    let (mut first, mut second, mut third) = (0.0, 0.0, 0.0);
    for iy in 0..5_usize {
        for ix in 0..5_usize {
            let s = bc.vel_scale(ix, iy);
            // The four quarter-cell samples give 4 hits at the center and 2 per axial neighbor.
            let expected = match ix.abs_diff(2) + iy.abs_diff(2) {
                0 => 1.0,
                1 => q / 2.0,
                _ => 0.0,
            };
            check(s, expected);
            first += s;
            second += s * s;
            third += s * s * s;
        }
    }
    check(first, 1.0 + 2.0 * q);
    check(second, 1.0 + q * q);
    check(third, 1.0 + q * q * q / 2.0);
    check(bc.effective_momentum_area(), 1.0 + q * q);
    assert!(bc.effective_momentum_area() < AREA);
}

#[test]
fn shifted_nozzle_has_distinct_mass_and_momentum_centroids() {
    let bc = nozzle(0.25, 2.0);
    let (mut mass, mut mass_x, mut mass_y) = (0.0, 0.0, 0.0);
    let (mut momentum, mut momentum_x, mut momentum_y) = (0.0, 0.0, 0.0);
    for iy in 0..5 {
        for ix in 0..5 {
            let x = ix as f64 - 2.0;
            let y = iy as f64 - 2.0;
            let s = bc.vel_scale(ix, iy);
            mass += s;
            mass_x += x * s;
            mass_y += y * s;
            momentum += s * s;
            momentum_x += x * s * s;
            momentum_y += y * s * s;
        }
    }
    check(momentum, AREA);
    check(mass_x / mass, 0.25);
    check(mass_y / mass, 0.0);
    check(momentum_x / momentum, 2.0 / 11.0);
    check(momentum_y / momentum, 0.0);
}
