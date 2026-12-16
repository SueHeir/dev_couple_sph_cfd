use sph_cfd::volfrac::CompressibleNozzleState;
use std::f64::consts::TAU;

fn vortex_speeds(r: f64) -> (f64, f64) {
    let p = (1.0 - 1.0 / (4.0 * r * r)).powi(2);
    let state = CompressibleNozzleState::from_npr_gas(1.0 / p, 1.0, p, 1.0, 2.0, 1.0);
    assert!(!state.choked, "choked at r={r}");
    (state.u_e, (2.0 * state.t_e).sqrt())
}

fn assert_close(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 2e-12,
        "got {actual}, expected {expected}"
    );
}

fn bisect(mut lo: f64, mut hi: f64, residual: impl Fn(f64) -> f64) -> f64 {
    let left = residual(lo);
    let right = residual(hi);
    assert!(
        left * right < 0.0,
        "no sign change on [{lo}, {hi}]: {left}, {right}"
    );
    for _ in 0..60 {
        let mid = (lo + hi) / 2.0;
        let value = residual(mid);
        assert!(value.is_finite());
        if value * left > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let root = (lo + hi) / 2.0;
    assert_close(residual(root), 0.0);
    root
}

#[test]
fn guided_sound_return_times() {
    let r = bisect(1.0, 2.0, |r| {
        let (u, c) = vortex_speeds(r);
        TAU * r * (1.0 / (c - u) - 1.0 / (c + u)) - 2.0 * TAU
    });
    let expected_r = (3.0_f64 / 2.0).sqrt();
    assert_close(r, expected_r);

    let (u, c) = vortex_speeds(r);
    let expected_c = (5.0_f64 / 3.0).sqrt();
    let expected_u = (2.0_f64 / 3.0).sqrt();
    assert_close(
        TAU * r / (c - u),
        TAU * expected_r / (expected_c - expected_u),
    );
    assert_close(
        TAU * r / (c + u),
        TAU * expected_r / (expected_c + expected_u),
    );
}

#[test]
fn counterrotating_unit_mode_turning_radii() {
    let residual = |r| {
        let (u, c) = vortex_speeds(r);
        (c - u) / r - 1.0 / 3.0
    };
    let inner = bisect(1.0, 2.0, residual);
    let outer = bisect(2.0, 4.0, residual);
    assert!(inner < outer);

    // With x = 1/r², the turning condition gives 27x² - 24x + 2 = 0.
    assert_close(inner, 3.0 / (4.0 + 10.0_f64.sqrt()).sqrt());
    assert_close(outer, 3.0 / (4.0 - 10.0_f64.sqrt()).sqrt());
}
