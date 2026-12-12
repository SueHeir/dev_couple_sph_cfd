use sph_cfd::drag::{beta_for, SeamMode};

fn assert_close(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 1e-12 * expected.abs(),
        "expected {expected}, got {actual}"
    );
}

#[test]
fn doubling_diameter_at_fixed_reynolds_quarters_beta() {
    let (eps, rho, mu) = (0.4, 1000.0, 0.001);
    let (d1, u1) = (0.002, 0.1);
    let (d2, u2) = (0.004, 0.05);
    assert_close(rho * u1 * d1 / mu, 200.0);
    assert_close(rho * u2 * d2 / mu, 200.0);

    for (macdonald, expected) in [(true, 94_500.0), (false, 86_250.0)] {
        let mode = SeamMode {
            macdonald,
            ..Default::default()
        };
        let first = beta_for(mode, eps, rho, mu, d1, u1);
        let second = beta_for(mode, eps, rho, mu, d2, u2);
        assert_close(first, expected);
        assert_close(second, first / 4.0);
    }
}

#[test]
fn speed_difference_separates_inertial_and_viscous_drag() {
    let (eps, rho, mu, d, u) = (0.5, 1000.0, 0.001, 0.001, 0.08);
    for (macdonald, viscous, inertial) in [
        (true, 180.0 * 500.0, 1.8 * 40_000.0),
        (false, 150.0 * 500.0, 1.75 * 40_000.0),
    ] {
        let mode = SeamMode {
            macdonald,
            ..Default::default()
        };
        let slow = beta_for(mode, eps, rho, mu, d, u);
        let fast = beta_for(mode, eps, rho, mu, d, 2.0 * u);
        let increment = fast - slow;
        assert_close(increment, inertial);
        assert_close(slow - increment, viscous);
    }
}
