use sph_cfd::volfrac::CompressibleNozzleState;
use std::f64::consts::PI;

fn ramjet(x: f64, recovery: f64, t0: f64, choked: bool) -> (f64, CompressibleNozzleState) {
    let n =
        CompressibleNozzleState::from_npr_gas(recovery * x * x, 2.0 / PI.sqrt(), 1.0, t0, 2.0, 1.0);
    assert_eq!(n.choked, choked, "x={x}, recovery={recovery}");
    assert!([
        n.mdot_kg_s,
        n.mach_e,
        n.u_e,
        n.t_e,
        n.p_e,
        n.rho_e,
        n.p0_e,
        n.thrust_n,
        n.gamma,
        n.r_gas,
        n.p_amb,
        n.t0
    ]
    .into_iter()
    .all(f64::is_finite));
    assert!(n.mdot_kg_s > 0.0);
    let s = n.thrust_n / n.mdot_kg_s - 2.0 * (x - 1.0).sqrt();
    assert!(s.is_finite());
    (s, n)
}

fn close(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "got {actual}, expected {expected} within {tolerance}"
    );
}

#[test]
fn unchoked_specific_thrust_peaks_at_cube_root_of_exit_stagnation_temperature() {
    let s = |x| ramjet(x, 1.0, 125.0 / 64.0, false).0;
    let h = 1e-5;
    let derivative = |x: f64| {
        let slope = (s(x + h) - s(x - h)) / (2.0 * h);
        assert!(slope.is_finite());
        slope
    };
    let (mut lo, mut hi) = (1.1, 1.45);
    let endpoints = (s(lo), s(hi));
    assert!(derivative(lo) > 0.0 && derivative(hi) < 0.0);
    for _ in 0..45 {
        let mid = (lo + hi) / 2.0;
        if derivative(mid) > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let x = (lo + hi) / 2.0;
    let peak = s(x);
    close(x, 5.0 / 4.0, 2e-9);
    close(peak, 1.0 / 4.0, 1e-12);
    assert!(endpoints.0 < peak && endpoints.1 < peak);
}

#[test]
fn choked_pressure_thrust_cancels_momentum_deficit_at_three_quarters_recovery() {
    let evaluate = |r| ramjet(2.0, r, 64.0 / 27.0, true);
    let (mut lo, mut hi) = (5.0 / 8.0, 7.0 / 8.0);
    close(evaluate(lo).0, -2.0 / 15.0, 1e-12);
    close(evaluate(hi).0, 2.0 / 21.0, 1e-12);
    for _ in 0..48 {
        let mid = (lo + hi) / 2.0;
        if evaluate(mid).0 < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let recovery = (lo + hi) / 2.0;
    let (s, n) = evaluate(recovery);
    close(recovery, 3.0 / 4.0, 1e-12);
    close(s, 0.0, 1e-12);
    close(n.p_e, 4.0 / 3.0, 1e-12);
    close(n.u_e, 16.0 / 9.0, 1e-12);
    close((n.p_e - 1.0) / n.mdot_kg_s, 2.0 - n.u_e, 1e-12);
}
