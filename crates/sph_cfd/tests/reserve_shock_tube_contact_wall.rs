//! Algebraic state matching for gamma = 2, not a transient CFD simulation.

use sph_cfd::volfrac::CompressibleNozzleState;
use std::f64::consts::PI;

fn exit(npr: f64, p: f64, t0: f64) -> CompressibleNozzleState {
    let state = CompressibleNozzleState::from_npr_gas(npr, 2.0 / PI.sqrt(), p, t0, 2.0, 1.0);
    assert!(!state.choked, "choked at NPR={npr}, p={p}");
    state
}

fn close(actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 2e-12,
        "{actual} != {expected}, error={error}"
    );
}

fn bisect(mut lo: f64, mut hi: f64, residual: impl Fn(f64) -> f64) -> f64 {
    let left = residual(lo);
    let right = residual(hi);
    assert!(
        left.is_finite() && right.is_finite() && left * right < 0.0,
        "unbracketed residuals: {left}, {right}"
    );
    for _ in 0..60 {
        let mid = (lo + hi) / 2.0;
        let value = residual(mid);
        assert!(value.is_finite());
        if (value > 0.0) == (left > 0.0) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo + hi) / 2.0
}

#[test]
fn expansion_matches_right_shock_at_contact() {
    let expansion = |p: f64| {
        let a = 4.0 * (p / 30.0).powf(0.25);
        let u = 2.0 * (5.0 - a);
        exit(
            (1.0 + u * u / (2.0 * a * a)).powi(2),
            p,
            a * a / 2.0 + u * u / 4.0,
        )
    };
    let mismatch = |p: f64| {
        let hugoniot = (p - 6.0) * (2.0 / (9.0 * (p + 2.0))).sqrt();
        expansion(p).u_e - hugoniot
    };
    let p = bisect(24.0, 36.0, mismatch);
    let left = expansion(p);
    close(mismatch(p), 0.0);
    close(p, 30.0);
    close(left.p_e, 30.0);
    close(left.u_e, 2.0);
    close(left.rho_e, 15.0 / 4.0);

    let rho_right = 3.0 * (3.0 * p + 6.0) / (p + 18.0);
    close(rho_right, 6.0);
    let incident_speed = rho_right * left.u_e / (rho_right - 3.0);
    close(incident_speed, 4.0);
}

#[test]
fn reflected_shock_stops_flow_at_fixed_wall() {
    let reflected = |v: f64| {
        let incoming = 2.0 + v;
        let p = 30.0 + 12.0 * incoming;
        let t = 5.0 + (incoming * incoming - v * v) / 4.0;
        exit((1.0 + v * v / (4.0 * t)).powi(2), p, t + v * v / 4.0)
    };
    let mismatch = |v: f64| reflected(v).mdot_kg_s - 6.0 * (2.0 + v);
    let v = bisect(2.0, 4.0, mismatch);
    let wall = reflected(v);
    close(mismatch(v), 0.0);
    close(v, 3.0);
    close(wall.p_e, 90.0);
    close(wall.rho_e, 10.0);
    close(wall.u_e - v, 0.0);

    let meeting_time = (4.0 + v) / (2.0 + v);
    let front = 4.0 - v * (meeting_time - 1.0);
    close(meeting_time, 7.0 / 5.0);
    close(front, 2.0 * meeting_time);
    close(front, 14.0 / 5.0);
}
