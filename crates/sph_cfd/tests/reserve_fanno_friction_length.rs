use sph_cfd::volfrac::CompressibleNozzleState;
use std::f64::consts::PI;

fn nozzle(npr: f64, ambient: f64) -> CompressibleNozzleState {
    CompressibleNozzleState::from_npr_gas(npr, 2.0 / PI.sqrt(), ambient, 3.0, 2.0, 1.0)
}

fn check(actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-12,
        "got {actual}, expected {expected}, error {error:e}"
    );
}

#[test]
fn unit_flux_fanno_path_recovers_friction_length() {
    let momentum = |u: f64| {
        let t = 3.0 - u * u / 4.0;
        let ambient = t / u;
        let state = nozzle((3.0 / t).powi(2), ambient);
        check(state.mdot_kg_s, 1.0);
        check(state.u_e, u);
        ambient + state.thrust_n
    };

    const PANELS: usize = 2048;
    let h = 1.0 / PANELS as f64;
    let start = momentum(1.0);
    let end = momentum(2.0);
    let mut sum = start + end / 4.0;
    for i in 1..PANELS {
        let u = 1.0 + i as f64 * h;
        let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
        sum += weight * momentum(u) / (u * u);
    }
    let integral = h * sum / 3.0;
    let length = 2.0 * start - end - 2.0 * integral;
    let expected = 9.0 / 4.0 - 1.5 * 2.0_f64.ln();
    let error = (length - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-11,
        "length {length}, expected {expected}, error {error:e}"
    );
}

#[test]
fn fixed_stagnation_pressure_root_has_expected_losses_to_sonic_state() {
    let inlet = |p: f64| nozzle((32.0 / 13.0) / p, p);
    let residual = |p| {
        let r = inlet(p).mdot_kg_s - 1.0;
        assert!(r.is_finite());
        r
    };
    let (mut lo, mut hi) = (1.1, 2.0);
    assert!(residual(lo) > 0.0 && residual(hi) < 0.0);
    for _ in 0..60 {
        let mid = (lo + hi) / 2.0;
        if residual(mid) > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }

    let p = (lo + hi) / 2.0;
    let state = inlet(p);
    assert!(!state.choked);
    check(state.mdot_kg_s, 1.0);
    check(p, 13.0 / 8.0);
    check(state.p_e, 13.0 / 8.0);
    check(state.u_e, 1.5);
    check(state.t_e, 39.0 / 16.0);

    let sonic = nozzle(9.0 / 4.0, 1.0);
    assert!(sonic.choked);
    check(sonic.mach_e, 1.0);
    check(sonic.mdot_kg_s, 1.0);
    check(sonic.p_e, 1.0);
    check(sonic.t_e, 2.0);
    check(sonic.u_e, 2.0);

    let entropy_gain = 2.0 * (sonic.t_e / state.t_e).ln() - (sonic.p_e / state.p_e).ln();
    check(entropy_gain, (128.0_f64 / 117.0).ln());
    let momentum_loss = (p + state.thrust_n) - (1.0 + sonic.thrust_n);
    check(momentum_loss, 1.0 / 8.0);
}
