use sph_cfd::volfrac::CompressibleNozzleState;
use std::f64::consts::{LN_2, PI};

fn close(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        actual.is_finite() && (actual - expected).abs() <= tolerance,
        "expected {expected} ± {tolerance}, got {actual}"
    );
}

fn jet(area: f64, npr: f64) -> CompressibleNozzleState {
    let diameter = 2.0 * (area / PI).sqrt();
    let state = CompressibleNozzleState::from_npr_gas(npr, diameter, 1.0, 5.0, 2.0, 1.0);
    assert!(!state.choked && state.mach_e > 0.0 && state.mach_e < 1.0);
    close(state.p_e, 1.0, f64::EPSILON);
    state
}

fn bisect(mut lo: f64, mut hi: f64, residual: impl Fn(f64) -> f64) -> f64 {
    let checked = |x| {
        let value = residual(x);
        assert!(value.is_finite());
        value
    };
    assert!(checked(lo) > 0.0 && checked(hi) < 0.0);
    for _ in 0..48 {
        let mid = (lo + hi) * 0.5;
        if checked(mid) > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo + hi) * 0.5
}

#[test]
fn single_translating_vane_maximizes_captured_jet_power() {
    let area = 1.0;
    let flow = jet(area, 25.0 / 16.0);
    close(flow.u_e, 2.0, 1e-12);
    close(flow.rho_e, 0.25, 1e-12);

    let power = |speed: f64| {
        let relative = flow.u_e - speed;
        let captured = flow.rho_e * area * relative;
        2.0 * captured * relative * speed
    };
    let h = 1e-5;
    let optimum = bisect(0.1, 1.5, |u| (power(u + h) - power(u - h)) / (2.0 * h));
    close(optimum, 2.0 / 3.0, 2e-9);
    close(power(optimum), 16.0 / 27.0, 1e-11);
}

fn segment(flow: &CompressibleNozzleState, mut omega: f64) -> (f64, f64) {
    const STEPS: usize = 2048;
    let dt = LN_2 / 2.0 / STEPS as f64;
    let mut work = 0.0;
    let rates = |w: f64| (2.0 * flow.mdot_kg_s * (flow.u_e - w) - w, w * w);
    for _ in 0..STEPS {
        let (a1, p1) = rates(omega);
        let (a2, p2) = rates(omega + 0.5 * dt * a1);
        let (a3, p3) = rates(omega + 0.5 * dt * a2);
        let (a4, p4) = rates(omega + dt * a3);
        omega += dt / 6.0 * (a1 + 2.0 * a2 + 2.0 * a3 + a4);
        work += dt / 6.0 * (p1 + 2.0 * p2 + 2.0 * p3 + p4);
    }
    assert!(omega.is_finite() && work.is_finite());
    (omega, work)
}

#[test]
fn continuous_runner_periodic_speeds_and_load_work() {
    let fast = jet(1.0, 25.0 / 16.0);
    let slow = jet(19.0 / 8.0, 400.0 / 361.0);
    close(fast.u_e, 2.0, 1e-12);
    close(slow.u_e, 1.0, 1e-12);
    close(fast.mdot_kg_s, 0.5, 1e-12);
    close(slow.mdot_kg_s, 0.5, 1e-12);

    let cycle = |start| {
        let (switch, first) = segment(&fast, start);
        let (end, second) = segment(&slow, switch);
        (switch, end, first + second)
    };
    let start = bisect(0.0, 1.0, |w| cycle(w).1 - w);
    let (switch, end, work) = cycle(start);

    // Each segment halves the offset from u_e/2: w(t) = u_e/2 + (w(0) - u_e/2) exp(-2t).
    close(start, 2.0 / 3.0, 1e-10);
    close(switch, 5.0 / 6.0, 1e-10);
    close(end, start, 1e-10);
    close(work, 5.0 * LN_2 / 8.0 - 1.0 / 24.0, 1e-10);
}
