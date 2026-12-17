use sph_cfd::volfrac::CompressibleNozzleState;
use std::f64::consts::{PI, TAU};

const D: f64 = 0.02;
const A: f64 = PI * D * D / 4.0;
const P: f64 = 120_000.0;
const R: f64 = 200.0;
const T_REF: f64 = 500.0;
const N: usize = 4096;

fn sample(x: f64, t0: f64) -> (f64, f64, bool) {
    let b = (1.0 - x * x).powi(2);
    let state = CompressibleNozzleState::from_npr_gas(1.0 / b, D, P * b, t0, 2.0, R);
    let m = state.mdot_kg_s * (R * T_REF).sqrt() / (2.0 * A * P);
    let thrust = state.thrust_n / (A * P);
    assert!(m.is_finite() && thrust.is_finite(), "x={x}, t0={t0}");
    (m, thrust, state.choked)
}

fn check(actual: f64, expected: f64) {
    assert!(
        actual.is_finite() && (actual - expected).abs() <= 1e-11,
        "expected {expected}, got {actual}"
    );
}

#[test]
fn mean_flow_and_thrust_across_choking() {
    let sqrt3 = 3.0_f64.sqrt();
    let h = 0.5 / N as f64;
    let mut flow_sum = 0.0;
    let mut thrust_sum = 0.0;

    for start in [0.5, 1.0] {
        for i in 0..=N {
            let y = start + i as f64 * h;
            let (m, thrust, choked) = sample(y / sqrt3, T_REF);
            if y != 1.0 {
                assert_eq!(choked, y > 1.0, "y={y}");
            }
            let weight = match i {
                0 | N => 1.0,
                _ if i % 2 == 0 => 2.0,
                _ => 4.0,
            };
            flow_sum += weight * m;
            thrust_sum += weight * thrust;
        }
    }

    check(flow_sum * h / 3.0, 121.0 / (192.0 * sqrt3));
    check(thrust_sum * h / 3.0, 245.0 / 288.0);
}

#[test]
fn signed_flow_pressure_loop_reverses_with_temperature_phase() {
    let step = TAU / N as f64;
    let expected = 86_327.0 * PI / 5_971_968.0;
    for (q, target) in [(0.25, expected), (-0.25, -expected)] {
        let mut sum = 0.0;
        for i in 0..N {
            let theta = i as f64 * step;
            let (sin, cos) = theta.sin_cos();
            let x = (2.0 + cos) / 6.0;
            let t0 = T_REF / (1.0 + q * sin).powi(2);
            let (m, _, choked) = sample(x, t0);
            assert!(!choked, "theta={theta}, q={q}");
            let db_dtheta = 2.0 * x * (1.0 - x * x) * sin / 3.0;
            sum += m * db_dtheta;
        }
        check(sum * step, target);
    }
}
