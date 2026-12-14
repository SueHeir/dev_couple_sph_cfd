use sph_cfd::drag::{ergun_beta, macdonald_beta};
use std::f64::consts::PI;

const R: f64 = 2.0;
const H: f64 = 0.5;
const EPS: f64 = 0.5;
const RHO: f64 = 2.0;
const MU: f64 = 0.01;
const D: f64 = 0.25;

type Beta = fn(f64, f64, f64, f64, f64) -> f64;
const CASES: [(&str, Beta, f64, f64); 2] = [
    ("Ergun", ergun_beta, 12.0, 7.0),
    ("MacDonald", macdonald_beta, 14.4, 7.2),
];

fn radial_gauss(f: impl Fn(f64) -> f64) -> f64 {
    let mid = R / 2.0;
    let offset = mid * (3.0_f64 / 5.0).sqrt();
    mid * (5.0 * f(mid - offset) + 8.0 * f(mid) + 5.0 * f(mid + offset)) / 9.0
}

fn check(model: &str, quantity: &str, actual: f64, expected: f64, tolerance: f64) {
    let relative_error = ((actual - expected) / expected).abs();
    assert!(
        relative_error <= tolerance,
        "{model} {quantity}: got {actual}, expected {expected}, relative error {relative_error:e} exceeds {tolerance:e}"
    );
}

#[test]
fn combined_slip_load_and_torque() {
    for (model, beta, a, b) in CASES {
        let drag = |r: f64| {
            let radial = 3.0 * r;
            let tangential = 4.0 * r;
            let coefficient = beta(EPS, RHO, MU, D, radial.hypot(tangential));
            (coefficient * radial, coefficient * tangential)
        };
        let load = PI * radial_gauss(|r| r * r * drag(r).0);
        let torque = 2.0 * PI * H * radial_gauss(|r| r * r * drag(r).1);

        let q = a * R.powi(4) / 4.0 + 5.0 * b * R.powi(5) / 5.0;
        check(model, "load", load, 3.0 * PI * q, 1e-12);
        check(model, "torque", torque, 8.0 * PI * H * q, 1e-12);
    }
}

#[test]
fn pure_rotation_half_speed_time() {
    const INERTIA: f64 = 10.0;
    const INITIAL: f64 = 3.0;
    const PANELS: u32 = 1024;
    let half = INITIAL / 2.0;
    let step = (INITIAL - half) / f64::from(PANELS);

    for (model, beta, a, b) in CASES {
        let integrand = |omega: f64| {
            let torque = 2.0
                * PI
                * H
                * radial_gauss(|r| r.powi(3) * omega * beta(EPS, RHO, MU, D, omega * r));
            INERTIA / torque
        };
        let mut sum = integrand(half) + integrand(INITIAL);
        for i in 1..PANELS {
            let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
            sum += weight * integrand(half + f64::from(i) * step);
        }
        let elapsed = step * sum / 3.0;

        let c1 = 2.0 * PI * H * a * R.powi(4) / 4.0;
        let c2 = 2.0 * PI * H * b * R.powi(5) / 5.0;
        let expected = INERTIA / c1 * ((2.0 * c1 + INITIAL * c2) / (c1 + INITIAL * c2)).ln();
        check(model, "half-speed time", elapsed, expected, 1e-11);
    }
}
