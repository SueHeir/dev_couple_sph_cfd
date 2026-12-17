//! Ideal nozzle crosschecks only, not CFD solver validation.
//! Independent reference: for gamma = 1.4, Te/T0 = max(NPR^(-2/7), 5/6)
//! and pe = p0 (Te/T0)^(7/2). The isentropic enthalpy drop gives
//! u = sqrt(2 cp (T0 - Te)), cp = 3.5 Rgas. With q = A pe u/(Rgas Te),
//! the effective speed is c = u + A (pe - pamb)/q.

use sph_cfd::volfrac::CompressibleNozzleState;

fn nozzle(npr: f64, t0: f64) -> CompressibleNozzleState {
    CompressibleNozzleState::from_npr_gas(npr, 0.02, 1e5, t0, 1.4, 287.0)
}

fn check(label: &str, actual: f64, expected: f64, tolerance: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= tolerance,
        "{label}: got {actual}, expected {expected}, absolute error {error} > {tolerance}"
    );
}

#[test]
fn ideal_staging_distinguishes_boundary_and_interior_maxima() {
    let [c1, c2] =
        [nozzle(1.5, 300.0), nozzle(5.0, 450.0)].map(|state| state.thrust_n / state.mdot_kg_s);
    let (e1, e2) = (0.1, 0.2);
    let gain = |c: f64, e: f64, x: f64| -c * (e + (1.0 - e) * (-x).exp()).ln();
    let marginal = |c: f64, e: f64, x: f64| c * (1.0 - e) / (1.0 - e + e * x.exp());

    // Reference interior split: equate marginals with y = exp(x1) and
    // exp(x2) = R/y, then take the positive quadratic root in [1, R].
    for (ratio, expected_x1, expected_dv) in [
        (3.0_f64, 0.0, 427.1522074624563),
        (16.0, 0.8322656844580223, 829.9196424923482),
    ] {
        let total = ratio.ln();
        for (c, e) in [(c1, e1), (c2, e2)] {
            // On [0, ln R], 1 <= exp(x) <= R bounds each second
            // derivative above by this negative value, hence strict concavity.
            let upper = -c * e * (1.0 - e) / (1.0 - e + e * ratio).powi(2);
            assert!(upper.is_finite() && upper < 0.0);
        }
        let slope = |x| marginal(c1, e1, x) - marginal(c2, e2, total - x);
        let (left, right) = (slope(0.0), slope(total));
        assert!(left > right);
        let x1 = if left <= 0.0 {
            0.0
        } else if right >= 0.0 {
            total
        } else {
            let (mut lo, mut hi) = (0.0, total);
            for _ in 0..60 {
                let mid = (lo + hi) * 0.5;
                if slope(mid) > 0.0 {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            (lo + hi) * 0.5
        };
        if expected_x1 == 0.0 {
            assert!(left < 0.0 && x1 == 0.0);
        } else {
            assert!(left > 0.0 && right < 0.0 && x1 > 0.0 && x1 < total);
            check("marginal difference", slope(x1), 0.0, 1e-8);
        }
        check("x1", x1, expected_x1, 1e-10);
        let dv = gain(c1, e1, x1) + gain(c2, e2, total - x1);
        check("delta-v", dv, expected_dv, 1e-8);
    }
}

#[test]
fn vertical_burnout_and_ballistic_apogee_at_constant_ambient() {
    const G: f64 = 9.81;
    const PANELS: usize = 4096;

    // Integrating a = c q/(2 - q t) - g from rest to T = 1/q gives
    // v = c ln 2 - g T and z = integral (T-t) a dt = c T (1-ln 2) - g T²/2.
    for (npr, t0, expected_v, expected_z, expected_apogee) in [
        (
            1.5,
            300.0,
            84.72098783129746,
            305.73271771855553,
            671.5658359199242,
        ),
        (
            5.0,
            450.0,
            355.7066562339632,
            519.8669900526742,
            6968.757167888905,
        ),
    ] {
        let state = nozzle(npr, t0);
        let burn = 1.0 / state.mdot_kg_s;
        assert!(burn.is_finite() && burn > 0.0);
        let dt = burn / PANELS as f64;
        let (mut v_sum, mut z_sum) = (0.0, 0.0);
        for i in 0..=PANELS {
            let weight = match i {
                0 | PANELS => 1.0,
                _ if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            let t = i as f64 * dt;
            let mass = 2.0 - state.mdot_kg_s * t;
            let a = state.thrust_n / mass - G;
            v_sum += weight * a;
            z_sum += weight * a * (burn - t);
        }
        let v = v_sum * dt / 3.0;
        let z = z_sum * dt / 3.0;
        check("burnout velocity", v, expected_v, 1e-8);
        check("burnout height", z, expected_z, 1e-8);
        check(
            "ballistic apogee",
            z + v * v / (2.0 * G),
            expected_apogee,
            1e-8,
        );
    }
}
