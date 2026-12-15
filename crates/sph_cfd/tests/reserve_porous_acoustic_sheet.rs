use sph_cfd::drag::{ergun_beta, macdonald_beta};

fn scatter(a: f64, c: f64, beta: fn(f64) -> f64) -> (f64, f64, f64) {
    let (mut lo, mut hi) = (-4.0_f64, 4.0_f64);
    for _ in 0..64 {
        let u = (lo + hi) / 2.0;
        if (2.0 + beta(u.abs())) * u < 2.0 * (a - c) {
            lo = u;
        } else {
            hi = u;
        }
    }
    let u = (lo + hi) / 2.0;
    (a - u, c + u, u)
}

fn check(label: &str, actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 2e-12,
        "{label}: got {actual}, expected {expected}, absolute error {error:e}"
    );
}

#[test]
fn macdonald_opposed_waves_cancel_at_critical_matching() {
    let beta = |speed| macdonald_beta(0.5, 2.0, 0.01, 1.0, speed);
    // Cancellation requires u = a and beta = 0.9 + 1.8 |a| = 2.
    let critical = 11.0 / 18.0;
    for a in [-critical, critical] {
        let (b, d, _) = scatter(a, -a, beta);
        check("b", b, 0.0);
        check("d", d, 0.0);
    }

    let reflected = |a: f64| scatter(a, -a, beta).0;
    let below = reflected(critical / 2.0);
    let above = reflected(critical * 2.0);
    assert!(
        below.is_finite() && below < 0.0,
        "half amplitude: b = {below}"
    );
    assert!(
        above.is_finite() && above > 0.0,
        "double amplitude: b = {above}"
    );
}

#[test]
fn ergun_ramp_partitions_incident_energy() {
    const PANELS: usize = 2048;
    let beta = |speed| ergun_beta(0.5, 8.0 / 7.0, 1.0 / 75.0, 1.0, speed);
    let h = 2.0 / PANELS as f64;
    let (mut transmitted, mut reflected, mut dissipated) = (0.0, 0.0, 0.0);
    for i in 0..=PANELS {
        let weight = match i {
            0 | PANELS => 1.0,
            _ if i % 2 == 1 => 4.0,
            _ => 2.0,
        };
        let (b, d, u) = scatter(i as f64 * h, 0.0, beta);
        transmitted += weight * d * d;
        reflected += weight * b * b;
        dissipated += weight * beta(u.abs()) * u * u;
    }

    // Exact integrals use t = (3u + u²)/2, dt = (3/2 + u) du on [0, 1].
    check("transmitted", transmitted * h / 3.0, 3.0 / 4.0);
    check("reflected", reflected * h / 3.0, 71.0 / 120.0);
    check("dissipated", dissipated * h / 3.0, 53.0 / 40.0);
}
