use sph_cfd::reference::shields_threshold;

fn assert_close(actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-11,
        "actual={actual}, expected={expected}, error={error}"
    );
}

#[test]
fn number_uniform_mean_critical_stress() {
    // D_star = d and tau_cr = d * theta_cr(d) for these unit scales.
    let stress = |d| shields_threshold(1.0, 2.0, 1.0, d, 1.0).1;
    let panels = 16_384;
    let h = 49.0 / f64::from(panels);
    let mut sum = stress(1.0) + stress(50.0);
    for i in 1..panels {
        let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
        sum += weight * stress(1.0 + f64::from(i) * h);
    }
    let mean = h * sum / 3.0 / 49.0;

    let primitive = |x: f64| {
        let (a, b) = (1.2_f64, 0.02_f64);
        0.30 * (x / a - (a * x).ln_1p() / a.powi(2))
            + 0.055 * (x.powi(2) / 2.0 + (x / b + 1.0 / b.powi(2)) * (-b * x).exp())
    };
    let analytic = (primitive(50.0) - primitive(1.0)) / 49.0;
    assert_close(mean, analytic);
    assert_close(mean, 0.8974349446104896);
}

#[test]
fn selective_entrainment_at_half_unit_shear() {
    let residual = |d| shields_threshold(1.0, 2.0, 1.0, d, 1.0).2 - 0.5_f64.sqrt();
    // (d theta)' = 0.30/(1+1.2d)^2 + 0.055[1-exp(-0.02d) + 0.02d exp(-0.02d)] > 0
    // for d > 0, so its square root crosses the applied friction velocity only once.
    let (mut lo, mut hi) = (1.0, 50.0);
    assert!(residual(lo) < 0.0 && residual(hi) > 0.0);
    for _ in 0..60 {
        let mid = (lo + hi) / 2.0;
        let r = residual(mid);
        assert!(r.is_finite());
        if r < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let cutoff = (lo + hi) / 2.0;
    assert_close(cutoff, 16.73656206671824);
    assert!(residual(cutoff - 0.01) < 0.0);
    assert!(residual(cutoff + 0.01) > 0.0);

    let mobile_number = (cutoff - 1.0) / 49.0;
    // Integrating spherical mass proportional to d^3 gives a fourth-power ratio.
    let mobile_mass = (cutoff.powi(4) - 1.0) / (50.0_f64.powi(4) - 1.0);
    assert_close(mobile_number, 0.32115432789220895);
    assert_close(mobile_mass, 0.012553924913236098);
}
