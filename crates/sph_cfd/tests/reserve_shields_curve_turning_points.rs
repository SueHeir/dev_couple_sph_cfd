use sph_cfd::reference::shields_critical_soulsby_whitehouse as shields;

fn derivative(d: f64) -> f64 {
    -0.36 / (1.0 + 1.2 * d).powi(2) + 0.0011 * (-0.02 * d).exp()
}

fn turning_point(mut lo: f64, mut hi: f64) -> f64 {
    const H: f64 = 0.001;
    for d in [lo, hi] {
        let slope = (shields(d + H) - shields(d - H)) / (2.0 * H);
        let expected = derivative(d);
        assert!(
            (slope - expected).abs() <= 1e-10,
            "D={d}: centered slope {slope}, expected {expected}"
        );
    }

    let left_slope = derivative(lo);
    assert!(left_slope * derivative(hi) < 0.0);
    for _ in 0..60 {
        let mid = (lo + hi) / 2.0;
        if left_slope * derivative(mid) > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo + hi) / 2.0
}

#[test]
fn shields_curve_local_minimum() {
    let d = turning_point(10.0, 30.0);
    let value = shields(d);
    assert!(
        (value - 0.029871255316745587).abs() <= 1e-14,
        "D={d}: {value}"
    );
    assert!(shields(d - 1.0) > value);
    assert!(shields(d + 1.0) > value);
}

#[test]
fn shields_curve_local_maximum() {
    let d = turning_point(200.0, 500.0);
    let value = shields(d);
    assert!(
        (value - 0.055694711117132215).abs() <= 1e-14,
        "D={d}: {value}"
    );
    assert!(shields(d - 10.0) < value);
    assert!(shields(d + 10.0) < value);
}
