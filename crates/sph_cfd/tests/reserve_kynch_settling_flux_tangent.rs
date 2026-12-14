use sph_cfd::drag::{beta_for, SeamMode};

fn bisect(mut lo: f64, mut hi: f64, residual: impl Fn(f64) -> f64) -> f64 {
    let left = residual(lo);
    let right = residual(hi);
    assert!(
        left.is_finite() && right.is_finite() && left > 0.0 && right < 0.0,
        "expected a downward crossing on [{lo}, {hi}], got {left}, {right}"
    );
    for _ in 0..60 {
        let mid = (lo + hi) / 2.0;
        let value = residual(mid);
        assert!(value.is_finite(), "nonfinite residual at {mid}");
        if value > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo + hi) / 2.0
}

fn flux(mode: SeamMode, x: f64) -> f64 {
    let e = 1.0 - x;
    let u = bisect(0.0, 2.0, |u| {
        x * e - beta_for(mode, e, 1.0, 0.01, 1.0, u) * u
    });
    assert!(u.is_finite() && u > 0.0);
    x * e * u
}

fn characteristic(mode: SeamMode, x: f64) -> f64 {
    let h = 0.0001;
    let f = |offset: f64| flux(mode, x + offset * h);
    (8.0 * (f(1.0) - f(-1.0)) - (f(2.0) - f(-2.0))) / (12.0 * h)
}

fn check(macdonald: bool, quantity: &str, actual: f64, expected: f64) {
    assert!(
        actual.is_finite() && (actual - expected).abs() <= 1e-9,
        "macdonald={macdonald}: {quantity}={actual}, expected {expected}"
    );
}

// References use the positive root of B*u² + A*x*u/e = e and its implicit derivative,
// with (A, B) = (1.5, 1.75) for Ergun and (1.8, 1.8) for MacDonald.
#[test]
fn manufactured_flux_maximum() {
    for (macdonald, expected_x, expected_flux) in [
        (false, 0.283203488623375, 0.100016208396063),
        (true, 0.271960232512667, 0.094258947255793),
    ] {
        let mode = SeamMode {
            macdonald,
            ..SeamMode::default()
        };
        let x = bisect(0.1, 0.5, |x| characteristic(mode, x));
        check(macdonald, "peak x", x, expected_x);
        check(macdonald, "peak flux", flux(mode, x), expected_flux);
        check(macdonald, "peak slope", characteristic(mode, x), 0.0);
    }
}

#[test]
fn manufactured_contact_tangent() {
    for (macdonald, expected_x, expected_speed) in [
        (false, 0.385636773510147, -0.174521471272770),
        (true, 0.365811377845384, -0.160308741448001),
    ] {
        let mode = SeamMode {
            macdonald,
            ..SeamMode::default()
        };
        let end_flux = flux(mode, 0.9);
        let secant = |x| (flux(mode, x) - end_flux) / (x - 0.9);
        let x = bisect(0.2, 0.6, |x| characteristic(mode, x) - secant(x));
        let speed = secant(x);
        check(macdonald, "contact x", x, expected_x);
        check(macdonald, "contact speed", speed, expected_speed);
        check(macdonald, "characteristic", characteristic(mode, x), speed);
    }
}
