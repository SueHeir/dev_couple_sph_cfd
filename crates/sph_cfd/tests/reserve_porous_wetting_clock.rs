//! Sharp-front arrival times check the drag closures in isolation, not a flow solver.

use sph_cfd::drag::{beta_for, SeamMode};

fn front_speed(mode: SeamMode, rho: f64, mu: f64, x: f64, pressure: f64) -> f64 {
    let eps = 0.5;
    let d = 1.0;
    let residual = |v: f64| {
        let gradient = beta_for(mode, eps, rho, mu, d, v) * v / eps;
        let r = x * gradient - pressure;
        assert!(r.is_finite(), "nonfinite residual at x={x}, v={v}");
        r
    };

    let (mut lo, mut hi) = (0.0, 8.0 / x);
    assert!(
        residual(lo) <= 0.0 && residual(hi) >= 0.0,
        "unbracketed speed at x={x}"
    );
    for _ in 0..90 {
        let mid = (lo + hi) / 2.0;
        if residual(mid) < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo + hi) / 2.0
}

fn simpson(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    const PANELS: u32 = 2048;
    let h = (b - a) / f64::from(PANELS);
    let mut sum = f(a) + f(b);
    for i in 1..PANELS {
        let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
        sum += weight * f(a + f64::from(i) * h);
    }
    sum * h / 3.0
}

#[test]
fn horizontal_ergun_arrival_time() {
    let mode = SeamMode {
        macdonald: false,
        ..SeamMode::default()
    };
    let time = simpson(0.0, 1.0, |t| {
        if t == 0.0 {
            return 0.0;
        }
        let v = front_speed(mode, 4.0 / 7.0, 1.0 / 150.0, t * t, 1.0);
        2.0 * t / v
    });

    // G(v) = v + v² gives 1/v = (x + sqrt(x² + 4x))/2.
    let expected = 0.25 + 0.75 * 5.0_f64.sqrt() - 1.5_f64.acosh();
    let error = (time - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-10,
        "time={time}, expected={expected}, error={error}"
    );
}

#[test]
fn vertical_macdonald_arrival_time() {
    let mode = SeamMode {
        macdonald: true,
        ..SeamMode::default()
    };
    let time = simpson(1.0 / 4.0, 9.0 / 16.0, |x| {
        1.0 / front_speed(mode, 5.0 / 9.0, 1.0 / 90.0, x, 1.0 - x)
    });

    // G(v) = 2v + v² gives x = (1 + v)^(-2), with v falling from 1 to 1/3.
    let expected = 2.0 * 2.0_f64.ln() - 13.0 / 16.0;
    let error = (time - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-10,
        "time={time}, expected={expected}, error={error}"
    );
}
