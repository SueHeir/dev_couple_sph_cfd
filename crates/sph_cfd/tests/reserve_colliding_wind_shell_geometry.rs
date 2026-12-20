use sph_cfd::volfrac::CompressibleNozzleState;
use std::f64::consts::PI;

fn check(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        actual.is_finite() && (actual - expected).abs() <= tolerance,
        "expected {expected} within {tolerance}, got {actual}"
    );
}

fn supply(p: f64, choked: bool) -> f64 {
    let state = CompressibleNozzleState::from_npr_gas(p, 2.0 / PI.sqrt(), 1.0, 1.0, 2.0, 1.0);
    assert_eq!(state.choked, choked);
    let expected = if choked {
        4.0 * p / 3.0 - 1.0
    } else {
        4.0 * (p.sqrt() - 1.0)
    };
    check(state.thrust_n, expected, 1e-13);
    state.thrust_n
}

fn bisect(mut lo: f64, mut hi: f64, residual: impl Fn(f64) -> f64) -> f64 {
    let left = residual(lo);
    let right = residual(hi);
    assert!(left.is_finite() && right.is_finite());
    assert!(left > 0.0 && right < 0.0, "not bracketed: {left}, {right}");
    for _ in 0..55 {
        let mid = (lo + hi) / 2.0;
        let value = residual(mid);
        assert!(value.is_finite());
        if value > 0.0 {
            lo = mid;
        } else if value < 0.0 {
            hi = mid;
        } else {
            return mid;
        }
    }
    (lo + hi) / 2.0
}

#[test]
fn local_normal_ram_balance_apex_and_curvature() {
    let strong = supply(3.75, true);
    let weak = supply(1.5625, false);
    let x0 = bisect(1.0, 2.5, |x| strong / x.powi(2) - weak / (3.0 - x).powi(2));
    check(x0, 2.0, 1e-13);

    let coefficient = |y: f64| {
        bisect(-1.0, 1.0, |a| {
            let x = x0 + a * y * y;
            let d = 2.0 * a * y;
            let r = 3.0 - x;
            strong * (x - y * d).powi(2) / (x * x + y * y).powi(2)
                - weak * (r + y * d).powi(2) / (r * r + y * y).powi(2)
        })
    };
    let large = coefficient(0.01);
    let small = coefficient(0.005);
    // At x0 = 2 the y² coefficient of the imbalance is 3/2 - 9a.
    check((4.0 * small - large) / 3.0, 1.0 / 6.0, 1e-9);
}

#[test]
fn fully_mixed_radiative_shell_asymptotic_cone() {
    let strong = supply(3.0, true);
    let weak = supply(1.265625, false);
    let angle = bisect(0.0, PI / 2.0, |t| {
        let integral = |start: f64, end: f64| {
            const PANELS: usize = 1024;
            let h = (end - start) / PANELS as f64;
            let flux = |u: f64| u.sin() * (u - t).sin();
            let mut sum = flux(start) + flux(end);
            for i in 1..PANELS {
                let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
                sum += weight * flux(start + i as f64 * h);
            }
            sum * h / 3.0
        };
        strong * integral(0.0, t) + weak * integral(t, PI)
    });
    // For a 6:1 supply ratio the exact integrals give tan(t) - t = π/5.
    check(angle, 1.0274883450212156, 1e-11);
}
