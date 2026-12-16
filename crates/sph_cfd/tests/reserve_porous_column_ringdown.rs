use sph_cfd::drag::{ergun_beta, macdonald_beta};

fn column(mut x: f64, end: f64, beta: impl Fn(f64) -> f64) -> (f64, f64) {
    const STEPS: usize = 4096;
    let dt = end / STEPS as f64;
    let mut v = 0.0;
    let rhs = |x: f64, v: f64| (v, -x - beta(v.abs()) * v);
    for _ in 0..STEPS {
        let (a, b) = rhs(x, v);
        let (c, d) = rhs(x + dt * a / 2.0, v + dt * b / 2.0);
        let (e, f) = rhs(x + dt * c / 2.0, v + dt * d / 2.0);
        let (g, k) = rhs(x + dt * e, v + dt * f);
        x += dt * (a + 2.0 * (c + e) + g) / 6.0;
        v += dt * (b + 2.0 * (d + f) + k) / 6.0;
    }
    assert!(x.is_finite() && v.is_finite(), "t={end}: x={x}, v={v}");
    (x, v)
}

fn rising_zero(mut lo: f64, mut hi: f64, value: impl Fn(f64) -> f64) -> f64 {
    assert!(
        value(lo) < 0.0 && value(hi) > 0.0,
        "no rising zero in [{lo}, {hi}]"
    );
    for _ in 0..55 {
        let mid = (lo + hi) / 2.0;
        let y = value(mid);
        assert!(y.is_finite());
        if y < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo + hi) / 2.0
}

#[test]
fn ergun_first_negative_turn_matches_phase_plane_root() {
    let state = |t| column(1.0, t, |speed| ergun_beta(0.5, 8.0 / 7.0, 0.0, 1.0, speed));
    let turn = rising_zero(2.0, 5.0, |t| state(t).1);
    let x = state(turn).0;
    let expected = rising_zero(-0.5, 0.0, |x| 2.0 * x + 1.0 - 3.0 * (2.0 * (x - 1.0)).exp());
    assert!(
        x < 0.0 && (x - expected).abs() < 1e-10,
        "t={turn}: x={x}, expected {expected}"
    );
}

#[test]
fn macdonald_quadratic_response_matches_green_function() {
    let decay = (-2.0_f64).exp();
    let q = |h| {
        let (x, _) = column(h, 2.0, |speed| {
            macdonald_beta(0.5, 10.0 / 9.0, 1.0 / 45.0, 1.0, speed)
        });
        (x - 3.0 * h * decay) / (h * h)
    };
    let h = 1.0 / 4096.0;
    let response = 2.0 * q(h / 2.0) - q(h);
    let expected = decay * (-2.0 + 18.0 * decay);
    assert!(
        response.is_finite() && (response - expected).abs() < 2e-9,
        "response={response}, expected {expected}"
    );
}
