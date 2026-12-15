use sph_cfd::drag::{ergun_beta, macdonald_beta};
use std::f64::consts::PI;

fn rk4<const N: usize>(
    start: f64,
    end: f64,
    mut state: [f64; N],
    rhs: impl Fn(f64, [f64; N]) -> [f64; N],
) -> [f64; N] {
    const STEPS: usize = 4096;
    let dt = (end - start) / STEPS as f64;
    for step in 0..STEPS {
        let t = start + step as f64 * dt;
        let advance = |scale: f64, k: [f64; N]| std::array::from_fn(|i| state[i] + scale * k[i]);
        let k1 = rhs(t, state);
        let k2 = rhs(t + dt / 2.0, advance(dt / 2.0, k1));
        let k3 = rhs(t + dt / 2.0, advance(dt / 2.0, k2));
        let k4 = rhs(t + dt, advance(dt, k3));
        for i in 0..N {
            state[i] += dt / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
        }
    }
    assert!(state.iter().all(|value| value.is_finite()), "{state:?}");
    state
}

#[test]
fn ergun_stagnation_first_focus_slope() {
    let end = 4.0 * PI / (3.0 * 3.0_f64.sqrt());
    let trajectory = |s: f64| {
        rk4(0.0, end, [1.0, 0.0], |_, [x, v]| {
            let z = x + v;
            let beta = ergun_beta(0.5, 8.0 / 7.0, 1.0 / 75.0, 1.0, s * z.abs());
            [v, -beta * z]
        })
    };
    let [x0, v0] = trajectory(0.0);
    assert!(x0.abs() <= 2e-12, "X(T;0) = {x0}");
    assert!((v0 + (-end / 2.0).exp()).abs() <= 2e-12, "V(T;0) = {v0}");

    // Differentiating X(T(s);s)=0 gives T'(0)=-X_s/V. At s=0 the damped
    // oscillator for X_s has forcing -Z|Z|, where w=sqrt(3)/2 and
    // Z=X+V=exp(-t/2)(cos(wt)-sin(wt)/sqrt(3)). Its Green function gives
    // T'(0) = -int_0^T exp(t/2) sin(w(T-t)) Z|Z| / w dt.
    let h = 1.0 / 2048.0;
    let [xh, x2h, x3h] = [h, 2.0 * h, 3.0 * h].map(|s| trajectory(s)[0]);
    let slope = (-11.0 * x0 + 18.0 * xh - 9.0 * x2h + 2.0 * x3h) / (6.0 * h) * (end / 2.0).exp();
    assert!((slope + 0.384713109647576).abs() <= 2e-9, "T'(0) = {slope}");
}

#[test]
fn macdonald_extension_velocity_coefficients() {
    let h = 1.0 / 128.0;
    let [a, b, c, d] = [h, h / 2.0, h / 4.0, h / 8.0].map(|q| {
        let [y] = rk4(-16.0, 0.0, [1.0], |t, [y]| {
            let slip = 2.0 - y;
            let speed = q * t.exp() * slip.abs();
            let beta = macdonald_beta(0.5, 10.0 / 9.0, 1.0 / 90.0, 1.0, speed);
            [beta * slip / y - y]
        });
        (y - 1.0) / q
    });

    // Matching powers in v dv/dx=(2x-v)(1+2x-v) gives v=x+x²/4-x³/8+O(x⁴).
    let quadratic = (-a + 14.0 * b - 56.0 * c + 64.0 * d) / 21.0;
    let cubic = (2.0 * (a - b) - 24.0 * (b - c) + 64.0 * (c - d)) / (3.0 * h);
    assert!((quadratic - 0.25).abs() <= 2e-10, "quadratic = {quadratic}");
    assert!((cubic + 0.125).abs() <= 5e-8, "cubic = {cubic}");
}
