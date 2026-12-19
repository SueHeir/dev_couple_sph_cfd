use sph_cfd::drag::{ergun_beta, macdonald_beta};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

fn advance(
    start: f64,
    end: f64,
    mut w: f64,
    torque: f64,
    rho: f64,
    beta: fn(f64, f64, f64, f64, f64) -> f64,
) -> f64 {
    const STEPS: usize = 8192;
    let h = (end - start) / STEPS as f64;
    let slope = |theta: f64, w: f64| {
        assert!(w.is_finite() && w > 0.0, "stage w={w} at theta={theta}");
        let speed = w.sqrt();
        let drag = speed * beta(0.5, rho, 0.0, 1.0, speed);
        2.0 * (torque - theta.sin() - drag)
    };

    for i in 0..STEPS {
        let theta = start + i as f64 * h;
        let mid = theta + 0.5 * h;
        let k1 = slope(theta, w);
        let k2 = slope(mid, w + 0.5 * h * k1);
        let k3 = slope(mid, w + 0.5 * h * k2);
        let k4 = slope(theta + h, w + h * k3);
        w += h * (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0;
        assert!(w.is_finite() && w > 0.0, "output w={w} after step {i}");
    }
    w
}

#[test]
fn ergun_launch_required_for_crest_reserve() {
    let reserve = 0.125;
    let launch = advance(PI, 0.0, reserve, 0.0, 8.0 / 7.0, ergun_beta);

    // Integrating factor exp(2 theta) for w' + 2w = -2 sin(theta).
    let factor = TAU.exp();
    let expected = factor * reserve + 2.0 * (factor + 1.0) / 5.0;
    assert!(
        (launch - expected).abs() / expected < 1e-10,
        "launch={launch}, expected={expected}"
    );
}

#[test]
fn macdonald_running_orbit_return_and_minimum() {
    let torque = 1.1;
    let from_zero = |end, w| advance(0.0, end, w, torque, 10.0 / 9.0, macdonald_beta);
    let mut w = 2.0;
    for _ in 0..4 {
        w = from_zero(TAU, w);
    }

    // Periodic solution: w = T + (2 cos(theta) - 4 sin(theta)) / 5.
    assert!((w - 1.5).abs() < 1e-10, "return w={w}");
    let minimum = from_zero(FRAC_PI_2 + 0.5_f64.atan(), w);
    let expected = torque - 2.0 / 5.0_f64.sqrt();
    assert!(
        (minimum - expected).abs() < 1e-10,
        "minimum={minimum}, expected={expected}"
    );
}
