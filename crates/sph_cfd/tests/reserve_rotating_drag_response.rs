use sph_cfd::drag::{beta_for, SeamMode};

fn rotating_slip(
    mode: SeamMode,
    f: f64,
    (p, q): (f64, f64),
    (mut x, mut y): (f64, f64),
    duration: f64,
) -> (f64, f64) {
    const STEPS: u32 = 4096;
    let dt = duration / f64::from(STEPS);
    let rhs = |x: f64, y: f64| {
        let beta = beta_for(mode, 0.5, 2.0, 0.01, 1.0, x.hypot(y));
        (p - beta * x + f * y, q - beta * y - f * x)
    };

    for _ in 0..STEPS {
        let (x1, y1) = rhs(x, y);
        let (x2, y2) = rhs(x + 0.5 * dt * x1, y + 0.5 * dt * y1);
        let (x3, y3) = rhs(x + 0.5 * dt * x2, y + 0.5 * dt * y2);
        let (x4, y4) = rhs(x + dt * x3, y + dt * y3);
        x += dt * (x1 + 2.0 * x2 + 2.0 * x3 + x4) / 6.0;
        y += dt * (y1 + 2.0 * y2 + 2.0 * y3 + y4) / 6.0;
    }
    assert!(x.is_finite() && y.is_finite(), "slip = ({x}, {y})");
    (x, y)
}

#[test]
fn ergun_rotating_slip_reaches_equilibrium_from_rest() {
    let mode = SeamMode {
        macdonald: false,
        ..SeamMode::default()
    };
    let (x, y) = rotating_slip(mode, 2.0, (20.5, 44.0), (0.0, 0.0), 5.0);

    // At speed 5, beta = 9.5 balances both forcing components.
    assert!((x - 3.0).abs() <= 1e-10, "x = {x}");
    assert!((y - 4.0).abs() <= 1e-10, "y = {y}");
}

#[test]
fn macdonald_rotating_slip_matches_initial_x_tangent() {
    let mode = SeamMode {
        macdonald: true,
        ..SeamMode::default()
    };
    let trajectory = |x| rotating_slip(mode, 3.0, (9.0, 6.0), (x, 0.0), 0.4);
    let h = 1e-4;
    let (xp, yp) = trajectory(2.0 + h);
    let (xm, ym) = trajectory(2.0 - h);
    let dx = (xp - xm) / (2.0 * h);
    let dy = (yp - ym) / (2.0 * h);
    assert!(dx.is_finite() && dy.is_finite(), "tangent = ({dx}, {dy})");

    // First column of exp(0.4 J), J = [[-8.1, 3], [-3, -4.5]] at (2, 0).
    let decay = (-2.52_f64).exp();
    let (sin, cos) = 0.96_f64.sin_cos();
    let expected_x = decay * (cos - 0.75 * sin);
    let expected_y = decay * (-1.25 * sin);
    assert!(
        (dx - expected_x).abs() <= 1e-9,
        "dx = {dx}, expected {expected_x}"
    );
    assert!(
        (dy - expected_y).abs() <= 1e-9,
        "dy = {dy}, expected {expected_y}"
    );
}
