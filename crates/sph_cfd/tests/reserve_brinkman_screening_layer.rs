use sph_cfd::drag::{ergun_beta, macdonald_beta};

type Beta = fn(f64, f64, f64, f64, f64) -> f64;

const CASES: [(&str, Beta, f64, f64); 2] = [
    ("Ergun", ergun_beta, 1.5, 1.75),
    ("MacDonald", macdonald_beta, 1.8, 1.8),
];

fn simpson(end: f64, panels: u32, f: impl Fn(f64) -> f64) -> f64 {
    assert!(panels > 0 && panels.is_multiple_of(2));
    let h = end / f64::from(panels);
    let mut sum = f(0.0) + f(end);
    for i in 1..panels {
        let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
        sum += weight * f(f64::from(i) * h);
    }
    sum * h / 3.0
}

#[test]
fn wall_shear_matches_first_integral() {
    for (name, beta, a, b) in CASES {
        let c = 2.0 * b / 3.0;
        let shear = simpson(2.0, 64, |s| 2.0 * s * beta(0.5, 2.0, 0.02, 1.0, s)).sqrt();
        let expected = 2.0 * (a + 2.0 * c).sqrt();
        assert!(
            shear.is_finite() && (shear - expected).abs() <= 1e-12,
            "{name}: wall shear {shear}, expected {expected}"
        );
    }
}

#[test]
fn first_drag_moment_equals_wall_velocity() {
    for (name, beta, a, b) in CASES {
        let c = 2.0 * b / 3.0;
        let shift = (a / (2.0 * c)).sqrt().asinh();
        let moment = simpson(40.0, 65_536, |x| {
            let u = (a / c) / (shift + a.sqrt() * x / 2.0).sinh().powi(2);
            x * beta(0.5, 2.0, 0.02, 1.0, u) * u
        });
        // Integration by parts gives [x u' - u] from zero to infinity = u(0).
        assert!(
            moment.is_finite() && (moment - 2.0).abs() <= 1e-10,
            "{name}: first drag moment {moment}, expected 2"
        );
    }
}
