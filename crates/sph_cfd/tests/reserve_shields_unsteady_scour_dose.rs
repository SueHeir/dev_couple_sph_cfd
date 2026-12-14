use sph_cfd::volfrac::{grain_scale_recession_velocity, ShieldsErosionLaw};
use std::f64::consts::PI;

fn velocity(law: ShieldsErosionLaw, tau_b: f64) -> f64 {
    let v = grain_scale_recession_velocity(law, tau_b, 3.0, 1.0, 2.0, 1.0, 4.0, 1.0, 1.0, 1.0);
    assert!(v.is_finite(), "{law:?}: tau_b={tau_b}, v={v}");
    v
}

fn simpson(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    const PANELS: u32 = 1024;
    let h = (b - a) / f64::from(PANELS);
    let mut sum = f(a) + f(b);
    for i in 1..PANELS {
        let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
        sum += weight * f(a + f64::from(i) * h);
    }
    let integral = h * sum / 3.0;
    assert!(
        integral.is_finite(),
        "integral over [{a}, {b}] = {integral}"
    );
    integral
}

#[test]
fn linear_cosine_dose_is_confined_to_the_active_interval() {
    let crossing = PI / 3.0;
    let law = ShieldsErosionLaw::LinearExcessShear { erodibility: 2.0 };
    let rate = |t: f64| {
        let v = velocity(law, 2.0 + 2.0 * t.cos());
        if t.abs() > crossing {
            assert!(v == 0.0, "inactive at t={t}, v={v}");
        }
        v
    };
    let total = simpson(-PI, -crossing, rate)
        + simpson(-crossing, crossing, rate)
        + simpson(crossing, PI, rate);
    let expected = 2.0 * 3.0_f64.sqrt() - 2.0 * PI / 3.0;
    assert!(
        (total - expected).abs() <= 1e-10,
        "total={total}, expected={expected}"
    );
}

#[test]
fn van_rijn_sine_squared_shear_dose_and_time_centroid() {
    let rate = |t: f64| {
        velocity(
            ShieldsErosionLaw::VanRijn1984,
            3.0 * (1.0 + t.sin().powi(2)),
        )
    };
    let total = simpson(0.0, PI, rate);
    let moment = simpson(0.0, PI, |t| t * rate(t));
    assert!((total - 0.00176).abs() <= 1e-11, "total={total}");
    let centroid = moment / total;
    assert!(
        centroid.is_finite() && (centroid - PI / 2.0).abs() <= 1e-11,
        "centroid={centroid}"
    );
}
