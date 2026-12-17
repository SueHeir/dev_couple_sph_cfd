use sph_cfd::lander::VerticalLanderConfig;
use std::f64::consts::{PI, TAU};

const TOL: f64 = 2e-10;

#[test]
fn reflected_accelerator_orbits_remain_unwrapped() {
    let config = VerticalLanderConfig::new(1.0, 16.0, 0.0, -10000.0, -10000.0);
    let k = (TAU * TAU + 4.0).sqrt();
    let z0 = PI - (TAU / k).asin();

    for sign in [1.0, -1.0] {
        let (mut z, mut v) = (sign * z0, 0.0);
        for step in 1..=12 {
            (z, v) = config.integrate_step(z, v, 16.0 + k * z.sin(), 1.0);
            let n = f64::from(step);
            let expected_v = sign * TAU * n;
            let expected_z = sign * (z0 + PI * n * (n + 1.0));
            assert!(
                (v - expected_v).abs() <= TOL,
                "step {step}: v={v}, expected {expected_v}"
            );
            assert!(
                (z - expected_z).abs() <= TOL,
                "step {step}: z={z}, expected {expected_z}"
            );
        }
    }
}

#[test]
fn three_kick_momentum_variance_includes_lag_two_correlation() {
    const N: u32 = 128;
    let config = VerticalLanderConfig::new(1.0, 16.0, 0.0, -10000.0, -10000.0);
    let spacing = TAU / f64::from(N);

    // On the uniform torus adjacent phases are independent, but
    // z2 = 2*z1 - z0 + K*sin(z1). Averaging sin(z0)*sin(z2) over z0 gives
    // -cos(2*z1 + K*sin(z1))/2, whose phase average is -J2(K)/2.
    // The doubled cross term gives K²(3/2 - J2(K)), not the random-walk 3K²/2.
    for (k, expected) in [(2.0, 4.588663885537449), (5.0, 36.3358720930562)] {
        let mut sum = 0.0;
        for i in 0..N {
            for j in 0..N {
                let v0 = spacing * f64::from(j);
                let (mut z, mut v) = (spacing * f64::from(i), v0);
                for _ in 0..3 {
                    (z, v) = config.integrate_step(z, v, 16.0 + k * z.sin(), 1.0);
                }
                sum += (v - v0).powi(2);
            }
        }
        let mean = sum / f64::from(N * N);
        assert!(
            (mean - expected).abs() <= TOL,
            "K={k}: mean={mean}, expected {expected}"
        );
    }
}
