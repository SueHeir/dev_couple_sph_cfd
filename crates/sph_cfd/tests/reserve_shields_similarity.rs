use sph_cfd::reference::shields_threshold;

const RHO_F: f64 = 1000.0;
const RHO_S: f64 = 2600.0;
const G: f64 = 5.0;
const D: f64 = 1e-3;
const MU: f64 = 1e-3;

fn assert_close(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 1e-13 * expected.abs(),
        "expected {expected:e}, got {actual:e}"
    );
}

#[test]
fn cubed_grain_size_matches_fixed_archimedes_number() {
    let ar = RHO_F * (RHO_S - RHO_F) * G * D.powi(3) / MU.powi(2);
    for (d, mu) in [(D / 4.0, MU / 8.0), (D, MU), (4.0 * D, 8.0 * MU)] {
        for g in [G, -G] {
            let (_, _, _, d_star) = shields_threshold(RHO_F, RHO_S, g, d, mu);
            assert_close(d_star.powi(3), ar);
        }
    }
}

#[test]
fn stress_scales_with_diameter_and_friction_velocity_with_its_square_root() {
    // At Ar = 8000, D_* = 20 in the Soulsby–Whitehouse fit.
    let theta_ref = 0.30 / 25.0 - 0.055 * (-0.4_f64).exp_m1();
    let stress_ref = theta_ref * (RHO_S - RHO_F) * G * D;
    let velocity_ref = (stress_ref / RHO_F).sqrt();

    for scale in [0.5_f64, 1.0, 3.0] {
        let d = D * scale.powi(2);
        let mu = MU * scale.powi(3);
        for g in [G, -G] {
            let (theta, stress, velocity, _) = shields_threshold(RHO_F, RHO_S, g, d, mu);
            assert_close(theta, theta_ref);
            assert_close(stress, stress_ref * scale.powi(2));
            assert_close(velocity, velocity_ref * scale);
        }
    }
}
