//! Manufactured damped oscillator split map only; not a solver stability test.

use sph_cfd::volfrac::settle::{
    damp_velocities_soa_physical, damp_velocities_vec3_physical, physical_damping_tau,
};
use std::f64::consts::FRAC_PI_2;

#[test]
fn vec3_split_converges_quadratically_in_both_components() {
    let tau = physical_damping_tau(FRAC_PI_2, 1.0, 1.0);
    let root = 3.0_f64.sqrt();
    let decay = (-1.0_f64).exp();
    let exact_q = decay * (root.cos() + root.sin() / root);
    let exact_v = -2.0 * decay * root.sin() / root;

    let errors = [64, 128, 256].map(|n| {
        let h = 2.0 / f64::from(n);
        let (s, c) = h.sin_cos();
        let mut q = 1.0;
        let mut vel = [[0.0; 3]];
        for _ in 0..n {
            damp_velocities_vec3_physical(&mut vel, h / 2.0, tau);
            let v = vel[0][0];
            (q, vel[0][0]) = (q * c + v * s, v * c - q * s);
            damp_velocities_vec3_physical(&mut vel, h / 2.0, tau);
        }
        [(q - exact_q).abs(), (vel[0][0] - exact_v).abs()]
    });

    for (i, name) in ["q", "v"].iter().enumerate() {
        for pair in errors.windows(2) {
            let ratio = pair[0][i] / pair[1][i];
            assert!(
                (3.99..4.01).contains(&ratio),
                "{name}: ratio={ratio}, errors={errors:?}"
            );
        }
        assert!(errors[2][i] < 8e-6, "{name}: errors={errors:?}");
    }
}

#[test]
fn soa_split_multipliers_change_from_conjugate_to_negative_real() {
    let tau = physical_damping_tau(FRAC_PI_2, 1.0, 1.0);
    for (h, expect_complex) in [(2.0_f64, true), (3.0, false)] {
        let (s, c) = h.sin_cos();
        // Each column is the image of one basis vector in (q, v).
        let mut q = [1.0, 0.0];
        let mut v = [0.0, 1.0];
        let mut y = [0.0; 2];
        let mut z = [0.0; 2];
        damp_velocities_soa_physical(&mut v, &mut y, &mut z, h / 2.0, tau);
        for i in 0..2 {
            (q[i], v[i]) = (q[i] * c + v[i] * s, v[i] * c - q[i] * s);
        }
        damp_velocities_soa_physical(&mut v, &mut y, &mut z, h / 2.0, tau);

        let det = q[0] * v[1] - q[1] * v[0];
        let trace = q[0] + v[1];
        let normalized = trace / (2.0 * det.sqrt());
        assert!((det - (-h).exp()).abs() < 1e-13, "h={h}, det={det}");
        assert!(
            (normalized - (h / 2.0).cosh() * h.cos()).abs() < 1e-13,
            "h={h}, normalized={normalized}"
        );

        let discriminant = trace * trace - 4.0 * det;
        if expect_complex {
            assert!(discriminant < 0.0, "h={h}, discriminant={discriminant}");
        } else {
            assert!(
                discriminant > 0.0 && trace < 0.0 && det > 0.0,
                "h={h}, discriminant={discriminant}, trace={trace}, det={det}"
            );
        }
    }
}
