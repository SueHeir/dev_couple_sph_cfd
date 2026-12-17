//! Manufactured discrete feedback, not a physical solver validation.

use sph_cfd::lander::VerticalLanderConfig;

fn trajectories(
    c: f64,
    choices: &[(f64, u32)],
    n: u32,
) -> impl Iterator<Item = (f64, f64, u32)> + '_ {
    let config = VerticalLanderConfig::new(1.0, 1024.0, c, -1024.0, -1025.0)
        .with_contact_force_threshold(1.0);
    let radix = choices.len();
    (0..radix.pow(n)).map(move |mut word| {
        let (mut z, mut v) = (1.0, 1.0);
        let mut weight = 1;
        for _ in 0..n {
            let (k, multiplicity) = choices[word % radix];
            word /= radix;
            weight *= multiplicity;
            let force = 1024.0 - k * z;
            assert!(force > config.contact_force_threshold);
            assert!(z > config.z_pad_floor);
            (z, v) = config.integrate_step(z, v, force, 1.0);
            assert!(z > config.z_pad_floor);
        }
        (z, v, weight)
    })
}

// With y = z - v, the previous height, z_next = (2-c-k)z - (1-c)y.
#[test]
fn bounded_mean_with_fibonacci_second_moments() {
    // Given (z,y), 2-k is a fair sign: E[z_next] = -y and E[z_next²] = z²+y².
    // Thus E[z_next*z] = -E[yz] stays zero, so E[v_next²] adds E[z²] to E[z_next²].
    let (mut previous, mut current) = (0.0, 1.0);
    for n in 1..=12 {
        let (mut mean, mut z2, mut v2, mut cross) = (0.0, 0.0, 0.0, 0.0);
        for (z, v, _) in trajectories(0.0, &[(1.0, 1), (3.0, 1)], n) {
            mean += z;
            z2 += z * z;
            v2 += v * v;
            cross += z * (z - v);
        }
        let count = f64::from(2_u32.pow(n));
        (previous, current) = (current, previous + current);
        let expected_mean = [1.0, 0.0, -1.0, 0.0][n as usize % 4];
        assert_eq!(mean / count, expected_mean, "mean at n={n}");
        assert_eq!(z2 / count, current, "height second moment at n={n}");
        assert_eq!(
            v2 / count,
            current + previous,
            "velocity second moment at n={n}"
        );
        assert_eq!(cross / count, 0.0, "cross moment at n={n}");
    }
}

#[test]
fn damped_quadratic_moment_decays_holds_or_grows() {
    // Given (z,y), 1.5-k has mean zero and variance p/4. Hence
    // E[z_next² + z²/4 | z,y] = (p+1)z²/4 + y²/4.
    for (p, expected_end) in [(2, 89.0 / 512.0), (3, 1.0), (4, 1189.0 / 256.0)] {
        let choices = [(0.5, p), (1.5, 8 - 2 * p), (2.5, p)];
        let (mut prior_l, mut prior_z2) = (1.0, 1.0);
        for n in 1..=8 {
            let (mut sum_l, mut sum_z2) = (0.0, 0.0);
            for (z, v, weight) in trajectories(0.5, &choices, n) {
                let y = z - v;
                sum_l += f64::from(weight) * (z * z + y * y / 4.0);
                sum_z2 += f64::from(weight) * z * z;
            }
            let total = f64::from(8_u32.pow(n));
            let l = sum_l / total;
            assert_eq!(
                l - prior_l,
                (f64::from(p) - 3.0) * prior_z2 / 4.0,
                "p={p}, n={n}"
            );
            assert_eq!(l.partial_cmp(&prior_l), Some(p.cmp(&3)), "p={p}, n={n}");
            prior_l = l;
            prior_z2 = sum_z2 / total;
        }
        assert_eq!(prior_l, expected_end, "p={p}, n=8");
    }
}
