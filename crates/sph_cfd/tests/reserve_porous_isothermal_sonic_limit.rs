use sph_cfd::drag::{beta_for, SeamMode};

fn assert_reference(macdonald: bool, actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-10,
        "macdonald={macdonald}: expected {expected}, got {actual}, absolute error {error}"
    );
}

#[test]
fn unit_length_sonic_exit_mass_flux() {
    const PANELS: u32 = 4096;
    for (macdonald, expected) in [(false, 1.741770162510825), (true, 1.6928793771555708)] {
        let mode = SeamMode {
            macdonald,
            ..SeamMode::default()
        };
        let (mut low, mut high) = (0.5, 3.0);
        for _ in 0..60 {
            let j = (low + high) / 2.0;
            let integrand = |p: f64| {
                let u = j / p;
                let beta = beta_for(mode, 0.5, p, 0.01, 1.0, u);
                (1.0 - u * u) / (beta * u)
            };
            let dp = (4.0 - j) / f64::from(PANELS);
            let mut sum = integrand(j) + integrand(4.0);
            for i in 1..PANELS {
                let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
                sum += weight * integrand(j + f64::from(i) * dp);
            }
            let length = sum * dp / 3.0;
            assert!(length.is_finite());
            if length > 1.0 {
                low = j;
            } else {
                high = j;
            }
        }
        assert_reference(macdonald, (low + high) / 2.0, expected);
    }
}

#[test]
fn unit_flux_outlets_stay_on_opposite_sonic_branches() {
    const STEPS: u32 = 4096;
    let j = 1.0;
    let dx = 0.1 / f64::from(STEPS);
    for (macdonald, upper, lower) in [
        (false, 1.8862308413896662, 0.6351017420932501),
        (true, 1.873246213612727, 0.6544102931574314),
    ] {
        let mode = SeamMode {
            macdonald,
            ..SeamMode::default()
        };
        for (inlet, expected) in [(2.0, upper), (0.5, lower)] {
            let check_branch = |p: f64| {
                assert!(
                    p.is_finite() && p > 0.0 && (p - j) * (inlet - j) > 0.0,
                    "macdonald={macdonald}, inlet={inlet}, p={p}"
                );
            };
            let slope = |p: f64| {
                check_branch(p);
                let u = j / p;
                let beta = beta_for(mode, 0.5, p, 0.01, 1.0, u);
                -beta * u / (1.0 - u * u)
            };
            let mut p = inlet;
            for _ in 0..STEPS {
                let k1 = slope(p);
                let k2 = slope(p + dx * k1 / 2.0);
                let k3 = slope(p + dx * k2 / 2.0);
                let k4 = slope(p + dx * k3);
                p += dx * (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0;
            }
            check_branch(p);
            assert_reference(macdonald, p, expected);
        }
    }
}
