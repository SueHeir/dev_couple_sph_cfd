use sph_cfd::lander::VerticalLanderConfig;

const H: f64 = 0.125;

fn step(cfg: &VerticalLanderConfig, (z, v): (f64, f64)) -> (f64, f64) {
    let force = 20.0 - 8.0 * z;
    assert!(
        force > cfg.contact_force_threshold,
        "lost contact at z={z}, force={force}"
    );
    cfg.integrate_step(z, v, force, H)
}

#[test]
fn undamped_steps_preserve_the_modified_quadratic() {
    let cfg =
        VerticalLanderConfig::new(2.0, 10.0, 0.0, -10.0, -11.0).with_contact_force_threshold(1.0);
    let (mut z, mut v) = (0.5, -0.25);
    let initial = v * v + 4.0 * z * z;

    for n in 1..=128 {
        (z, v) = step(&cfg, (z, v));
        let ordinary = v * v + 4.0 * z * z;
        if n == 1 {
            assert!(
                (ordinary - initial).abs() > 1e-12,
                "ordinary quadratic did not change"
            );
        }
        let modified = ordinary - 4.0 * H * z * v;
        assert!(
            (modified - 1.125).abs() <= 1e-12,
            "step {n}: modified quadratic={modified}"
        );
    }
}

#[test]
fn damped_steps_contract_signed_phase_area_by_three_quarters() {
    let cfg =
        VerticalLanderConfig::new(2.0, 10.0, 4.0, -10.0, -11.0).with_contact_force_threshold(1.0);
    let mut points = [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0)];

    for n in 1..=12 {
        points = points.map(|point| step(&cfg, point));
        let [(z0, v0), (z1, v1), (z2, v2)] = points;
        let det = (z1 - z0) * (v2 - v0) - (v1 - v0) * (z2 - z0);
        let expected = 0.75_f64.powi(n);
        assert!(
            (det - expected).abs() <= 1e-13,
            "step {n}: determinant={det}, expected={expected}"
        );
    }
}
