use sph_cfd::lander::VerticalLanderConfig;

fn first_exit(a: f64, c: f64) -> (usize, f64, f64, f64) {
    const DT: f64 = 1.0;
    let config =
        VerticalLanderConfig::new(1.0, 0.0, c, -10.0, -11.0).with_contact_force_threshold(0.0);
    let (mut z, mut v) = (-a, -1.0);
    let mut impulse = 0.0;
    for step in 1..=4 {
        let reaction = (-z).max(0.0);
        impulse += reaction * DT;
        (z, v) = config.integrate_step(z, v, reaction, DT);
        assert!(z.is_finite() && v.is_finite(), "a={a}, c={c}, step={step}");
        if z >= 0.0 {
            return (step, z, v, impulse);
        }
    }
    panic!("no exit within four steps for a={a}, c={c}");
}

fn assert_close(actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-13,
        "expected {expected}, got {actual}"
    );
}

#[test]
fn undamped_exit_preserves_speed_and_reverses_penetration() {
    for a in [1.0 / 8.0, 3.0 / 8.0, 5.0 / 8.0, 7.0 / 8.0] {
        let (steps, z, v, impulse) = first_exit(a, 0.0);
        assert_eq!(steps, 3, "a={a}");
        assert_close(z, a);
        assert_close(v, 1.0);
        assert_close(impulse, 2.0);
    }
}

#[test]
fn damped_uniform_phase_exit_speed_and_retained_energy() {
    let offset = 0.25 / 3.0_f64.sqrt();
    let mut mean_speed = 0.0;
    let mut mean_retained = 0.0;
    for (midpoint, expected_steps) in [(0.25, 3), (0.75, 2)] {
        for a in [midpoint - offset, midpoint + offset] {
            let (steps, _, v, _) = first_exit(a, 0.5);
            assert_eq!(steps, expected_steps, "a={a}");
            assert!(v > 0.0, "a={a}, exit velocity={v}");
            mean_speed += 0.25 * v;
            mean_retained += 0.25 * v * v;
        }
    }

    // Integrating 3/8 - a/4 and 1/4 + a/2 on their respective half-intervals
    // gives 5/32 + 10/32; their squares give 19/384 + 76/384.
    assert_close(mean_speed, 15.0 / 32.0);
    assert_close(mean_retained, 95.0 / 384.0);
}
