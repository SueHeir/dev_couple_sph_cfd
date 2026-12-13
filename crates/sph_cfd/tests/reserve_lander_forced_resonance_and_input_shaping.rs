use sph_cfd::lander::VerticalLanderConfig;

fn response<const N: usize>(k: f64, input: impl Fn(usize) -> f64) -> [(f64, f64); N] {
    let config =
        VerticalLanderConfig::new(1.0, 10.0, 0.0, -10.0, -11.0).with_contact_force_threshold(1.0);
    let mut state = (0.0, 0.0);
    std::array::from_fn(|i| {
        let (z, v) = state;
        let force = 10.0 - k * z + input(i);
        assert!(force > 1.0, "kick {i}: force={force}");
        state = config.integrate_step(z, v, force, 1.0 / 8.0);
        state
    })
}

fn check(states: &[(f64, f64)], step: usize, expected_v: f64) {
    let (z, v) = states[step - 1];
    assert!(
        z.abs() <= 1e-13 && (v - expected_v).abs() <= 1e-13,
        "step {step}: expected (0, {expected_v}), got ({z}, {v})"
    );
}

#[test]
fn resonant_velocity_grows_while_constant_input_returns_to_rest() {
    let cycle = [1.0 / 8.0, 0.0, -1.0 / 8.0, 0.0];
    let resonant = response::<32>(128.0, |i| cycle[i % 4]);
    let constant = response::<32>(128.0, |_| 1.0 / 8.0);

    for m in 1..=8 {
        check(&resonant, 4 * m, m as f64 / 32.0);
        check(&constant, 4 * m, 0.0);
    }
}

#[test]
fn second_pulse_cancels_motion_at_kick_three_but_not_kick_two() {
    let pulses = |second| response::<10>(64.0, |i| if i == 0 || i == second { 1.0 } else { 0.0 });
    let timed = pulses(3);
    check(&timed, 3, -1.0 / 8.0);
    for step in 4..=10 {
        check(&timed, step, 0.0);
    }

    let early = pulses(2);
    for step in [4, 10] {
        check(&early, step, -1.0 / 8.0);
    }
}
