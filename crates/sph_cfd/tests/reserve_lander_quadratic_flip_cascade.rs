use sph_cfd::lander::VerticalLanderConfig;

type State = (f64, f64);
type Matrix = [[f64; 2]; 2];

fn step(config: &VerticalLanderConfig, a: f64, (z, v): State) -> State {
    config.integrate_step(z, v, 32.0 + a - z * z - 2.0 * z, 1.0)
}

fn return_jacobian(config: &VerticalLanderConfig, a: f64, (z, v): State, period: usize) -> Matrix {
    const H: f64 = 1.0 / (1 << 20) as f64;
    let evolve = |initial| (0..period).fold(initial, |state, _| step(config, a, state));
    let column = |dz, dv| {
        let plus = evolve((z + dz, v + dv));
        let minus = evolve((z - dz, v - dv));
        (
            (plus.0 - minus.0) / (2.0 * H),
            (plus.1 - minus.1) / (2.0 * H),
        )
    };
    let (zz, vz) = column(H, 0.0);
    let (zv, vv) = column(0.0, H);
    [[zz, zv], [vz, vv]]
}

fn assert_matrix(actual: Matrix, expected: Matrix) {
    for i in 0..2 {
        for j in 0..2 {
            assert!(
                (actual[i][j] - expected[i][j]).abs() <= 1e-7,
                "entry [{i}][{j}]: got {actual:?}, expected {expected:?}"
            );
        }
    }
}

#[test]
fn two_cycle_crosses_flip_with_defective_return() {
    let config = VerticalLanderConfig::new(1.0, 32.0, 0.0, -16.0, -16.0);
    // Linearizing z_next + z_prev = a - z² gives δz_next = -2z δz - δz_prev.
    // With δz_prev = δz - δv, the two-step trace is 4 z0 z1 - 2.
    for (a, initial, first_z, expected_trace) in [
        (3.25, (1.5, 1.0), 0.5, 1.0),
        (4.0, (2.0, 2.0), 0.0, -2.0),
        (4.5625, (2.25, 2.5), -0.25, -4.25),
    ] {
        let first = step(&config, a, initial);
        assert_eq!(first.0, first_z, "a={a}");
        assert_eq!(step(&config, a, first), initial, "a={a}");

        let jac = return_jacobian(&config, a, initial, 2);
        let trace = jac[0][0] + jac[1][1];
        assert!(
            (trace - expected_trace).abs() <= 1e-7,
            "a={a}: trace {trace}, expected {expected_trace}"
        );
        if a == 4.0 {
            assert_matrix(jac, [[-1.0, 0.0], [4.0, -1.0]]);
        }
    }
}

#[test]
fn primitive_four_cycle_has_predicted_return() {
    let config = VerticalLanderConfig::new(1.0, 32.0, 0.0, -16.0, -16.0);
    // Heights s,t,s,-t require s²=a and t²=a-2s; v is the backward difference.
    let a: f64 = 81.0 / 16.0;
    let s = a.sqrt();
    let t = (a - 2.0 * s).sqrt();
    let initial = (s, s + t);
    assert_eq!(initial, (2.25, 3.0));
    let mut state = initial;
    for expected in [(0.75, -1.5), (2.25, 1.5), (-0.75, -3.0), initial] {
        state = step(&config, a, state);
        assert_eq!(state, expected);
    }

    // The height tangent gives (δz4, δz3) in the (δz0, δv0) basis;
    // subtract the previous height row to recover δv4.
    let mut prev = [1.0, -1.0];
    let mut current = [1.0, 0.0];
    for z in [s, t, s, -t] {
        let next = std::array::from_fn(|i| -2.0 * z * current[i] - prev[i]);
        prev = current;
        current = next;
    }
    let tangent = [current, std::array::from_fn(|i| current[i] - prev[i])];
    assert_eq!(tangent, [[-47.9375, 10.125], [-20.8125, 4.375]]);
    assert_matrix(return_jacobian(&config, a, initial, 4), tangent);
}
