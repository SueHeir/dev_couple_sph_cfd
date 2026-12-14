use sph_cfd::drag::{beta_for, SeamMode};
use std::f64::consts::{PI, TAU};

const PHASES: usize = 12_000;
const CLOSURES: [(bool, f64); 2] = [(false, 1.75), (true, 1.8)];

fn resistance(macdonald: bool, u: f64) -> f64 {
    let mode = SeamMode {
        macdonald,
        ..SeamMode::default()
    };
    u * beta_for(mode, 0.5, 2.0, 0.01, 1.0, u.abs())
}

fn mean(sample: impl Fn(f64) -> f64) -> f64 {
    (0..PHASES)
        .map(|i| sample(TAU * i as f64 / PHASES as f64))
        .sum::<f64>()
        / PHASES as f64
}

fn check(label: &str, macdonald: bool, actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-11,
        "{label} (macdonald={macdonald}): got {actual}, expected {expected}, absolute error {error}"
    );
}

#[test]
fn sinusoidal_drag_has_a_pure_cosine_third_harmonic() {
    for (macdonald, b) in CLOSURES {
        let drag = |t: f64| resistance(macdonald, t.cos());
        let cosine = 2.0 * mean(|t| drag(t) * (3.0 * t).cos());
        let sine = 2.0 * mean(|t| drag(t) * (3.0 * t).sin());
        check("third cosine", macdonald, cosine, 8.0 * b / (15.0 * PI));
        check("third sine", macdonald, sine, 0.0);
    }
}

#[test]
fn reversing_the_second_harmonic_negates_mean_drag() {
    for (macdonald, b) in CLOSURES {
        // cos(t) + cos(2t) changes sign at ±π/3 over [-π, π].
        let expected = b * (-1.0 / 3.0 + 9.0 * 3.0_f64.sqrt() / (8.0 * PI));
        let forward = mean(|t| resistance(macdonald, t.cos() + (2.0 * t).cos()));
        let reversed = mean(|t| resistance(macdonald, t.cos() - (2.0 * t).cos()));
        check("forward mean", macdonald, forward, expected);
        check("reversed mean", macdonald, reversed, -expected);
        check("mean sum", macdonald, forward + reversed, 0.0);
    }
}
