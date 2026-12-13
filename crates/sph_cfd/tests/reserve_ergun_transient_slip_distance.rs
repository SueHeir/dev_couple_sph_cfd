use sph_cfd::volfrac::{solve_point_implicit_granular_speed_with_phi, GranularDragLaw};
use std::f64::consts::LN_2;

fn step(w_pred: f64, h: f64) -> f64 {
    solve_point_implicit_granular_speed_with_phi(
        GranularDragLaw::Ergun { diameter: 2.625 },
        0.5,
        0.75,
        1.0,
        0.030625,
        0.5,
        w_pred,
        h,
        false,
    )
}

fn check_refinement(expected: [f64; 3], measure: impl Fn(usize, f64) -> (f64, f64)) {
    let mut previous = None;
    for (n, reference) in [64, 128, 256].into_iter().zip(expected) {
        let (actual, error) = measure(n, LN_2 / n as f64);
        assert!(
            (actual - reference).abs() <= 1e-10,
            "N={n}: got {actual}, expected {reference}"
        );
        assert!(error > 0.0, "N={n}: signed error {error}");
        if let Some(coarse) = previous {
            let ratio = coarse / error;
            assert!(ratio > 1.98 && ratio < 2.01, "N={n}: error ratio {ratio}");
        }
        previous = Some(error);
    }
}

#[test]
fn terminal_speed_converges_from_above() {
    check_refinement(
        [0.5083789100688597, 0.5042059853239012, 0.5021071654547895],
        |n, h| {
            let mut w = 2.0;
            for _ in 0..n {
                w = step(w, h);
            }
            (w, w - 0.5)
        },
    );
}

#[test]
fn right_endpoint_travel_converges_from_below() {
    check_refinement(
        [0.40416993500750026, 0.40481618842264105, 0.4051403151030179],
        |n, h| {
            let mut w = 1.0;
            let mut sum = 0.0;
            for _ in 0..n {
                w = step(w, h);
                sum += w;
            }
            let distance = h * sum;
            (distance, 1.5_f64.ln() - distance)
        },
    );
}
