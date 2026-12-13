use sph_cfd::volfrac::CompressibleNozzleState;
use std::f64::consts::PI;

const AMBIENT: f64 = 60_000.0;
const AREA: f64 = PI * 1e-4;
const H: f64 = 1.0 / 1024.0;

fn check_regularity(
    normalized: impl Fn(CompressibleNozzleState) -> f64,
    expected_slope: f64,
    left_curvature: f64,
) {
    let sample = |x: f64| {
        let state = CompressibleNozzleState::from_npr_gas(
            (9.0 / 4.0) * x,
            0.02,
            AMBIENT,
            450.0,
            2.0,
            200.0,
        );
        assert_eq!(state.choked, x >= 1.0, "x={x}");
        normalized(state)
    };

    let a = sample(1.0);
    for (s, expected_curvature, tolerance) in [(-1.0, left_curvature, 1e-5), (1.0, 0.0, 1e-7)] {
        let [b, c, d] = [1.0, 2.0, 3.0].map(|j| sample(1.0 + s * j * H));
        let slope = s * (-11.0 * a + 18.0 * b - 9.0 * c + 2.0 * d) / (6.0 * H);
        let curvature = (2.0 * a - 5.0 * b + 4.0 * c - d) / (H * H);
        assert!(
            (slope - expected_slope).abs() <= 5e-9,
            "side={s}, slope={slope}, expected {expected_slope}"
        );
        assert!(
            (curvature - expected_curvature).abs() <= tolerance,
            "side={s}, curvature={curvature}, expected {expected_curvature}"
        );
    }
}

#[test]
fn thrust_is_c1_but_not_c2_at_choking() {
    // Isentropic M² = 3√x - 2 gives 2M² below choking; sonic momentum
    // plus pressure thrust gives 2x + (x - 1) above it.
    check_regularity(|state| state.thrust_n / (AMBIENT * AREA), 3.0, -1.5);
}

#[test]
fn mass_flow_is_c1_but_not_c2_at_choking() {
    // Below choking T = 300/√x, so normalized flux is √(3x - 2√x).
    // At the sonic limit T = 300 and exit pressure is x times ambient, giving flux x.
    let sonic_scale = AREA * AMBIENT * (2.0_f64 / (200.0 * 300.0)).sqrt();
    check_regularity(|state| state.mdot_kg_s / sonic_scale, 1.0, -0.75);
}
