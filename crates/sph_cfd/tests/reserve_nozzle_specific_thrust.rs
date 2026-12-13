use sph_cfd::volfrac::CompressibleNozzleState;
use std::f64::consts::PI;

const GAMMA: f64 = 1.5;
const R: f64 = 200.0;
const DIAMETER: f64 = 0.02;
const AREA: f64 = PI * 1e-4;
const AMBIENT: f64 = 60_000.0;

#[track_caller]
fn check(actual: f64, expected: f64) {
    let relative_error = (actual - expected).abs() / expected.abs();
    assert!(
        relative_error <= 1e-13,
        "expected {expected}, got {actual} (relative error {relative_error:e})"
    );
}

#[test]
fn unchoked_npr_gives_half_mach_and_momentum_thrust() {
    let npr = (17.0_f64 / 16.0).powi(3);
    let state = CompressibleNozzleState::from_npr_gas(npr, DIAMETER, AMBIENT, 318.75, GAMMA, R);

    assert!(!state.choked);
    check(state.mach_e, 0.5);
    check(state.t_e, 300.0);
    check(state.u_e, 150.0);
    check(state.p_e, AMBIENT);
    check(state.mdot_kg_s / AREA, 150.0);
    check(state.thrust_n / AREA, 22_500.0);
}

#[test]
fn choked_fixed_mass_flux_preserves_specific_thrust_when_diameter_doubles() {
    let mdot = 600.0 * AREA;
    let base = CompressibleNozzleState::from_mdot_gas(mdot, DIAMETER, AMBIENT, 375.0, GAMMA, R);
    let doubled = CompressibleNozzleState::from_mdot_gas(
        4.0 * mdot,
        2.0 * DIAMETER,
        AMBIENT,
        375.0,
        GAMMA,
        R,
    );

    for (state, area) in [(&base, AREA), (&doubled, 4.0 * AREA)] {
        assert!(state.choked);
        check(state.mach_e, 1.0);
        check(state.t_e, 300.0);
        check(state.u_e, 300.0);
        check(state.p_e, 120_000.0);
        check(state.p0_e, 234_375.0);
        check(state.mdot_kg_s / area, 600.0);
        check(state.thrust_n / area, 240_000.0);
        check(state.thrust_n / state.mdot_kg_s, 400.0);
    }
    check(doubled.thrust_n, 4.0 * base.thrust_n);
}
