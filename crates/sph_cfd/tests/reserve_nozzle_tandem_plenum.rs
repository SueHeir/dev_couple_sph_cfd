use sph_cfd::volfrac::CompressibleNozzleState;
use std::f64::consts::PI;

const INLET_AREA: f64 = 1.0;

#[track_caller]
fn check(actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-12,
        "expected {expected}, got {actual}, absolute error {error:e}"
    );
}

fn nozzle(up: f64, down: f64, area: f64) -> CompressibleNozzleState {
    let diameter = (4.0 * area / PI).sqrt();
    CompressibleNozzleState::from_npr_gas(up / down, diameter, down, 1.0, 2.0, 1.0)
}

fn balance(
    supply: f64,
    back: f64,
    outlet_area: f64,
) -> (f64, CompressibleNozzleState, CompressibleNozzleState) {
    // The stagnant, fully mixed plenum supplies the second stage at the original T0.
    let stages = |p| (nozzle(supply, p, INLET_AREA), nozzle(p, back, outlet_area));
    let residual = |p| {
        let (inlet, outlet) = stages(p);
        let difference = inlet.mdot_kg_s - outlet.mdot_kg_s;
        assert!(difference.is_finite());
        difference
    };

    let (mut lo, mut hi) = (back, supply);
    for _ in 0..60 {
        let mid = (lo + hi) / 2.0;
        if residual(mid) > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let p = (lo + hi) / 2.0;
    assert!(residual(p - 1e-6) > 0.0);
    assert!(residual(p + 1e-6) < 0.0);
    let (inlet, outlet) = stages(p);
    check(inlet.mdot_kg_s, outlet.mdot_kg_s);
    (p, inlet, outlet)
}

#[test]
fn choked_pair_keeps_common_flux_as_back_pressure_rises() {
    let [low, high] = [1.0, 1.5].map(|back| {
        let (p, inlet, outlet) = balance(12.0, back, 3.0);
        check(p, 4.0);
        assert!(inlet.choked && outlet.choked);
        let flux = 12.0 * (16.0_f64 / 27.0).sqrt();
        check(inlet.mdot_kg_s / INLET_AREA, flux);
        check(outlet.mdot_kg_s / INLET_AREA, flux);
        check(
            outlet.thrust_n - outlet.mdot_kg_s * outlet.u_e,
            (16.0 / 9.0 - back) * 3.0,
        );
        outlet.thrust_n
    });
    check(low - high, 1.5);
}

#[test]
fn unchoked_pair_matches_isentropic_flux_at_each_stage() {
    let outlet_area = 2.7_f64.sqrt();
    let (p, inlet, outlet) = balance(2.25, 1.0, outlet_area);
    check(p, 1.44);
    assert!(!inlet.choked && !outlet.choked);

    let flux_squared = |up: f64, down: f64| 4.0 * up * down * (1.0 - (down / up).sqrt());
    check(
        (inlet.mdot_kg_s / INLET_AREA).powi(2),
        flux_squared(2.25, 1.44),
    );
    check(
        (outlet.mdot_kg_s / outlet_area).powi(2),
        flux_squared(1.44, 1.0),
    );
    let common_flow = 2.592_f64.sqrt();
    check(inlet.mdot_kg_s, common_flow);
    check(outlet.mdot_kg_s, common_flow);
}
