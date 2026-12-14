use sph_cfd::volfrac::CompressibleNozzleState;
use std::f64::consts::{PI, SQRT_2};

const MASS_FLUX: f64 = 2.0 * SQRT_2;

fn unit_exit(npr: f64, ambient: f64) -> CompressibleNozzleState {
    CompressibleNozzleState::from_npr_gas(npr, 2.0 / PI.sqrt(), ambient, 3.0, 2.0, 1.0)
}

#[track_caller]
fn close(actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-12,
        "actual={actual}, expected={expected}, absolute error={error}"
    );
}

#[test]
fn mass_matched_exit_recovers_downstream_jump_state() {
    // With rho1 = p1 = 1, momentum flux is 1 + j² = 9 and h0 = 2 + j²/2 = 6.
    let momentum = 9.0;
    let h0 = 6.0;
    let p2 = 5.0;
    let u2 = (momentum - p2) / MASS_FLUX;
    let rho2 = MASS_FLUX / u2;
    let t2 = (h0 - 0.5 * u2 * u2) / 2.0;

    let (mut low, mut high) = (1.1, 2.0);
    assert!(unit_exit(low, p2).mdot_kg_s < MASS_FLUX);
    assert!(unit_exit(high, p2).mdot_kg_s > MASS_FLUX);
    for _ in 0..54 {
        let mid = (low + high) * 0.5;
        let flux = unit_exit(mid, p2).mdot_kg_s;
        assert!(flux.is_finite());
        if flux < MASS_FLUX {
            low = mid;
        } else {
            high = mid;
        }
    }

    let exit = unit_exit((low + high) * 0.5, p2);
    assert!(!exit.choked);
    close(exit.mdot_kg_s, MASS_FLUX);
    close(exit.p_e, p2);
    close(exit.p0_e, 36.0 / 5.0);
    close(exit.rho_e, rho2);
    close(exit.t_e, t2);
    close(exit.u_e, u2);
    close(exit.thrust_n + exit.p_e, momentum);
    close(2.0 * exit.t_e + 0.5 * exit.u_e * exit.u_e, h0);
}

#[test]
fn critical_area_growth_matches_static_shock_entropy_increase() {
    let upstream = unit_exit(9.0, 1.0);
    let downstream = unit_exit(36.0 / 5.0, 1.0);
    assert!(upstream.choked && downstream.choked);

    // At sonic conditions h0 = 6 gives T* = u* = 2, so j* = p* = 4 p0 / 9.
    let area1 = MASS_FLUX / upstream.mdot_kg_s;
    let area2 = MASS_FLUX / downstream.mdot_kg_s;
    close(area1, SQRT_2 / 2.0);
    close(area2, 5.0 * SQRT_2 / 8.0);

    let ratio = area2 / area1;
    close(ratio, 5.0 / 4.0);
    let entropy_jump_over_r = (5.0_f64 / 2.0).ln() - 2.0_f64.ln();
    close(ratio.ln(), entropy_jump_over_r);
}
