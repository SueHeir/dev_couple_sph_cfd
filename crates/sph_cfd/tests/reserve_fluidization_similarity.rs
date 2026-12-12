use sph_cfd::reference::{u_mf_balance, u_mf_wen_yu};

const G: f64 = 10.0;
const AR: f64 = 120_000.0;

struct Bed {
    rho_f: f64,
    rho_s: f64,
    d: f64,
    mu: f64,
}

// Quadrupling d and multiplying kinematic viscosity by eight preserves
// Ar = (rho_s/rho_f - 1) g d³/nu² and doubles the velocity scale nu/d.
const BEDS: [Bed; 2] = [
    Bed {
        rho_f: 1000.0,
        rho_s: 2500.0,
        d: 0.002,
        mu: 0.001,
    },
    Bed {
        rho_f: 500.0,
        rho_s: 1250.0,
        d: 0.008,
        mu: 0.004,
    },
];

fn check_ratio(actual: f64, expected: f64) {
    let residual = actual / expected - 1.0;
    assert!(
        residual.abs() < 1e-12,
        "actual={actual}, expected={expected}, relative residual={residual}"
    );
}

#[test]
fn wen_yu_preserves_reynolds_number_and_scales_velocity() {
    let [(u1, re1), (u2, re2)] = BEDS.map(|bed| {
        let (u, ar, reported_re) = u_mf_wen_yu(bed.rho_f, bed.rho_s, G, bed.d, bed.mu);
        assert!(u > 0.0);
        let re = u * bed.d / (bed.mu / bed.rho_f);
        check_ratio(ar, AR);
        check_ratio(reported_re, re);
        check_ratio(re * (re + 67.4), 0.0408 * AR);
        (u, re)
    });

    check_ratio(re2, re1);
    check_ratio(u2, 2.0 * u1);
}

#[test]
fn packed_bed_balance_preserves_reynolds_number_and_scales_velocity() {
    let eps: f64 = 0.4;
    let (c1, c2) = (150.0, 1.75);
    let [(u1, re1), (u2, re2)] = BEDS.map(|bed| {
        let u = u_mf_balance(c1, c2, eps, bed.rho_f, bed.rho_s, G, bed.d, bed.mu);
        assert!(u > 0.0);
        let re = u * bed.d / (bed.mu / bed.rho_f);
        check_ratio(c1 * (1.0 - eps) * re + c2 * re * re, eps.powi(3) * AR);
        (u, re)
    });

    check_ratio(re2, re1);
    check_ratio(u2, 2.0 * u1);
}
