use sph_cfd::volfrac::nozzle::CompressibleNozzleState;
use std::f64::consts::PI;

fn check(actual: f64, expected: f64) {
    assert!(
        actual.is_finite()
            && expected.is_finite()
            && (actual - expected).abs() <= 1e-12 * expected.abs().max(1.0),
        "expected {expected:.16e}, got {actual:.16e}"
    );
}

fn assert_finite(s: &CompressibleNozzleState) {
    assert!(
        [
            s.mdot_kg_s,
            s.mach_e,
            s.u_e,
            s.t_e,
            s.p_e,
            s.rho_e,
            s.p0_e,
            s.thrust_n,
            s.gamma,
            s.r_gas,
            s.p_amb,
            s.t0,
        ]
        .into_iter()
        .all(f64::is_finite),
        "{s:?}"
    );
}

#[test]
fn subsonic_temperature_peaks_while_enthalpy_and_entropy_proxy_rise() {
    let d = 2.0 / PI.sqrt();
    let mut previous = None;
    for (p, temperature, proxy) in [
        (1.75, 35.0 / 16.0, 175.0 / 64.0),
        (1.5, 9.0 / 4.0, 27.0 / 8.0),
        (1.25, 35.0 / 16.0, 245.0 / 64.0),
    ] {
        let u = 3.0 - p;
        let t0 = 3.0 * u - 0.75 * u * u;
        let exit = |npr| CompressibleNozzleState::from_npr_gas(npr, d, p, t0, 2.0, 1.0);
        let (mut low, mut high) = (1.0, 2.25);
        for _ in 0..60 {
            let mid = 0.5 * (low + high);
            let trial = exit(mid);
            assert_finite(&trial);
            if trial.mdot_kg_s < 1.0 {
                low = mid;
            } else {
                high = mid;
            }
        }
        let s = exit(0.5 * (low + high));
        assert_finite(&s);
        assert!(!s.choked && s.mach_e > 0.0 && s.mach_e < 1.0);
        check(s.mdot_kg_s, 1.0);
        check(s.p_e, p);
        check(s.u_e, u);
        check(s.p_e + s.mdot_kg_s * s.u_e, 3.0);
        check(s.t_e, temperature);

        let h0 = 2.0 * s.t_e + 0.5 * s.u_e.powi(2);
        let entropy_proxy = s.t_e.powi(2) / s.p_e;
        check(h0, 2.0 * t0);
        check(entropy_proxy, proxy);
        if let Some((last_h0, last_proxy)) = previous {
            assert!(h0 > last_h0 && entropy_proxy > last_proxy);
        }
        previous = Some((h0, entropy_proxy));
    }
}

#[test]
fn sonic_exit_attains_heat_ceiling_at_momentum_three() {
    let d = 2.0 / PI.sqrt();
    for (i, t0) in [2.0, 3.0, 4.5].into_iter().enumerate() {
        let s = CompressibleNozzleState::from_mdot_gas(1.0, d, 0.25, t0, 2.0, 1.0);
        assert_finite(&s);
        assert!(s.choked && s.p_e > 0.25);
        check(s.mdot_kg_s, 1.0);
        check(s.mach_e, 1.0);
        check(s.u_e, (2.0 * s.t_e).sqrt());
        let pi = s.thrust_n + 0.25;
        check(pi, s.p_e + s.mdot_kg_s * s.u_e);
        check(pi.powi(2), 3.0 * t0);
        match i {
            0 => assert!(pi < 3.0),
            1 => {
                check(pi, 3.0);
                check(s.u_e, 2.0);
                check(s.p_e, 1.0);
                check(s.t_e, 2.0);
                let h0 = 2.0 * s.t_e + 0.5 * s.u_e.powi(2);
                check(h0, 6.0 - 1.5 * (s.u_e - 2.0).powi(2));
                check(h0, 6.0);
            }
            _ => assert!(pi > 3.0),
        }
    }
}
