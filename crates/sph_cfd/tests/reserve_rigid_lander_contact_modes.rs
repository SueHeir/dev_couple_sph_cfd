use sph_cfd::lander::{FootpadTelemetry, RigidLander2Dof};

const H: f64 = 0.125;

fn lander() -> RigidLander2Dof {
    RigidLander2Dof {
        x_cm: 0.0,
        z_cm: 10.0,
        vx: 0.0,
        vz: 1.0,
        theta: 0.0,
        omega_y: 1.0,
        mass: 2.0,
        i_yy: 4.0,
        gravity: 2.0,
        c_strut_z: 4.0,
        c_strut_theta: 8.0,
        contact_force_threshold: 4.0,
        h_cm_above_pad: 1.0,
        r_pad: 1.0,
        z_pad_floor: -100.0,
        z_floor_cutoff: -99.0,
        x_cm_max: 100.0,
        theta_max: 2.0,
    }
}

fn forces(left: f64, right: f64, torque_y: f64) -> FootpadTelemetry {
    let mut tel = FootpadTelemetry::new(0.0, 10.0, -99.0);
    tel.pad_force[0][2] = left;
    tel.pad_force[1][2] = right;
    tel.total_force[2] = left + right;
    tel.torque_y = torque_y;
    tel
}

fn check(step: i32, field: &str, actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 1e-13,
        "step {step}, {field}: expected {expected}, got {actual}"
    );
}

#[test]
fn one_loaded_pad_engages_only_pitch_damping_at_total_threshold() {
    let mut asymmetric = lander();
    asymmetric.integrate_step(&forces(6.0, -2.0, 8.0), H);
    check(1, "asymmetric omega_y", asymmetric.omega_y, 1.0);
    check(1, "asymmetric vz", asymmetric.vz, 1.0);
    check(1, "asymmetric theta", asymmetric.theta, 0.125);

    let mut balanced = lander();
    balanced.integrate_step(&forces(2.0, 2.0, 0.0), H);
    check(1, "balanced omega_y", balanced.omega_y, 1.0);
    check(1, "balanced vz", balanced.vz, 1.0);
}

#[test]
fn total_above_threshold_damps_both_modes_with_post_kick_drift() {
    let mut body = lander();
    let tel = forces(3.0, 3.0, 0.0);
    for n in 1..=8 {
        body.integrate_step(&tel, H);

        let decay = 0.75_f64.powi(n);
        let post_kick_sum = 3.0 * (1.0 - decay);
        check(n, "omega_y", body.omega_y, decay);
        check(n, "vz", body.vz, 0.5 + 0.5 * decay);
        check(n, "theta", body.theta, H * post_kick_sum);
        check(
            n,
            "z_cm",
            body.z_cm,
            10.0 + 0.5 * H * (f64::from(n) + post_kick_sum),
        );
    }
}
