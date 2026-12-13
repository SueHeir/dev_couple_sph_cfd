use sph_cfd::lander::{FootpadTelemetry, RigidLander2Dof};

const DT: f64 = 1.0 / 16.0;
const Z_REF: f64 = 10.0;

fn lander(q: [f64; 2], v: [f64; 2]) -> RigidLander2Dof {
    RigidLander2Dof {
        x_cm: 0.0,
        z_cm: Z_REF + q[0],
        vx: 0.0,
        vz: v[0],
        theta: q[1] / 2.0,
        omega_y: v[1] / 2.0,
        mass: 1.0,
        i_yy: 4.0,
        gravity: 0.0,
        c_strut_z: 0.0,
        c_strut_theta: 0.0,
        contact_force_threshold: 0.0,
        h_cm_above_pad: 1.0,
        r_pad: 1.0,
        z_pad_floor: -100.0,
        z_floor_cutoff: -100.0,
        x_cm_max: 100.0,
        theta_max: 100.0,
    }
}

fn loads(body: &RigidLander2Dof, right_stiffness: f64) -> FootpadTelemetry {
    let z = body.z_cm - Z_REF;
    let left = -25.0 * (z + body.theta);
    let right = -right_stiffness * (z - body.theta);
    let mut tel = FootpadTelemetry::new(body.x_cm, body.z_cm, body.z_floor_cutoff);
    tel.pad_force[0][2] = left;
    tel.pad_force[1][2] = right;
    tel.total_force[2] = left + right;
    tel.torque_y = left - right;
    tel
}

fn check(n: usize, quantity: &str, actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 1e-12,
        "step {n}, {quantity}: got {actual}, expected {expected}"
    );
}

#[test]
fn two_support_modes_follow_discrete_cosines_without_leakage() {
    for ([x, y], lambda) in [([3.0, 1.0], 35.0), ([-1.0, 3.0], 5.0)] {
        let q0 = [x / 64.0, y / 64.0];
        let mut body = lander(q0, [0.0; 2]);
        let a = (1.0 - lambda * DT * DT / 2.0).acos();

        for n in 1..=32 {
            body.integrate_step(&loads(&body, 7.0), DT);
            let scale = ((n as f64 + 0.5) * a).cos() / (a / 2.0).cos();
            let z = body.z_cm - Z_REF;
            let pitch = 2.0 * body.theta;
            check(n, "z", z, q0[0] * scale);
            check(n, "2 theta", pitch, q0[1] * scale);
            check(n, "transverse displacement", x * pitch - y * z, 0.0);
            check(
                n,
                "transverse velocity",
                x * 2.0 * body.omega_y - y * body.vz,
                0.0,
            );
        }
    }
}

#[test]
fn left_support_preserves_neutral_momentum_and_linear_drift() {
    let mut body = lander([1.0 / 64.0, 0.0], [1.0 / 8.0, -1.0 / 4.0]);
    for n in 1..=32 {
        let tel = loads(&body, 0.0);
        if n == 1 {
            check(0, "initial left load", tel.pad_force[0][2], -25.0 / 64.0);
        }
        body.integrate_step(&tel, DT);
        check(
            n,
            "neutral momentum",
            body.vz - 4.0 * body.omega_y,
            5.0 / 8.0,
        );
        check(
            n,
            "neutral drift",
            body.z_cm - Z_REF - 4.0 * body.theta,
            1.0 / 64.0 + n as f64 * DT * 5.0 / 8.0,
        );
    }
}
