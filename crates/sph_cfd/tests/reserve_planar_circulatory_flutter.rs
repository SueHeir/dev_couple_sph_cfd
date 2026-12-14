//! Manufactured discrete modes, not physical lander validation.

use sph_cfd::lander::{FootpadTelemetry, RigidLander2Dof};

fn check_mode(c: f64, vx: f64, vz: f64, position: impl Fn(usize) -> (f64, f64)) {
    let (x_cm, z_cm) = position(0);
    let mut body = RigidLander2Dof {
        x_cm,
        z_cm,
        vx,
        vz,
        theta: 0.0,
        omega_y: 0.0,
        mass: 2.0,
        i_yy: 1.0,
        gravity: 0.0,
        c_strut_z: 0.0,
        c_strut_theta: 0.0,
        contact_force_threshold: 0.0,
        h_cm_above_pad: 1.0,
        r_pad: 1.0,
        z_pad_floor: -100_000.0,
        z_floor_cutoff: -100_001.0,
        x_cm_max: 100_000.0,
        theta_max: 1.0,
    };

    for n in 1..=12 {
        let (x, z) = (body.x_cm, body.z_cm);
        let telemetry = FootpadTelemetry {
            total_force: [2.0 * (-32.0 * x - 24.0 * z), 0.0, 2.0 * (c * x - 32.0 * z)],
            torque_y: 0.0,
            ..FootpadTelemetry::new(x, z, body.z_floor_cutoff)
        };
        body.integrate_step(&telemetry, 0.25);

        let (px, pz) = position(n - 1);
        let (qx, qz) = position(n);
        assert_eq!(
            (body.x_cm, body.z_cm),
            (qx, qz),
            "position: c={c}, initial vz={vz}, n={n}"
        );
        assert_eq!(
            (body.vx, body.vz),
            (4.0 * (qx - px), 4.0 * (qz - pz)),
            "velocity: c={c}, initial vz={vz}, n={n}"
        );
    }
}

#[test]
fn defective_stiffness_has_linear_even_step_growth() {
    check_mode(0.0, 0.0, 4.0, |n| {
        let m = n / 2;
        let sign = [1.0, -1.0][m % 2];
        if n % 2 == 0 {
            (sign * 1.5 * m as f64, 0.0)
        } else {
            (0.0, sign)
        }
    });
}

#[test]
fn circulatory_flutter_grows_and_decays_in_opposite_quarter_turns() {
    let axes = [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)];
    check_mode(24.0, 4.0, 2.0, |n| {
        let (x, z) = axes[n % 4];
        let scale = f64::from(1_u32 << n);
        (scale * x, scale * z)
    });
    check_mode(24.0, 4.0, -8.0, |n| {
        let (x, z) = axes[(4 - n % 4) % 4];
        let scale = f64::from(1_u32 << n);
        (x / scale, z / scale)
    });
}
