use sph_cfd::lander::{FootpadTelemetry, RigidLander2Dof};

const DT: f64 = 1.0 / 8.0;
const RESTITUTION: f64 = 0.5;

fn initial() -> RigidLander2Dof {
    RigidLander2Dof {
        x_cm: 0.0,
        z_cm: 10.0,
        theta: 0.0,
        vx: 2.0,
        vz: -1.0,
        omega_y: 0.0,
        mass: 2.0,
        i_yy: 2.0,
        r_pad: 1.0,
        h_cm_above_pad: 1.0,
        gravity: 0.0,
        c_strut_z: 0.0,
        c_strut_theta: 0.0,
        contact_force_threshold: 0.0,
        z_pad_floor: -100.0,
        z_floor_cutoff: -100.0,
        x_cm_max: 100.0,
        theta_max: 100.0,
    }
}

fn kick(jx: f64, jz: f64) -> RigidLander2Dof {
    let mut body = initial();
    let mut tel = FootpadTelemetry::new(body.x_cm, body.z_cm, body.z_floor_cutoff);
    tel.pad_force[1] = [jx / DT, 0.0, jz / DT];
    tel.total_force = tel.pad_force[1];
    tel.torque_y = -(jx + jz) / DT;
    body.integrate_step(&tel, DT);
    body
}

fn frozen_contact(body: &RigidLander2Dof) -> (f64, f64) {
    (body.vx - body.omega_y, body.vz - body.omega_y)
}

fn energy(body: &RigidLander2Dof) -> f64 {
    0.5 * body.mass * (body.vx * body.vx + body.vz * body.vz)
        + 0.5 * body.i_yy * body.omega_y * body.omega_y
}

struct Mobility {
    xx: f64,
    xz: f64,
    zx: f64,
    zz: f64,
}

impl Mobility {
    fn probe() -> Self {
        let (x, z) = frozen_contact(&initial());
        let (xx, zx) = frozen_contact(&kick(1.0, 0.0));
        let (xz, zz) = frozen_contact(&kick(0.0, 1.0));
        Self {
            xx: xx - x,
            xz: xz - x,
            zx: zx - z,
            zz: zz - z,
        }
    }

    fn sticking(&self) -> (f64, f64) {
        let (x, z) = frozen_contact(&initial());
        let dx = -x;
        let dz = -(1.0 + RESTITUTION) * z;
        let det = self.xx * self.zz - self.xz * self.zx;
        assert!(det > 0.0);
        (
            (self.zz * dx - self.xz * dz) / det,
            (self.xx * dz - self.zx * dx) / det,
        )
    }
}

#[track_caller]
fn close(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() < 1e-12,
        "got {actual}, expected {expected}"
    );
}

#[test]
fn sticking_strictly_inside_cone() {
    let mu = 6.0 / 5.0;
    let (jx, jz) = Mobility::probe().sticking();
    assert!(jx.abs() < mu * jz);
    close(jx, -11.0 / 3.0);
    close(jz, 10.0 / 3.0);

    let after = kick(jx, jz);
    let (x, z) = frozen_contact(&after);
    close(x, 0.0);
    close(z, 0.5);
    close(energy(&initial()) - energy(&after), 9.0 / 2.0);
}

#[test]
fn sliding_on_cone_when_sticking_is_infeasible() {
    let mu = 3.0 / 4.0;
    let m = Mobility::probe();
    let (stick_x, stick_z) = m.sticking();
    assert!(stick_z > 0.0 && stick_x.abs() > mu * stick_z);

    let (x0, z0) = frozen_contact(&initial());
    assert!(x0 > 0.0);
    let jz = -(1.0 + RESTITUTION) * z0 / (m.zz - mu * m.zx);
    let jx = -mu * jz;
    close(jx, -9.0 / 5.0);
    close(jz, 12.0 / 5.0);

    let after = kick(jx, jz);
    let (x, z) = frozen_contact(&after);
    close(x, 7.0 / 5.0);
    close(z, 0.5);
    close(energy(&initial()) - energy(&after), 183.0 / 50.0);
}
