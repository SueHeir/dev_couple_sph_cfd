use sph_cfd::volfrac::settle::{damp_velocities_soa_physical, damp_velocities_vec3_physical};

fn sign(history: usize, step: usize) -> f64 {
    if history & (1 << step) == 0 {
        -1.0
    } else {
        1.0
    }
}

fn mean(count: usize, moment: impl Fn(usize) -> f64) -> f64 {
    fn sum(start: usize, len: usize, moment: &impl Fn(usize) -> f64) -> f64 {
        if len == 1 {
            return moment(start);
        }
        let mid = len / 2;
        sum(start, mid, moment) + sum(start + mid, len - mid, moment)
    }
    sum(0, count, &moment) / count as f64
}

fn check(label: &str, actual: f64, expected: f64) {
    let tolerance = 1e-12 * expected.abs().max(1.0);
    assert!(
        actual.is_finite() && expected.is_finite() && (actual - expected).abs() <= tolerance,
        "{label}: got {actual}, expected {expected} within {tolerance}"
    );
}

#[test]
fn vec3_stationary_covariance_predicts_displacement_variance() {
    const N: usize = 10;
    const HISTORIES: usize = 1 << N;
    let r = 0.5_f64;
    let tau = 1.0 / 2.0_f64.ln();
    let kick = (1.0 - r * r).sqrt();
    let mut v: [[f64; 3]; HISTORIES] = std::array::from_fn(|h| [sign(h, 0), 0.0, 0.0]);
    let mut x = v.map(|velocity| velocity[0]);

    for step in 1..N {
        damp_velocities_vec3_physical(&mut v, 1.0, tau);
        for (h, velocity) in v.iter_mut().enumerate() {
            velocity[0] += kick * sign(h, step);
            x[h] += velocity[0];
        }
    }

    check("E[X]", mean(HISTORIES, |h| x[h]), 0.0);
    check("E[v9^2]", mean(HISTORIES, |h| v[h][0].powi(2)), 1.0);
    check(
        "E[v0*v9]",
        mean(HISTORIES, |h| sign(h, 0) * v[h][0]),
        r.powi(9),
    );
    let prediction =
        N as f64 * (1.0 + r) / (1.0 - r) - 2.0 * r * (1.0 - r.powi(N as i32)) / (1.0 - r).powi(2);
    check("E[X^2]", mean(HISTORIES, |h| x[h].powi(2)), prediction);
}

#[test]
fn soa_zero_start_component_moments_and_fourth_cumulants() {
    const N: usize = 8;
    const HISTORIES: usize = 1 << N;
    let r = 2.0_f64 / 3.0;
    let tau = 1.0 / 1.5_f64.ln();
    let mut vx = [0.0; HISTORIES];
    let mut vy = [0.0; HISTORIES];
    let mut vz = [0.0; HISTORIES];

    for step in 0..N {
        damp_velocities_soa_physical(&mut vx, &mut vy, &mut vz, 1.0, tau);
        for h in 0..HISTORIES {
            let sigma = sign(h, step);
            vx[h] += sigma;
            vy[h] -= 2.0 * sigma;
            vz[h] += 3.0 * sigma;
        }
    }

    for (axis, v, a) in [("x", &vx, 1.0_f64), ("y", &vy, -2.0), ("z", &vz, 3.0)] {
        let m2 = mean(HISTORIES, |h| v[h].powi(2));
        let m4 = mean(HISTORIES, |h| v[h].powi(4));
        check(&format!("{axis} mean"), mean(HISTORIES, |h| v[h]), 0.0);
        check(
            &format!("{axis} second moment"),
            m2,
            a.powi(2) * (1.0 - r.powi(16)) / (1.0 - r.powi(2)),
        );
        check(
            &format!("{axis} fourth cumulant"),
            m4 - 3.0 * m2.powi(2),
            -2.0 * a.powi(4) * (1.0 - r.powi(32)) / (1.0 - r.powi(4)),
        );
    }
}
