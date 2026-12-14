use sph_cfd::volfrac::CompressibleNozzleState;
use std::f64::consts::PI;

fn nozzle(x: f64) -> CompressibleNozzleState {
    CompressibleNozzleState::from_npr_gas(9.0 * x * x, 2.0 / PI.sqrt(), 1.0, x, 2.0, 1.0)
}

fn simpson(a: f64, b: f64, integrands: impl Fn(f64) -> (f64, f64)) -> (f64, f64) {
    const PANELS: u32 = 1024;
    let h = (b - a) / f64::from(PANELS);
    let mut time = 0.0;
    let mut impulse = 0.0;
    for i in 0..=PANELS {
        let weight = match i {
            0 | PANELS => 1.0,
            _ if i % 2 == 0 => 2.0,
            _ => 4.0,
        };
        let (dt, di) = integrands(a + f64::from(i) * h);
        time += weight * dt;
        impulse += weight * di;
    }
    (time * h / 3.0, impulse * h / 3.0)
}

#[track_caller]
fn check(actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error <= 1e-10,
        "expected {expected}, got {actual} (absolute error {error:e})"
    );
}

#[test]
fn choked_blowdown_to_half_mass() {
    let (time, impulse) = simpson(0.5, 1.0, |x| {
        let state = nozzle(x);
        if x > 0.5 {
            assert!(state.choked, "expected choked flow at x={x}");
        }
        (1.0 / state.mdot_kg_s, state.thrust_n / state.mdot_kg_s)
    });

    let sqrt3 = 3.0_f64.sqrt();
    let f = |x: f64| (8.0 * x * x.sqrt() + 2.0 / x.sqrt()) / (4.0 * sqrt3);
    check(time, (2.0_f64.sqrt() - 1.0) / (2.0 * sqrt3));
    check(impulse, f(1.0) - f(0.5));
}

#[test]
fn unchoked_blowdown_to_equilibrium() {
    let sqrt6 = 6.0_f64.sqrt();
    let z_max = 1.0 / sqrt6;
    let (time, impulse) = simpson(0.0, z_max, |z| {
        if z == 0.0 {
            return (1.0 / 3.0, 0.0);
        }
        let x = 1.0 / 3.0 + z * z;
        let state = nozzle(x);
        if z < z_max {
            assert!(!state.choked, "expected unchoked flow at x={x}");
        }
        let dt_dz = 2.0 * z / state.mdot_kg_s;
        (dt_dz, state.thrust_n * dt_dz)
    });

    check(time, 1.0 / (3.0 * sqrt6));
    check(impulse, 4.0 / (3.0 * 6.0 * sqrt6));
}
