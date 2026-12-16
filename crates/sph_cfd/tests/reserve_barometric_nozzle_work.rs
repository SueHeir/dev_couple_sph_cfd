use sph_cfd::volfrac::CompressibleNozzleState;
use std::f64::consts::{LN_2, PI};

fn thrust(h: f64) -> f64 {
    let ambient = (-h).exp();
    let npr = (9.0 / 4.0) / ambient;
    CompressibleNozzleState::from_npr_gas(npr, 2.0 / PI.sqrt(), ambient, 3.0, 2.0, 1.0).thrust_n
}

fn simpson(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    const PANELS: u32 = 1024;
    let step = (b - a) / f64::from(PANELS);
    let mut sum = f(a) + f(b);
    for i in 1..PANELS {
        let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
        sum += weight * f(a + f64::from(i) * step);
    }
    sum * step / 3.0
}

#[test]
fn unchoked_thrust_work_to_choking() {
    let work = simpson((9.0_f64 / 16.0).ln(), 0.0, thrust);
    // Integral of 6 exp(-h/2) - 4 exp(-h).
    assert!((work - 8.0 / 9.0).abs() <= 1e-12, "work = {work}");
}

#[test]
fn choked_unstable_equilibrium_and_work_barrier() {
    let net_force = |h| thrust(h) - 2.5;
    let (mut lo, mut hi) = (0.0, 2.0);
    assert!(net_force(lo) < 0.0 && net_force(hi) > 0.0);
    for _ in 0..60 {
        let mid = (lo + hi) / 2.0;
        if net_force(mid) < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let root = (lo + hi) / 2.0;
    assert!((root - LN_2).abs() <= 1e-12, "root = {root}");
    assert!(net_force(root).abs() <= 1e-12);
    assert!(net_force(root - 0.125) < 0.0);
    assert!(net_force(root + 0.125) > 0.0);

    let barrier = simpson(0.0, root, |h| -net_force(h));
    // Choked thrust is 3 - exp(-h), so the opposing work integrates exp(-h) - 1/2.
    assert!(
        (barrier - (1.0 - LN_2) / 2.0).abs() <= 1e-12,
        "barrier = {barrier}"
    );
}
