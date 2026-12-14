use sph_cfd::{reference::shields_threshold, volfrac::bed_shear_stress_rough_wall};

fn excess_shear(d: f64, u: f64) -> f64 {
    let excess = bed_shear_stress_rough_wall(1.0, 1.0, u, 100.0, 5.0 * d)
        - shields_threshold(1.0, 2.0, 1.0, d, 1.0).1;
    assert!(excess.is_finite(), "d={d}, u={u}, excess={excess}");
    excess
}

fn bisect(mut lo: f64, mut hi: f64, f: impl Fn(f64) -> f64) -> f64 {
    let left = f(lo);
    assert!(left * f(hi) < 0.0, "no sign change on [{lo}, {hi}]");
    for _ in 0..60 {
        let mid = (lo + hi) / 2.0;
        let value = f(mid);
        if value == 0.0 || mid == lo || mid == hi {
            return mid;
        }
        if value.is_sign_positive() == left.is_sign_positive() {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo + hi) / 2.0
}

#[test]
fn fixed_speed_has_disconnected_mobile_size_ranges() {
    let f = |d| excess_shear(d, 5.7);
    assert!(f(1.0) > 0.0);
    assert!(f(2.0) < 0.0);
    assert!(f(6.0) > 0.0);
    assert!(f(12.0) < 0.0);

    for (lo, hi, expected) in [
        (1.0, 2.0, 1.4252580789593005),
        (2.0, 6.0, 3.8568949647855836),
        (6.0, 12.0, 9.55276831260486),
    ] {
        let root = bisect(lo, hi, f);
        assert!(
            (root - expected).abs() <= 1e-10,
            "root={root}, expected={expected}"
        );
    }
}

fn critical_speed(d: f64) -> f64 {
    bisect(5.0, 6.0, |u| excess_shear(d, u))
}

#[test]
fn critical_speed_minimum_marks_interior_mobility_onset() {
    let (mut lo, mut hi) = (5.0, 8.0);
    let ratio = (5.0_f64.sqrt() - 1.0) / 2.0;
    while hi - lo > 1e-8 {
        let left = hi - ratio * (hi - lo);
        let right = lo + ratio * (hi - lo);
        if critical_speed(left) < critical_speed(right) {
            hi = right;
        } else {
            lo = left;
        }
    }
    let d_min = (lo + hi) / 2.0;
    let u_min = critical_speed(d_min);
    assert!((d_min - 6.582524334901744).abs() <= 2e-6, "d_min={d_min}");
    assert!((u_min - 5.631549685104083).abs() <= 1e-11, "u_min={u_min}");

    assert!(excess_shear(d_min, u_min - 0.001) < 0.0);
    let above = u_min + 0.001;
    assert!(excess_shear(d_min, above) > 0.0);
    assert!(excess_shear(5.0, above) < 0.0);
    assert!(excess_shear(8.0, above) < 0.0);
}
