use sph_cfd::reference::u_mf_balance;

fn u_mf(g: f64) -> f64 {
    let u = u_mf_balance(
        150.0,
        1.75,
        0.5,
        1.0 / 14.0,
        15.0 / 14.0,
        g,
        1.0,
        1.0 / 600.0,
    );
    assert!(u.is_finite(), "nonfinite speed at g={g}");
    u
}

fn bisect(mut lo: f64, mut hi: f64, residual: impl Fn(f64) -> f64) -> f64 {
    let left = residual(lo);
    let right = residual(hi);
    assert!(left.is_finite() && right.is_finite());
    assert!(
        left * right < 0.0,
        "no sign change on [{lo}, {hi}]: {left}, {right}"
    );
    for _ in 0..64 {
        let mid = (lo + hi) / 2.0;
        let value = residual(mid);
        assert!(value.is_finite(), "nonfinite residual at {mid}");
        if (value < 0.0) == (left < 0.0) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo + hi) / 2.0
}

fn check(actual: f64, expected: f64) {
    assert!(
        actual.is_finite() && (actual - expected).abs() <= 1e-9,
        "got {actual}, expected {expected}"
    );
}

#[test]
fn local_support_at_q_two_covers_inner_fifth_of_annulus() {
    let margin = |r: f64| 2.0 / r - u_mf(r);
    assert!(margin(1.0) > 0.0 && margin(4.0) < 0.0);
    let front = bisect(1.0, 4.0, margin);
    check(front, 2.0);
    check((front * front - 1.0) / 15.0, 1.0 / 5.0);
}

fn integrated_balance(q: f64) -> f64 {
    const PANELS: usize = 1024;
    let h = 3.0 / PANELS as f64;
    let mut sum = 0.0;
    for i in 0..=PANELS {
        let r = 1.0 + i as f64 * h;
        let required = bisect(0.0, 32.0, |g| u_mf(g) - q / r);
        let weight = match i {
            0 | PANELS => 1.0,
            _ if i % 2 == 0 => 2.0,
            _ => 4.0,
        };
        sum += weight * r * (required - r);
    }
    sum * h / 3.0
}

#[test]
fn integrated_balance_leaves_outer_edge_locally_unsupported() {
    let q = bisect(2.0, 4.0, integrated_balance);
    check(q, 2.957_665_338_509_296);
    check(3.0 * q + 4.0_f64.ln() * q * q, 21.0);
    assert!(q > u_mf(1.0));
    assert!(q / 4.0 < u_mf(4.0));
}
