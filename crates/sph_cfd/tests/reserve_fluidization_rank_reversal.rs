use sph_cfd::reference::{u_mf_balance, u_mf_wen_yu};

fn balance(eps: f64, g: f64) -> f64 {
    u_mf_balance(150.0, 1.75, eps, 1.0, 2.0, g, 1.0, 1.0)
}

fn bisect(mut lo: f64, mut hi: f64, residual: impl Fn(f64) -> f64) -> f64 {
    let checked = |x| {
        let value = residual(x);
        assert!(value.is_finite(), "nonfinite residual at {x}");
        value
    };
    assert!(checked(lo) > 0.0);
    assert!(checked(hi) < 0.0);
    for _ in 0..64 {
        let mid = (lo + hi) * 0.5;
        if checked(mid) > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo + hi) * 0.5
}

#[test]
fn balance_speed_crosses_from_above_wen_yu_at_fixed_voidage() {
    let wen_yu = |g| u_mf_wen_yu(1.0, 2.0, g, 1.0, 1.0).0;
    let g = bisect(1e6, 2e7, |g| balance(0.41, g) - wen_yu(g));

    // Nonzero intersection: (88.5 + 1.75 U) / 0.41³ = (U + 67.4) / 0.0408.
    assert!((g - 4_957_382.314_792_279).abs() <= 1e-5, "g={g}");
    for speed in [balance(0.41, g), wen_yu(g)] {
        assert!(
            (speed - 417.295_441_710_362_5).abs() <= 1e-9,
            "speed={speed}"
        );
    }
}

#[test]
fn matching_wen_yu_requires_different_voidages_at_low_and_high_re() {
    for (re, expected) in [
        (50.0, 0.395_609_133_909_699_76),
        (1000.0, 0.412_636_576_887_397_3),
    ] {
        let g = re * (re + 67.4) / 0.0408;
        let eps = bisect(0.3, 0.6, |eps| re - balance(eps, g));
        assert!((eps - expected).abs() <= 1e-12, "Re={re}, eps={eps}");
    }
}
