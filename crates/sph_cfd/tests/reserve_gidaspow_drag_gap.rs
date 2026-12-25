use sph_cfd::volfrac::GranularDragLaw;

fn beta(eps: f64, u: f64) -> f64 {
    GranularDragLaw::Gidaspow { diameter: 1.0 }.beta_over_phi(eps, 1.0, 1.0, u)
}

#[test]
fn low_re_gap_has_a_positive_minimum_among_sampled_slips() {
    let a = 0.8_f64;
    let b = f64::from_bits(a.to_bits() + 1);
    let gap = |u| beta(a, u) - beta(b, u);
    let u0 = 4.881_486_610_888_93;
    let dense = beta(a, u0);
    let g0 = gap(u0);

    assert!((dense - (37.5 + 1.75 * u0)).abs() <= 1e-12, "dense={dense}");
    assert!((g0 - 1.092_934_852_784_81).abs() <= 1e-12, "gap={g0}");
    for u in [u0 - 1.0, u0 + 1.0] {
        let g = gap(u);
        assert!(g - g0 > 0.05, "gap({u})={g}, gap({u0})={g0}");
    }
}

#[test]
fn terminal_slips_straddle_the_gidaspow_switch() {
    let a = 0.8_f64;
    let b = f64::from_bits(a.to_bits() + 1);
    for (eps, expected) in [(a, 2000.0), (b, 3_851.726_942_382_231_3)] {
        let residual = |u: f64| u * beta(eps, u) - 7_075_000.0;
        let (mut lo, mut hi) = (1500.0, 5000.0);
        assert!(residual(lo) < 0.0 && residual(hi) > 0.0, "eps={eps}");

        for _ in 0..48 {
            let mid = (lo + hi) / 2.0;
            let r = residual(mid);
            assert!(r.is_finite(), "eps={eps}, u={mid}, residual={r}");
            if r < 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        assert!(residual(lo) <= 0.0 && residual(hi) >= 0.0, "eps={eps}");
        let slip = (lo + hi) / 2.0;
        assert!(
            (slip - expected).abs() <= 1e-9,
            "eps={eps}, slip={slip}, expected={expected}"
        );
    }
}
