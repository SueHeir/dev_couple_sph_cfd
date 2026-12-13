use sph_cfd::volfrac::shields_erosion::slope_adjusted_shields_tau_cr;

fn assert_close(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 1e-12,
        "expected {expected}, got {actual}"
    );
}

#[test]
fn signed_oblique_thresholds_have_cross_slope_midpoint() {
    let threshold = |alignment| slope_adjusted_shields_tau_cr(10.0, 0.8, alignment, 0.75);
    let uphill = threshold(-0.5);
    let cross_slope = threshold(0.0);
    let downhill = threshold(0.5);

    assert_close(uphill, 12.0);
    assert_close(cross_slope, 8.0);
    assert_close(downhill, 4.0);
    assert_close(cross_slope, (uphill + downhill) / 2.0);
}

#[test]
fn super_repose_zero_threshold_sector_starts_at_two_thirds_alignment() {
    let threshold = |alignment| slope_adjusted_shields_tau_cr(10.0, 0.8, alignment, 0.5);

    assert_close(threshold(0.0), 8.0);
    assert_close(threshold(5.0 / 8.0), 0.5);
    assert_close(threshold(2.0 / 3.0), 0.0);
    assert_eq!(threshold(3.0 / 4.0), 0.0);
}
