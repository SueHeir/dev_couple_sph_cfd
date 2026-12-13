use sph_cfd::volfrac::GranularDragLaw;

fn assert_close(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 1e-11,
        "expected {expected}, got {actual}"
    );
}

#[test]
fn wen_yu_preserves_jump_at_re_1000() {
    let law = GranularDragLaw::WenYu { diameter: 1.0 };
    let d = |r| law.beta_over_phi(1.0, 1.0, 1.0, r) / 0.75;

    assert_close(d(999.0), 438.00347950590077);
    assert_close(d(1000.0), 440.0);
    assert_close(d(1001.0), 440.44);

    let below = d(1000.0 - 2.0_f64.powi(-20));
    assert!(
        (below - 438.28814001999694).abs() <= 5e-7,
        "D below switch: {below}"
    );
    let jump = d(1000.0) - below;
    assert!(1.71185 < jump && jump < 1.71187, "jump: {jump}");
}

#[test]
fn wen_yu_force_scaling_at_half_void_fraction() {
    let law = GranularDragLaw::WenYu { diameter: 1.0 };
    let force = |u: f64| u * law.beta_over_phi(0.5, 1.0, 1.0, u);

    assert_close(force(4000.0) / force(2000.0), 4.0);
    assert_close(force(8000.0) / force(4000.0), 4.0);

    let excess = |u| force(u) / u - 18.0 * 2.0_f64.powf(2.65);
    let expected = 4.0_f64.powf(0.687);
    assert_close(excess(512.0) / excess(128.0), expected);
    assert_close(excess(128.0) / excess(32.0), expected);
}
