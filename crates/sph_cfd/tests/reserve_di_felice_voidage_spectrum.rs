use sph_cfd::volfrac::GranularDragLaw;

const TOL: f64 = 1e-12;

fn inferred_chi(re: f64) -> f64 {
    let law = GranularDragLaw::DiFelice { diameter: 1.0 };
    let coefficient = |eps: f64| {
        let beta = law.beta_over_phi(eps, 1.0, 1.0, re / eps);
        assert!(
            beta.is_finite() && beta > 0.0,
            "R={re}, eps={eps}, beta_over_phi={beta}"
        );
        beta
    };
    let small = coefficient(0.375);
    let large = coefficient(0.75);
    1.0 - (small / large).ln() / 0.5_f64.ln()
}

#[test]
fn exponent_minimum_at_sqrt_1000() {
    let chi = inferred_chi(1000_f64.sqrt());
    assert!((chi - 3.05).abs() <= TOL, "chi={chi}");
}

#[test]
fn log_symmetric_wings_exceed_the_minimum() {
    let minimum = inferred_chi(1000_f64.sqrt());
    for re in [10_f64.sqrt(), 100_000_f64.sqrt()] {
        let chi = inferred_chi(re);
        assert!(
            (chi - 3.305_755_071_186_789).abs() <= TOL,
            "R={re}, chi={chi}"
        );
        assert!(chi > minimum, "R={re}, chi={chi}, minimum={minimum}");
    }
}
