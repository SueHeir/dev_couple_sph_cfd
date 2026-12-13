use sph_cfd::volfrac::bed_shear_stress_rough_wall;

#[test]
fn crossover_has_equal_component_stress_and_log_slope_of_three_halves() {
    let ks = 30.0 / 0.41_f64.exp_m1();
    let stress = |u| bed_shear_stress_rough_wall(2.0, 3.0, u, 1.0, ks);
    let u = 1.5;
    let tau = stress(u);
    let expected = 4.5 * 2.0_f64.sqrt();
    assert!(
        (tau - expected).abs() <= 1e-13,
        "tau={tau}, expected={expected}"
    );

    let h = 0.001_f64;
    let upper = stress(u * h.exp());
    let lower = stress(u * (-h).exp());
    let slope = (upper.ln() - lower.ln()) / (2.0 * h);
    assert!((slope - 1.5).abs() <= 1e-11, "log slope={slope}");
}

#[test]
fn mixed_stress_recovers_physical_roughness() {
    let (rho, mu, z, u) = (1.2, 0.000018, 0.002, 5.0);
    let viscous = mu * u / z;
    for ks in [0.0002, 0.0008] {
        let tau = bed_shear_stress_rough_wall(rho, mu, u, z, ks);
        let turbulent = (tau * tau - viscous * viscous).sqrt();
        let log_term = 0.41 * u * (rho / turbulent).sqrt();
        let recovered = 30.0 * z / log_term.exp_m1();
        let relative_error = (recovered - ks).abs() / ks;
        assert!(
            relative_error <= 1e-12,
            "ks={ks}, recovered={recovered}, relative error={relative_error}"
        );
    }
}
