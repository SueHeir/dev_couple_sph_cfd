use sph_cfd::volfrac::CompressibleNozzleState;
use std::f64::consts::PI;

fn centered(f: impl Fn(f64) -> f64) -> f64 {
    const H: f64 = 1.0 / 65536.0;
    (f(H) - f(-H)) / (2.0 * H)
}

fn scattering(a: f64, s: f64, mach: f64, backpressure: f64, choked: bool) -> (f64, f64) {
    let factor = 1.0 + mach * mach / 2.0;
    let te = (9.0 / 16.0) / factor;
    let pe = (81.0 / 64.0) / factor.powi(2);
    let area = (te / 2.0).sqrt() / (pe * mach);
    let diameter = 2.0 * (area / PI).sqrt();

    let sample = |e: f64, b: f64| {
        let p = 1.0 + 2.0 * e * (a + b);
        let rho = 2.0 * (1.0 + e * (a + b - s));
        let u = 0.5 + e * (a - b);
        let t = p / rho;
        let t0 = t + u * u / 4.0;
        let p0 = p * (t0 / t).powi(2);
        let exit = CompressibleNozzleState::from_npr_gas(
            p0 / backpressure,
            diameter,
            backpressure,
            t0,
            2.0,
            1.0,
        );
        assert_eq!(exit.choked, choked, "e={e}, b={b}");
        (rho * u, exit)
    };

    let (_, base) = sample(0.0, 0.0);
    assert!(
        (base.mdot_kg_s - 1.0).abs() <= 2e-13,
        "mdot={}",
        base.mdot_kg_s
    );

    let mass_slope = |b| {
        centered(|e| {
            let (inflow, exit) = sample(e, b);
            inflow - exit.mdot_kg_s
        })
    };
    let d0 = mass_slope(0.0);
    let b = d0 / (d0 - mass_slope(1.0));
    let thrust_slope = centered(|e| sample(e, b).1.thrust_n) / base.thrust_n;
    (b, thrust_slope)
}

#[test]
fn choked_incident_acoustic_wave() {
    let (b, thrust) = scattering(1.0, 0.0, 1.0, 0.25, true);
    assert!((b - 3.0 / 5.0).abs() <= 3e-9, "b={b}");
    assert!(
        (thrust - 432.0 / 115.0).abs() <= 3e-9,
        "normalized thrust slope={thrust}"
    );
}

#[test]
fn unchoked_advected_entropy_wave() {
    let (b, thrust) = scattering(0.0, 1.0, 0.75, (36.0_f64 / 41.0).powi(2), false);
    assert!((b + 20.0 / 163.0).abs() <= 3e-9, "b={b}");
    assert!(
        (thrust + 123.0 / 163.0).abs() <= 3e-9,
        "normalized thrust slope={thrust}"
    );
}
