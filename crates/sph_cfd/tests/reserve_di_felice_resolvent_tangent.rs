use sph_cfd::volfrac::{solve_point_implicit_granular_speed_with_phi, GranularDragLaw};

const H: f64 = 0.125;

fn j(h: f64, x: f64) -> f64 {
    let u = solve_point_implicit_granular_speed_with_phi(
        GranularDragLaw::DiFelice { diameter: 1.0 },
        1.0,
        0.25,
        1.0,
        1.0,
        1.0,
        x,
        h,
        false,
    );
    assert!(u.is_finite(), "J_{h}({x}) = {u}");
    u
}

#[test]
fn di_felice_resolvent_identity() {
    for x in [4.0, 16.0, 64.0] {
        let u = j(H, x);
        assert!(0.0 < u && u < x, "x={x}, u={u}");
        let quarter = j(H / 4.0, 0.25 * x + 0.75 * u);
        assert!(
            (quarter - u).abs() <= 1e-10,
            "x={x}, u={u}, quarter={quarter}"
        );
    }
}

#[test]
fn di_felice_centered_input_sensitivity() {
    // du/dx from x = u * (1 + 3/128 * (0.63 * sqrt(u) + 4.8)^2).
    for (x, expected) in [
        (4.0, 0.5259711293694466),
        (16.0, 0.43721316733698756),
        (64.0, 0.3232466242384505),
    ] {
        let slope = (j(H, x + 0.001) - j(H, x - 0.001)) / 0.002;
        assert!(
            (slope - expected).abs() <= 1e-7,
            "x={x}, slope={slope}, expected={expected}"
        );
    }
}
