use sph_cfd::drag::{beta_for, SeamMode};

const CLOSURES: [(bool, f64, f64); 2] = [(false, 0.75, 1.75), (true, 0.9, 1.8)];

fn sphere_mean(f: impl Fn(f64) -> f64) -> f64 {
    const PANELS: usize = 4096;
    let h = 2.0 / PANELS as f64;
    let mut sum = f(-1.0) + f(1.0);
    for i in 1..PANELS {
        let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
        sum += weight * f(-1.0 + i as f64 * h);
    }
    // Simpson's integral times the uniform density 1/2 of n_z.
    sum * h / 6.0
}

#[test]
fn axial_mean_recovers_unit_drift() {
    let v = 2.0;
    for (macdonald, a, b) in CLOSURES {
        let mode = SeamMode {
            macdonald,
            ..SeamMode::default()
        };
        // For U < V, E[|u| u_z] = (d/dU)(V^3 + 2VU^2 + U^4/(5V))/3
        // = (4VU + 4U^3/(5V))/3, hence 14/5 at U=1, V=2.
        let target = a + 14.0 * b / 5.0;
        let (mut lo, mut hi) = (0.5, 1.5);
        for _ in 0..60 {
            let u = (lo + hi) / 2.0;
            let mean = sphere_mean(|t| {
                let speed = (u * u + v * v + 2.0 * u * v * t).sqrt();
                beta_for(mode, 0.5, 2.0, 0.01, 1.0, speed) * (u + v * t)
            });
            assert!(mean.is_finite());
            if mean < target {
                lo = u;
            } else {
                hi = u;
            }
        }
        let terminal = (lo + hi) / 2.0;
        assert!(
            (terminal - 1.0).abs() <= 1e-10,
            "macdonald={macdonald}, U={terminal}"
        );
    }
}

#[test]
fn transverse_force_variance_at_double_drift() {
    for (macdonald, a, b) in CLOSURES {
        let mode = SeamMode {
            macdonald,
            ..SeamMode::default()
        };
        // At U=2, V=1, azimuthal symmetry gives zero mean and E[u_x^2 | t]=(1-t^2)/2.
        let variance = sphere_mean(|t| {
            let speed = (5.0 + 4.0 * t).sqrt();
            let beta = beta_for(mode, 0.5, 2.0, 0.01, 1.0, speed);
            beta * beta * (1.0 - t * t) / 2.0
        });
        // With t=(s^2-5)/4 and dt=s ds/2, E[u_x^2 s^k] is the integral
        // of s^(k+1)(-s^4+10s^2-9)/128 from 1 to 3: 1/3, 41/56, 5/3 for k=0,1,2.
        let expected = a * a / 3.0 + 41.0 * a * b / 28.0 + 5.0 * b * b / 3.0;
        assert!(
            (variance - expected).abs() <= 1e-10,
            "macdonald={macdonald}, variance={variance}, expected={expected}"
        );
    }
}
