use sph_cfd::volfrac::{grain_scale_recession_velocity, ShieldsErosionLaw};

fn speed(law: ShieldsErosionLaw, tau_b: f64, d_star: f64) -> f64 {
    grain_scale_recession_velocity(law, tau_b, 2.0, 1.0, 5.0, 2.0, 4.0, 0.25, d_star, 1.0)
}

#[test]
fn van_rijn_overtakes_linear_at_nonzero_crossing() {
    let d_star = 2.0_f64.powf(10.0 / 3.0);
    let van_rijn = |tau_b| speed(ShieldsErosionLaw::VanRijn1984, tau_b, d_star);
    let linear = |tau_b| {
        speed(
            ShieldsErosionLaw::LinearExcessShear {
                erodibility: 0.0132,
            },
            tau_b,
            d_star,
        )
    };

    assert!(van_rijn(4.0) < linear(4.0));
    let (v, l) = (van_rijn(10.0), linear(10.0));
    assert!((v - l).abs() <= 1e-14, "Van Rijn={v}, linear={l}");
    assert!((v - 0.0264).abs() <= 1e-14, "Van Rijn={v}");
    assert!((l - 0.0264).abs() <= 1e-14, "linear={l}");
    assert!(van_rijn(20.0) > linear(20.0));

    let (mut lo, mut hi) = (4.0, 20.0);
    for _ in 0..60 {
        let mid = (lo + hi) / 2.0;
        if van_rijn(mid) < linear(mid) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let crossing = (lo + hi) / 2.0;
    assert!((crossing - 10.0).abs() <= 1e-12, "crossing={crossing}");
}

#[test]
fn van_rijn_recovers_threshold_at_both_grain_sizes() {
    for (d_star, coefficient) in [(2.0_f64.powf(10.0 / 3.0), 0.0033), (1.0, 0.00165)] {
        for tau_b in [4.0, 10.0, 20.0] {
            let v = speed(ShieldsErosionLaw::VanRijn1984, tau_b, d_star);
            let threshold = tau_b / (1.0 + (v / coefficient).powf(2.0 / 3.0));
            assert!(
                (threshold - 2.0).abs() <= 1e-13,
                "D_star={d_star}, tau_b={tau_b}, threshold={threshold}"
            );
        }
    }
}
