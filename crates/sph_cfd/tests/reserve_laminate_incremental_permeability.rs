use sph_cfd::drag::{ergun_beta, macdonald_beta};

type Beta = fn(f64, f64, f64, f64, f64) -> f64;
const CASES: [(&str, Beta, f64, f64); 2] = [
    ("Ergun", ergun_beta, 8.0 / 7.0, 1.0 / 75.0),
    ("MacDonald", macdonald_beta, 10.0 / 9.0, 1.0 / 90.0),
];
const N: f64 = 3.0;
const V: f64 = 92.0 / 15.0;

fn laminate(beta: Beta, rho: f64, mu: f64, n: f64, v: f64) -> ([f64; 2], [f64; 2]) {
    let layers = |t1: f64| {
        let t2 = (3.0 * v - t1) / 2.0;
        let b1 = beta(0.5, rho, mu, 1.0, n.hypot(t1));
        let b2 = beta(0.5, rho, mu, 2.461859125446734, n.hypot(t2));
        (t2, b1, b2)
    };
    let (mut lo, mut hi) = (0.0, 10.0);
    for _ in 0..60 {
        let t1 = (lo + hi) / 2.0;
        let (t2, b1, b2) = layers(t1);
        if b1 * t1 < b2 * t2 {
            lo = t1;
        } else {
            hi = t1;
        }
    }
    let t1 = (lo + hi) / 2.0;
    let (t2, b1, b2) = layers(t1);
    ([t1, t2], [n * (b1 + 2.0 * b2) / 3.0, b1 * t1])
}

#[test]
fn equilibrium_slips_and_resistance() {
    for (name, beta, rho, mu) in CASES {
        let ([t1, t2], [gn, gt]) = laminate(beta, rho, mu, N, V);
        assert!((t1 - 4.0).abs() <= 1e-11, "{name}: t1={t1}");
        assert!((t2 - 7.2).abs() <= 1e-11, "{name}: t2={t2}");
        assert!((gn - 38.0 / 3.0).abs() <= 1e-11, "{name}: Gn={gn}");
        assert!((gt - 24.0).abs() <= 1e-11, "{name}: Gt={gt}");
    }
}

#[test]
fn incremental_resistance_matches_reciprocal_tangent() {
    // At t=(4,7.2), H=(1/d²+|u|/d)I + uuᵀ/(d|u|) has entries (a,b;b,c).
    // Eliminating dt=(dGt-b dn)/c gives J=(A+B²/C,B/C;B/C,1/C),
    // where A,B,C are layer averages of a-b²/c, b/c, 1/c respectively.
    let reference = [
        [5.090315294821632, 1.439712116718657],
        [1.439712116718657, 6.814980502356104],
    ];
    let h = 1e-4;
    for (name, beta, rho, mu) in CASES {
        let centered = |dn, dv| {
            let plus = laminate(beta, rho, mu, N + dn, V + dv).1;
            let minus = laminate(beta, rho, mu, N - dn, V - dv).1;
            [
                (plus[0] - minus[0]) / (2.0 * h),
                (plus[1] - minus[1]) / (2.0 * h),
            ]
        };
        let [nn, tn] = centered(h, 0.0);
        let [nv, tv] = centered(0.0, h);
        let jac = [[nn, nv], [tn, tv]];
        for i in 0..2 {
            for j in 0..2 {
                assert!(
                    (jac[i][j] - reference[i][j]).abs() <= 2e-8,
                    "{name}: J[{i}][{j}]={}, expected {}",
                    jac[i][j],
                    reference[i][j]
                );
            }
        }
        assert!((nv - tn).abs() <= 2e-8, "{name}: dGn/dv={nv}, dGt/dn={tn}");
    }
}
