//! Manufactured discrete transfer response, not a physical solver validation.

use sph_cfd::lander::VerticalLanderConfig;

fn word(n: usize, b: f64) -> Vec<f64> {
    let (mut current, mut next) = (vec![0.0], vec![b]);
    for _ in 0..n {
        current.extend_from_slice(&next);
        (current, next) = (next, current);
    }
    current
}

fn transfer(sites: &[f64], energy: f64) -> [[f64; 2]; 2] {
    let config = VerticalLanderConfig::new(1.0, 0.0, 0.0, -1e15, -1e15);
    // In (z, z-v), each step sends (u_j, u_{j-1}) to ((E-V_j)u_j-u_{j-1}, u_j).
    let column = |mut z, mut v| {
        for &potential in sites {
            (z, v) = config.integrate_step(z, v, (energy - potential - 2.0) * z, 1.0);
        }
        [z, z - v]
    };
    let [a, c] = column(1.0, 1.0);
    let [b, d] = column(0.0, -1.0);
    [[a, b], [c, d]]
}

#[test]
fn exact_fibonacci_transfers_and_fricke_invariant() {
    let expected = [0, 1, -2, -2, 3, -4, -10, 37, -366, -13532];
    let mut traces = Vec::new();
    for (n, trace) in expected.into_iter().enumerate() {
        let matrix = transfer(&word(n, -1.0), 0.0);
        let [[a, b], [c, d]] = matrix;
        assert_eq!(a * d - b * c, 1.0, "W{n} determinant");
        assert_eq!(a + d, f64::from(trace), "W{n} trace");
        if n == 7 {
            assert_eq!(matrix, [[49.0, -19.0], [31.0, -12.0]]);
        }
        traces.push(a + d);
    }
    for triple in traces.windows(3) {
        let (x, y, w) = (triple[0], triple[1], triple[2]);
        assert_eq!(x * x + y * y + w * w - x * y * w, 5.0, "{triple:?}");
    }
}

fn assert_close(actual: f64, expected: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= 1e-8,
        "got {actual}, expected {expected}"
    );
}

#[test]
fn w7_quarter_twisted_ring_spectrum() {
    let sites = word(7, 1.0);
    assert_eq!(sites.len(), 21);
    // A quarter turn imposes multiplier i around the nearest-neighbor ring.
    // For determinant one the other multiplier is -i, hence trace zero.
    let trace = |energy| {
        let [[a, _], [_, d]] = transfer(&sites, energy);
        let value = a + d;
        assert!(value.is_finite(), "nonfinite trace at E={energy}");
        value
    };
    let mut roots = Vec::new();
    let mut left = -2.0;
    let mut previous = trace(left);
    if previous == 0.0 {
        roots.push(left);
    }
    for tick in -2047..=3072 {
        let right = f64::from(tick) / 1024.0;
        let value = trace(right);
        if value == 0.0 {
            roots.push(right);
        } else if previous != 0.0 && previous.is_sign_positive() != value.is_sign_positive() {
            let (mut lo, mut hi) = (left, right);
            for _ in 0..44 {
                let mid = (lo + hi) * 0.5;
                let t = trace(mid);
                if t == 0.0 {
                    (lo, hi) = (mid, mid);
                } else if t.is_sign_positive() == previous.is_sign_positive() {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            roots.push((lo + hi) * 0.5);
        }
        (left, previous) = (right, value);
    }
    assert_eq!(roots.len(), 21);
    assert!(roots.windows(2).all(|pair| pair[0] < pair[1]));
    assert_close(roots[0], -1.4621592446770149);
    assert_close(roots[20], 2.690542548540857);

    // Tr(H^k) counts closed walks: 21 sites, 13 unit loops and 5 B-B edges.
    // No winding for k <= 4: moments are 13, 13+2*21, 13+6*13,
    // and 13+8*13+4*5+6*21 (zero, two or four hops).
    for (power, expected) in (1..=4).zip([13.0, 55.0, 91.0, 263.0]) {
        assert_close(roots.iter().map(|e| e.powi(power)).sum(), expected);
    }
}
