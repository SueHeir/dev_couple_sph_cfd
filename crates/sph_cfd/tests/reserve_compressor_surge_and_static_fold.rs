use sph_cfd::volfrac::CompressibleNozzleState;
use std::f64::consts::PI;

fn nozzle(p: f64) -> CompressibleNozzleState {
    CompressibleNozzleState::from_npr_gas(p, 2.0 / PI.sqrt(), 1.0, 1.0, 2.0, 1.0)
}

fn close(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{actual} != {expected} within {tolerance}"
    );
}

fn bisect(mut lo: f64, mut hi: f64, steps: usize, f: impl Fn(f64) -> f64) -> f64 {
    let left = f(lo);
    let right = f(hi);
    assert!(left.is_finite() && right.is_finite() && left * right < 0.0);
    for _ in 0..steps {
        let mid = (lo + hi) / 2.0;
        let value = f(mid);
        assert!(value.is_finite());
        if value == 0.0 {
            lo = mid;
            hi = mid;
        } else if value.signum() == left.signum() {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo + hi) / 2.0
}

#[test]
fn unchoked_surge_trace_crossing() {
    let q0 = 3.0 / 4.0;
    let p0 = 81.0 / 64.0;
    let h = 1e-5;
    let rhs = |q: f64, p: f64, s: f64| {
        let state = nozzle(p);
        assert!(!state.choked);
        [p0 + s * (q - q0) - p, (q - state.mdot_kg_s) / 4.0]
    };
    close(nozzle(p0).mdot_kg_s, q0, 1e-12);

    // G = 2 sqrt(x(x-1)), x = sqrt(p), so G' = (2x-1)/(x G).
    let x = p0.sqrt();
    let g_prime = (2.0 * x - 1.0) / (x * q0);
    let spectrum = |s: f64| {
        let column = |dq: f64, dp: f64| {
            let plus = rhs(q0 + dq, p0 + dp, s);
            let minus = rhs(q0 - dq, p0 - dp, s);
            [
                (plus[0] - minus[0]) / (2.0 * h),
                (plus[1] - minus[1]) / (2.0 * h),
            ]
        };
        let [a, c] = column(h, 0.0);
        let [b, d] = column(0.0, h);
        close(a, s, 1e-8);
        close(b, -1.0, 1e-8);
        close(c, 0.25, 1e-8);
        close(d, -g_prime / 4.0, 1e-8);
        (a + d, a * d - b * c)
    };
    let critical = bisect(0.0, 0.6, 45, |s| spectrum(s).0);
    close(critical, 10.0 / 27.0, 1e-8);
    for residual in rhs(q0, p0, critical) {
        close(residual, 0.0, 1e-12);
    }
    let (trace, det) = spectrum(critical);
    close(trace, 0.0, 1e-8);
    close(det, (1.0 - 400.0 / 729.0) / 4.0, 1e-8);
    assert!(det > 0.0);
    for offset in [-0.01, 0.01] {
        let (trace, det) = spectrum(critical + offset);
        assert!(trace * offset > 0.0 && trace * trace - 4.0 * det < 0.0);
    }
}

#[test]
fn choked_static_fold() {
    let k = 4.0 / (3.0 * 3.0_f64.sqrt());
    let residual = |q: f64, mu: f64| {
        let p = 3.0 * 3.0_f64.sqrt() * q / 4.0 - (q - 3.0).powi(2) + mu;
        let state = nozzle(p);
        assert!(state.choked);
        close(state.mdot_kg_s, k * p, 1e-12);
        let r = state.mdot_kg_s - q;
        close(r, k * (mu - (q - 3.0).powi(2)), 1e-12);
        r
    };
    let mu = 1.0 / 16.0;
    for (lo, hi, expected) in [(2.5, 3.0, 11.0 / 4.0), (3.0, 3.5, 13.0 / 4.0)] {
        let root = bisect(lo, hi, 48, |q| residual(q, mu));
        close(root, expected, 1e-12);
        close(residual(root, mu), 0.0, 1e-12);
    }

    // The choked residual is a concave quadratic with its unique maximum at q = 3.
    for shift in [0.0, -mu] {
        let peak = residual(3.0, shift);
        close(peak, k * shift, 1e-12);
        if shift < 0.0 {
            assert!(peak < 0.0);
        }
        for delta in [0.25, 0.5] {
            let left = residual(3.0 - delta, shift);
            let right = residual(3.0 + delta, shift);
            assert!(left < peak && right < peak);
            close((right - left) / (2.0 * delta), 0.0, 1e-12);
        }
    }
}
