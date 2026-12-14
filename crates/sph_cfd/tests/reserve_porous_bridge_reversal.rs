use sph_cfd::drag::ergun_beta;

struct Arm {
    length: f64,
    diameter: f64,
}

impl Arm {
    fn drop_at(&self, u: f64) -> f64 {
        self.length * u * ergun_beta(0.5, 8.0 / 7.0, 1.0 / 75.0, self.diameter, u.abs())
    }
}

const A: Arm = Arm {
    length: 4.0,
    diameter: 2.0,
};
const B: Arm = Arm {
    length: 0.5,
    diameter: 0.5,
};
const C: Arm = Arm {
    length: 1.0,
    diameter: 1.0,
};

fn bisect(mut lo: f64, mut hi: f64, residual: impl Fn(f64) -> f64) -> f64 {
    let (left, right) = (residual(lo), residual(hi));
    assert!(
        left.is_finite() && right.is_finite() && left <= 0.0 && right >= 0.0,
        "invalid bracket [{lo}, {hi}]: residuals {left}, {right}"
    );
    for _ in 0..60 {
        let mid = (lo + hi) * 0.5;
        let value = residual(mid);
        assert!(value.is_finite(), "nonfinite residual at {mid}");
        if value < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo + hi) * 0.5
}

fn check(actual: f64, expected: f64, tolerance: f64) {
    let error = (actual - expected).abs();
    assert!(
        error.is_finite() && error <= tolerance,
        "got {actual}, expected {expected}, absolute error {error} exceeds {tolerance}"
    );
}

#[test]
fn disconnected_midpoint_difference_reverses() {
    // For positive flow A + B = 3u + 3u², and the symmetric right branch gives q = H/2.
    for (head, flow, difference) in [(2.25, 0.5, 0.125), (6.0, 1.0, 0.0), (18.0, 2.0, -1.0)] {
        let left = bisect(0.0, 3.0, |u| A.drop_at(u) + B.drop_at(u) - head);
        let right = bisect(0.0, 3.0, |u| 2.0 * A.drop_at(u) - head);
        let (p, q) = (B.drop_at(left), A.drop_at(right));
        check(left, flow, 1e-11);
        check(q, head / 2.0, 1e-11);
        check(p - q, difference, 1e-11);
    }
}

fn connected(head: f64) -> [f64; 3] {
    let pressures = |j: f64| {
        let x = bisect(0.0, 3.0, |x| A.drop_at(x + j) + B.drop_at(x) - head);
        let y = bisect(0.0, 3.0, |y| A.drop_at(y) + A.drop_at(y + j) - head);
        (B.drop_at(x), A.drop_at(y + j))
    };
    let j = bisect(-0.25, 0.25, |j| {
        let (p, q) = pressures(j);
        C.drop_at(j) - (p - q)
    });
    let (p, q) = pressures(j);
    [j, p, q]
}

#[test]
fn connected_crossflow_reverses_with_balance_slopes() {
    let [low, _, _] = connected(2.25);
    let [high, _, _] = connected(18.0);
    assert!(low > 0.0 && high < 0.0, "crossflows: {low}, {high}");
    let [j, p, q] = connected(6.0);
    check(j, 0.0, 1e-11);
    check(p, 3.0, 1e-11);
    check(q, 3.0, 1e-11);

    let centered = |h: f64| {
        let plus = connected(6.0 + h);
        let minus = connected(6.0 - h);
        [0, 1, 2].map(|i| (plus[i] - minus[i]) / (2.0 * h))
    };
    let h = 1.0 / 1024.0;
    let coarse = centered(h);
    let fine = centered(h / 2.0);
    // Linearizing with resistances (5, 4, 5, 5, 1) gives (j', p', q').
    for (i, numerator) in [-1.0, 48.0, 49.0].into_iter().enumerate() {
        // Cancel the first-order centered-difference error from j|j|.
        check(2.0 * fine[i] - coarse[i], numerator / 103.0, 1e-8);
    }
}
