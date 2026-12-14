use sph_cfd::lander::RigidLander2Dof;

fn heights(theta: f64, bed: fn(f64) -> f64) -> (f64, f64) {
    let lander = RigidLander2Dof {
        x_cm: 0.0,
        z_cm: 2.0,
        theta,
        r_pad: 1.0,
        h_cm_above_pad: 2.0,
        vx: 0.0,
        vz: 0.0,
        omega_y: 0.0,
        mass: 1.0,
        i_yy: 1.0,
        gravity: 0.0,
        c_strut_z: 0.0,
        c_strut_theta: 0.0,
        contact_force_threshold: 0.0,
        z_pad_floor: 0.0,
        z_floor_cutoff: 0.0,
        x_cm_max: f64::INFINITY,
        theta_max: f64::INFINITY,
    };
    (
        bed(lander.x_pad_left()) - (lander.z_pad_left() - lander.z_cm),
        bed(lander.x_pad_right()) - (lander.z_pad_right() - lander.z_cm),
    )
}

fn bisect(mut lo: f64, mut hi: f64, gap: impl Fn(f64) -> f64) -> f64 {
    let start = gap(lo);
    assert!(start * gap(hi) < 0.0);
    for _ in 0..60 {
        let mid = (lo + hi) / 2.0;
        let value = gap(mid);
        if value == 0.0 || mid == lo || mid == hi {
            return mid;
        }
        if value * start > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo + hi) / 2.0
}

fn close(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 1e-12,
        "got {actual}, expected {expected}"
    );
}

#[test]
fn inclined_bed_switches_support_with_a_slope_jump() {
    let pads = |theta| heights(theta, |x| 3.0 + x / 2.0);
    let gap = |theta| {
        let (left, right) = pads(theta);
        left - right
    };
    let touchdown = |theta| {
        let (left, right) = pads(theta);
        left.max(right)
    };
    let theta = bisect(-1.0, 0.0, gap);
    close(theta, -0.5_f64.atan());
    close(gap(theta), 0.0);
    let height = touchdown(theta);
    close(height, 3.0 + 4.0 / 5.0_f64.sqrt());

    let h = 1e-5;
    assert!(gap(theta - h) > 0.0);
    assert!(gap(theta + h) < 0.0);
    let slope = |step: f64| {
        (4.0 * (touchdown(theta + step) - height) - (touchdown(theta + 2.0 * step) - height))
            / (2.0 * step)
    };
    let jump = slope(h) - slope(-h);
    assert!((jump - 5.0_f64.sqrt()).abs() <= 1e-8, "jump = {jump}");
}

#[test]
fn cubic_bed_alternates_support_at_three_pitches() {
    let pads = |theta| heights(theta, |x| 2.5 * (x * x * x - x));
    let gap = |theta| {
        let (left, right) = pads(theta);
        left - right
    };
    let mut roots = Vec::new();
    let mut lo = -0.2;
    for i in 1..=256 {
        let hi = -0.2 + 1.5 * f64::from(i) / 256.0;
        if gap(hi) == 0.0 {
            roots.push(hi);
        } else if gap(lo) * gap(hi) < 0.0 {
            roots.push(bisect(lo, hi, gap));
        }
        lo = hi;
    }
    assert_eq!(roots.len(), 3);
    for (&theta, tangent) in roots.iter().zip([0.0_f64, 0.5, 2.0]) {
        close(theta, tangent.atan());
        close(theta.tan(), tangent);
        let (left, right) = pads(theta);
        close(left, right);
        close(left.max(right), 2.0 * theta.cos());
    }

    let bounds = [-0.2, roots[0], roots[1], roots[2], 1.3];
    for (interval, sign) in bounds.windows(2).zip([1.0, -1.0, 1.0, -1.0]) {
        let mid = (interval[0] + interval[1]) / 2.0;
        assert!(sign * gap(mid) > 0.0, "wrong supporting pad at {mid}");
    }
}
