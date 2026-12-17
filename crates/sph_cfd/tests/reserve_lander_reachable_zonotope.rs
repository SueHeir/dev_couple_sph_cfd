use sph_cfd::lander::VerticalLanderConfig;

type Point = (f64, f64);
const H: f64 = 0.25;

fn terminal(c: f64, controls: impl IntoIterator<Item = f64>) -> Point {
    let cfg = VerticalLanderConfig::new(1.0, 10.0, c, -100.0, -101.0);
    let (mut z, mut v) = (0.0, 0.0);
    for u in controls {
        let force = 10.0 + u;
        assert!(force > cfg.contact_force_threshold);
        assert!(z > cfg.z_pad_floor);
        (z, v) = cfg.integrate_step(z, v, force, H);
    }
    assert!(z > cfg.z_pad_floor);
    (z, v)
}

fn chain(points: impl Iterator<Item = Point>) -> Vec<Point> {
    let mut hull: Vec<Point> = Vec::new();
    for p in points {
        while hull.len() >= 2 {
            let a = hull[hull.len() - 2];
            let b = hull[hull.len() - 1];
            if (b.0 - a.0) * (p.1 - a.1) > (b.1 - a.1) * (p.0 - a.0) {
                break;
            }
            hull.pop();
        }
        hull.push(p);
    }
    hull.pop(); // The opposite chain starts at this endpoint.
    hull
}

#[test]
fn undamped_eight_kick_hull_matches_zonotope_area() {
    let mut points: Vec<_> = (0..256)
        .map(|mask| {
            let kicks = (0..8).map(|i| if mask & (1 << i) == 0 { -1.0 } else { 1.0 });
            terminal(0.0, kicks)
        })
        .collect();
    points.sort_by(|a, b| a.partial_cmp(b).unwrap());
    points.dedup();
    let mut hull = chain(points.iter().copied());
    hull.extend(chain(points.iter().rev().copied()));
    assert_eq!(hull.len(), 16);

    let twice_area: f64 = hull
        .iter()
        .zip(hull.iter().cycle().skip(1))
        .map(|(a, b)| a.0 * b.1 - a.1 * b.0)
        .sum();
    let area = twice_area / 2.0;
    assert_eq!(area, 21.0 / 4.0);

    let separations: i32 = (0..8).flat_map(|i| (i + 1..8).map(move |j| j - i)).sum();
    let generator_area = 4.0 * H * H * H * f64::from(separations);
    assert_eq!(area, generator_area);
}

fn effort(controls: [f64; 4]) -> f64 {
    controls.iter().map(|u| u * u).sum()
}

#[test]
fn damped_four_kick_minimum_effort_certificate() {
    let base = [0.5, 0.0, -1.0, -3.0];
    let target = (-57.0 / 256.0, -55.0 / 64.0);
    let minimum = 41.0 / 4.0;
    assert_eq!(terminal(2.0, base), target);
    assert_eq!(effort(base), minimum);

    let grid = [-1.0, -0.5, 0.0, 0.5, 1.0];
    for a in grid {
        for b in grid {
            let delta = [a, b - 1.5 * a, 0.5 * a - 1.5 * b, 0.5 * b];
            let controls = std::array::from_fn(|i| base[i] + delta[i]);
            assert_eq!(terminal(2.0, controls), target, "a={a}, b={b}");
            let cost = effort(controls);
            assert_eq!(cost, minimum + effort(delta), "a={a}, b={b}");
            if a != 0.0 || b != 0.0 {
                assert!(cost > minimum, "a={a}, b={b}");
            }
        }
    }
}
