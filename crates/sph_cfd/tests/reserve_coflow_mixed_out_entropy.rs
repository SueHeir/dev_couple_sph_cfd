use sph_cfd::volfrac::CompressibleNozzleState;
use std::f64::consts::PI;

fn close(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 1e-12,
        "expected {expected}, got {actual}"
    );
}

struct Inlet {
    area: f64,
    mass: f64,
    momentum: f64,
    h: f64,
    entropy: f64,
}

fn inlet(ambient: f64, jets: [(f64, f64, f64); 2]) -> Inlet {
    let (mut area, mut mass, mut momentum, mut energy, mut entropy_flux) =
        (0.0, 0.0, 0.0, 0.0, 0.0);
    for (a, t, u) in jets {
        let d = 2.0 * (a / PI).sqrt();
        let t0 = t + u * u / 4.0;
        let jet = CompressibleNozzleState::from_npr_gas((t0 / t).powi(2), d, ambient, t0, 2.0, 1.0);
        assert!(!jet.choked && jet.mach_e < 1.0);
        let mdot = jet.mdot_kg_s;
        area += a;
        mass += mdot;
        momentum += jet.p_e * a + mdot * jet.u_e;
        energy += mdot * (2.0 * jet.t_e + jet.u_e.powi(2) / 2.0);
        entropy_flux += mdot * (2.0 * jet.t_e.ln() - jet.p_e.ln());
    }
    Inlet {
        area,
        mass,
        momentum,
        h: energy / mass,
        entropy: entropy_flux / mass,
    }
}

impl Inlet {
    fn roots(&self) -> [f64; 2] {
        let b = 2.0 * self.momentum / self.mass;
        let delta = (b * b - 6.0 * self.h).sqrt();
        [(b - delta) / 3.0, (b + delta) / 3.0]
    }

    fn mixed(&self, u: f64) -> (f64, f64) {
        let p = (self.momentum - self.mass * u) / self.area;
        let t = p * self.area * u / self.mass;
        (p, t)
    }
}

#[test]
fn velocity_contrast_only_subsonic_root_increases_entropy() {
    let flow = inlet(2.0, [(3.0, 2.0, 1.0), (2.0, 2.0, 1.5)]);
    close(flow.mass, 6.0);
    close(flow.momentum, 17.5);
    close(flow.h, 77.0 / 16.0);

    let [u, other] = flow.roots();
    close(u, (35.0 - 185.5_f64.sqrt()) / 18.0);
    let entropy_rise = |speed| {
        let (p, t) = flow.mixed(speed);
        2.0 * (t / 2.0).ln() - (p / 2.0).ln()
    };
    let (_, t) = flow.mixed(u);
    assert!(u < (2.0 * t).sqrt());
    close(entropy_rise(u), 0.01618841910665937);
    assert!(entropy_rise(other) < 0.0);
}

#[test]
fn temperature_contrast_increases_mass_averaged_entropy() {
    let flow = inlet(4.0, [(1.0, 1.0, 1.0), (4.0, 4.0, 1.0)]);
    close(flow.mass, 8.0);
    let [u, _] = flow.roots();
    let (p, t) = flow.mixed(u);
    close(u, 1.0);
    close(p, 4.0);
    close(t, 2.5);
    close(
        2.0 * t.ln() - p.ln() - flow.entropy,
        2.0 * (5.0_f64 / 4.0).ln(),
    );
}
