use std::f64::consts::PI;

use grass_app::prelude::*;
use grass_multi::MultiAppExt;
use soil_core::ParticleStore;
use sph_cfd::volfrac::{measure_crater, CraterConfig, CraterMetrics};
use sph_core::prelude::{Atom, AtomDataRegistry, SphAtom};

fn measure(half_window: bool, dep_cut_spacing_frac: f64) -> CraterMetrics {
    let mut atoms = Atom::new();
    let mut registry = AtomDataRegistry::new();
    let mut running_total = 0;
    for sign in [1.0, -1.0] {
        if half_window && sign < 0.0 {
            continue;
        }
        for (y, depths) in [(1.0, [2, 8, 3]), (3.0, [1, 4, 9])] {
            for (x, depth) in [-2.0, 0.0, 2.0].into_iter().zip(depths) {
                for level in 0..10 - depth {
                    let i = atoms.nlocal() as usize;
                    running_total += 1;
                    ParticleStore::new(&mut atoms, &mut registry)
                        .push_default_local(running_total)
                        .expect("insert local bed parcel");
                    atoms.pos[i] = [x, sign * y, f64::from(level) + 0.5];
                    atoms.vel[i] = [0.0; 3];
                }
            }
        }
    }

    let mut sub = App::new();
    sub.add_resource(atoms);
    sub.add_resource(registry);
    soil_core::register_atom_data_in_app(&mut sub, SphAtom::new());
    {
        let reg = sub.get_resource_ref::<AtomDataRegistry>().unwrap();
        let mut sph = reg.expect_mut::<SphAtom>("SphAtom");
        sph.is_boundary.fill(0.0);
        sph.particle_mass.fill(2.0);
    }
    let mut parent = App::new();
    parent.add_subapp("sph", sub);
    parent.prepare();

    let cfg = CraterConfig {
        y_lo: if half_window { 0.0 } else { -4.0 },
        y_hi: 4.0,
        half_window,
        phi_thresh: 0.25,
        dep_cut_spacing_frac,
        r_volume_max: Some(3.0),
        ..CraterConfig::symmetric(3.0, 0.0, 12.0, 1.0, 2.0, 1.0, 1.0)
    };
    measure_crater(&parent, 10.0, &cfg)
}

fn check_footprint(m: CraterMetrics, volume: f64, area: f64) {
    assert_eq!(m.depth_m, 8.0);
    assert_eq!(m.width_m, 6.0);
    assert_eq!(m.volume_m3, volume);
    assert_eq!(m.z_profile_x, [(-2.0, 8.0), (0.0, 2.0), (2.0, 7.0)]);
    let recovered = PI * m.radius_m.powi(2);
    assert!(
        (recovered - area).abs() <= 1e-12,
        "area {recovered}, expected {area}"
    );
}

#[test]
fn half_window_doubles_only_volume_at_relative_cutoff() {
    // max(0.15 * 8, 0.25 * 1) = 1.2; only x = 0 lies within r <= 3 at y = 3.
    let volume = 2.0 * 4.0 * (2.0 + 8.0 + 3.0 + 4.0);
    check_footprint(measure(true, 0.25), volume, 16.0);
    check_footprint(measure(false, 0.25), volume, 32.0);
}

#[test]
fn spacing_cutoff_excludes_equal_depth_but_radius_includes_equal_distance() {
    let volume = 2.0 * 4.0 * (8.0 + 3.0 + 4.0);
    check_footprint(measure(true, 2.0), volume, 12.0);
    check_footprint(measure(false, 2.0), volume, 24.0);
}
