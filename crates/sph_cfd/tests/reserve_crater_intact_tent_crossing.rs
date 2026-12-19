use grass_app::prelude::*;
use grass_multi::MultiAppExt;
use soil_core::{register_atom_data_in_app, ParticleStore};
use sph_cfd::volfrac::{measure_crater, CraterConfig, SphSubgridErosionData};
use sph_core::prelude::{Atom, AtomDataRegistry, SphAtom};

fn bed(parcels: &[(f64, f64, f64)]) -> App {
    let mut sph_app = App::new();
    let mut atoms = Atom::new();
    let mut reg = AtomDataRegistry::new();
    for (i, &(x, z, _)) in parcels.iter().enumerate() {
        ParticleStore::new(&mut atoms, &mut reg)
            .push_default_local((i + 1) as u64)
            .expect("insert local parcel");
        atoms.pos[i] = [x, 0.0, z];
        atoms.vel[i] = [0.0; 3];
    }
    sph_app.add_resource(atoms);
    sph_app.add_resource(reg);
    register_atom_data_in_app(&mut sph_app, SphAtom::new());
    register_atom_data_in_app(&mut sph_app, SphSubgridErosionData::default());
    {
        let reg = sph_app.get_resource_ref::<AtomDataRegistry>().unwrap();
        let mut sph = reg.expect_mut::<SphAtom>("SphAtom");
        sph.is_boundary.fill(0.0);
        sph.particle_mass.fill(2.0);
        let mut erosion = reg.expect_mut::<SphSubgridErosionData>("erosion");
        for (i, &(_, _, progress)) in parcels.iter().enumerate() {
            erosion.progress[i] = progress;
        }
    }
    let mut parent = App::new();
    parent.add_subapp("sph", sph_app);
    parent.prepare();
    parent
}

fn config(half_x: f64) -> CraterConfig {
    CraterConfig {
        x_lo: -half_x,
        x_hi: half_x,
        phi_thresh: 3.0 / 16.0,
        eroded_speed_thresh: 1.0,
        use_tent_kernel: true,
        account_partial_erosion: true,
        ..CraterConfig::symmetric(1.0, 0.0, 8.0, 1.0, 2.0, 1.0, 1.0)
    }
}

#[test]
fn partial_erosion_shifts_tent_crossings_without_reducing_free_mass() {
    let app = bed(&[(-2.0, 1.25, 0.0), (0.0, 1.25, 0.5), (2.0, 1.25, 0.75)]);
    let mut cfg = config(3.0);
    // Peak and shoulder are (1/2, 1/4) times the intact fraction. At 3/16,
    // cross 1/4 bin past the intact shoulder, halfway from the half-intact
    // peak to its shoulder, or never (quarter-intact peak = 1/8).
    let partial = measure_crater(&app, 3.0, &cfg);
    assert_eq!(partial.z_profile_x, [(-2.0, 1.875), (0.0, 1.5), (2.0, 0.0)]);
    cfg.account_partial_erosion = false;
    let full = measure_crater(&app, 3.0, &cfg);
    assert_eq!(
        full.z_profile_x,
        [(-2.0, 1.875), (0.0, 1.875), (2.0, 1.875)]
    );
    for metrics in [partial, full] {
        assert_eq!(metrics.mass_free_kg, 6.0);
        assert_eq!(metrics.n_free, 3);
    }
}

#[test]
fn detached_upper_island_counts_as_eroded_but_does_not_raise_first_surface() {
    let app = bed(&[(0.0, 1.25, 0.0), (0.0, 5.25, 0.0)]);
    let metrics = measure_crater(&app, 3.0, &config(1.0));
    assert_eq!(metrics.z_profile_x, [(0.0, 1.875)]);
    assert_eq!(metrics.n_eroded, 1);
    assert_eq!(metrics.n_free, 2);
    assert_eq!(metrics.mass_free_kg, 4.0);
}
