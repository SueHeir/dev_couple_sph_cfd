//! Packed-bed seam forces and parcel volumes must follow parcels when SOIL sorts its rows.

use std::any::TypeId;

use cfd_ibm::coupling::InterphaseForces;
use field_core::UniformMeshConfig;
use grass_multi::{MultiAppExt, SubApps};
use sph_cfd::prelude::*;
use sph_cfd::volfrac::{inspect_subapp_resource, with_subapp_resource};
use sph_core::prelude::*;

const RHO_S: f64 = 2500.0;
const FORCE_PER_TAG: f64 = 1.0e9;

#[derive(Default)]
struct SeenForces(Vec<(u32, f64, bool)>);

fn record_forces(atoms: Res<Atom>, reg: Res<AtomDataRegistry>, mut seen: ResMut<SeenForces>) {
    let sph = reg.expect::<SphAtom>("SphAtom");
    seen.0 = (0..atoms.nlocal() as usize)
        .map(|i| (atoms.tag[i], atoms.force[i][0], sph.is_boundary[i] > 0.5))
        .collect();
}

fn build_parent() -> App {
    let bed = |z: [f64; 2], frozen| SphInsertBox {
        min: [0.0, 0.0, z[0]],
        max: [0.02, 0.02, z[1]],
        spacing: 0.005,
        frozen,
        rest_density: None,
    };
    let mut sph = build_sph_bed_app(&SphBedConfig {
        domain_min: [0.0, 0.0, -0.01],
        domain_max: [0.02, 0.02, 0.05],
        boundary: ["periodic", "periodic", "fixed"],
        bin_size: 0.02,
        gravity_z: 0.0,
        material: SphBedMaterial {
            name: "s".into(),
            mu_s: 0.38,
            mu_2: 0.64,
            i0: 0.28,
            rho_s: RHO_S,
            rho_c: 1500.0,
            bulk_modulus: 1.0e5,
            poisson: 0.3,
            d_grain: 5.0e-4,
            restitution: 0.7,
        },
        inserts: vec![bed([-0.01, 0.0], true), bed([0.0, 0.02], false)],
        dt: 1.0e-9,
        run_steps: 1000,
        filename: "row_sort".into(),
        dump_dir: std::env::temp_dir()
            .join("sph_cfd_row_sort")
            .to_string_lossy()
            .into_owned(),
    });
    register_sph_fluid_force(&mut sph);
    sph.add_resource(SeenForces::default());
    sph.add_update_system(record_forces, ParticleSimScheduleSet::PostForce);

    let gas = GasCfg {
        rho: 1.2,
        p: 1.0e5,
        mu: 1.8e-5,
    };
    let props = CoupledGasProps {
        mu: gas.mu,
        rho: gas.rho,
        d_grain: 5.0e-4,
        eps_bed: 0.4,
        dt: 1.0e-9,
        g: 9.81,
        u_super: 0.1,
    };
    let mesh = UniformMeshConfig {
        nx: 4,
        ny: 4,
        nz: 8,
        ng: 2,
        bounds_lo: [0.0; 3],
        bounds_hi: [0.02, 0.02, 0.05],
        ..Default::default()
    };
    let mut parent = App::new();
    parent.add_subapp("sph", sph);
    parent.add_subapp("cfd", build_coupled_cfd(&gas, mesh, props));
    parent.add_update_system(export_kinematics, Phase::Export);
    parent.add_update_system(import_forces, Phase::Import);
    parent.prepare();
    prime_sph_and_spec(&mut parent, 1, RHO_S);
    parent
}

fn reverse_rows(parent: &App) {
    with_subapp_resource(parent, "sph", |atoms: &mut Atom| {
        inspect_subapp_resource(parent, "sph", |reg: &AtomDataRegistry| {
            let mut store = soil_core::ParticleStore::new(atoms, reg);
            store.discard_ghosts().unwrap();
            let n = store.atoms().nlocal() as usize;
            let reversed: Vec<usize> = (0..n).rev().collect();
            store.apply_permutation(&reversed, &mut Vec::new()).unwrap();
        });
    });
    with_subapp_resource(parent, "sph", |neighbor: &mut soil_core::Neighbor| {
        neighbor.sort_every = 1;
    });
}

fn tags(parent: &App) -> Vec<u32> {
    inspect_subapp_resource(parent, "sph", |atoms: &Atom| {
        atoms.tag[..atoms.nlocal() as usize].to_vec()
    })
}

#[test]
fn seam_state_follows_parcels_through_a_row_sort() {
    let mut parent = build_parent();
    reverse_rows(&parent);
    parent.run();

    inspect_subapp_resource(&parent, "sph", |atoms: &Atom| {
        inspect_subapp_resource(&parent, "sph", |reg: &AtomDataRegistry| {
            inspect_subapp_resource(&parent, "cfd", |spec: &ParcelSpec| {
                let sph = reg.expect::<SphAtom>("SphAtom");
                for i in 0..atoms.nlocal() as usize {
                    let expected = if sph.is_boundary[i] > 0.5 {
                        0.0
                    } else {
                        sph.particle_mass[i] / RHO_S
                    };
                    assert_eq!(spec.v_solid[i], expected, "row {i} tag {}", atoms.tag[i]);
                }
            });
        });
    });

    let exported = tags(&parent);
    with_subapp_resource(&parent, "cfd", |forces: &mut InterphaseForces| {
        forces.force = exported
            .iter()
            .map(|&tag| [FORCE_PER_TAG * f64::from(tag), 0.0, 0.0])
            .collect();
    });
    parent.run();
    {
        let cell = parent.get_mut_resource(TypeId::of::<SubApps>()).unwrap();
        let mut guard = cell.borrow_mut();
        guard.downcast_mut::<SubApps>().unwrap().tick("sph");
    }
    assert_ne!(tags(&parent), exported, "the tick must sort rows");
    inspect_subapp_resource(&parent, "sph", |seen: &SeenForces| {
        assert!(!seen.0.is_empty());
        for &(tag, fx, frozen) in &seen.0 {
            if !frozen {
                let expected = FORCE_PER_TAG * f64::from(tag);
                assert!(
                    (fx - expected).abs() <= 1e-3 * expected.max(FORCE_PER_TAG),
                    "parcel {tag}: got {fx:e}, expected {expected:e}"
                );
            }
        }
    });
}
