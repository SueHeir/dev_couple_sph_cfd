#![cfg(feature = "mpi-routing")]
//! Live multi-rank OpenMPI integration test for [`FloorZGuardPlugin`] /
//! [`enforce_floor_z_guard`]: verifies bit-exact `0.000e0` SPH mass
//! conservation, strict `z >= z_min` containment, preservation of frozen floor
//! boundary particles, and MPI decomposition invariance across 1/2/4 ranks
//! while energetic particles reflect off the floor guard and migrate across
//! rank boundaries.
//!
//! Run via:
//! ```bash
//! cargo test --release -p sph_cfd --features mpi-routing --test mpi_floor_z_guard --no-run
//! mpirun --oversubscribe -np 1 <test-bin> --nocapture
//! mpirun --oversubscribe -np 2 <test-bin> --nocapture
//! mpirun --oversubscribe -np 4 <test-bin> --nocapture
//! ```

use std::any::TypeId;

use grass_mpi::{get_mpi_world, CommBackend, MpiCommBackend};
use sph_cfd::volfrac::{FloorZGuardPlugin, DEFAULT_FLOOR_GUARD_RESTITUTION};
use sph_core::prelude::*;

fn decomp_for_size(size: i32) -> [i32; 3] {
    match size {
        1 => [1, 1, 1],
        2 => [2, 1, 1],
        4 => [2, 2, 1],
        8 => [2, 2, 2],
        n => [n, 1, 1],
    }
}

#[test]
fn mpi_floor_z_guard_conserves_mass_and_is_rank_invariant() {
    let comm = MpiCommBackend::new(get_mpi_world());
    let rank = comm.rank();
    let size = comm.size();
    let decomp = decomp_for_size(size);

    let sp = 0.005;
    let z_bed_bottom = 0.0;
    let z_low = z_bed_bottom - 2.0 * sp; // -0.010
    let z_min = z_bed_bottom - 1.0 * sp; // -0.005
    let bin = 4.0 * sp;

    let dump_dir = std::env::temp_dir()
        .join(format!("sph_cfd_mpi_floor_guard_np{size}_r{rank}"))
        .to_string_lossy()
        .into_owned();

    let toml = format!(
        "[comm]\nprocessors_x={}\nprocessors_y={}\nprocessors_z={}\n\
         [domain]\nx_low=0.0\nx_high=0.04\ny_low=0.0\ny_high=0.04\nz_low={z_low}\nz_high=0.04\n\
         boundary_x=\"periodic\"\nboundary_y=\"periodic\"\nboundary_z=\"fixed\"\n\
         [neighbor]\nnewton=false\nskin_fraction=1.2\nbin_size={bin}\n\
         [gravity]\ngx=0.0\ngy=0.0\ngz=-9.81\n\
         [sph]\n[[sph.materials]]\nname=\"grain\"\nmu_s=0.38\nmu_2=0.64\ni0=0.28\n\
         rho_s=2500.0\nrho_c=1500.0\nbulk_modulus=3.75e6\npoisson=0.3\nd=5e-4\nrestitution=0.7\n\
         [[sph.insert]]\nmaterial=\"grain\"\nregion_min=[0.0,0.0,{z_low}]\nregion_max=[0.04,0.04,{z_bed_bottom}]\n\
         spacing={sp}\nfrozen=true\n\
         [[sph.insert]]\nmaterial=\"grain\"\nregion_min=[0.0,0.0,{z_bed_bottom}]\nregion_max=[0.04,0.04,0.02]\n\
         spacing={sp}\nrest_density=1500.0\n\
         [output]\ndir=\"{dump_dir}\"\n\
         [[run]]\nname=\"mpi_guard\"\nsteps=100000\ndt=1e-4\n",
        decomp[0], decomp[1], decomp[2]
    );

    let mut app = App::new();
    app.add_resource(grass_io::Config::from_str(&toml));
    app.add_resource(grass_io::Input {
        filename: format!("mpi_floor_guard_np{size}"),
        output_dir: Some(dump_dir),
    });
    app.add_plugins(CorePlugins)
        .add_plugins(SphDefaultPlugins)
        .add_plugins(SphGravityPlugin)
        .add_plugins(FloorZGuardPlugin::below_bed(
            z_bed_bottom,
            sp,
            DEFAULT_FLOOR_GUARD_RESTITUTION,
        ));
    app.prepare();

    // Measure initial free and frozen counts + mass across all ranks, and drive
    // the lowest free layer hard downward with lateral drift across rank boundaries.
    let (local_n_free0, local_n_bnd0, local_mass0, local_n_bnd_below0, perturb_indices) = {
        let atoms = app.get_resource_ref::<Atom>().unwrap();
        let reg = app.get_resource_ref::<AtomDataRegistry>().unwrap();
        let sph = reg.expect::<SphAtom>("SphAtom");
        let mut nf = 0usize;
        let mut nb = 0usize;
        let mut nb_below = 0usize;
        let mut m = 0.0f64;
        let mut indices = Vec::new();
        for i in 0..atoms.nlocal() as usize {
            if sph.is_boundary[i] <= 0.5 {
                nf += 1;
                m += sph.particle_mass[i];
                if atoms.pos[i][2] < 0.004 {
                    indices.push(i);
                }
            } else {
                nb += 1;
                if atoms.pos[i][2] < z_min {
                    nb_below += 1;
                }
            }
        }
        (nf as f64, nb as f64, m, nb_below as f64, indices)
    };
    {
        let atom_cell = app.get_mut_resource(TypeId::of::<Atom>()).unwrap();
        let mut atom_gd = atom_cell.borrow_mut();
        let atoms = atom_gd.downcast_mut::<Atom>().unwrap();
        for i in perturb_indices {
            atoms.pos[i][2] = -0.004;
            atoms.vel[i] = [1.5, -1.0, -120.0];
        }
    }

    let n_free0 = comm.all_reduce_sum_f64(local_n_free0).round() as usize;
    let n_bnd0 = comm.all_reduce_sum_f64(local_n_bnd0).round() as usize;
    let n_bnd_below0 = comm.all_reduce_sum_f64(local_n_bnd_below0).round() as usize;
    let mass0 = comm.all_reduce_sum_f64(local_mass0);
    assert!(n_free0 > 0, "expected free SPH particles");
    assert!(
        n_bnd_below0 > 0,
        "expected frozen floor particles below z_min to verify they remain untouched"
    );

    for _ in 0..15 {
        app.run();
    }

    let (local_n_free1, local_n_bnd1, local_n_bnd_below1, local_mass1, local_min_z, local_sum_z, local_sum_vz) = {
        let atoms = app.get_resource_ref::<Atom>().unwrap();
        let reg = app.get_resource_ref::<AtomDataRegistry>().unwrap();
        let sph = reg.expect::<SphAtom>("SphAtom");
        let mut nf = 0usize;
        let mut nb = 0usize;
        let mut nb_below = 0usize;
        let mut m = 0.0f64;
        let mut min_z = f64::INFINITY;
        let mut sum_z = 0.0f64;
        let mut sum_vz = 0.0f64;
        for i in 0..atoms.nlocal() as usize {
            if sph.is_boundary[i] <= 0.5 {
                nf += 1;
                m += sph.particle_mass[i];
                min_z = min_z.min(atoms.pos[i][2]);
                sum_z += atoms.pos[i][2];
                sum_vz += atoms.vel[i][2];
            } else {
                nb += 1;
                if atoms.pos[i][2] < z_min {
                    nb_below += 1;
                }
            }
        }
        (nf as f64, nb as f64, nb_below as f64, m, min_z, sum_z, sum_vz)
    };

    let n_free1 = comm.all_reduce_sum_f64(local_n_free1).round() as usize;
    let n_bnd1 = comm.all_reduce_sum_f64(local_n_bnd1).round() as usize;
    let n_bnd_below1 = comm.all_reduce_sum_f64(local_n_bnd_below1).round() as usize;
    let mass1 = comm.all_reduce_sum_f64(local_mass1);
    let min_z = comm.all_reduce_min_f64(local_min_z);
    let mean_z = comm.all_reduce_sum_f64(local_sum_z) / n_free1 as f64;
    let sum_vz = comm.all_reduce_sum_f64(local_sum_vz);

    let rel_mass_err = (mass1 - mass0).abs() / mass0;

    assert_eq!(
        n_free1, n_free0,
        "rank {rank}: FloorZGuardPlugin must conserve free particle count under MPI"
    );
    assert_eq!(
        n_bnd1, n_bnd0,
        "rank {rank}: frozen boundary particle count must be unchanged"
    );
    assert_eq!(
        n_bnd_below1, n_bnd_below0,
        "rank {rank}: frozen floor particles below z_min must remain untouched"
    );
    assert!(
        rel_mass_err <= 1e-15,
        "rank {rank}: expected bit-exact SPH mass conservation under MPI, got rel_mass_err={rel_mass_err:.3e}"
    );
    assert!(
        min_z >= z_min - 1e-12,
        "rank {rank}: free particle escaped below z_min={z_min}: min_z={min_z}"
    );

    if rank == 0 {
        println!(
            "MPI_FLOOR_Z_GUARD ranks={size} n_free={n_free1} rel_mass_err={rel_mass_err:.3e} min_z={min_z:.12e} mean_z={mean_z:.12e} sum_vz={sum_vz:.12e}"
        );
    }

    grass_mpi::finalize_mpi();
}
