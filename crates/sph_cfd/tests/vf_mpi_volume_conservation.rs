#![cfg(feature = "mpi-routing")]
//! Live multi-rank OpenMPI integration test for Gate 1: solid volume
//! conservation to floating-point round-off across MPI rank decompositions and
//! moving granular SPH particles (`dev_soil_sph`).

use std::f64::consts::PI;

use field_core::{StructuredMesh, UniformMesh, UniformMeshConfig};
use grass_mpi::{get_mpi_world, CommBackend, MpiCommBackend};
use sph_cfd::volfrac::*;
use sph_core::prelude::*;

fn rank_pos(rank: i32, d: [i32; 3]) -> [i32; 3] {
    [rank % d[0], (rank / d[0]) % d[1], rank / (d[0] * d[1])]
}

fn decomp_for_size(size: i32) -> [i32; 3] {
    match size {
        1 => [1, 1, 1],
        2 => [2, 1, 1],
        4 => [2, 2, 1],
        8 => [2, 2, 2],
        n => [n, 1, 1],
    }
}

fn build_settled_sph_particles(rho_s: f64, decomp: [i32; 3]) -> Vec<PeriPoint> {
    let dump_dir = std::env::temp_dir()
        .join("vf_mpi_vol_cons_sph")
        .to_string_lossy()
        .into_owned();
    let toml = format!(
        "[comm]\nprocessors_x={}\nprocessors_y={}\nprocessors_z={}\n\
         [domain]\nx_low=0.0\nx_high=0.02\ny_low=0.0\ny_high=0.02\nz_low=-0.01\nz_high=0.06\n\
         boundary_x=\"periodic\"\nboundary_y=\"periodic\"\nboundary_z=\"fixed\"\n\
         [neighbor]\nnewton=false\nskin_fraction=1.2\nbin_size=0.02\n\
         [gravity]\ngx=0.0\ngy=0.0\ngz=-9.81\n\
         [sph]\n[[sph.materials]]\nname=\"grain\"\nmu_s=0.38\nmu_2=0.64\ni0=0.28\n\
         rho_s={rho_s}\nrho_c=1500.0\nbulk_modulus=3.75e6\npoisson=0.3\nd=5e-4\nrestitution=0.7\n\
         [[sph.insert]]\nmaterial=\"grain\"\nregion_min=[0.0,0.0,-0.01]\nregion_max=[0.02,0.02,0.0]\n\
         spacing=0.005\nfrozen=true\n\
         [[sph.insert]]\nmaterial=\"grain\"\nregion_min=[0.0,0.0,0.0]\nregion_max=[0.02,0.02,0.03]\n\
         spacing=0.005\nrest_density=1500.0\n\
         [output]\ndir=\"{dump_dir}\"\n\
         [[run]]\nname=\"settle\"\nsteps=1000000\ndt=1e-5\n",
        decomp[0], decomp[1], decomp[2]
    );
    let mut app = App::new();
    app.add_resource(grass_io::Config::from_str(&toml));
    app.add_resource(grass_io::Input {
        filename: String::from("vf_mpi_sph"),
        output_dir: Some(dump_dir),
    });
    app.add_plugins(CorePlugins)
        .add_plugins(SphDefaultPlugins)
        .add_plugins(SphGravityPlugin);
    app.prepare();
    for _ in 0..50 {
        app.run();
    }
    extract_sph_peri_points(&app, rho_s)
}

#[test]
fn mpi_sph_volume_conservation_across_ranks_and_motion() {
    let comm = MpiCommBackend::new(get_mpi_world());
    let rank = comm.rank();
    let size = comm.size();

    let rho_s = 2500.0;
    let decomp = decomp_for_size(size);
    let local_pts = build_settled_sph_particles(rho_s, decomp);
    let local_v: f64 = local_pts.iter().map(|p| p.volume).sum();
    let expected_total_v = comm.all_reduce_sum_f64(local_v);
    assert!(expected_total_v > 0.0, "expected free SPH particles");

    let cfg_mesh = UniformMeshConfig {
        nx: 8,
        ny: 8,
        nz: 16,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [0.02, 0.02, 0.08],
        ..Default::default()
    };
    let global = GlobalUniformGrid::from_mesh_config(&cfg_mesh);

    let sub_mesh =
        UniformMesh::from_config_decomposed(&cfg_mesh, decomp, rank_pos(rank, decomp));
    let mut mpi_bufs = MpiCouplingBuffers::default();

    for kernel in [
        DepositionKernel::NearestCell,
        DepositionKernel::Trilinear,
        DepositionKernel::QuadraticBSpline,
    ] {
        let pcfg = PorosityConfig {
            kernel,
            wrap: BoundaryWrap {
                periodic: [true, true, false],
            },
            eps_min: 1e-6,
        };
        let mut sub_por = PorosityField::default();

        for step in 0..8 {
            let phase = 0.5 * step as f64;
            let moved: Vec<PeriPoint> = local_pts
                .iter()
                .map(|p| {
                    let mut q = *p;
                    q.pos[0] = (q.pos[0] + 0.004 * (2.0 * PI * p.pos[2] / 0.03 + phase).sin())
                        .rem_euclid(0.02);
                    q.pos[1] = (q.pos[1] + 0.004 * (2.0 * PI * p.pos[0] / 0.02 - phase).cos())
                        .rem_euclid(0.02);
                    q.pos[2] = (q.pos[2] + 0.002 * step as f64).clamp(0.001, 0.075);
                    q
                })
                .collect();

            let stats = deposit_solid_fraction_mpi(
                &sub_mesh,
                &global,
                &moved,
                &mut sub_por,
                pcfg,
                &comm,
                &mut mpi_bufs,
            );
            let global_deposited = comm.all_reduce_sum_f64(stats.deposited_volume_local);
            let rel_err = relative_volume_error(global_deposited, expected_total_v);
            assert!(
                rel_err < 1e-13,
                "rank {rank}/{size} kernel={kernel:?} step={step}: rel_err={rel_err:.3e}"
            );
        }
    }

    grass_mpi::finalize_mpi();
}
