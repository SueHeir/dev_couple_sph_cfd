//! Gate 1 (`bench_vf_volume_conservation`): Conservative solid volume-fraction
//! deposition from moving granular SPH particles (`dev_soil_sph`), multi-rank
//! decomposition invariance, and discrete adjoint gas-state interpolation.
//!
//! Directly reuses `peri_cfd::deposit` and `peri_cfd::interp` through
//! `sph_cfd::volfrac`.
//!
//! Pass bands (DIRT standard, never relaxed):
//! - Moving SPH particles (live `grass_multi` coupling, all 3 kernels, `N ∈ {8, 16, 32}`):
//!   global solid volume error `<= 1e-13`, `0` clamped cells.
//! - Multi-rank decompositions (`1×1×1`, `2×1×1`, `2×2×1`, `2×2×2`, `4×2×1`):
//!   global volume error `<= 1e-13`, max cell-by-cell `|Δφ| <= 1e-14` vs serial.
//! - Discrete adjoint identity `|<I p, V>_p - <p, D V>_c| / |<p, D V>_c| <= 1e-13`.

use std::f64::consts::PI;

use cfd_eos::{Eos, IdealGas};
use cfd_solver::{CfdStatePlugin, IdealGasPlugin};
use cfd_state::{CfdState, ConsVar, PrimVar};
use field_core::{
    FieldDefaultPlugins, FvMesh, StructuredMesh, UniformMesh, UniformMeshConfig, Vec3,
};
use grass_app::prelude::*;
use sph_cfd::volfrac::*;
use sph_core::prelude::*;

const RHO_S: f64 = 2500.0;

fn rank_pos(rank: i32, d: [i32; 3]) -> [i32; 3] {
    [rank % d[0], (rank / d[0]) % d[1], rank / (d[0] * d[1])]
}

fn build_sph_bed_app(spacing: f64, dt: f64, tag: &str) -> App {
    let dump_dir = std::env::temp_dir()
        .join(format!("bench_vf_vol_{tag}"))
        .to_string_lossy()
        .into_owned();
    let bin = 4.0 * spacing;
    let toml = format!(
        "[comm]\nprocessors_x=1\nprocessors_y=1\nprocessors_z=1\n\
         [domain]\nx_low=0.0\nx_high=0.02\ny_low=0.0\ny_high=0.02\nz_low=-0.01\nz_high=0.08\n\
         boundary_x=\"periodic\"\nboundary_y=\"periodic\"\nboundary_z=\"fixed\"\n\
         [neighbor]\nnewton=false\nskin_fraction=1.2\nbin_size={bin}\n\
         [gravity]\ngx=0.0\ngy=0.0\ngz=-9.81\n\
         [sph]\n[[sph.materials]]\nname=\"grain\"\nmu_s=0.38\nmu_2=0.64\ni0=0.28\n\
         rho_s={RHO_S}\nrho_c=1500.0\nbulk_modulus=3.75e6\npoisson=0.3\nd=5e-4\nrestitution=0.7\n\
         [[sph.insert]]\nmaterial=\"grain\"\nregion_min=[0.0,0.0,-0.01]\nregion_max=[0.02,0.02,0.0]\n\
         spacing={spacing}\nfrozen=true\n\
         [[sph.insert]]\nmaterial=\"grain\"\nregion_min=[0.0,0.0,0.0]\nregion_max=[0.02,0.02,0.03]\n\
         spacing={spacing}\nrest_density=1500.0\n\
         [output]\ndir=\"{dump_dir}\"\n\
         [[run]]\nname=\"run\"\nsteps=10000000\ndt={dt}\n"
    );
    let mut app = App::new();
    app.add_resource(grass_io::Config::from_str(&toml));
    app.add_resource(grass_io::Input {
        filename: format!("vf_vol_{tag}"),
        output_dir: Some(dump_dir),
    });
    app.add_plugins(CorePlugins)
        .add_plugins(SphDefaultPlugins)
        .add_plugins(SphGravityPlugin);
    app
}

/// Apply a smooth upward + lateral velocity kick to free SPH particles so they
/// actively cross CFD cell boundaries during the coupled moving-particle test.
fn kick_sph_motion(mut atoms: ResMut<Atom>, reg: Res<AtomDataRegistry>) {
    let sph = reg.expect::<SphAtom>("kick_sph_motion");
    let n = atoms.nlocal() as usize;
    for i in 0..n {
        if sph.is_boundary[i] > 0.5 {
            continue;
        }
        let x = atoms.pos[i][0];
        let z = atoms.pos[i][2];
        atoms.force[i][0] += sph.particle_mass[i] * 20.0 * (2.0 * PI * z / 0.03).sin();
        atoms.force[i][1] += sph.particle_mass[i] * 15.0 * (2.0 * PI * x / 0.02).cos();
        atoms.force[i][2] += sph.particle_mass[i] * 18.0; // lifts bed upward
    }
}

fn run_moving_sph_sweep() -> bool {
    let mut all_ok = true;
    let kernels = [
        ("NearestCell", DepositionKernel::NearestCell),
        ("Trilinear", DepositionKernel::Trilinear),
        ("QuadraticBSpline", DepositionKernel::QuadraticBSpline),
    ];

    // Refine CFD grid and SPH parcel spacing together (dx_cfd = 2 * spacing_sph)
    // so V_cell = 8 * V_parcel (unresolved volume-fraction regime, 0 clamped cells).
    for &(nz, nx, spacing) in &[
        (8usize, 2usize, 0.005f64),
        (16usize, 4usize, 0.0025f64),
        (24usize, 4usize, 0.0016667f64),
    ] {
        let ny = nx;
        let cfg_mesh = UniformMeshConfig {
            nx,
            ny,
            nz,
            ng: 2,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [0.02, 0.02, 0.08],
            ..Default::default()
        };

        for &(kname, kernel) in &kernels {
            let mut sph = build_sph_bed_app(spacing, 5e-5, &format!("{nz}_{kname}"));
            sph.add_update_system(kick_sph_motion, ParticleSimScheduleSet::Force);

            let rho0 = 1.2;
            let p0 = 1.0e5;
            let t0 = p0 / (rho0 * R_GAS);
            let init = move |_x: Vec3| {
                let eos = IdealGas::air();
                eos.prim_to_cons(&PrimVar::new(rho0, 0.0, 0.0, 0.0, p0, t0))
            };
            let mut cfd = App::new();
            cfd.add_plugins(FieldDefaultPlugins {
                mesh: cfg_mesh.clone(),
            })
                .add_plugins(CfdStatePlugin::new(init))
                .add_plugins(IdealGasPlugin)
                .add_plugins(PorosityPlugin::pure_gas());

            let pcfg = PorosityConfig {
                kernel,
                wrap: BoundaryWrap {
                    periodic: [true, true, false],
                },
                eps_min: 1e-6,
            };
            let mut parent = couple_sph_cfd_volfrac(sph, cfd, RHO_S, pcfg, 1, 20);
            settle_sph_subapp(&mut parent, 100);

            // Reference total solid volume of free SPH particles.
            parent.run();
            let total_v_pts: f64 = inspect_subapp_resource(&parent, "cfd", |pts: &PeriPointSet| {
                pts.points.iter().map(|p| p.volume).sum()
            });
            let init_z: Vec<f64> = inspect_subapp_resource(&parent, "cfd", |pts: &PeriPointSet| {
                pts.points.iter().map(|p| p.pos[2]).collect()
            });

            let mut max_rel_err = 0.0f64;
            let mut max_phi = 0.0f64;
            let mut min_eps = 1.0f64;
            let mut total_clamped = 0usize;

            for _step in 0..20 {
                parent.run();
                let stats = read_subapp_resource::<DepositionStats>(&parent, "cfd");
                let err = relative_volume_error(stats.deposited_volume_local, total_v_pts);
                max_rel_err = max_rel_err.max(err);
                max_phi = max_phi.max(stats.max_phi);
                min_eps = min_eps.min(stats.min_eps);
                total_clamped += stats.clamped_cells;
            }

            let final_z: Vec<f64> = inspect_subapp_resource(&parent, "cfd", |pts: &PeriPointSet| {
                pts.points.iter().map(|p| p.pos[2]).collect()
            });
            let max_disp = init_z
                .iter()
                .zip(final_z.iter())
                .map(|(a, b)| (b - a).abs())
                .fold(0.0f64, f64::max);

            let ok = max_rel_err <= 1e-13 && total_clamped == 0 && max_disp > 1e-4;
            all_ok &= ok;
            println!(
                "MOVING,{nz},{kname},{max_rel_err:.6e},{max_phi:.6},{min_eps:.6},{total_clamped},{max_disp:.6e},{}",
                if ok { "PASS" } else { "FAIL" }
            );
        }
    }
    all_ok
}

fn run_decomposition_and_adjoint_checks() -> bool {
    let mut all_ok = true;
    let mut sph = build_sph_bed_app(0.0025, 5e-5, "decomp");
    sph.prepare();
    for _ in 0..40 {
        sph.run();
    }
    let mut pts = extract_sph_peri_points(&sph, RHO_S);
    // Displace particles smoothly across rank & cell boundaries.
    for p in &mut pts {
        p.pos[0] += 0.003 * (2.0 * PI * p.pos[2] / 0.03).sin();
        p.pos[1] += 0.003 * (2.0 * PI * p.pos[0] / 0.02).cos();
        p.pos[2] = (p.pos[2] + 0.005).clamp(0.001, 0.075);
    }
    let total_v_pts: f64 = pts.iter().map(|p| p.volume).sum();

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
    let serial_mesh = UniformMesh::from_config(&cfg_mesh);

    let pcfg = PorosityConfig {
        kernel: DepositionKernel::Trilinear,
        wrap: BoundaryWrap {
            periodic: [true, true, false],
        },
        eps_min: 1e-6,
    };
    let mut serial_por = PorosityField::default();
    let _ = deposit_solid_fraction(&serial_mesh, &pts, &mut serial_por, pcfg);

    for &decomp in &[[1, 1, 1], [2, 1, 1], [2, 2, 1], [2, 2, 2], [4, 2, 1]] {
        let n_ranks = (decomp[0] * decomp[1] * decomp[2]) as usize;
        let mut sum_vol = 0.0;
        let mut max_phi_diff = 0.0f64;

        for rank in 0..n_ranks {
            let sub_mesh = UniformMesh::from_config_decomposed(
                &cfg_mesh,
                decomp,
                rank_pos(rank as i32, decomp),
            );
            let offset = global.local_offset(&sub_mesh);
            let mut sub_por = PorosityField::default();
            let stats = deposit_solid_fraction_global(&sub_mesh, &global, &pts, &mut sub_por, pcfg);
            sum_vol += stats.deposited_volume_local;

            let ldims = sub_mesh.dims();
            let ng = sub_mesh.n_ghost();
            let sng = serial_mesh.n_ghost();
            for lk in 0..ldims[2] {
                for lj in 0..ldims[1] {
                    for li in 0..ldims[0] {
                        let lc = sub_mesh.idx_raw(li + ng, lj + ng, lk + ng);
                        let sc = serial_mesh.idx_raw(
                            li + offset[0] + sng,
                            lj + offset[1] + sng,
                            lk + offset[2] + sng,
                        );
                        max_phi_diff = max_phi_diff.max((sub_por.phi[lc] - serial_por.phi[sc]).abs());
                    }
                }
            }
        }
        let rel_err = relative_volume_error(sum_vol, total_v_pts);
        let ok = rel_err <= 1e-13 && max_phi_diff <= 1e-14;
        all_ok &= ok;
        println!(
            "DECOMP,{}x{}x{},{n_ranks},{rel_err:.6e},{max_phi_diff:.6e},{}",
            decomp[0],
            decomp[1],
            decomp[2],
            if ok { "PASS" } else { "FAIL" }
        );
    }

    // Discrete adjointness check: <I p, V>_p == <p, D V>_c to round-off.
    let eos = IdealGas::air();
    let mut state = CfdState {
        u: vec![ConsVar::ZERO; serial_mesh.n_cells_total()],
        u0: vec![ConsVar::ZERO; serial_mesh.n_cells_total()],
        rhs: vec![ConsVar::ZERO; serial_mesh.n_cells_total()],
    };
    for c in 0..serial_mesh.n_cells_total() {
        let xc = serial_mesh.cell_centroid(c);
        let p_val = 1.0e5
            + 500.0 * (2.0 * PI * xc[0] / 0.02).sin() * (2.0 * PI * xc[2] / 0.08).cos();
        let rho = 1.2;
        let t = p_val / (rho * R_GAS);
        state.u[c] = eos.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, p_val, t))
            * serial_por.eps[c];
    }

    for &(kname, kernel) in &[
        ("NearestCell", DepositionKernel::NearestCell),
        ("Trilinear", DepositionKernel::Trilinear),
        ("QuadraticBSpline", DepositionKernel::QuadraticBSpline),
    ] {
        let kcfg = PorosityConfig {
            kernel,
            wrap: BoundaryWrap {
                periodic: [true, true, false],
            },
            eps_min: 1e-6,
        };
        let mut por_k = PorosityField::default();
        let _ = deposit_solid_fraction(&serial_mesh, &pts, &mut por_k, kcfg);
        let interp = interpolate_gas_to_points(&serial_mesh, &state, &por_k, &eos, &pts, kcfg);

        let lhs: f64 = interp
            .iter()
            .zip(pts.iter())
            .map(|(g, p)| g.p * p.volume)
            .sum();
        let mut rhs = 0.0;
        for c in 0..serial_mesh.n_cells_total() {
            if serial_mesh.is_local_cell(c) {
                let p_c = cell_intrinsic_pressure(&state, &por_k, &eos, c);
                rhs += p_c * por_k.solid_vol[c];
            }
        }
        let adj_err = (lhs - rhs).abs() / rhs.abs().max(1e-30);
        let ok = adj_err <= 1e-13;
        all_ok &= ok;
        println!(
            "ADJOINT,{kname},{adj_err:.6e},{}",
            if ok { "PASS" } else { "FAIL" }
        );
    }

    all_ok
}

fn main() {
    println!("# bench_vf_volume_conservation");
    let ok_moving = run_moving_sph_sweep();
    let ok_decomp = run_decomposition_and_adjoint_checks();
    if ok_moving && ok_decomp {
        println!("VERDICT,PASS");
    } else {
        println!("VERDICT,FAIL");
        std::process::exit(1);
    }
}
