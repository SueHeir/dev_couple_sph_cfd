//! Reusable volume-fraction coupling setup helpers (`sph_cfd::volfrac::setup`):
//!
//! - [`predeposit_initial_porosity`]: deposits the settled SPH bed porosity
//!   into the CFD sub-App and scales conservative gas (and optional SST) state
//!   `U_ε = ε U_intr`.
//! - [`refresh_porosity_preserve_intrinsic`] /
//!   [`refresh_porosity_preserve_intrinsic_with_scratch`]: updates
//!   `PorosityField` from the exported `PeriPointSet` while preserving
//!   intrinsic gas (and optional SST) state `U_intr = U_ε / ε`, respecting any
//!   registered IBM `SolidMask`.
//! - [`refresh_porosity_preserve_intrinsic_partial_erosion`] /
//!   [`refresh_porosity_preserve_intrinsic_partial_erosion_with_scratch`]:
//!   partial-erosion porosity refresh weighting each parcel's intact volume by
//!   `(1 - ξ_i).clamp(0, 1)` from [`SubgridShieldsSinkField::progress`], with
//!   reusable [`PorosityRefreshScratch`] buffers to avoid per-step allocations.
//! - [`SphBedConfig`] / [`SphBedMaterial`] / [`build_sph_bed_app`]:
//!   declarative builder for μ(I) granular SPH bed sub-Apps.
//! - [`RunArgs`] / [`parse_args`] / [`parse_args_with`]: shared CLI argument
//!   struct and parser for volume-fraction PSI benchmarks.

use std::any::TypeId;
use std::path::PathBuf;

use cfd_state::{CfdState, SolidMask};
use cfd_turbulence::SstState;
use field_core::{FieldRegistry, FvMesh, UniformMesh};
use grass_app::prelude::*;
#[cfg(feature = "mpi-routing")]
use grass_mpi::CommResource;
use grass_multi::SubApps;
use sph_core::prelude::*;

#[cfg(feature = "mpi-routing")]
use super::{deposit_solid_fraction_mpi, GlobalUniformGrid, MpiCouplingBuffers};
use super::{
    deposit_solid_fraction, PeriPoint, PeriPointSet, PorosityConfig, PorosityField,
    SubgridShieldsSinkField,
};

/// Reusable scratch buffers for allocation-free porosity refreshes via
/// [`refresh_porosity_preserve_intrinsic_with_scratch`],
/// [`refresh_porosity_preserve_intrinsic_with_scratch_in`],
/// [`refresh_porosity_preserve_intrinsic_partial_erosion_with_scratch`], and
/// [`refresh_porosity_preserve_intrinsic_partial_erosion_with_scratch_in`].
///
/// Retaining one instance across coupling steps eliminates per-step heap
/// allocations of the previous cell porosity (`eps_old`) and the
/// intact-volume-scaled point staging buffer (`scaled_pts`), keeping the
/// coupling hot loop allocation-free and ready for a future device-buffer path.
#[derive(Clone, Debug, Default)]
pub struct PorosityRefreshScratch {
    /// Previous cell porosity `ε_old` copied from `PorosityField::eps` prior to
    /// re-depositing solid fraction.
    pub eps_old: Vec<f64>,
    /// Staged parcel buffer with intact solid volume
    /// `p.volume * (1 - ξ_i).clamp(0, 1)` for partial-erosion deposition.
    pub scaled_pts: Vec<PeriPoint>,
}

impl PorosityRefreshScratch {
    /// Pre-allocate scratch buffers for `n_cells` CFD cells and `n_points`
    /// local parcels.
    pub fn with_capacity(n_cells: usize, n_points: usize) -> Self {
        Self {
            eps_old: Vec::with_capacity(n_cells),
            scaled_pts: Vec::with_capacity(n_points),
        }
    }
}

fn deposit_porosity(
    subs: &SubApps,
    cfd_name: &str,
    mesh: &UniformMesh,
    points: &[PeriPoint],
    por: &mut PorosityField,
    pcfg: PorosityConfig,
) {
    #[cfg(feature = "mpi-routing")]
    {
        let cfd_sub = subs
            .find(cfd_name)
            .unwrap_or_else(|| panic!("sub-App '{cfd_name}' not found in SubApps"));
        if let Some(comm_cell) = cfd_sub.resource_cell(TypeId::of::<CommResource>()) {
            let comm_b = comm_cell.borrow();
            let comm = comm_b
                .downcast_ref::<CommResource>()
                .expect("CommResource downcast failed");
            if let Some(bufs_cell) = cfd_sub.resource_cell(TypeId::of::<MpiCouplingBuffers>()) {
                let mut bufs_b = bufs_cell.borrow_mut();
                let mpi_bufs = bufs_b
                    .downcast_mut::<MpiCouplingBuffers>()
                    .expect("MpiCouplingBuffers downcast failed");
                let global = mpi_bufs
                    .global_grid
                    .clone()
                    .unwrap_or_else(|| GlobalUniformGrid::from_serial_mesh(mesh));
                let _ = deposit_solid_fraction_mpi(
                    mesh,
                    &global,
                    points,
                    por,
                    pcfg,
                    comm.0.as_ref(),
                    mpi_bufs,
                );
                return;
            }
            let global = GlobalUniformGrid::from_serial_mesh(mesh);
            let mut mpi_bufs = MpiCouplingBuffers::default();
            let _ = deposit_solid_fraction_mpi(
                mesh,
                &global,
                points,
                por,
                pcfg,
                comm.0.as_ref(),
                &mut mpi_bufs,
            );
            return;
        }
    }
    #[cfg(not(feature = "mpi-routing"))]
    let _ = (subs, cfd_name);
    let _ = deposit_solid_fraction(mesh, points, por, pcfg);
}

fn rescale_state_preserve_intrinsic(
    reg: &FieldRegistry,
    por: &mut PorosityField,
    eps_old: &[f64],
    n: usize,
    pcfg: PorosityConfig,
) {
    let mut state = reg.expect_mut::<CfdState>("CfdState");
    let mask_opt = reg.get::<SolidMask>();

    for c in 0..n {
        if let Some(ref mask) = mask_opt {
            if mask.solid[c] {
                por.eps[c] = 1.0;
                por.phi[c] = 0.0;
                continue;
            }
        }
        let eo = eps_old[c].clamp(pcfg.eps_min, 1.0);
        let en = por.eps[c].clamp(pcfg.eps_min, 1.0);
        state.u[c] = state.u[c] * (en / eo);
    }

    if let Some(mut sst) = reg.get_mut::<SstState>() {
        for c in 0..n {
            if let Some(ref mask) = mask_opt {
                if mask.solid[c] {
                    continue;
                }
            }
            let eo = eps_old[c].clamp(pcfg.eps_min, 1.0);
            let en = por.eps[c].clamp(pcfg.eps_min, 1.0);
            sst.q[c] = sst.q[c] * (en / eo);
        }
    }
}

/// Deposit the initial settled free SPH bed porosity into the `"cfd"` sub-App
/// and scale conservative CFD state `U_ε = ε U_intr` (and optional `SstState`
/// `Q_ε = ε Q_intr` when registered).
pub fn predeposit_initial_porosity(parent: &App, rho_s: f64, pcfg: PorosityConfig) {
    predeposit_initial_porosity_in(parent, "sph", "cfd", rho_s, pcfg);
}

/// Sub-App-name-parameterized variant of [`predeposit_initial_porosity`].
pub fn predeposit_initial_porosity_in(
    parent: &App,
    sph_name: &str,
    cfd_name: &str,
    rho_s: f64,
    pcfg: PorosityConfig,
) {
    let subs = parent
        .get_resource_ref::<SubApps>()
        .expect("parent App missing SubApps resource");
    let sph_sub = subs
        .find(sph_name)
        .unwrap_or_else(|| panic!("sub-App '{sph_name}' not found in SubApps"));
    let inv_rho_s = 1.0 / rho_s;
    let pts = {
        let atom_c = sph_sub
            .resource_cell(TypeId::of::<Atom>())
            .expect("SPH sub-App missing Atom resource")
            .borrow();
        let reg_c = sph_sub
            .resource_cell(TypeId::of::<AtomDataRegistry>())
            .expect("SPH sub-App missing AtomDataRegistry resource")
            .borrow();
        let atoms = atom_c.downcast_ref::<Atom>().expect("Atom downcast failed");
        let reg = reg_c
            .downcast_ref::<AtomDataRegistry>()
            .expect("AtomDataRegistry downcast failed");
        let sph = reg.expect::<SphAtom>("SphAtom");
        let mut v = Vec::new();
        for i in 0..atoms.nlocal() as usize {
            if sph.is_boundary[i] <= 0.5 {
                v.push(PeriPoint {
                    id: atoms.tag[i] as u64,
                    pos: [atoms.pos[i][0], atoms.pos[i][1], atoms.pos[i][2]],
                    vel: [atoms.vel[i][0], atoms.vel[i][1], atoms.vel[i][2]],
                    volume: sph.particle_mass[i] * inv_rho_s,
                });
            }
        }
        v
    };

    let cfd_sub = subs
        .find(cfd_name)
        .unwrap_or_else(|| panic!("sub-App '{cfd_name}' not found in SubApps"));
    let mesh_c = cfd_sub
        .resource_cell(TypeId::of::<UniformMesh>())
        .expect("CFD sub-App missing UniformMesh")
        .borrow();
    let reg_c = cfd_sub
        .resource_cell(TypeId::of::<FieldRegistry>())
        .expect("CFD sub-App missing FieldRegistry")
        .borrow();
    let mesh = mesh_c
        .downcast_ref::<UniformMesh>()
        .expect("UniformMesh downcast failed");
    let reg = reg_c
        .downcast_ref::<FieldRegistry>()
        .expect("FieldRegistry downcast failed");
    let mut por = reg.expect_mut::<PorosityField>("PorosityField");
    deposit_porosity(&subs, cfd_name, mesh, &pts, &mut por, pcfg);
    let mut state = reg.expect_mut::<CfdState>("CfdState");
    let n = mesh.n_cells_total();
    for (u, &eps) in state.u.iter_mut().zip(por.eps.iter()).take(n) {
        *u = *u * eps;
    }
    if let Some(mut sst) = reg.get_mut::<SstState>() {
        for (q, &eps) in sst.q.iter_mut().zip(por.eps.iter()).take(n) {
            *q = *q * eps;
        }
    };
}

/// Re-deposit `PorosityField` from the CFD sub-App's exported [`PeriPointSet`]
/// while preserving intrinsic gas state `U_intr = U_ε / ε` (and optional
/// `SstState` when registered). If an IBM [`SolidMask`] is registered, solid
/// body cells are held at `eps = 1.0, phi = 0.0` without rescaling.
///
/// Allocates temporary scratch storage per call; prefer
/// [`refresh_porosity_preserve_intrinsic_with_scratch`] inside coupling loops.
pub fn refresh_porosity_preserve_intrinsic(parent: &App, pcfg: PorosityConfig) {
    refresh_porosity_preserve_intrinsic_in(parent, "cfd", pcfg);
}

/// Sub-App-name-parameterized variant of [`refresh_porosity_preserve_intrinsic`].
pub fn refresh_porosity_preserve_intrinsic_in(
    parent: &App,
    cfd_name: &str,
    pcfg: PorosityConfig,
) {
    let mut scratch = PorosityRefreshScratch::default();
    refresh_porosity_preserve_intrinsic_with_scratch_in(parent, cfd_name, pcfg, &mut scratch);
}

/// Scratch-reusing variant of [`refresh_porosity_preserve_intrinsic`] that
/// eliminates per-coupling-step `eps_old` heap allocations.
pub fn refresh_porosity_preserve_intrinsic_with_scratch(
    parent: &App,
    pcfg: PorosityConfig,
    scratch: &mut PorosityRefreshScratch,
) {
    refresh_porosity_preserve_intrinsic_with_scratch_in(parent, "cfd", pcfg, scratch);
}

/// Sub-App-name-parameterized variant of
/// [`refresh_porosity_preserve_intrinsic_with_scratch`].
pub fn refresh_porosity_preserve_intrinsic_with_scratch_in(
    parent: &App,
    cfd_name: &str,
    pcfg: PorosityConfig,
    scratch: &mut PorosityRefreshScratch,
) {
    let subs = parent
        .get_resource_ref::<SubApps>()
        .expect("parent App missing SubApps resource");
    let cfd_sub = subs
        .find(cfd_name)
        .unwrap_or_else(|| panic!("sub-App '{cfd_name}' not found in SubApps"));
    let mesh_c = cfd_sub
        .resource_cell(TypeId::of::<UniformMesh>())
        .expect("CFD sub-App missing UniformMesh")
        .borrow();
    let reg_c = cfd_sub
        .resource_cell(TypeId::of::<FieldRegistry>())
        .expect("CFD sub-App missing FieldRegistry")
        .borrow();
    let pts_c = cfd_sub
        .resource_cell(TypeId::of::<PeriPointSet>())
        .expect("CFD sub-App missing PeriPointSet")
        .borrow();
    let mesh = mesh_c
        .downcast_ref::<UniformMesh>()
        .expect("UniformMesh downcast failed");
    let reg = reg_c
        .downcast_ref::<FieldRegistry>()
        .expect("FieldRegistry downcast failed");
    let pts = pts_c
        .downcast_ref::<PeriPointSet>()
        .expect("PeriPointSet downcast failed");

    let mut por = reg.expect_mut::<PorosityField>("PorosityField");
    scratch.eps_old.clear();
    scratch.eps_old.extend_from_slice(&por.eps);
    deposit_porosity(&subs, cfd_name, mesh, &pts.points, &mut por, pcfg);

    let n = mesh.n_cells_total();
    rescale_state_preserve_intrinsic(reg, &mut por, &scratch.eps_old, n, pcfg);
}

/// Re-deposit `PorosityField` from the CFD sub-App's exported [`PeriPointSet`]
/// weighting each parcel's intact bed volume by `(1 - ξ_i).clamp(0, 1)` from
/// [`SubgridShieldsSinkField::progress`] (if registered), while preserving
/// intrinsic gas state `U_intr = U_ε / ε` and leaving `PeriPointSet::points`
/// (true parcel solid volume for drag/reaction) untouched.
///
/// Allocates temporary `eps_old` and `scaled_pts` buffers per call; prefer
/// [`refresh_porosity_preserve_intrinsic_partial_erosion_with_scratch`] inside
/// coupling loops.
pub fn refresh_porosity_preserve_intrinsic_partial_erosion(parent: &App, pcfg: PorosityConfig) {
    refresh_porosity_preserve_intrinsic_partial_erosion_in(parent, "cfd", pcfg);
}

/// Sub-App-name-parameterized variant of
/// [`refresh_porosity_preserve_intrinsic_partial_erosion`].
pub fn refresh_porosity_preserve_intrinsic_partial_erosion_in(
    parent: &App,
    cfd_name: &str,
    pcfg: PorosityConfig,
) {
    let mut scratch = PorosityRefreshScratch::default();
    refresh_porosity_preserve_intrinsic_partial_erosion_with_scratch_in(
        parent,
        cfd_name,
        pcfg,
        &mut scratch,
    );
}

/// Scratch-reusing variant of
/// [`refresh_porosity_preserve_intrinsic_partial_erosion`] that eliminates
/// per-coupling-step `eps_old` and `scaled_pts` heap allocations.
pub fn refresh_porosity_preserve_intrinsic_partial_erosion_with_scratch(
    parent: &App,
    pcfg: PorosityConfig,
    scratch: &mut PorosityRefreshScratch,
) {
    refresh_porosity_preserve_intrinsic_partial_erosion_with_scratch_in(
        parent, "cfd", pcfg, scratch,
    );
}

/// Sub-App-name-parameterized variant of
/// [`refresh_porosity_preserve_intrinsic_partial_erosion_with_scratch`].
pub fn refresh_porosity_preserve_intrinsic_partial_erosion_with_scratch_in(
    parent: &App,
    cfd_name: &str,
    pcfg: PorosityConfig,
    scratch: &mut PorosityRefreshScratch,
) {
    let subs = parent
        .get_resource_ref::<SubApps>()
        .expect("parent App missing SubApps resource");
    let cfd_sub = subs
        .find(cfd_name)
        .unwrap_or_else(|| panic!("sub-App '{cfd_name}' not found in SubApps"));
    let mesh_c = cfd_sub
        .resource_cell(TypeId::of::<UniformMesh>())
        .expect("CFD sub-App missing UniformMesh")
        .borrow();
    let reg_c = cfd_sub
        .resource_cell(TypeId::of::<FieldRegistry>())
        .expect("CFD sub-App missing FieldRegistry")
        .borrow();
    let pts_c = cfd_sub
        .resource_cell(TypeId::of::<PeriPointSet>())
        .expect("CFD sub-App missing PeriPointSet")
        .borrow();
    let mesh = mesh_c
        .downcast_ref::<UniformMesh>()
        .expect("UniformMesh downcast failed");
    let reg = reg_c
        .downcast_ref::<FieldRegistry>()
        .expect("FieldRegistry downcast failed");
    let pts = pts_c
        .downcast_ref::<PeriPointSet>()
        .expect("PeriPointSet downcast failed");

    let mut por = reg.expect_mut::<PorosityField>("PorosityField");
    scratch.eps_old.clear();
    scratch.eps_old.extend_from_slice(&por.eps);

    if let Some(sink_cell) = cfd_sub.resource_cell(TypeId::of::<SubgridShieldsSinkField>()) {
        let sink_b = sink_cell.borrow();
        let sink = sink_b
            .downcast_ref::<SubgridShieldsSinkField>()
            .expect("SubgridShieldsSinkField downcast failed");
        scratch.scaled_pts.clear();
        scratch
            .scaled_pts
            .extend(pts.points.iter().enumerate().map(|(k, p)| {
                let xi = sink.progress.get(k).copied().unwrap_or(0.0);
                let intact = (1.0 - xi).clamp(0.0, 1.0);
                PeriPoint {
                    volume: p.volume * intact,
                    ..*p
                }
            }));
        deposit_porosity(&subs, cfd_name, mesh, &scratch.scaled_pts, &mut por, pcfg);
    } else {
        deposit_porosity(&subs, cfd_name, mesh, &pts.points, &mut por, pcfg);
    }

    let n = mesh.n_cells_total();
    rescale_state_preserve_intrinsic(reg, &mut por, &scratch.eps_old, n, pcfg);
}

/// μ(I) granular SPH material parameters for [`build_sph_bed_app`].
#[derive(Clone, Debug)]
pub struct SphBedMaterial {
    pub name: String,
    pub mu_s: f64,
    pub mu_2: f64,
    pub i0: f64,
    pub rho_s: f64,
    pub rho_c: f64,
    pub bulk_modulus: f64,
    pub poisson: f64,
    pub d_grain: f64,
    pub restitution: f64,
}

/// Axis-aligned SPH particle insertion box.
#[derive(Clone, Copy, Debug)]
pub struct SphInsertBox {
    pub min: [f64; 3],
    pub max: [f64; 3],
    pub spacing: f64,
    pub frozen: bool,
    pub rest_density: Option<f64>,
}

/// Declarative configuration for building a granular SPH bed sub-App via
/// [`build_sph_bed_app`].
#[derive(Clone, Debug)]
pub struct SphBedConfig {
    pub domain_min: [f64; 3],
    pub domain_max: [f64; 3],
    pub boundary: [&'static str; 3],
    pub bin_size: f64,
    pub gravity_z: f64,
    pub material: SphBedMaterial,
    pub inserts: Vec<SphInsertBox>,
    pub dt: f64,
    pub run_steps: usize,
    pub filename: String,
    pub dump_dir: String,
}

/// Build a granular SPH bed `App` with `CorePlugins`, `SphDefaultPlugins`, and
/// `SphGravityPlugin` from a declarative [`SphBedConfig`] (serial `1×1×1` rank
/// decomposition).
pub fn build_sph_bed_app(cfg: &SphBedConfig) -> App {
    build_sph_bed_app_with_decomp(cfg, [1, 1, 1])
}

/// Build a granular SPH bed `App` with an explicit 3-D MPI processor grid
/// `[processors_x, processors_y, processors_z]`.
pub fn build_sph_bed_app_with_decomp(cfg: &SphBedConfig, processors: [i32; 3]) -> App {
    let mut insert_blocks = String::new();
    for bx in &cfg.inserts {
        insert_blocks.push_str(&format!(
            "[[sph.insert]]\nmaterial=\"{mat}\"\n\
             region_min=[{x0},{y0},{z0}]\n\
             region_max=[{x1},{y1},{z1}]\n\
             spacing={sp}\n",
            mat = cfg.material.name,
            x0 = bx.min[0],
            y0 = bx.min[1],
            z0 = bx.min[2],
            x1 = bx.max[0],
            y1 = bx.max[1],
            z1 = bx.max[2],
            sp = bx.spacing,
        ));
        if bx.frozen {
            insert_blocks.push_str("frozen=true\n");
        }
        if let Some(rd) = bx.rest_density {
            insert_blocks.push_str(&format!("rest_density={rd}\n"));
        }
    }

    let m = &cfg.material;
    let toml = format!(
        "[comm]\nprocessors_x={px}\nprocessors_y={py}\nprocessors_z={pz}\n\
         [domain]\nx_low={x0}\nx_high={x1}\ny_low={y0}\ny_high={y1}\nz_low={z0}\nz_high={z1}\n\
         boundary_x=\"{bx}\"\nboundary_y=\"{by}\"\nboundary_z=\"{bz}\"\n\
         [neighbor]\nnewton=false\nskin_fraction=1.2\nbin_size={bin}\n\
         [gravity]\ngx=0.0\ngy=0.0\ngz={gz}\n\
         [sph]\n[[sph.materials]]\nname=\"{mat}\"\nmu_s={mu_s}\nmu_2={mu_2}\ni0={i0}\n\
         rho_s={rho_s}\nrho_c={rho_c}\nbulk_modulus={bm}\npoisson={nu}\nd={d}\nrestitution={rest}\n\
         {insert_blocks}\
         [output]\ndir=\"{dump_dir}\"\n\
         [[run]]\nname=\"run\"\nsteps={steps}\ndt={dt}\n",
        px = processors[0].max(1),
        py = processors[1].max(1),
        pz = processors[2].max(1),
        x0 = cfg.domain_min[0],
        x1 = cfg.domain_max[0],
        y0 = cfg.domain_min[1],
        y1 = cfg.domain_max[1],
        z0 = cfg.domain_min[2],
        z1 = cfg.domain_max[2],
        bx = cfg.boundary[0],
        by = cfg.boundary[1],
        bz = cfg.boundary[2],
        bin = cfg.bin_size,
        gz = cfg.gravity_z,
        mat = m.name,
        mu_s = m.mu_s,
        mu_2 = m.mu_2,
        i0 = m.i0,
        rho_s = m.rho_s,
        rho_c = m.rho_c,
        bm = m.bulk_modulus,
        nu = m.poisson,
        d = m.d_grain,
        rest = m.restitution,
        dump_dir = cfg.dump_dir,
        steps = cfg.run_steps,
        dt = cfg.dt,
    );

    let mut app = App::new();
    app.add_resource(grass_io::Config::from_str(&toml));
    app.add_resource(grass_io::Input {
        filename: cfg.filename.clone(),
        output_dir: Some(cfg.dump_dir.clone()),
    });
    app.add_plugins(CorePlugins)
        .add_plugins(SphDefaultPlugins)
        .add_plugins(SphGravityPlugin);
    app
}

/// Common CLI configuration shared by volume-fraction PSI benchmarks.
#[derive(Clone, Debug)]
pub struct RunArgs {
    pub nx: usize,
    pub nz: usize,
    pub spacing: f64,
    pub t_end: f64,
    pub dt_sph: f64,
    pub couple_dt: f64,
    pub cfd_substeps: usize,
    pub cfd_init_substeps: usize,
    pub severed_drag: bool,
    pub out_csv: Option<PathBuf>,
    pub max_secs: f64,
    pub tag: String,
}

impl Default for RunArgs {
    fn default() -> Self {
        Self {
            nx: 24,
            nz: 28,
            spacing: 0.004,
            t_end: 1.0,
            dt_sph: 4.0e-5,
            couple_dt: 0.005,
            cfd_substeps: 20,
            cfd_init_substeps: 140,
            severed_drag: false,
            out_csv: None,
            max_secs: 600.0,
            tag: "default".to_string(),
        }
    }
}

/// Parse common CLI flags from `std::env::args()` using `RunArgs::default()`.
pub fn parse_args() -> RunArgs {
    let args: Vec<String> = std::env::args().collect();
    parse_args_from(&args, RunArgs::default(), |_, _, _| false)
}

/// Parse common CLI flags from `std::env::args()` starting from `defaults`,
/// delegating unrecognized flags to `on_custom(flag, args, &mut i) -> bool`.
pub fn parse_args_with<F>(defaults: RunArgs, on_custom: F) -> RunArgs
where
    F: FnMut(&str, &[String], &mut usize) -> bool,
{
    let args: Vec<String> = std::env::args().collect();
    parse_args_from(&args, defaults, on_custom)
}

/// Slice-based CLI parser underlying [`parse_args`] and [`parse_args_with`].
pub fn parse_args_from<F>(args: &[String], mut cfg: RunArgs, mut on_custom: F) -> RunArgs
where
    F: FnMut(&str, &[String], &mut usize) -> bool,
{
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--nx" => {
                i += 1;
                cfg.nx = args[i].parse().expect("--nx");
            }
            "--nz" => {
                i += 1;
                cfg.nz = args[i].parse().expect("--nz");
            }
            "--spacing" => {
                i += 1;
                cfg.spacing = args[i].parse().expect("--spacing");
            }
            "--t-end" => {
                i += 1;
                cfg.t_end = args[i].parse().expect("--t-end");
            }
            "--dt-sph" => {
                i += 1;
                cfg.dt_sph = args[i].parse().expect("--dt-sph");
            }
            "--couple-dt" => {
                i += 1;
                cfg.couple_dt = args[i].parse().expect("--couple-dt");
            }
            "--cfd-substeps" => {
                i += 1;
                cfg.cfd_substeps = args[i].parse().expect("--cfd-substeps");
            }
            "--cfd-init-substeps" => {
                i += 1;
                cfg.cfd_init_substeps = args[i].parse().expect("--cfd-init-substeps");
            }
            "--severed-drag" => {
                cfg.severed_drag = true;
            }
            "--out-csv" => {
                i += 1;
                cfg.out_csv = Some(PathBuf::from(&args[i]));
            }
            "--max-secs" => {
                i += 1;
                cfg.max_secs = args[i].parse().expect("--max-secs");
            }
            "--tag" => {
                i += 1;
                cfg.tag = args[i].clone();
            }
            other => {
                if !on_custom(other, args, &mut i) {
                    panic!("Unknown argument: {other}");
                }
            }
        }
        i += 1;
    }
    cfg
}

#[cfg(test)]
mod tests {
    use super::*;
    use cfd_state::ConsVar;
    use field_core::{FieldData, StructuredMesh, UniformMeshConfig};
    use grass_multi::MultiAppExt;
    use peri_cfd::deposit::{BoundaryWrap, DepositionKernel};

    fn build_test_parent(cfd_name: &str, with_sink: bool, with_sst: bool, with_mask: bool) -> App {
        let cfg = UniformMeshConfig {
            nx: 6,
            ny: 4,
            nz: 8,
            ng: 2,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [0.024, 0.016, 0.032],
            ..Default::default()
        };
        let mesh = UniformMesh::from_config(&cfg);
        let n = mesh.n_cells_total();
        let ng = mesh.n_ghost();

        let mut reg = FieldRegistry::default();
        let mut por = PorosityField::default();
        por.reset_pure_gas(n);
        // Non-uniform initial porosity so rescaling exercises eo != 1.0 as well.
        for c in 0..n {
            let e = 0.65 + 0.25 * ((c % 7) as f64 / 6.0);
            por.eps[c] = e;
            por.phi[c] = 1.0 - e;
        }
        reg.register(por);

        let mut u = Vec::with_capacity(n);
        for c in 0..n {
            let eps = 0.65 + 0.25 * ((c % 7) as f64 / 6.0);
            let rho_i = 1.15 + 0.03 * (c % 5) as f64;
            let ux = 2.0 + 0.5 * (c % 3) as f64;
            let uy = -0.4 + 0.2 * (c % 4) as f64;
            let uz = 1.1 - 0.15 * (c % 6) as f64;
            let e_tot = 2.5e5 + 1.0e3 * (c % 11) as f64;
            u.push(
                ConsVar {
                    rho: rho_i,
                    rho_u: rho_i * ux,
                    rho_v: rho_i * uy,
                    rho_w: rho_i * uz,
                    rho_e: e_tot,
                } * eps,
            );
        }
        reg.register(CfdState {
            u: u.clone(),
            u0: u,
            rhs: vec![ConsVar::ZERO; n],
        });

        if with_sst {
            let mut sst = SstState::default();
            sst.resize(n);
            for (c, q) in sst.q.iter_mut().enumerate().take(n) {
                let eps = 0.65 + 0.25 * ((c % 7) as f64 / 6.0);
                q.rho_k = eps * (0.12 + 0.01 * (c % 5) as f64);
                q.rho_omega = eps * (1200.0 + 50.0 * (c % 7) as f64);
            }
            reg.register(sst);
        }

        if with_mask {
            let mut mask = SolidMask {
                solid: vec![false; n],
            };
            for iz in 6..8 {
                for iy in 1..3 {
                    for ix in 2..4 {
                        let c = mesh.idx_raw(ix + ng, iy + ng, iz + ng);
                        mask.solid[c] = true;
                    }
                }
            }
            reg.register(mask);
        }

        let mut cfd_app = App::new();
        cfd_app.add_resource(mesh);
        cfd_app.add_resource(reg);
        cfd_app.add_resource(PeriPointSet::default());
        if with_sink {
            cfd_app.add_resource(SubgridShieldsSinkField::default());
        }

        let mut parent = App::new();
        parent.add_subapp(cfd_name, cfd_app);
        parent
    }

    fn set_points_and_progress(
        parent: &App,
        cfd_name: &str,
        points: &[PeriPoint],
        progress: Option<&[f64]>,
    ) {
        let subs = parent.get_resource_ref::<SubApps>().unwrap();
        let cfd_sub = subs.find(cfd_name).unwrap();
        {
            let pts_c = cfd_sub
                .resource_cell(TypeId::of::<PeriPointSet>())
                .unwrap();
            pts_c
                .borrow_mut()
                .downcast_mut::<PeriPointSet>()
                .unwrap()
                .points = points.to_vec();
        }
        if let Some(prog) = progress {
            let sink_c = cfd_sub
                .resource_cell(TypeId::of::<SubgridShieldsSinkField>())
                .unwrap();
            sink_c
                .borrow_mut()
                .downcast_mut::<SubgridShieldsSinkField>()
                .unwrap()
                .progress = prog.to_vec();
        }
    }

    fn assert_cfd_state_bit_exact(a: &App, b: &App, cfd_name: &str, step_label: &str) {
        let subs_a = a.get_resource_ref::<SubApps>().unwrap();
        let subs_b = b.get_resource_ref::<SubApps>().unwrap();
        let cfd_a = subs_a.find(cfd_name).unwrap();
        let cfd_b = subs_b.find(cfd_name).unwrap();
        let reg_a_c = cfd_a.resource_cell(TypeId::of::<FieldRegistry>()).unwrap().borrow();
        let reg_b_c = cfd_b.resource_cell(TypeId::of::<FieldRegistry>()).unwrap().borrow();
        let reg_a = reg_a_c.downcast_ref::<FieldRegistry>().unwrap();
        let reg_b = reg_b_c.downcast_ref::<FieldRegistry>().unwrap();

        let por_a = reg_a.expect::<PorosityField>("PorosityField");
        let por_b = reg_b.expect::<PorosityField>("PorosityField");
        assert_eq!(por_a.eps.len(), por_b.eps.len());
        for c in 0..por_a.eps.len() {
            assert_eq!(
                por_a.eps[c].to_bits(),
                por_b.eps[c].to_bits(),
                "{step_label}: eps mismatch at cell {c}"
            );
            assert_eq!(
                por_a.phi[c].to_bits(),
                por_b.phi[c].to_bits(),
                "{step_label}: phi mismatch at cell {c}"
            );
        }

        let st_a = reg_a.expect::<CfdState>("CfdState");
        let st_b = reg_b.expect::<CfdState>("CfdState");
        assert_eq!(st_a.u.len(), st_b.u.len());
        for c in 0..st_a.u.len() {
            assert_eq!(st_a.u[c].rho.to_bits(), st_b.u[c].rho.to_bits(), "{step_label}: rho@{c}");
            assert_eq!(st_a.u[c].rho_u.to_bits(), st_b.u[c].rho_u.to_bits(), "{step_label}: rho_u@{c}");
            assert_eq!(st_a.u[c].rho_v.to_bits(), st_b.u[c].rho_v.to_bits(), "{step_label}: rho_v@{c}");
            assert_eq!(st_a.u[c].rho_w.to_bits(), st_b.u[c].rho_w.to_bits(), "{step_label}: rho_w@{c}");
            assert_eq!(st_a.u[c].rho_e.to_bits(), st_b.u[c].rho_e.to_bits(), "{step_label}: rho_e@{c}");
        }

        if let (Some(sst_a), Some(sst_b)) = (reg_a.get::<SstState>(), reg_b.get::<SstState>()) {
            assert_eq!(sst_a.q.len(), sst_b.q.len());
            for c in 0..sst_a.q.len() {
                assert_eq!(
                    sst_a.q[c].rho_k.to_bits(),
                    sst_b.q[c].rho_k.to_bits(),
                    "{step_label}: rho_k@{c}"
                );
                assert_eq!(
                    sst_a.q[c].rho_omega.to_bits(),
                    sst_b.q[c].rho_omega.to_bits(),
                    "{step_label}: rho_omega@{c}"
                );
            }
        };
    }

    fn make_sample_points(count: usize, shift_x: f64, shift_z: f64) -> Vec<PeriPoint> {
        let mut pts = Vec::with_capacity(count);
        for k in 0..count {
            let ix = k % 4;
            let iy = (k / 4) % 2;
            let iz = k / 8;
            pts.push(PeriPoint {
                id: (k + 1) as u64,
                pos: [
                    (0.003 + 0.005 * ix as f64 + shift_x).rem_euclid(0.024),
                    (0.003 + 0.006 * iy as f64).rem_euclid(0.016),
                    (0.003 + 0.004 * iz as f64 + shift_z).clamp(0.001, 0.029),
                ],
                vel: [0.1 * ix as f64, -0.05 * iy as f64, 0.02 * iz as f64],
                volume: 2.2e-8 * (1.0 + 0.08 * (k % 5) as f64),
            });
        }
        pts
    }

    #[test]
    fn porosity_refresh_partial_erosion_scratch_matches_allocating_bit_exact_and_reuses_capacity() {
        let pcfg = PorosityConfig {
            kernel: DepositionKernel::Trilinear,
            wrap: BoundaryWrap {
                periodic: [true, true, false],
            },
            eps_min: 0.25,
        };

        let app_alloc = build_test_parent("cfd", true, true, true);
        let app_scratch = build_test_parent("cfd", true, true, true);

        // Pre-seed scratch with stale data of mismatched sizes to confirm no stale
        // values leak across refreshes.
        let mut scratch = PorosityRefreshScratch {
            eps_old: vec![99.0, -5.0, 0.123, 42.0, 7.0],
            scaled_pts: vec![PeriPoint {
                id: 9999,
                pos: [0.01, 0.01, 0.01],
                vel: [0.0; 3],
                volume: 1.0,
            }],
        };

        // Step 0: 16 points, progress shorter than points (tail defaults to xi = 0)
        // and includes out-of-range values (< 0 and > 1) to exercise clamping.
        let pts0 = make_sample_points(16, 0.0, 0.0);
        let prog0 = vec![
            -0.25, 0.0, 0.15, 0.35, 0.5, 0.72, 0.95, 1.0, 1.35, 0.2, 0.6, 0.8,
        ];
        set_points_and_progress(&app_alloc, "cfd", &pts0, Some(&prog0));
        set_points_and_progress(&app_scratch, "cfd", &pts0, Some(&prog0));

        refresh_porosity_preserve_intrinsic_partial_erosion(&app_alloc, pcfg);
        refresh_porosity_preserve_intrinsic_partial_erosion_with_scratch(
            &app_scratch,
            pcfg,
            &mut scratch,
        );
        assert_cfd_state_bit_exact(&app_alloc, &app_scratch, "cfd", "step0");

        let cap_eps = scratch.eps_old.capacity();
        let ptr_eps = scratch.eps_old.as_ptr();
        let cap_pts = scratch.scaled_pts.capacity();
        let ptr_pts = scratch.scaled_pts.as_ptr();
        assert!(cap_eps > 0 && cap_pts >= pts0.len());

        // Step 1: same point count, moved particles & evolved progress -> zero realloc.
        let pts1 = make_sample_points(16, 0.0017, 0.0009);
        let prog1: Vec<f64> = (0..16).map(|k| (k as f64 * 0.08).min(1.0)).collect();
        set_points_and_progress(&app_alloc, "cfd", &pts1, Some(&prog1));
        set_points_and_progress(&app_scratch, "cfd", &pts1, Some(&prog1));

        refresh_porosity_preserve_intrinsic_partial_erosion(&app_alloc, pcfg);
        refresh_porosity_preserve_intrinsic_partial_erosion_with_scratch(
            &app_scratch,
            pcfg,
            &mut scratch,
        );
        assert_cfd_state_bit_exact(&app_alloc, &app_scratch, "cfd", "step1");
        assert_eq!(scratch.eps_old.capacity(), cap_eps);
        assert_eq!(scratch.eps_old.as_ptr(), ptr_eps);
        assert_eq!(scratch.scaled_pts.capacity(), cap_pts);
        assert_eq!(scratch.scaled_pts.as_ptr(), ptr_pts);

        // Step 2: shrink point count (9 < 16) -> no stale tail points deposited, zero realloc.
        let pts2 = make_sample_points(9, 0.0031, 0.0014);
        let prog2 = vec![0.1, 0.4, 0.9, 1.0, 0.0, 0.25, 0.55, 0.75, 0.3];
        set_points_and_progress(&app_alloc, "cfd", &pts2, Some(&prog2));
        set_points_and_progress(&app_scratch, "cfd", &pts2, Some(&prog2));

        refresh_porosity_preserve_intrinsic_partial_erosion(&app_alloc, pcfg);
        refresh_porosity_preserve_intrinsic_partial_erosion_with_scratch(
            &app_scratch,
            pcfg,
            &mut scratch,
        );
        assert_cfd_state_bit_exact(&app_alloc, &app_scratch, "cfd", "step2_shrink");
        assert_eq!(scratch.scaled_pts.len(), pts2.len());
        assert_eq!(scratch.eps_old.capacity(), cap_eps);
        assert_eq!(scratch.eps_old.as_ptr(), ptr_eps);
        assert_eq!(scratch.scaled_pts.capacity(), cap_pts);
        assert_eq!(scratch.scaled_pts.as_ptr(), ptr_pts);

        // Step 3: fully eroded (xi = 1.0 for all parcels) -> eps = 1.0, phi = 0.0 everywhere,
        // and PeriPointSet::points true parcel volumes remain untouched.
        let pts3 = make_sample_points(14, 0.0005, 0.002);
        let prog3 = vec![1.0; 14];
        set_points_and_progress(&app_alloc, "cfd", &pts3, Some(&prog3));
        set_points_and_progress(&app_scratch, "cfd", &pts3, Some(&prog3));

        refresh_porosity_preserve_intrinsic_partial_erosion(&app_alloc, pcfg);
        refresh_porosity_preserve_intrinsic_partial_erosion_with_scratch(
            &app_scratch,
            pcfg,
            &mut scratch,
        );
        assert_cfd_state_bit_exact(&app_alloc, &app_scratch, "cfd", "step3_full_erosion");
        assert_eq!(scratch.eps_old.capacity(), cap_eps);
        assert_eq!(scratch.eps_old.as_ptr(), ptr_eps);
        assert_eq!(scratch.scaled_pts.capacity(), cap_pts);
        assert_eq!(scratch.scaled_pts.as_ptr(), ptr_pts);

        let subs = app_scratch.get_resource_ref::<SubApps>().unwrap();
        let cfd = subs.find("cfd").unwrap();
        let reg_c = cfd.resource_cell(TypeId::of::<FieldRegistry>()).unwrap().borrow();
        let reg = reg_c.downcast_ref::<FieldRegistry>().unwrap();
        let por = reg.expect::<PorosityField>("PorosityField");
        for c in 0..por.eps.len() {
            assert!((por.eps[c] - 1.0).abs() < 1e-15);
            assert!(por.phi[c].abs() < 1e-15);
        }
        let pts_c = cfd.resource_cell(TypeId::of::<PeriPointSet>()).unwrap().borrow();
        let pts_after = pts_c.downcast_ref::<PeriPointSet>().unwrap();
        for (a, b) in pts_after.points.iter().zip(pts3.iter()) {
            assert_eq!(a.volume.to_bits(), b.volume.to_bits());
        }
    }

    #[test]
    fn porosity_refresh_scratch_in_matches_allocating_without_sink_and_custom_subapp_name() {
        let pcfg = PorosityConfig {
            kernel: DepositionKernel::QuadraticBSpline,
            wrap: BoundaryWrap {
                periodic: [true, true, false],
            },
            eps_min: 0.25,
        };
        let sub_name = "gas_cfd";
        let app_alloc = build_test_parent(sub_name, false, true, true);
        let app_scratch = build_test_parent(sub_name, false, true, true);
        let mut scratch = PorosityRefreshScratch::with_capacity(64, 16);

        let pts0 = make_sample_points(12, 0.0, 0.0);
        set_points_and_progress(&app_alloc, sub_name, &pts0, None);
        set_points_and_progress(&app_scratch, sub_name, &pts0, None);

        // Partial-erosion entrypoint without SubgridShieldsSinkField falls back to
        // unscaled points and must match bit-exact.
        refresh_porosity_preserve_intrinsic_partial_erosion_in(&app_alloc, sub_name, pcfg);
        refresh_porosity_preserve_intrinsic_partial_erosion_with_scratch_in(
            &app_scratch,
            sub_name,
            pcfg,
            &mut scratch,
        );
        assert_cfd_state_bit_exact(&app_alloc, &app_scratch, sub_name, "no_sink_partial");
        assert!(scratch.scaled_pts.is_empty());

        let cap_eps = scratch.eps_old.capacity();
        let ptr_eps = scratch.eps_old.as_ptr();

        // Standard (non-partial-erosion) scratch overload on custom sub-App name.
        let pts1 = make_sample_points(10, 0.0023, 0.0011);
        set_points_and_progress(&app_alloc, sub_name, &pts1, None);
        set_points_and_progress(&app_scratch, sub_name, &pts1, None);

        refresh_porosity_preserve_intrinsic_in(&app_alloc, sub_name, pcfg);
        refresh_porosity_preserve_intrinsic_with_scratch_in(
            &app_scratch,
            sub_name,
            pcfg,
            &mut scratch,
        );
        assert_cfd_state_bit_exact(&app_alloc, &app_scratch, sub_name, "no_sink_standard");
        assert_eq!(scratch.eps_old.capacity(), cap_eps);
        assert_eq!(scratch.eps_old.as_ptr(), ptr_eps);
    }

    #[test]
    fn parse_args_from_handles_common_and_custom_flags() {
        let argv: Vec<String> = [
            "bench",
            "--nx",
            "32",
            "--nz",
            "36",
            "--spacing",
            "0.0033",
            "--t-end",
            "0.5",
            "--severed-drag",
            "--custom-val",
            "42.5",
            "--tag",
            "test_run",
        ]
        .iter()
        .map(|s| s.to_string())
        .collect();

        let mut custom_val = 0.0_f64;
        let cfg = parse_args_from(&argv, RunArgs::default(), |flag, args, i| match flag {
            "--custom-val" => {
                *i += 1;
                custom_val = args[*i].parse().expect("--custom-val");
                true
            }
            _ => false,
        });

        assert_eq!(cfg.nx, 32);
        assert_eq!(cfg.nz, 36);
        assert!((cfg.spacing - 0.0033).abs() < 1e-12);
        assert!((cfg.t_end - 0.5).abs() < 1e-12);
        assert!(cfg.severed_drag);
        assert_eq!(cfg.tag, "test_run");
        assert!((custom_val - 42.5).abs() < 1e-12);
    }
}
