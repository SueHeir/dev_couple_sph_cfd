//! Reusable volume-fraction coupling setup helpers (`sph_cfd::volfrac::setup`):
//!
//! - [`predeposit_initial_porosity`]: deposits the settled SPH bed porosity
//!   into the CFD sub-App and scales conservative gas (and optional SST) state
//!   `U_ε = ε U_intr`.
//! - [`refresh_porosity_preserve_intrinsic`]: updates `PorosityField` from the
//!   exported `PeriPointSet` while preserving intrinsic gas (and optional SST)
//!   state `U_intr = U_ε / ε`, respecting any registered IBM `SolidMask`.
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
use grass_multi::SubApps;
use sph_core::prelude::*;

use super::{
    deposit_solid_fraction, PeriPoint, PeriPointSet, PorosityConfig, PorosityField,
    SubgridShieldsSinkField,
};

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
    let _ = deposit_solid_fraction(mesh, &pts, &mut por, pcfg);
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
pub fn refresh_porosity_preserve_intrinsic(parent: &App, pcfg: PorosityConfig) {
    refresh_porosity_preserve_intrinsic_in(parent, "cfd", pcfg);
}

/// Sub-App-name-parameterized variant of [`refresh_porosity_preserve_intrinsic`].
pub fn refresh_porosity_preserve_intrinsic_in(
    parent: &App,
    cfd_name: &str,
    pcfg: PorosityConfig,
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
    let eps_old = por.eps.clone();
    let _ = deposit_solid_fraction(mesh, &pts.points, &mut por, pcfg);
    let mut state = reg.expect_mut::<CfdState>("CfdState");
    let mask_opt = reg.get::<SolidMask>();
    let n = mesh.n_cells_total();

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
    };
}

/// Re-deposit `PorosityField` from the CFD sub-App's exported [`PeriPointSet`]
/// weighting each parcel's intact bed volume by `(1 - ξ_i).clamp(0, 1)` from
/// [`SubgridShieldsSinkField::progress`] (if registered), while preserving
/// intrinsic gas state `U_intr = U_ε / ε` and leaving `PeriPointSet::points`
/// (true parcel solid volume for drag/reaction) untouched.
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
    let eps_old = por.eps.clone();

    if let Some(sink_cell) = cfd_sub.resource_cell(TypeId::of::<SubgridShieldsSinkField>()) {
        let sink_b = sink_cell.borrow();
        let sink = sink_b
            .downcast_ref::<SubgridShieldsSinkField>()
            .expect("SubgridShieldsSinkField downcast failed");
        let scaled_pts: Vec<PeriPoint> = pts
            .points
            .iter()
            .enumerate()
            .map(|(k, p)| {
                let xi = sink.progress.get(k).copied().unwrap_or(0.0);
                let intact = (1.0 - xi).clamp(0.0, 1.0);
                PeriPoint {
                    volume: p.volume * intact,
                    ..*p
                }
            })
            .collect();
        let _ = deposit_solid_fraction(mesh, &scaled_pts, &mut por, pcfg);
    } else {
        let _ = deposit_solid_fraction(mesh, &pts.points, &mut por, pcfg);
    }

    let mut state = reg.expect_mut::<CfdState>("CfdState");
    let mask_opt = reg.get::<SolidMask>();
    let n = mesh.n_cells_total();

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
    };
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
/// `SphGravityPlugin` from a declarative [`SphBedConfig`].
pub fn build_sph_bed_app(cfg: &SphBedConfig) -> App {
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
        "[comm]\nprocessors_x=1\nprocessors_y=1\nprocessors_z=1\n\
         [domain]\nx_low={x0}\nx_high={x1}\ny_low={y0}\ny_high={y1}\nz_low={z0}\nz_high={z1}\n\
         boundary_x=\"{bx}\"\nboundary_y=\"{by}\"\nboundary_z=\"{bz}\"\n\
         [neighbor]\nnewton=false\nskin_fraction=1.2\nbin_size={bin}\n\
         [gravity]\ngx=0.0\ngy=0.0\ngz={gz}\n\
         [sph]\n[[sph.materials]]\nname=\"{mat}\"\nmu_s={mu_s}\nmu_2={mu_2}\ni0={i0}\n\
         rho_s={rho_s}\nrho_c={rho_c}\nbulk_modulus={bm}\npoisson={nu}\nd={d}\nrestitution={rest}\n\
         {insert_blocks}\
         [output]\ndir=\"{dump_dir}\"\n\
         [[run]]\nname=\"run\"\nsteps={steps}\ndt={dt}\n",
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
