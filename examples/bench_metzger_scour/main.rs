//! Metzger subsonic pipe-jet scour-hole benchmark (`bench_metzger_scour`).
//!
//! 3-D volume-fraction coupled compressible CFD (`dev_field_efvm` + `sph_cfd::volfrac`)
//! impinging on a continuum μ(I) granular SPH bed (`dev_soil_sph`), reproducing
//! Metzger's reduced-gravity subsonic pipe-jet scour experiments:
//!
//! - P. T. Metzger, R. C. Latta III, J. M. Schuler & C. D. Immer, "Craters Formed in
//!   Granular Beds by Impinging Jets of Gas," *AIP Conf. Proc.* **1145**(1):767–770
//!   (2009), doi:10.1063/1.3180041, arXiv:0905.4851.
//! - P. T. Metzger, "Reduced Gravity Experiment Data for Scour Hole Formation Including
//!   Raw Videos," Zenodo (2024), doi:10.5281/zenodo.10611667.
//! - T. Stubbs & M. Mehta, "Scaling of Plume-Surface Interaction Crater Formation to
//!   Flight Scale," NASA NTRS 20250011216 (2025), Sec. III.D.
//!
//! No erosion threshold or empirical scour-rate law is hard-coded: crater excavation
//! emerges solely from Di Felice (1994) interphase drag + `-V_p ∇p` pressure-gradient
//! forcing acting on the μ(I) continuum SPH granular bed.

use std::any::TypeId;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::PathBuf;
use std::sync::Arc;
use std::time::Instant;

use cfd_boundary::{BoundaryRegistry, SlipWall};
use cfd_eos::{Eos, EosResource, IdealGas, Prandtl, Viscosity};
use cfd_riemann::Hllc;
use cfd_solver::{
    CfdStatePlugin, IdealGasPlugin, IntegratorPlugin, RkStage, SolverConfig, SolverPlugin,
    SolverState,
};
use cfd_state::{CfdState, EddyViscosity, PrimVar};
use cfd_turbulence::{
    SstBc, SstBoundaryRegistry, SstConfig, SstPlugin, SstState, SstVariant, WallDistanceSpec,
    WallTreatment,
};
use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, FvMesh, MeshScheduleSet, StructuredMesh,
    UniformMesh, UniformMeshConfig, Vec3,
};
use grass_app::prelude::*;
use grass_multi::SubApps;
use grass_scheduler::{Res, ResMut};
use sph_cfd::volfrac::*;
use sph_core::prelude::*;

// ─── Experimental constants (Metzger 2009 / Zenodo 10611667 / Stubbs & Mehta 2025) ───

/// Pipe inner diameter D = 0.95 cm (CITED).
const D_PIPE: f64 = 0.0095;
const R_PIPE: f64 = 0.5 * D_PIPE;
/// Nozzle stand-off height above initial bed H = 7.62 cm (CITED).
const H_JET: f64 = 0.0762;
/// Ambient pressure p_amb = 101.325 kPa (CITED: 101 kPa).
const P_AMB: f64 = 101_325.0;
/// Ambient air temperature T_amb = 293.0 K (ASSUMED room temperature).
const T_AMB: f64 = 293.0;
/// Air dynamic viscosity μ = 1.81e-5 Pa·s (standard air at 293 K).
const MU_GAS: f64 = 1.81e-5;
/// Sand median grain diameter d_p = 275 µm (midpoint of CITED 250–300 µm sand).
const D_GRAIN: f64 = 2.75e-4;
/// Quartz grain density ρ_s = 2650 kg/m³ (ASSUMED: standard quartz).
const RHO_S: f64 = 2650.0;
/// Initial bulk density ρ_b = 1590 kg/m³ (ε_0 = 0.40, ASSUMED: loose-to-medium quartz sand).
const RHO_B: f64 = 1590.0;
/// Static friction coefficient μ_s = 0.65 (φ = 33.0°, ASSUMED dry quartz sand;
/// Zenodo viewing-window outer slope is ~36°).
const MU_S: f64 = 0.65;
const MU_2: f64 = 0.91;
const I0_RHEO: f64 = 0.28;
/// Weakly compressible SPH bulk modulus K = 5.0e4 Pa (c_sph ≈ 5.6 m/s >> U_grain, ASSUMED;
/// matches `jet_crater/config.toml` for stable explicit μ(I) SPH integration).
const BULK_MODULUS: f64 = 5.0e4;

/// Horizontal domain half-width [m] (full box = 10 cm × 10 cm, crater radius ~2.5–3.5 cm).
const HALF_XY: f64 = 0.05;
/// Initial granular bed depth [m] (7.2 cm >= 0.07 m; 18 SPH layers at 4 mm spacing,
/// preventing floor contact during 1-g and reduced-g Lunar/Mars excavation).
const H_BED: f64 = 0.072;
/// SPH domain ceiling height [m] (0.40 m >= 0.35 m; eliminates reduced-g airborne
/// ejecta escape at Lunar 1.67 m/s² and Mars 3.73 m/s²).
const Z_DOM_HI: f64 = 0.40;
/// Frozen viewing-window / back-wall height [m] in `--half-window` mode so airborne
/// ejecta cannot escape over the wall lip and exit the fixed y-boundaries.
const HALF_WIN_WALL_HI: f64 = 0.20;

// ─── CLI configuration ───────────────────────────────────────────────────────

#[derive(Clone, Debug)]
struct RunArgs {
    g_acc: f64,
    u_jet: f64,
    nx: usize,
    nz: usize,
    spacing: f64,
    t_end: f64,
    dt_sph: f64,
    couple_dt: f64,
    cfd_substeps: usize,
    cfd_init_substeps: usize,
    half_window: bool,
    severed_drag: bool,
    inviscid: bool,
    out_csv: Option<PathBuf>,
    video_dir: Option<PathBuf>,
    max_secs: f64,
    tag: String,
}

impl Default for RunArgs {
    fn default() -> Self {
        Self {
            g_acc: 9.81,
            u_jet: 30.0,
            nx: 24,
            nz: 34,
            spacing: 0.004,
            t_end: 1.0,
            dt_sph: 4.0e-5,
            couple_dt: 0.005,
            cfd_substeps: 20,
            cfd_init_substeps: 450,
            half_window: false,
            severed_drag: false,
            inviscid: false,
            out_csv: None,
            video_dir: None,
            max_secs: 1800.0,
            tag: "earth_1g".to_string(),
        }
    }
}

fn parse_args() -> RunArgs {
    let mut cfg = RunArgs::default();
    let args: Vec<String> = std::env::args().collect();
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--g" => {
                i += 1;
                cfg.g_acc = args[i].parse().expect("--g");
            }
            "--u-jet" => {
                i += 1;
                cfg.u_jet = args[i].parse().expect("--u-jet");
            }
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
            "--half-window" => {
                cfg.half_window = true;
            }
            "--severed-drag" => {
                cfg.severed_drag = true;
            }
            "--inviscid" => {
                cfg.inviscid = true;
            }
            "--out-csv" => {
                i += 1;
                cfg.out_csv = Some(PathBuf::from(&args[i]));
            }
            "--video-dir" => {
                i += 1;
                cfg.video_dir = Some(PathBuf::from(&args[i]));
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
                panic!("Unknown argument: {other}");
            }
        }
        i += 1;
    }
    cfg
}

// ─── SPH granular bed builder ────────────────────────────────────────────────

fn build_sph_bed_app(cfg: &RunArgs) -> App {
    let dump_dir = std::env::temp_dir()
        .join(format!("bench_metzger_scour_{}", cfg.tag))
        .to_string_lossy()
        .into_owned();
    let sp = cfg.spacing;
    let bin = 3.5 * sp;
    let floor_lo = -H_BED - 2.0 * sp;
    let z_dom_hi = Z_DOM_HI;

    let (y_dom_lo, y_dom_hi, y_bed_lo, y_bc, window_block) = if cfg.half_window {
        let win_lo = -2.0 * sp;
        let back_hi = HALF_XY + 2.0 * sp;
        let wb = format!(
            "[[sph.insert]]\nmaterial=\"sand\"\nregion_min=[-{HALF_XY},{win_lo},{floor_lo}]\n\
             region_max=[{HALF_XY},0.0,{HALF_WIN_WALL_HI}]\nspacing={sp}\nfrozen=true\n\
             [[sph.insert]]\nmaterial=\"sand\"\nregion_min=[-{HALF_XY},{HALF_XY},{floor_lo}]\n\
             region_max=[{HALF_XY},{back_hi},{HALF_WIN_WALL_HI}]\nspacing={sp}\nfrozen=true\n"
        );
        (win_lo, back_hi, 0.0, "fixed", wb)
    } else {
        (-HALF_XY, HALF_XY, -HALF_XY, "periodic", String::new())
    };

    let toml = format!(
        "[comm]\nprocessors_x=1\nprocessors_y=1\nprocessors_z=1\n\
         [domain]\nx_low=-{HALF_XY}\nx_high={HALF_XY}\ny_low={y_dom_lo}\ny_high={y_dom_hi}\n\
         z_low={floor_lo}\nz_high={z_dom_hi}\n\
         boundary_x=\"periodic\"\nboundary_y=\"{y_bc}\"\nboundary_z=\"fixed\"\n\
         [neighbor]\nnewton=false\nskin_fraction=1.2\nbin_size={bin}\n\
         [gravity]\ngx=0.0\ngy=0.0\ngz=-{g}\n\
         [sph]\n[[sph.materials]]\nname=\"sand\"\nmu_s={MU_S}\nmu_2={MU_2}\ni0={I0_RHEO}\n\
         rho_s={RHO_S}\nrho_c={RHO_B}\nbulk_modulus={BULK_MODULUS}\npoisson=0.3\nd={D_GRAIN}\nrestitution=0.7\n\
         [[sph.insert]]\nmaterial=\"sand\"\nregion_min=[-{HALF_XY},{y_bed_lo},{floor_lo}]\n\
         region_max=[{HALF_XY},{HALF_XY},-{H_BED}]\nspacing={sp}\nfrozen=true\n\
         {window_block}\
         [[sph.insert]]\nmaterial=\"sand\"\nregion_min=[-{HALF_XY},{y_bed_lo},-{H_BED}]\n\
         region_max=[{HALF_XY},{HALF_XY},0.0]\nspacing={sp}\nrest_density={RHO_B}\n\
         [output]\ndir=\"{dump_dir}\"\n\
         [[run]]\nname=\"run\"\nsteps=10000000\ndt={dt}\n",
        g = cfg.g_acc,
        dt = cfg.dt_sph,
    );

    let mut app = App::new();
    app.add_resource(grass_io::Config::from_str(&toml));
    app.add_resource(grass_io::Input {
        filename: format!("metzger_scour_{}", cfg.tag),
        output_dir: Some(dump_dir),
    });
    app.add_plugins(CorePlugins)
        .add_plugins(SphDefaultPlugins)
        .add_plugins(SphGravityPlugin);
    app
}

// ─── Crater diagnostics (depth, outer width, volume, mass conservation) ──────

struct CraterMetrics {
    depth_m: f64,
    width_m: f64,
    volume_m3: f64,
    mass_free_kg: f64,
    n_free: usize,
    n_eroded: usize,
    z_profile_x: Vec<(f64, f64)>, // centerline (x, z_bed)
}

fn measure_crater(
    parent: &App,
    spacing: f64,
    half_window: bool,
    z0_bed: f64,
) -> CraterMetrics {
    let col_w = (1.25 * spacing).max(0.004);
    let nx_b = ((2.0 * HALF_XY) / col_w).round() as usize;
    let y_lo = if half_window { 0.0 } else { -HALF_XY };
    let ny_b = ((HALF_XY - y_lo) / col_w).round() as usize;
    let dz_b = (1.5 * spacing).max(0.005);
    let nz_b = ((H_BED + 0.012) / dz_b).ceil() as usize;

    let mut counts = vec![0usize; nx_b * ny_b * nz_b];
    let mut mass_free_kg = 0.0;
    let mut n_free = 0usize;
    let mut n_eroded = 0usize;
    let cell_vol = col_w * col_w * dz_b;
    let mut v_p_sum = 0.0;

    inspect_subapp_resource(parent, "sph", |atoms: &Atom| {
        inspect_subapp_resource(parent, "sph", |reg: &AtomDataRegistry| {
            let sph = reg.expect::<SphAtom>("SphAtom");
            for i in 0..atoms.nlocal() as usize {
                if sph.is_boundary[i] > 0.5 {
                    continue;
                }
                let p = atoms.pos[i];
                let v = atoms.vel[i];
                let m = sph.particle_mass[i];
                mass_free_kg += m;
                v_p_sum += m / RHO_S;
                n_free += 1;
                let speed = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                if p[2] > z0_bed + spacing || speed > 0.05 {
                    n_eroded += 1;
                }
                let ix = ((p[0] + HALF_XY) / col_w).floor() as isize;
                let iy = ((p[1] - y_lo) / col_w).floor() as isize;
                let iz = ((p[2] + H_BED) / dz_b).floor() as isize;
                if ix >= 0
                    && (ix as usize) < nx_b
                    && iy >= 0
                    && (iy as usize) < ny_b
                    && iz >= 0
                    && (iz as usize) < nz_b
                {
                    counts[(iy as usize * nx_b + ix as usize) * nz_b + iz as usize] += 1;
                }
            }
        });
    });

    let mean_vp = if n_free > 0 {
        v_p_sum / (n_free as f64)
    } else {
        spacing.powi(3) * 0.6
    };
    let phi_thresh = 0.18;

    // For each (ix, iy) column, walk upward from floor to find contiguous dense bed top
    // with sub-cell linear interpolation at `phi_thresh` to avoid discrete dz stair-stepping.
    let mut z_bed = vec![-H_BED; nx_b * ny_b];
    for iy in 0..ny_b {
        for ix in 0..nx_b {
            let base = (iy * nx_b + ix) * nz_b;
            let mut top_z = -H_BED;
            let mut prev_phi = 0.0;
            for iz in 0..nz_b {
                let phi = (counts[base + iz] as f64) * mean_vp / cell_vol;
                if phi >= phi_thresh {
                    top_z = -H_BED + (iz as f64 + 0.5) * dz_b;
                    prev_phi = phi;
                } else if iz > 0 {
                    // Linearly interpolate the surface crossing between iz-1 (>= thresh) and iz (< thresh)
                    let denom = (prev_phi - phi).max(1e-12);
                    let frac = ((prev_phi - phi_thresh) / denom).clamp(0.0, 1.0);
                    top_z = -H_BED + ((iz as f64 - 0.5) + frac) * dz_b;
                    break;
                }
            }
            z_bed[iy * nx_b + ix] = top_z;
        }
    }

    // Centerline depth: minimum z_bed within r <= max(R_PIPE, col_w)
    let r_center = R_PIPE.max(col_w);
    let mut min_z_center = z0_bed;
    for iy in 0..ny_b {
        let cy = y_lo + (iy as f64 + 0.5) * col_w;
        for ix in 0..nx_b {
            let cx = -HALF_XY + (ix as f64 + 0.5) * col_w;
            if (cx * cx + cy * cy).sqrt() <= r_center {
                min_z_center = min_z_center.min(z_bed[iy * nx_b + ix]);
            }
        }
    }
    let depth_m = (z0_bed - min_z_center).max(0.0);

    // Crater volume and outer radius where depression > max(0.15 * depth, 0.3 * spacing)
    let dep_cut = (0.15 * depth_m).max(0.3 * spacing);
    let mut vol_raw = 0.0;
    let mut r_outer = 0.0f64;
    for iy in 0..ny_b {
        let cy = y_lo + (iy as f64 + 0.5) * col_w;
        for ix in 0..nx_b {
            let cx = -HALF_XY + (ix as f64 + 0.5) * col_w;
            let dep = z0_bed - z_bed[iy * nx_b + ix];
            if dep > dep_cut {
                vol_raw += dep * col_w * col_w;
                let r = (cx * cx + cy * cy).sqrt();
                if r > r_outer {
                    r_outer = r;
                }
            }
        }
    }
    let volume_m3 = if half_window { 2.0 * vol_raw } else { vol_raw };
    let width_m = 2.0 * r_outer;

    // Centerline x-profile (row closest to y = 0)
    let iy0 = if half_window { 0 } else { ny_b / 2 };
    let mut z_profile_x = Vec::with_capacity(nx_b);
    for ix in 0..nx_b {
        let cx = -HALF_XY + (ix as f64 + 0.5) * col_w;
        z_profile_x.push((cx, z_bed[iy0 * nx_b + ix]));
    }

    CraterMetrics {
        depth_m,
        width_m,
        volume_m3,
        mass_free_kg,
        n_free,
        n_eroded,
        z_profile_x,
    }
}

fn settle_deep_bed_hydrostatic(
    parent: &mut App,
    phase1_steps: usize,
    phase2_max_steps: usize,
    verify_steps: usize,
) {
    let cell = parent.get_mut_resource(TypeId::of::<SubApps>()).unwrap();
    let mut gd = cell.borrow_mut();
    let subs = gd.downcast_mut::<SubApps>().unwrap();
    // Phase 1: light critical damping (0.995) so the 7.2 cm bed rapidly reaches
    // full hydrostatic compression without overdamped terminal-velocity creep.
    for _ in 0..phase1_steps {
        subs.tick("sph");
        let sph_sub = subs.find("sph").expect("sph");
        let mut atom_c = sph_sub
            .resource_cell(TypeId::of::<Atom>())
            .unwrap()
            .borrow_mut();
        let atoms = atom_c.downcast_mut::<Atom>().unwrap();
        let n = atoms.nlocal() as usize;
        for i in 0..n {
            atoms.vel[i][0] *= 0.995;
            atoms.vel[i][1] *= 0.995;
            atoms.vel[i][2] *= 0.995;
        }
    }
    // Phase 2: stronger damping (0.985) until residual velocity < 0.005 m/s.
    for step in 0..phase2_max_steps {
        subs.tick("sph");
        let sph_sub = subs.find("sph").expect("sph");
        let mut atom_c = sph_sub
            .resource_cell(TypeId::of::<Atom>())
            .unwrap()
            .borrow_mut();
        let atoms = atom_c.downcast_mut::<Atom>().unwrap();
        let n = atoms.nlocal() as usize;
        let mut vmax2 = 0.0f64;
        for i in 0..n {
            atoms.vel[i][0] *= 0.985;
            atoms.vel[i][1] *= 0.985;
            atoms.vel[i][2] *= 0.985;
            let v = atoms.vel[i];
            let s2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
            if s2 > vmax2 {
                vmax2 = s2;
            }
        }
        if step >= 200 && step % 50 == 0 && vmax2 < 0.005 * 0.005 {
            break;
        }
    }
    // Undamped verification phase: no artificial damping is active once the jet starts.
    for _ in 0..verify_steps {
        subs.tick("sph");
    }
}
fn measure_initial_bed_top(parent: &App) -> f64 {
    let mut zs = Vec::new();
    inspect_subapp_resource(parent, "sph", |atoms: &Atom| {
        inspect_subapp_resource(parent, "sph", |reg: &AtomDataRegistry| {
            let sph = reg.expect::<SphAtom>("SphAtom");
            for i in 0..atoms.nlocal() as usize {
                if sph.is_boundary[i] <= 0.5 {
                    zs.push(atoms.pos[i][2]);
                }
            }
        });
    });
    if zs.is_empty() {
        return 0.0;
    }
    zs.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let idx = ((zs.len() as f64) * 0.98) as usize;
    zs[idx.min(zs.len() - 1)]
}

fn save_slice_frame(
    dir: &std::path::Path,
    frame_idx: usize,
    t: f64,
    parent: &App,
    spacing: f64,
    half_window: bool,
    profile_x: &[(f64, f64)],
) {
    // Save SPH centerline slice particles (|y| <= spacing, or y in [0, 2*spacing] for half-window)
    let p_path = dir.join(format!("sph_{frame_idx:04}.csv"));
    let mut pf = BufWriter::new(File::create(p_path).expect("create sph frame"));
    writeln!(pf, "# t={t:.6}").unwrap();
    writeln!(pf, "x,z,vx,vz,speed,pressure,is_boundary").unwrap();
    let y_max = if half_window { 2.0 * spacing } else { spacing };
    let y_min = if half_window { -2.0 * spacing } else { -spacing };
    inspect_subapp_resource(parent, "sph", |atoms: &Atom| {
        inspect_subapp_resource(parent, "sph", |reg: &AtomDataRegistry| {
            let sph = reg.expect::<SphAtom>("SphAtom");
            for i in 0..atoms.nlocal() as usize {
                let p = atoms.pos[i];
                if p[1] >= y_min && p[1] <= y_max {
                    let v = atoms.vel[i];
                    let spd = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                    writeln!(
                        pf,
                        "{:.6},{:.6},{:.5},{:.5},{:.5},{:.3},{:.0}",
                        p[0], p[2], v[0], v[2], spd, sph.pressure[i], sph.is_boundary[i]
                    )
                    .unwrap();
                }
            }
        });
    });

    // Save CFD centerline slice cells
    let c_path = dir.join(format!("cfd_{frame_idx:04}.csv"));
    let mut cf = BufWriter::new(File::create(c_path).expect("create cfd frame"));
    writeln!(cf, "# t={t:.6}").unwrap();
    writeln!(cf, "x,z,u,w,p,eps").unwrap();
    inspect_subapp_resource(parent, "cfd", |mesh: &UniformMesh| {
        inspect_subapp_resource(parent, "cfd", |reg: &FieldRegistry| {
            inspect_subapp_resource(parent, "cfd", |eos_res: &EosResource| {
                let state = reg.expect::<CfdState>("CfdState");
                let por = reg.expect::<PorosityField>("PorosityField");
                let eos = eos_res.0.as_ref();
                let [nx, ny, nz] = mesh.dims();
                let ng = mesh.n_ghost();
                let iy_slice = if half_window { ng } else { ng + ny / 2 };
                for iz in 0..nz {
                    for ix in 0..nx {
                        let c = mesh.idx_raw(ix + ng, iy_slice, iz + ng);
                        let ctr = mesh.cell_centroid(c);
                        let eps = por.eps[c].clamp(1e-6, 1.0);
                        let prim = eos.cons_to_prim(&(state.u[c] * (1.0 / eps)));
                        writeln!(
                            cf,
                            "{:.6},{:.6},{:.5},{:.5},{:.3},{:.5}",
                            ctr[0], ctr[2], prim.u, prim.w, prim.p, eps
                        )
                        .unwrap();
                    }
                }
            });
        });
    });

    // Save extracted crater surface profile
    let pr_path = dir.join(format!("prof_{frame_idx:04}.csv"));
    let mut prf = BufWriter::new(File::create(pr_path).expect("create prof frame"));
    writeln!(prf, "x,z_bed").unwrap();
    for &(x, z) in profile_x {
        writeln!(prf, "{x:.6},{z:.6}").unwrap();
    }
}

fn max_sph_speed_and_nan(parent: &App) -> (f64, usize) {
    let mut vmax = 0.0f64;
    let mut n_nan = 0usize;
    inspect_subapp_resource(parent, "sph", |atoms: &Atom| {
        inspect_subapp_resource(parent, "sph", |reg: &AtomDataRegistry| {
            let sph = reg.expect::<SphAtom>("SphAtom");
            for i in 0..atoms.nlocal() as usize {
                if sph.is_boundary[i] > 0.5 {
                    continue;
                }
                let p = atoms.pos[i];
                let v = atoms.vel[i];
                if !(p[0].is_finite()
                    && p[1].is_finite()
                    && p[2].is_finite()
                    && v[0].is_finite()
                    && v[1].is_finite()
                    && v[2].is_finite())
                {
                    n_nan += 1;
                    continue;
                }
                let spd = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                if spd > vmax {
                    vmax = spd;
                }
            }
        });
    });
    (vmax, n_nan)
}

fn max_cfd_speed_and_nan(parent: &App) -> (f64, usize) {
    let mut umax = 0.0f64;
    let mut n_nan = 0usize;
    inspect_subapp_resource(parent, "cfd", |mesh: &UniformMesh| {
        inspect_subapp_resource(parent, "cfd", |reg: &FieldRegistry| {
            inspect_subapp_resource(parent, "cfd", |eos_res: &EosResource| {
                let state = reg.expect::<CfdState>("CfdState");
                let por = reg.expect::<PorosityField>("PorosityField");
                let eos = eos_res.0.as_ref();
                for c in 0..mesh.n_cells_total() {
                    if !mesh.is_local_cell(c) {
                        continue;
                    }
                    let eps = por.eps[c].clamp(1e-6, 1.0);
                    let prim = eos.cons_to_prim(&(state.u[c] * (1.0 / eps)));
                    let spd = (prim.u * prim.u + prim.v * prim.v + prim.w * prim.w).sqrt();
                    if !spd.is_finite() || !prim.p.is_finite() {
                        n_nan += 1;
                    } else if spd > umax {
                        umax = spd;
                    }
                }
            });
        });
    });
    (umax, n_nan)
}

/// Allocation-free `MeshScheduleSet::PreFlux` system that clamps `SolverState::dt`
/// by the explicit viscous + turbulent diffusive CFL stability bound when
/// `QuasiSteadyAdvancePlugin`'s `precond_cfl_system` (inviscid Weiss–Smith CFL)
/// is active alongside `SolverConfig { viscous: true }` and `SstPlugin`.
fn turbulent_diffusive_cfl_clamp_system(
    mesh: Res<UniformMesh>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    visc: Res<Viscosity>,
    config: Res<SolverConfig>,
    mut solver: ResMut<SolverState>,
) {
    if !config.viscous || solver.rk_stage != RkStage::First {
        return;
    }
    let state = reg.expect::<CfdState>("CfdState");
    let eddy = reg.get::<EddyViscosity>();
    let [nx, ny, nz] = mesh.dims();
    let ng = mesh.n_ghost();
    let hx = mesh.spacing(0, 0);
    let hy = mesh.spacing(1, 0);
    let hz = mesh.spacing(2, 0);
    let inv_h2 = 1.0 / (hx * hx) + 1.0 / (hy * hy) + 1.0 / (hz * hz);
    let eos_ref = eos.0.as_ref();
    let mut lam_diff_max = 0.0f64;
    for iz in 0..nz {
        for iy in 0..ny {
            for ix in 0..nx {
                let c = mesh.idx_raw(ix + ng, iy + ng, iz + ng);
                let u = &state.u[c];
                if u.rho <= 0.0 || !u.rho.is_finite() {
                    continue;
                }
                let t = eos_ref.cons_to_prim(u).t;
                let mu_lam = visc.mu(t);
                let mu_t = eddy.as_deref().map_or(0.0, |e| e.mu_t[c]);
                let gamma = eos_ref.gamma_state(u);
                // Conservative diffusivity seen by viscous_system on U_eps = eps * U_intr:
                // nu_eff = (mu_lam + mu_t) / u.rho; thermal factor = gamma / min(Pr, Pr_t).
                let nu_eff = (mu_lam + mu_t) / u.rho.max(1e-30);
                let diff_factor = (gamma / 0.72_f64).max(4.0 / 3.0);
                let lam = 2.0 * nu_eff * diff_factor * inv_h2;
                if lam.is_finite() && lam > lam_diff_max {
                    lam_diff_max = lam;
                }
            }
        }
    }
    if lam_diff_max > 0.0 {
        let dt_diff = config.cfl / lam_diff_max;
        if dt_diff < solver.dt {
            solver.dt = dt_diff;
        }
    }
}

/// Measure peak eddy-viscosity ratio `max(mu_t) / MU_GAS` and centerline downward
/// jet speed `|w_c|` at `z ≈ 0.01 m` (just above the initial bed, `H/D ≈ 7`).
fn turbulence_and_jet_metrics(parent: &App, half_window: bool) -> (f64, f64) {
    let mut max_mut_ratio = 0.0f64;
    let mut w_center_bed = 0.0f64;
    inspect_subapp_resource(parent, "cfd", |mesh: &UniformMesh| {
        inspect_subapp_resource(parent, "cfd", |reg: &FieldRegistry| {
            let state = reg.expect::<CfdState>("CfdState");
            let por = reg.expect::<PorosityField>("PorosityField");
            let eddy = reg.get::<EddyViscosity>();
            let [nx, ny, nz] = mesh.dims();
            let ng = mesh.n_ghost();
            if let Some(ev) = eddy.as_deref() {
                for iz in 0..nz {
                    for iy in 0..ny {
                        for ix in 0..nx {
                            let c = mesh.idx_raw(ix + ng, iy + ng, iz + ng);
                            let ratio = ev.mu_t[c] / MU_GAS;
                            if ratio.is_finite() && ratio > max_mut_ratio {
                                max_mut_ratio = ratio;
                            }
                        }
                    }
                }
            }
            // Sample centerline jet downward velocity near z = 0.01 m (H/D ~ 7 above z = 0)
            let ix_c = nx / 2;
            let iy_c = if half_window { 0 } else { ny / 2 };
            let mut best_dz = f64::INFINITY;
            for iz in 0..nz {
                let c = mesh.idx_raw(ix_c + ng, iy_c + ng, iz + ng);
                let z = mesh.cell_centroid(c)[2];
                let dz = (z - 0.01).abs();
                if dz < best_dz && por.eps[c] > 0.9 {
                    best_dz = dz;
                    w_center_bed = (-state.u[c].velocity()[2]).max(0.0);
                }
            }
        });
    });
    (max_mut_ratio, w_center_bed)
}

// ─── Main driver ─────────────────────────────────────────────────────────────

fn main() {
    let cfg = parse_args();
    let t_wall0 = Instant::now();
    let rho_amb = P_AMB / (R_GAS * T_AMB);

    let ny = if cfg.half_window {
        (cfg.nx / 2).max(4)
    } else {
        cfg.nx
    };
    let y_lo = if cfg.half_window { 0.0 } else { -HALF_XY };

    let cfg_mesh = UniformMeshConfig {
        nx: cfg.nx,
        ny,
        nz: cfg.nz,
        ng: 2,
        bounds_lo: [-HALF_XY, y_lo, -H_BED],
        bounds_hi: [HALF_XY, HALF_XY, H_JET],
        ..Default::default()
    };
    let pcfg = PorosityConfig {
        kernel: DepositionKernel::Trilinear,
        wrap: BoundaryWrap {
            periodic: [false, false, false],
        },
        eps_min: 0.25,
    };

    let mut bcs = BoundaryRegistry::default();
    let outlet = BackPressureOutlet {
        p_out: P_AMB,
        r_gas: R_GAS,
    };
    bcs.set(BoundarySide::XLo, outlet);
    bcs.set(BoundarySide::XHi, outlet);
    if cfg.half_window {
        bcs.set(BoundarySide::YLo, SlipWall);
    } else {
        bcs.set(BoundarySide::YLo, outlet);
    }
    bcs.set(BoundarySide::YHi, outlet);
    bcs.set(BoundarySide::ZLo, SlipWall);
    bcs.set(BoundarySide::ZHi, outlet);

    let init_gas = move |_x: Vec3| {
        let eos = IdealGas::air();
        eos.prim_to_cons(&PrimVar::new(rho_amb, 0.0, 0.0, 0.0, P_AMB, T_AMB))
    };

    let drag_law = if cfg.severed_drag {
        GranularDragLaw::Zero
    } else {
        GranularDragLaw::DiFelice { diameter: D_GRAIN }
    };

    let dx = (2.0 * HALF_XY) / (cfg.nx as f64);
    let dy = (HALF_XY - y_lo) / (ny as f64);
    let nozzle_bc = {
        let m = UniformMesh::from_config(&cfg_mesh);
        PipeJetNozzleBc::new(
            &m,
            dx,
            dy,
            PipeJetNozzleConfig::subsonic(cfg.u_jet, R_PIPE, T_AMB, P_AMB, cfg.half_window),
        )
    };
    let mut cfd = App::new();
    cfd.add_plugins(FieldDefaultPlugins { mesh: cfg_mesh })
        .add_plugins(CfdStatePlugin::new(init_gas))
        .add_plugins(IdealGasPlugin)
        .add_plugins(PorosityPlugin::pure_gas())
        .add_plugins(VolumeAveragedBoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(VolumeAveragedMusclPlugin::<UniformMesh>::new(
            Hllc,
            IntrinsicLimiter::Minmod,
        ))
        .add_plugins(GranularDragPlugin::uniform(
            GranularDragConfig {
                viscosity: MU_GAS,
                include_pressure_grad: true,
                include_drag_work: true,
                stage_weights: StageWeightScheme::TvdRk3,
                integration: DragIntegration::PointImplicit,
                corrupt_eps_power: false,
            },
            drag_law,
        ))
        .add_plugins(QuasiSteadyAdvancePlugin::<UniformMesh>::new())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.45,
            fixed_dt: None,
            viscous: !cfg.inviscid,
        }));

    cfd.add_resource(Viscosity::Constant(MU_GAS));
    cfd.add_resource(Prandtl::AIR);

    if !cfg.inviscid {
        // Turbulent pipe-jet exit conditions at Re_D = rho * U_jet * D / mu (~1.9e4):
        //   I_jet = 5% (standard fully developed pipe flow: 0.16 * Re_D^(-1/8) ≈ 0.047)
        //   k_jet = 1.5 * (I_jet * U_jet)^2
        //   l_t   = 0.07 * D_PIPE (turbulent pipe integral length scale)
        //   omega_jet = sqrt(k_jet) / (C_mu^0.25 * l_t)
        let i_jet = 0.05;
        let k_jet = 1.5 * (i_jet * cfg.u_jet).powi(2);
        let l_t = 0.07 * D_PIPE;
        let c_mu_025 = 0.09_f64.powf(0.25);
        let omega_jet = k_jet.sqrt() / (c_mu_025 * l_t);
        let k_amb = 1.0e-4;
        let omega_amb = 10.0;
        let r_nozzle_turb = R_PIPE + 0.5 * dx.max(dy);

        let sst_bcs = SstBoundaryRegistry::default()
            .with(BoundarySide::XLo, SstBc::Outflow)
            .with(BoundarySide::XHi, SstBc::Outflow)
            .with(
                BoundarySide::YLo,
                if cfg.half_window {
                    SstBc::Symmetry
                } else {
                    SstBc::Outflow
                },
            )
            .with(BoundarySide::YHi, SstBc::Outflow)
            .with(BoundarySide::ZLo, SstBc::Symmetry)
            .with(
                BoundarySide::ZHi,
                SstBc::FreestreamFn(Arc::new(move |pos: Vec3| {
                    let r = pos[0].hypot(pos[1]);
                    if r <= r_nozzle_turb {
                        (k_jet, omega_jet)
                    } else {
                        (k_amb, omega_amb)
                    }
                })),
            );
        let sst_cfg = SstConfig {
            variant: SstVariant::SstVm,
            wall_treatment: WallTreatment::IntegrateToWall,
            // Ambient turbulence floors matching (k_amb, omega_amb) so omega cannot
            // collapse to 1e-10 inside the zero-velocity porous bed and spike mu_t/mu.
            k_min: 1.0e-6,
            omega_min: omega_amb,
            ..SstConfig::default()
        };
        cfd.add_plugins(
            SstPlugin::<UniformMesh>::new(sst_cfg, k_amb, omega_amb, sst_bcs)
                // Free turbulent round jet impinging on a porous granular bed (no no-slip CFD walls):
                // d = inf puts SST in its outer k-epsilon free-shear mode (F1 = F2 = 0).
                .with_wall_distance(WallDistanceSpec::None),
        );
        cfd.add_update_system(turbulent_diffusive_cfl_clamp_system, MeshScheduleSet::PreFlux);
    }

    cfd.add_resource(nozzle_bc);
    cfd.add_update_system(pipe_jet_nozzle_bc_system, MeshScheduleSet::Boundary);

    let sph = build_sph_bed_app(&cfg);
    // cfd_substeps = 0 in parent schedule because we drive CFD via quasi-steady
    // refresh every `couple_dt`, while parent Export/Import/TickSph handles SPH.
    let sph_per_couple = ((cfg.couple_dt / cfg.dt_sph).round() as usize).max(1);
    let mut parent = couple_sph_cfd_volfrac(sph, cfd, RHO_S, pcfg, 0, 0);

    // 1. Settle granular SPH bed under gravity to true hydrostatic equilibrium
    //    (two-phase critically-damped equilibration for H_BED = 7.2 cm followed by undamped verification ticks).
    settle_deep_bed_hydrostatic(&mut parent, 1200, 1200, 150);
    let z0_bed = measure_initial_bed_top(&parent);
    let m0 = measure_crater(&parent, cfg.spacing, cfg.half_window, z0_bed);
    let m_init = m0.mass_free_kg;

    // 2. Pre-deposit initial settled bed porosity and scale U_ε = ε U_intr.
    {
        let pts = inspect_subapp_resource(&parent, "sph", |atoms: &Atom| {
            inspect_subapp_resource(&parent, "sph", |reg: &AtomDataRegistry| {
                let sph = reg.expect::<SphAtom>("SphAtom");
                let inv_rho_s = 1.0 / RHO_S;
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
            })
        });
        let subs = parent.get_resource_ref::<SubApps>().expect("SubApps");
        let cfd_sub = subs.find("cfd").expect("cfd");
        let mesh_c = cfd_sub.resource_cell(TypeId::of::<UniformMesh>()).unwrap().borrow();
        let reg_c = cfd_sub.resource_cell(TypeId::of::<FieldRegistry>()).unwrap().borrow();
        let mesh = mesh_c.downcast_ref::<UniformMesh>().unwrap();
        let reg = reg_c.downcast_ref::<FieldRegistry>().unwrap();
        let mut por = reg.expect_mut::<PorosityField>("PorosityField");
        let _ = deposit_solid_fraction(mesh, &pts, &mut por, pcfg);
        let mut state = reg.expect_mut::<CfdState>("CfdState");
        for c in 0..mesh.n_cells_total() {
            state.u[c] = state.u[c] * por.eps[c];
        }
        if let Some(mut sst) = reg.get_mut::<SstState>() {
            for c in 0..mesh.n_cells_total() {
                sst.q[c] = sst.q[c] * por.eps[c];
            }
        };
    }

    // Prepare CSV and optional video directory
    let mut csv_writer = cfg.out_csv.as_ref().map(|p| {
        if let Some(par) = p.parent() {
            let _ = fs::create_dir_all(par);
        }
        let mut w = BufWriter::new(File::create(p).expect("create csv"));
        writeln!(
            w,
            "t_s,depth_m,width_m,volume_m3,mass_free_kg,rel_mass_err,n_eroded,u_max_gas,wall_s"
        )
        .unwrap();
        w
    });
    if let Some(vdir) = cfg.video_dir.as_ref() {
        fs::create_dir_all(vdir).expect("create video dir");
    }

    // Quasi-steady Weiss–Smith preconditioned CFD config
    let qs_init_cfg = QuasiSteadyConfig {
        mode: PorousFlowAdvanceMode::QuasiSteady,
        preconditioning: LowMachPrecond::WeissSmith(WeissSmithPrecondConfig {
            min_mach: 0.12,
            min_velocity: 2.0,
            cfl_pseudo: Some(0.35),
            local_time_stepping: false,
            max_local_dt_ratio: 1.0,
            anderson_depth: 0,
            anderson_interval: 10,
            anderson_reg: 1e-10,
        }),
        max_substeps: cfg.cfd_init_substeps,
        min_substeps: 20,
        check_interval: 10,
        consecutive_checks: 2,
        rel_residual_tol: 1e-3,
        abs_residual_tol: 1e-5,
        state_change_tol: 1e-5,
        sync_physical_clock: true,
        zero_porosity_rate: true,
    };
    let qs_step_cfg = QuasiSteadyConfig {
        max_substeps: cfg.cfd_substeps,
        min_substeps: 8,
        ..qs_init_cfg
    };

    let n_couples = (cfg.t_end / cfg.couple_dt).ceil() as usize;
    let video_every = (n_couples / 80).max(1);
    let mut frame_idx = 0usize;

    let host = std::env::var("MAC_RUN_HOST")
        .or_else(|_| std::env::var("HOSTNAME"))
        .unwrap_or_else(|_| "unknown".to_string());
    println!(
        "bench_metzger_scour host={} tag={} g={:.2} u_jet={:.1} grid={}x{}x{} sp={:.4} h_bed={:.3} z_dom_hi={:.2} viscous_sst={} half_win={} severed={} n_free={} z0={:.5} couples={} sph/couple={}",
        host, cfg.tag, cfg.g_acc, cfg.u_jet, cfg.nx, ny, cfg.nz, cfg.spacing,
        H_BED, Z_DOM_HI, !cfg.inviscid, cfg.half_window, cfg.severed_drag, m0.n_free, z0_bed, n_couples, sph_per_couple
    );

    let mut t_sim = 0.0;
    for k in 0..=n_couples {
        if t_wall0.elapsed().as_secs_f64() > cfg.max_secs {
            println!("WALL_CAP reached at t={t_sim:.4}s (cap={:.1}s)", cfg.max_secs);
            break;
        }

        // Export SPH -> CFD
        parent.run(); // runs Export (TickCfd=0, Import, TickSph=0)

        // Preserve intrinsic gas state U_intr = U_eps / eps across the quasi-steady
        // porosity update so moving grains do not inject artificial Δp = -(Δε/ε) p_amb
        // pressure shocks into the low-permeability bed between steady refreshes.
        if k > 0 {
            let subs = parent.get_resource_ref::<SubApps>().expect("SubApps");
            let cfd_sub = subs.find("cfd").expect("cfd");
            let mesh_c = cfd_sub
                .resource_cell(TypeId::of::<UniformMesh>())
                .unwrap()
                .borrow();
            let reg_c = cfd_sub
                .resource_cell(TypeId::of::<FieldRegistry>())
                .unwrap()
                .borrow();
            let pts_c = cfd_sub
                .resource_cell(TypeId::of::<PeriPointSet>())
                .unwrap()
                .borrow();
            let mesh = mesh_c.downcast_ref::<UniformMesh>().unwrap();
            let reg = reg_c.downcast_ref::<FieldRegistry>().unwrap();
            let pts = pts_c.downcast_ref::<PeriPointSet>().unwrap();
            let mut por = reg.expect_mut::<PorosityField>("PorosityField");
            let eps_old = por.eps.clone();
            let _ = deposit_solid_fraction(mesh, &pts.points, &mut por, pcfg);
            let mut state = reg.expect_mut::<CfdState>("CfdState");
            for c in 0..mesh.n_cells_total() {
                let eo = eps_old[c].clamp(pcfg.eps_min, 1.0);
                let en = por.eps[c].clamp(pcfg.eps_min, 1.0);
                state.u[c] = state.u[c] * (en / eo);
            }
            if let Some(mut sst) = reg.get_mut::<SstState>() {
                for c in 0..mesh.n_cells_total() {
                    let eo = eps_old[c].clamp(pcfg.eps_min, 1.0);
                    let en = por.eps[c].clamp(pcfg.eps_min, 1.0);
                    sst.q[c] = sst.q[c] * (en / eo);
                }
            };
        }

        // Advance CFD to quasi-steady equilibrium for current crater geometry
        let qcfg = if k == 0 { &qs_init_cfg } else { &qs_step_cfg };
        let report = {
            let cell = parent.get_mut_resource(TypeId::of::<SubApps>()).unwrap();
            let mut gd = cell.borrow_mut();
            let subs = gd.downcast_mut::<SubApps>().unwrap();
            advance_subapp_quasi_steady(subs, "cfd", cfg.couple_dt, qcfg)
        };

        // Import CFD forces -> SPH
        parent.run();

        // Measure & record
        let m = measure_crater(&parent, cfg.spacing, cfg.half_window, z0_bed);
        let rel_mass_err = (m.mass_free_kg - m_init).abs() / m_init.max(1e-30);
        let (umax, cfd_nan) = max_cfd_speed_and_nan(&parent);
        let (vmax_sph, sph_nan) = max_sph_speed_and_nan(&parent);
        let wall_s = t_wall0.elapsed().as_secs_f64();

        if cfd_nan > 0 || sph_nan > 0 {
            eprintln!(
                "ERROR: non-finite state at k={k} t={t_sim:.5}s cfd_nan={cfd_nan} sph_nan={sph_nan} umax={umax:.2} vmax_sph={vmax_sph:.3}"
            );
            std::process::exit(2);
        }

        if let Some(w) = csv_writer.as_mut() {
            writeln!(
                w,
                "{t_sim:.6},{:.6},{:.6},{:.9},{:.8},{:.3e},{},{:.4},{:.2}",
                m.depth_m, m.width_m, m.volume_m3, m.mass_free_kg, rel_mass_err,
                m.n_eroded, umax, wall_s
            )
            .unwrap();
            let _ = w.flush();
        }
        if let Some(vdir) = cfg.video_dir.as_ref() {
            if k % video_every == 0 || k == n_couples {
                save_slice_frame(
                    vdir,
                    frame_idx,
                    t_sim,
                    &parent,
                    cfg.spacing,
                    cfg.half_window,
                    &m.z_profile_x,
                );
                frame_idx += 1;
            }
        }
        if k <= 5 || k % 25 == 0 || k == n_couples {
            let (mut_ratio, w_bed) = turbulence_and_jet_metrics(&parent, cfg.half_window);
            println!(
                "  k={k:4}/{n_couples} t={t_sim:6.3}s d={:5.2}cm W={:5.2}cm V={:6.2}cm3 eroded={:4}/{} umax={:5.1}m/s wc_bed={:4.1}m/s mut/mu={:6.1} vsph={:5.2}m/s qs_steps={} mass_err={:.2e} wall={:.1}s",
                m.depth_m * 100.0,
                m.width_m * 100.0,
                m.volume_m3 * 1e6,
                m.n_eroded,
                m.n_free,
                umax,
                w_bed,
                mut_ratio,
                vmax_sph,
                report.substeps,
                rel_mass_err,
                wall_s
            );
        }

        if k == n_couples {
            break;
        }

        // Advance granular SPH sub-App for `sph_per_couple` steps under imported fluid forces
        {
            let cell = parent.get_mut_resource(TypeId::of::<SubApps>()).unwrap();
            let mut gd = cell.borrow_mut();
            let subs = gd.downcast_mut::<SubApps>().unwrap();
            for _ in 0..sph_per_couple {
                subs.tick("sph");
            }
        }
        t_sim += cfg.couple_dt;
    }

    let m_end = measure_crater(&parent, cfg.spacing, cfg.half_window, z0_bed);
    let rel_mass_err = (m_end.mass_free_kg - m_init).abs() / m_init.max(1e-30);
    println!(
        "DONE tag={} t_end={:.3}s d_final={:.3}cm W_final={:.3}cm V_final={:.3}cm3 mass_err={:.3e} wall={:.1}s",
        cfg.tag,
        t_sim,
        m_end.depth_m * 100.0,
        m_end.width_m * 100.0,
        m_end.volume_m3 * 1e6,
        rel_mass_err,
        t_wall0.elapsed().as_secs_f64()
    );
}
