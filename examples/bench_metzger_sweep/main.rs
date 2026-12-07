//! Metzger et al. (2009, 2010) subsonic pipe-jet cratering parameter sweep
//! (`bench_metzger_sweep`).
//!
//! 3-D volume-fraction coupled compressible CFD (`dev_field_efvm` + `sph_cfd::volfrac`)
//! impinging on a continuum μ(I) granular SPH bed (`dev_soil_sph`, never discrete DEM)
//! of 100–180 µm quartz sand, sweeping:
//!   - Gas species: He, N₂, Ar, CO₂ (molecular weight, R, γ, dynamic viscosity μ)
//!   - Nozzle stand-off height: H ∈ [6.35, 12.70] cm
//!   - Nozzle inner diameter: D ∈ [0.4572, 1.02108] cm
//!   - Jet exit velocity: U ∈ [37, 50] m/s (including Ar 37 m/s, H=7.62 cm, D=1.02108 cm)
//!
//! Primary references:
//! - P. T. Metzger, C. D. Immer, C. M. Donahue, B. M. Vu, R. C. Latta III &
//!   M. Deyo-Svendsen, "Jet-induced cratering of a granular surface with application
//!   to lunar spaceports," *J. Aerosp. Eng.* **22**(1):24–32 (2009),
//!   doi:10.1061/(ASCE)0893-1321(2009)22:1(24), arXiv:0906.0196.
//! - P. T. Metzger, J. E. Lane, C. D. Immer, J. N. Gamsky, W. Hauslein, X. Li,
//!   R. C. Latta III & C. M. Donahue, "Scaling of Erosion Rate in Subsonic Jet
//!   Experiments and Apollo Lunar Module Landings," *Earth and Space 2010* (ASCE),
//!   arXiv:2104.10038.
//!
//! No erosion threshold or empirical scour-rate law is hard-coded: crater excavation
//! emerges solely from Di Felice (1994) interphase drag + `-V_p ∇p` pressure-gradient
//! forcing acting on the μ(I) continuum SPH granular bed.

use std::any::TypeId;
use std::f64::consts::PI;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::PathBuf;
use std::sync::Arc;
use std::time::Instant;

use cfd_boundary::{BoundaryRegistry, SlipWall};
use cfd_eos::{Eos, EosResource, IdealGas};
use cfd_riemann::Hllc;
use cfd_solver::{CfdStatePlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin};
use cfd_state::{CfdState, PrimVar};
use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, FvMesh, MeshScheduleSet, StructuredMesh,
    UniformMesh, UniformMeshConfig, Vec3,
};
use grass_app::prelude::*;
use grass_multi::SubApps;
use grass_scheduler::Res;
use sph_cfd::volfrac::*;
use sph_core::prelude::*;

// ─── Experimental constants (Metzger et al. 2009 JAE / 2010) ──────────────────

/// Ambient pressure p_amb = 101.325 kPa (terrestrial 1 atm lab tests).
const P_AMB: f64 = 101_325.0;
/// Ambient gas temperature T_amb = 293.15 K (ASSUMED room temperature).
const T_AMB: f64 = 293.15;
/// Terrestrial gravity g = 9.81 m/s².
const G_ACC: f64 = 9.81;
/// Sieved Jetty Park quartz sand grain diameter d_p = 140 µm (midpoint of CITED 100–180 µm).
const D_GRAIN: f64 = 1.40e-4;
/// Quartz grain solid density ρ_s = 2650 kg/m³ (ASSUMED: standard quartz).
const RHO_S: f64 = 2650.0;
/// Initial bed bulk density ρ_b = 1590 kg/m³ (ε_0 = 0.40, ASSUMED loose-to-medium quartz sand).
const RHO_B: f64 = 1590.0;
/// Static friction coefficient μ_s = 0.65 (angle of repose φ = atan(0.65) = 33.0°, ASSUMED dry quartz).
const MU_S: f64 = 0.65;
const MU_2: f64 = 0.91;
const I0_RHEO: f64 = 0.28;
/// Weakly compressible SPH bulk modulus K = 5.0e4 Pa (c_sph ≈ 5.61 m/s, matching bench_metzger_scour).
const BULK_MODULUS: f64 = 5.0e4;

/// Horizontal domain half-width [m] (11 cm × 11 cm box).
const HALF_XY: f64 = 0.055;
/// Initial granular bed depth [m] (9.0 cm = 20 SPH layers at 4.5 mm; verified floor clearance > 2 layers across all sweeps).
const H_BED: f64 = 0.090;

// ─── Gas species properties at T = 293.15 K, p = 101.325 kPa (NIST WebBook) ───

#[derive(Clone, Copy, Debug)]
struct GasSpec {
    name: &'static str,
    gamma: f64,
    r_gas: f64,     // J/(kg·K)
    viscosity: f64, // Pa·s at 293 K
}

impl GasSpec {
    fn from_name(s: &str) -> Self {
        match s.to_ascii_lowercase().as_str() {
            "he" | "helium" => Self {
                name: "He",
                gamma: 1.6667,
                r_gas: 2077.1,
                viscosity: 1.96e-5,
            },
            "ne" | "neon" => Self {
                name: "Ne",
                gamma: 1.6667,
                r_gas: 411.95,
                viscosity: 3.13e-5,
            },
            "n2" | "nitrogen" => Self {
                name: "N2",
                gamma: 1.400,
                r_gas: 296.80,
                viscosity: 1.76e-5,
            },
            "ar" | "argon" => Self {
                name: "Ar",
                gamma: 1.6667,
                r_gas: 208.13,
                viscosity: 2.23e-5,
            },
            "co2" => Self {
                name: "CO2",
                gamma: 1.289,
                r_gas: 188.92,
                viscosity: 1.47e-5,
            },
            other => panic!("Unsupported gas '{other}' (expected He, Ne, N2, Ar, CO2)"),
        }
    }

    fn rho_amb(&self) -> f64 {
        P_AMB / (self.r_gas * T_AMB)
    }

    fn sound_speed_amb(&self) -> f64 {
        (self.gamma * self.r_gas * T_AMB).sqrt()
    }
}

// ─── CLI configuration ───────────────────────────────────────────────────────

#[derive(Clone, Debug)]
struct RunArgs {
    gas: GasSpec,
    h_jet: f64,    // nozzle height above initial bed [m]
    d_jet: f64,    // nozzle inner diameter [m]
    u_jet: f64,    // jet exit velocity [m/s]
    nx: usize,     // horizontal CFD cells
    nz: usize,     // vertical CFD cells (0 = auto-scale with H so dz ~ 4.5 mm)
    spacing: f64,  // SPH particle spacing [m]
    t_end: f64,    // physical duration [s]
    dt_sph: f64,   // SPH timestep [s]
    couple_dt: f64,
    cfd_substeps: usize,
    cfd_init_substeps: usize,
    severed_drag: bool,
    out_csv: Option<PathBuf>,
    out_profile: Option<PathBuf>,
    max_secs: f64,
    tag: String,
}

impl Default for RunArgs {
    fn default() -> Self {
        Self {
            gas: GasSpec::from_name("N2"),
            h_jet: 0.0762,   // 3.0 in = 7.62 cm
            d_jet: 0.00775,  // 0.305 in = 0.775 cm (mid-range of Metzger 2009)
            u_jet: 40.0,     // 40 m/s (one of Metzger 2009's 4 velocities: 37, 40, 50, 56)
            nx: 24,
            nz: 0,           // auto
            spacing: 0.0045, // 4.5 mm (~5,700 free parcels)
            t_end: 1.0,
            dt_sph: 5.0e-5,
            couple_dt: 0.005,
            cfd_substeps: 20,
            cfd_init_substeps: 140,
            severed_drag: false,
            out_csv: None,
            out_profile: None,
            max_secs: 2400.0,
            tag: "gas_n2".to_string(),
        }
    }
}

fn parse_args() -> RunArgs {
    let mut cfg = RunArgs::default();
    let args: Vec<String> = std::env::args().collect();
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--gas" => {
                i += 1;
                cfg.gas = GasSpec::from_name(&args[i]);
            }
            "--h-cm" => {
                i += 1;
                cfg.h_jet = args[i].parse::<f64>().expect("--h-cm") * 0.01;
            }
            "--d-cm" => {
                i += 1;
                cfg.d_jet = args[i].parse::<f64>().expect("--d-cm") * 0.01;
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
            "--severed-drag" => {
                cfg.severed_drag = true;
            }
            "--out-csv" => {
                i += 1;
                cfg.out_csv = Some(PathBuf::from(&args[i]));
            }
            "--out-profile" => {
                i += 1;
                cfg.out_profile = Some(PathBuf::from(&args[i]));
            }
            "--max-secs" => {
                i += 1;
                cfg.max_secs = args[i].parse().expect("--max-secs");
            }
            "--tag" => {
                i += 1;
                cfg.tag = args[i].clone();
            }
            other => panic!("Unknown argument: {other}"),
        }
        i += 1;
    }
    if cfg.nz == 0 {
        let dx = (2.0 * HALF_XY) / (cfg.nx as f64);
        cfg.nz = ((H_BED + cfg.h_jet) / dx).round().max(16.0) as usize;
    }
    cfg
}

// ─── Sub-cell area-weighted circular pipe-jet boundary condition on ZHi ──────

#[derive(Clone, Debug)]
struct PipeJetNozzleBc {
    u_jet: f64,
    t_jet: f64,
    r_gas: f64,
    vel_scale: Vec<f64>,
    nx: usize,
    ny: usize,
}

impl PipeJetNozzleBc {
    fn new(
        mesh: &UniformMesh,
        dx: f64,
        dy: f64,
        u_jet: f64,
        r_pipe: f64,
        t_jet: f64,
        r_gas: f64,
    ) -> Self {
        let [nx, ny, _nz] = mesh.dims();
        let ng = mesh.n_ghost();
        let mut frac = vec![0.0; nx * ny];
        let nsub = 12usize;
        let sub_w = 1.0 / ((nsub * nsub) as f64);
        let mut mom_sum = 0.0;
        for iy in 0..ny {
            for ix in 0..nx {
                let c = mesh.idx_raw(ix + ng, iy + ng, ng);
                let ctr = mesh.cell_centroid(c);
                let x0 = ctr[0] - 0.5 * dx;
                let y0 = ctr[1] - 0.5 * dy;
                let mut f = 0.0;
                for sy in 0..nsub {
                    let yy = y0 + (sy as f64 + 0.5) * dy / (nsub as f64);
                    for sx in 0..nsub {
                        let xx = x0 + (sx as f64 + 0.5) * dx / (nsub as f64);
                        if xx * xx + yy * yy <= r_pipe * r_pipe {
                            f += sub_w;
                        }
                    }
                }
                frac[iy * nx + ix] = f;
                mom_sum += f * f * dx * dy;
            }
        }
        let a_target = PI * r_pipe * r_pipe;
        let norm = if mom_sum > 0.0 {
            (a_target / mom_sum).sqrt()
        } else {
            1.0
        };
        let vel_scale: Vec<f64> = frac.into_iter().map(|f| (f * norm).min(1.5)).collect();
        Self {
            u_jet,
            t_jet,
            r_gas,
            vel_scale,
            nx,
            ny,
        }
    }
}

fn pipe_jet_nozzle_bc_system(
    mesh: Res<UniformMesh>,
    reg: Res<FieldRegistry>,
    eos_res: Res<EosResource>,
    nozzle: Res<PipeJetNozzleBc>,
) {
    let mut state = reg.expect_mut::<CfdState>("CfdState");
    let por = reg.expect::<PorosityField>("PorosityField");
    let eos = eos_res.0.as_ref();
    let [_, _, nz] = mesh.dims();
    let ng = mesh.n_ghost();
    for iy in 0..nozzle.ny {
        for ix in 0..nozzle.nx {
            let scale = nozzle.vel_scale[iy * nozzle.nx + ix];
            if scale <= 1e-6 {
                continue;
            }
            let c_int = mesh.idx_raw(ix + ng, iy + ng, ng + nz - 1);
            let eps = por.eps[c_int].clamp(1e-6, 1.0);
            let u_intr = state.u[c_int] * (1.0 / eps);
            let p_ext = eos.pressure(&u_intr).max(0.5 * P_AMB);
            let rho = p_ext / (nozzle.r_gas * nozzle.t_jet);
            let w_jet = -nozzle.u_jet * scale;
            let ghost_intr = eos.prim_to_cons(&PrimVar::new(
                rho,
                0.0,
                0.0,
                w_jet,
                p_ext,
                nozzle.t_jet,
            ));
            let ghost_eps = ghost_intr * eps;
            for g in 0..ng {
                let c_ghost = mesh.idx_raw(ix + ng, iy + ng, ng + nz + g);
                state.u[c_ghost] = ghost_eps;
            }
        }
    }
}

// ─── SPH granular bed builder ────────────────────────────────────────────────

fn build_sph_bed_app(cfg: &RunArgs) -> App {
    let dump_dir = std::env::temp_dir()
        .join(format!("bench_metzger_sweep_{}", cfg.tag))
        .to_string_lossy()
        .into_owned();
    let sp = cfg.spacing;
    let bin = 3.5 * sp;
    let floor_lo = -H_BED - 2.0 * sp;
    // Generous SPH ceiling so airborne ejecta never escape the domain (exact mass conservation).
    let z_dom_hi = (cfg.h_jet + 0.35).max(0.50);

    let toml = format!(
        "[comm]\nprocessors_x=1\nprocessors_y=1\nprocessors_z=1\n\
         [domain]\nx_low=-{HALF_XY}\nx_high={HALF_XY}\ny_low=-{HALF_XY}\ny_high={HALF_XY}\n\
         z_low={floor_lo}\nz_high={z_dom_hi}\n\
         boundary_x=\"periodic\"\nboundary_y=\"periodic\"\nboundary_z=\"fixed\"\n\
         [neighbor]\nnewton=false\nskin_fraction=1.2\nbin_size={bin}\n\
         [gravity]\ngx=0.0\ngy=0.0\ngz=-{G_ACC}\n\
         [sph]\n[[sph.materials]]\nname=\"sand\"\nmu_s={MU_S}\nmu_2={MU_2}\ni0={I0_RHEO}\n\
         rho_s={RHO_S}\nrho_c={RHO_B}\nbulk_modulus={BULK_MODULUS}\npoisson=0.3\nd={D_GRAIN}\nrestitution=0.7\n\
         [[sph.insert]]\nmaterial=\"sand\"\nregion_min=[-{HALF_XY},-{HALF_XY},{floor_lo}]\n\
         region_max=[{HALF_XY},{HALF_XY},-{H_BED}]\nspacing={sp}\nfrozen=true\n\
         [[sph.insert]]\nmaterial=\"sand\"\nregion_min=[-{HALF_XY},-{HALF_XY},-{H_BED}]\n\
         region_max=[{HALF_XY},{HALF_XY},0.0]\nspacing={sp}\nrest_density={RHO_B}\n\
         [output]\ndir=\"{dump_dir}\"\n\
         [[run]]\nname=\"run\"\nsteps=10000000\ndt={dt}\n",
        dt = cfg.dt_sph,
    );

    let mut app = App::new();
    app.add_resource(grass_io::Config::from_str(&toml));
    app.add_resource(grass_io::Input {
        filename: format!("metzger_sweep_{}", cfg.tag),
        output_dir: Some(dump_dir),
    });
    app.add_plugins(CorePlugins)
        .add_plugins(SphDefaultPlugins)
        .add_plugins(SphGravityPlugin);
    app
}

// ─── Crater diagnostics (depth, width, volume, radial profile, mass) ─────────

struct CraterMetrics {
    depth_m: f64,
    width_m: f64,
    volume_m3: f64,
    floor_clearance_m: f64,
    mass_free_kg: f64,
    n_free: usize,
    n_eroded: usize,
    radial_profile: Vec<(f64, f64, usize)>, // (r_m, mean_z_rel_m, count)
}

fn measure_crater(parent: &App, spacing: f64, r_pipe: f64, z0_bed: f64) -> CraterMetrics {
    let col_w = (1.20 * spacing).max(0.004);
    let nx_b = ((2.0 * HALF_XY) / col_w).round() as usize;
    let ny_b = nx_b;
    let dz_b = spacing;
    let nz_b = ((H_BED + 0.014) / dz_b).ceil() as usize;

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
                let iy = ((p[1] + HALF_XY) / col_w).floor() as isize;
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

    let mut z_bed = vec![-H_BED; nx_b * ny_b];
    for iy in 0..ny_b {
        for ix in 0..nx_b {
            let base = (iy * nx_b + ix) * nz_b;
            let mut top_z = -H_BED;
            for iz in (0..nz_b).rev() {
                let phi = (counts[base + iz] as f64) * mean_vp / cell_vol;
                let below_ok = iz == 0
                    || ((counts[base + iz - 1] as f64) * mean_vp / cell_vol) >= 0.5 * phi_thresh;
                if phi >= phi_thresh && below_ok {
                    if iz + 1 < nz_b {
                        let phi_above = (counts[base + iz + 1] as f64) * mean_vp / cell_vol;
                        let denom = (phi - phi_above).max(1e-12);
                        let frac = ((phi - phi_thresh) / denom).clamp(0.0, 1.0);
                        top_z = -H_BED + ((iz as f64 + 0.5) + frac) * dz_b;
                    } else {
                        top_z = -H_BED + (iz as f64 + 0.5) * dz_b;
                    }
                    break;
                }
            }
            z_bed[iy * nx_b + ix] = top_z;
        }
    }

    let r_center = r_pipe.max(col_w);
    let mut min_z_center = z0_bed;
    for iy in 0..ny_b {
        let cy = -HALF_XY + (iy as f64 + 0.5) * col_w;
        for ix in 0..nx_b {
            let cx = -HALF_XY + (ix as f64 + 0.5) * col_w;
            if (cx * cx + cy * cy).sqrt() <= r_center {
                min_z_center = min_z_center.min(z_bed[iy * nx_b + ix]);
            }
        }
    }
    let depth_m = (z0_bed - min_z_center).max(0.0);

    let dep_cut = (0.15 * depth_m).max(0.3 * spacing);
    let mut vol_raw = 0.0;
    let mut r_outer = 0.0f64;
    for iy in 0..ny_b {
        let cy = -HALF_XY + (iy as f64 + 0.5) * col_w;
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

    // Azimuthally averaged radial profile z(r) - z0_bed in rings of width dr = 0.75 * col_w
    let dr = 0.75 * col_w;
    let nr = (HALF_XY / dr).ceil() as usize;
    let mut r_sum = vec![0.0; nr];
    let mut z_sum = vec![0.0; nr];
    let mut r_cnt = vec![0usize; nr];
    for iy in 0..ny_b {
        let cy = -HALF_XY + (iy as f64 + 0.5) * col_w;
        for ix in 0..nx_b {
            let cx = -HALF_XY + (ix as f64 + 0.5) * col_w;
            let r = (cx * cx + cy * cy).sqrt();
            let ir = (r / dr).floor() as usize;
            if ir < nr {
                r_sum[ir] += r;
                z_sum[ir] += z_bed[iy * nx_b + ix] - z0_bed;
                r_cnt[ir] += 1;
            }
        }
    }
    let mut radial_profile = Vec::new();
    for ir in 0..nr {
        if r_cnt[ir] > 0 {
            let c = r_cnt[ir] as f64;
            radial_profile.push((r_sum[ir] / c, z_sum[ir] / c, r_cnt[ir]));
        }
    }

    let min_z_all = z_bed.iter().copied().fold(f64::INFINITY, f64::min);
    let floor_clearance_m = (min_z_all - (-H_BED)).max(0.0);

    CraterMetrics {
        depth_m,
        width_m: 2.0 * r_outer,
        volume_m3: vol_raw,
        floor_clearance_m,
        mass_free_kg,
        n_free,
        n_eroded,
        radial_profile,
    }
}

fn settle_sph_bed_hydrostatic(
    parent: &mut App,
    damped_steps: usize,
    verify_steps: usize,
    damp: f64,
) {
    let cell = parent.get_mut_resource(TypeId::of::<SubApps>()).unwrap();
    let mut gd = cell.borrow_mut();
    let subs = gd.downcast_mut::<SubApps>().unwrap();
    for _ in 0..damped_steps {
        subs.tick("sph");
        let sph_sub = subs.find("sph").expect("sph");
        let mut atom_c = sph_sub
            .resource_cell(TypeId::of::<Atom>())
            .unwrap()
            .borrow_mut();
        let atoms = atom_c.downcast_mut::<Atom>().unwrap();
        let n = atoms.nlocal() as usize;
        for i in 0..n {
            atoms.vel[i][0] *= damp;
            atoms.vel[i][1] *= damp;
            atoms.vel[i][2] *= damp;
        }
    }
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

// ─── Main driver ─────────────────────────────────────────────────────────────

fn main() {
    let cfg = parse_args();
    let t_wall0 = Instant::now();
    let gas = cfg.gas;
    let rho_amb = gas.rho_amb();
    let c_amb = gas.sound_speed_amb();
    let r_pipe = 0.5 * cfg.d_jet;

    let cfg_mesh = UniformMeshConfig {
        nx: cfg.nx,
        ny: cfg.nx,
        nz: cfg.nz,
        ng: 2,
        bounds_lo: [-HALF_XY, -HALF_XY, -H_BED],
        bounds_hi: [HALF_XY, HALF_XY, cfg.h_jet],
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
        r_gas: gas.r_gas,
    };
    bcs.set(BoundarySide::XLo, outlet);
    bcs.set(BoundarySide::XHi, outlet);
    bcs.set(BoundarySide::YLo, outlet);
    bcs.set(BoundarySide::YHi, outlet);
    bcs.set(BoundarySide::ZLo, SlipWall);
    bcs.set(BoundarySide::ZHi, outlet);

    let eos_concrete = IdealGas {
        gamma: gas.gamma,
        r_gas: gas.r_gas,
    };
    let init_gas = move |_x: Vec3| {
        eos_concrete.prim_to_cons(&PrimVar::new(rho_amb, 0.0, 0.0, 0.0, P_AMB, T_AMB))
    };

    let drag_law = if cfg.severed_drag {
        GranularDragLaw::Zero
    } else {
        GranularDragLaw::DiFelice { diameter: D_GRAIN }
    };

    let nozzle_bc = {
        let m = UniformMesh::from_config(&cfg_mesh);
        let dx = (2.0 * HALF_XY) / (cfg.nx as f64);
        PipeJetNozzleBc::new(&m, dx, dx, cfg.u_jet, r_pipe, T_AMB, gas.r_gas)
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
                viscosity: gas.viscosity,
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
            viscous: false,
        }));

    // Override default air IdealGas with the selected gas species (He, Ne, N2, Ar, CO2).
    cfd.add_resource(eos_concrete);
    cfd.add_resource(EosResource(Arc::new(eos_concrete)));
    cfd.add_resource(nozzle_bc);
    cfd.add_update_system(pipe_jet_nozzle_bc_system, MeshScheduleSet::Boundary);

    let sph = build_sph_bed_app(&cfg);
    let sph_per_couple = ((cfg.couple_dt / cfg.dt_sph).round() as usize).max(1);
    let mut parent = couple_sph_cfd_volfrac(sph, cfd, RHO_S, pcfg, 0, 0);

    // 1. Hydrostatic equilibration of the SPH bed before turning on the jet.
    //    For H_BED = 9.0 cm (acoustic period T_1 = 4 H_BED / c_sph ≈ 64 ms, omega_1 ≈ 98 rad/s),
    //    near-critical damping (damp = 0.992, gamma ≈ 160 /s ≈ 0.82 * gamma_crit) over 2000 steps
    //    (100 ms) decays acoustic modes by exp(-8) ≈ 3e-4 before 200 undamped verify steps.
    settle_sph_bed_hydrostatic(&mut parent, 2000, 200, 0.992);
    let z0_bed = measure_initial_bed_top(&parent);
    let m0 = measure_crater(&parent, cfg.spacing, r_pipe, z0_bed);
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
        let mesh_c = cfd_sub
            .resource_cell(TypeId::of::<UniformMesh>())
            .unwrap()
            .borrow();
        let reg_c = cfd_sub
            .resource_cell(TypeId::of::<FieldRegistry>())
            .unwrap()
            .borrow();
        let mesh = mesh_c.downcast_ref::<UniformMesh>().unwrap();
        let reg = reg_c.downcast_ref::<FieldRegistry>().unwrap();
        let mut por = reg.expect_mut::<PorosityField>("PorosityField");
        let _ = deposit_solid_fraction(mesh, &pts, &mut por, pcfg);
        let mut state = reg.expect_mut::<CfdState>("CfdState");
        for c in 0..mesh.n_cells_total() {
            state.u[c] = state.u[c] * por.eps[c];
        }
    }

    let mut csv_writer = cfg.out_csv.as_ref().map(|p| {
        if let Some(par) = p.parent() {
            let _ = fs::create_dir_all(par);
        }
        let mut w = BufWriter::new(File::create(p).expect("create csv"));
        writeln!(
            w,
            "t_s,depth_m,width_m,volume_m3,mass_free_kg,rel_mass_err,n_eroded,u_max_gas,floor_clearance_m,wall_s"
        )
        .unwrap();
        w
    });

    // Adapt Weiss–Smith min_mach to gas Mach number (important for He where c ≈ 1007 m/s, M ≈ 0.04).
    let mach_jet = cfg.u_jet / c_amb;
    let min_mach = (0.5 * mach_jet).clamp(0.03, 0.12);

    let qs_init_cfg = QuasiSteadyConfig {
        mode: PorousFlowAdvanceMode::QuasiSteady,
        preconditioning: LowMachPrecond::WeissSmith(WeissSmithPrecondConfig {
            min_mach,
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
    let host = std::env::var("MAC_RUN_HOST")
        .or_else(|_| std::env::var("HOSTNAME"))
        .unwrap_or_else(|_| "unknown".to_string());
    println!(
        "bench_metzger_sweep host={} tag={} gas={} rho={:.4} c={:.1} M={:.3} H={:.2}cm D={:.4}cm U={:.1}m/s rhoU2={:.1}Pa h_bed={:.2}cm grid={}x{}x{} sp={:.4} n_free={} z0={:.5}",
        host,
        cfg.tag,
        gas.name,
        rho_amb,
        c_amb,
        mach_jet,
        cfg.h_jet * 100.0,
        cfg.d_jet * 100.0,
        cfg.u_jet,
        rho_amb * cfg.u_jet * cfg.u_jet,
        H_BED * 100.0,
        cfg.nx,
        cfg.nx,
        cfg.nz,
        cfg.spacing,
        m0.n_free,
        z0_bed
    );

    let mut t_sim = 0.0;
    let mut min_floor_clearance_m = m0.floor_clearance_m;
    for k in 0..=n_couples {
        if t_wall0.elapsed().as_secs_f64() > cfg.max_secs {
            println!("WALL_CAP reached at t={t_sim:.4}s (cap={:.1}s)", cfg.max_secs);
            break;
        }

        // Export SPH -> CFD
        parent.run();

        // Preserve intrinsic gas state U_intr = U_eps / eps across porosity updates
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
        }

        // Advance CFD to quasi-steady equilibrium
        let qcfg = if k == 0 { &qs_init_cfg } else { &qs_step_cfg };
        let report = {
            let cell = parent.get_mut_resource(TypeId::of::<SubApps>()).unwrap();
            let mut gd = cell.borrow_mut();
            let subs = gd.downcast_mut::<SubApps>().unwrap();
            advance_subapp_quasi_steady(subs, "cfd", cfg.couple_dt, qcfg)
        };

        // Import CFD forces -> SPH
        parent.run();

        let m = measure_crater(&parent, cfg.spacing, r_pipe, z0_bed);
        min_floor_clearance_m = min_floor_clearance_m.min(m.floor_clearance_m);
        let rel_mass_err = (m.mass_free_kg - m_init).abs() / m_init.max(1e-30);
        let (umax, cfd_nan) = max_cfd_speed_and_nan(&parent);
        let (vmax_sph, sph_nan) = max_sph_speed_and_nan(&parent);
        let wall_s = t_wall0.elapsed().as_secs_f64();

        if cfd_nan > 0 || sph_nan > 0 {
            eprintln!(
                "ERROR: non-finite state at k={k} t={t_sim:.5}s cfd_nan={cfd_nan} sph_nan={sph_nan}"
            );
            std::process::exit(2);
        }

        if let Some(w) = csv_writer.as_mut() {
            writeln!(
                w,
                "{t_sim:.6},{:.6},{:.6},{:.9},{:.8},{:.3e},{},{:.4},{:.6},{:.2}",
                m.depth_m,
                m.width_m,
                m.volume_m3,
                m.mass_free_kg,
                rel_mass_err,
                m.n_eroded,
                umax,
                m.floor_clearance_m,
                wall_s
            )
            .unwrap();
            let _ = w.flush();
        }

        if k <= 4 || k % 25 == 0 || k == n_couples {
            println!(
                "  k={k:4}/{n_couples} t={t_sim:6.3}s d={:5.2}cm clr={:4.2}cm W={:5.2}cm V={:6.2}cm3 eroded={:4}/{} umax={:5.1}m/s vsph={:5.2}m/s qs={} mass_err={:.2e} wall={:.1}s",
                m.depth_m * 100.0,
                m.floor_clearance_m * 100.0,
                m.width_m * 100.0,
                m.volume_m3 * 1e6,
                m.n_eroded,
                m.n_free,
                umax,
                vmax_sph,
                report.substeps,
                rel_mass_err,
                wall_s
            );
        }

        if k == n_couples {
            break;
        }

        // Advance granular SPH sub-App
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

    let m_end = measure_crater(&parent, cfg.spacing, r_pipe, z0_bed);
    min_floor_clearance_m = min_floor_clearance_m.min(m_end.floor_clearance_m);
    let min_clr_layers = min_floor_clearance_m / cfg.spacing;
    if min_floor_clearance_m < 2.0 * cfg.spacing {
        eprintln!(
            "WARNING: floor clearance {:.3} cm ({:.2} SPH layers) < 2*spacing ({:.3} cm) — increase H_BED",
            min_floor_clearance_m * 100.0,
            min_clr_layers,
            2.0 * cfg.spacing * 100.0
        );
    }
    let rel_mass_err = (m_end.mass_free_kg - m_init).abs() / m_init.max(1e-30);

    // Save final azimuthally-averaged radial profile z_rel(r)
    if let Some(ppath) = cfg.out_profile.as_ref() {
        if let Some(par) = ppath.parent() {
            let _ = fs::create_dir_all(par);
        }
        let mut pf = BufWriter::new(File::create(ppath).expect("create profile csv"));
        writeln!(
            pf,
            "# tag={} gas={} H_cm={:.3} D_cm={:.4} U_m_s={:.2} h_bed_cm={:.2} z0_cm={:.4} min_clr_cm={:.4} t_end={:.4} host={}",
            cfg.tag,
            gas.name,
            cfg.h_jet * 100.0,
            cfg.d_jet * 100.0,
            cfg.u_jet,
            H_BED * 100.0,
            z0_bed * 100.0,
            min_floor_clearance_m * 100.0,
            t_sim,
            host
        )
        .unwrap();
        writeln!(pf, "r_m,z_rel_m,count").unwrap();
        for &(r, z, c) in &m_end.radial_profile {
            writeln!(pf, "{r:.6},{z:.6},{c}").unwrap();
        }
    }

    println!(
        "DONE tag={} gas={} H={:.2}cm D={:.4}cm U={:.1}m/s t_end={:.3}s d_final={:.3}cm min_clr={:.3}cm({:.1}L) W_final={:.3}cm V_final={:.3}cm3 mass_err={:.3e} wall={:.1}s",
        cfg.tag,
        gas.name,
        cfg.h_jet * 100.0,
        cfg.d_jet * 100.0,
        cfg.u_jet,
        t_sim,
        m_end.depth_m * 100.0,
        min_floor_clearance_m * 100.0,
        min_clr_layers,
        m_end.width_m * 100.0,
        m_end.volume_m3 * 1e6,
        rel_mass_err,
        t_wall0.elapsed().as_secs_f64()
    );
}
