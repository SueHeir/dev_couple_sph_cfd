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
use cfd_eos::{Eos, EosResource, IdealGas};
use cfd_riemann::Hllc;
use cfd_solver::{CfdStatePlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin};
use cfd_state::{CfdState, EddyViscosity, PrimVar};
use cfd_turbulence::{SstBc, SstBoundaryRegistry, SstConfig, SstPlugin, WallDistanceSpec};
use field_core::{
    BoundarySide, CommPlugin, FieldRegistry, FieldRegistryPlugin, FvMesh, HaloTopology,
    MeshScheduleSet, StructuredMesh, UniformMesh, UniformMeshConfig, UniformMeshPlugin, Vec3,
};
use grass_app::prelude::*;
use grass_multi::SubApps;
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
/// Nominal initial granular bed depth [m] (4.8 cm; prevents floor contact during 1-g
/// and reduced-g excavation). Snapped to an integer multiple of `sp` via
/// [`snapped_bed_height`] so fine spacings (e.g. `sp = 2.5 mm`, 19 layers = 4.75 cm)
/// do not introduce a fractional-layer standing-wave bounce during settling.
const H_BED: f64 = 0.048;

fn snapped_bed_height(sp: f64) -> f64 {
    ((H_BED / sp).round().max(1.0)) * sp
}

// ─── CLI configuration ───────────────────────────────────────────────────────

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum TurbulenceMode {
    Euler,
    Laminar,
    Sst,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum DragLawKind {
    DiFelice,
    Gidaspow,
    Ergun,
    WenYu,
}

#[derive(Clone, Debug)]
struct MetzgerArgs {
    common: RunArgs,
    g_acc: f64,
    u_jet: f64,
    half_window: bool,
    turbulence: TurbulenceMode,
    pope_round_jet: bool,
    ti: f64,
    drag_law: DragLawKind,
    include_pressure_grad: bool,
    subgrid_shields: bool,
    shields_two_way: bool,
    partial_porosity_erosion: bool,
    decouple_pinned_detach_sink: bool,
    shields_rate_scale: f64,
    z_dom_hi: f64,
    video_dir: Option<PathBuf>,
    /// CFD mesh halo topology. `Full26` (default) also exchanges the edge and
    /// corner ghosts that a 2-D/3-D rank split creates; `FaceOnly`
    /// (`--halo-face-only`) is kept as a comparison case for the MPI invariance
    /// check (it was bit-identical to `Full26` there).
    halo_topology: HaloTopology,
    /// Negative control (`--sst-ghost-bc-on-rank-faces`): keep the physical SST
    /// BC on rank-internal sides, so `sst_prepare_system` overwrites the
    /// halo-exchanged (k, omega) ghosts there (the pre-fix behaviour).
    sst_ghost_bc_on_rank_faces: bool,
}

impl Default for MetzgerArgs {
    fn default() -> Self {
        Self {
            common: RunArgs {
                tag: "earth_1g".to_string(),
                ..RunArgs::default()
            },
            g_acc: 9.81,
            u_jet: 30.0,
            half_window: false,
            turbulence: TurbulenceMode::Sst,
            pope_round_jet: true,
            ti: 0.05,
            drag_law: DragLawKind::DiFelice,
            include_pressure_grad: true,
            subgrid_shields: false,
            shields_two_way: true,
            partial_porosity_erosion: false,
            decouple_pinned_detach_sink: false,
            shields_rate_scale: 1.0,
            z_dom_hi: 0.35,
            video_dir: None,
            halo_topology: HaloTopology::Full26,
            sst_ghost_bc_on_rank_faces: false,
        }
    }
}

fn parse_metzger_args() -> MetzgerArgs {
    let mut cfg = MetzgerArgs::default();
    let defaults = cfg.common.clone();
    cfg.common = parse_args_with(defaults, |flag, args, i| match flag {
        "--g" => {
            *i += 1;
            cfg.g_acc = args[*i].parse().expect("--g");
            true
        }
        "--u-jet" => {
            *i += 1;
            cfg.u_jet = args[*i].parse().expect("--u-jet");
            true
        }
        "--half-window" => {
            cfg.half_window = true;
            true
        }
        "--turbulence" => {
            *i += 1;
            cfg.turbulence = match args[*i].as_str() {
                "euler" | "inviscid" => TurbulenceMode::Euler,
                "laminar" | "viscous" => TurbulenceMode::Laminar,
                "sst" | "rans" => TurbulenceMode::Sst,
                other => panic!("Unknown --turbulence: {other}"),
            };
            true
        }
        "--pope-round-jet" => {
            cfg.pope_round_jet = true;
            true
        }
        "--no-pope-round-jet" => {
            cfg.pope_round_jet = false;
            true
        }
        "--ti" => {
            *i += 1;
            cfg.ti = args[*i].parse().expect("--ti");
            true
        }
        "--drag-law" => {
            *i += 1;
            cfg.drag_law = match args[*i].as_str() {
                "difelice" => DragLawKind::DiFelice,
                "gidaspow" => DragLawKind::Gidaspow,
                "ergun" => DragLawKind::Ergun,
                "wenyu" => DragLawKind::WenYu,
                other => panic!("Unknown --drag-law: {other}"),
            };
            true
        }
        "--no-pressure-grad" => {
            cfg.include_pressure_grad = false;
            true
        }
        "--subgrid-shields" => {
            cfg.subgrid_shields = true;
            true
        }
        "--shields-one-way" => {
            cfg.shields_two_way = false;
            true
        }
        "--partial-porosity-erosion" => {
            cfg.partial_porosity_erosion = true;
            true
        }
        "--decouple-fdetach-sink" => {
            cfg.decouple_pinned_detach_sink = true;
            true
        }
        "--shields-rate-scale" => {
            *i += 1;
            cfg.shields_rate_scale = args[*i].parse().expect("--shields-rate-scale");
            true
        }
        "--z-dom-hi" => {
            *i += 1;
            cfg.z_dom_hi = args[*i].parse().expect("--z-dom-hi");
            true
        }
        "--halo-face-only" => {
            cfg.halo_topology = HaloTopology::FaceOnly;
            true
        }
        "--sst-ghost-bc-on-rank-faces" => {
            cfg.sst_ghost_bc_on_rank_faces = true;
            true
        }
        "--video-dir" => {
            *i += 1;
            cfg.video_dir = Some(PathBuf::from(&args[*i]));
            true
        }
        _ => false,
    });
    cfg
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

// ─── SPH granular bed builder ────────────────────────────────────────────────

fn build_metzger_sph_bed_app(cfg: &MetzgerArgs, decomp: [i32; 3]) -> App {
    let dump_dir = std::env::temp_dir()
        .join(format!("bench_metzger_scour_{}", cfg.common.tag))
        .to_string_lossy()
        .into_owned();
    let sp = cfg.common.spacing;
    let h_bed = snapped_bed_height(sp);
    let floor_lo = -h_bed - 2.0 * sp;
    let z_dom_hi = cfg.z_dom_hi.max(H_JET + 0.02);

    let (y_dom_lo, y_dom_hi, y_bed_lo, y_bc, mut inserts) = if cfg.half_window {
        let win_lo = -2.0 * sp;
        let back_hi = HALF_XY + 2.0 * sp;
        // Extend frozen viewing-window and back walls to z_dom_hi so lofted
        // low-gravity ejecta rising above H_JET cannot escape out the fixed y
        // boundaries (restores bit-exact Gate 6 mass conservation at Lunar g).
        let wall_top = z_dom_hi;
        (
            win_lo,
            back_hi,
            0.0,
            "fixed",
            vec![
                SphInsertBox {
                    min: [-HALF_XY, 0.0, floor_lo],
                    max: [HALF_XY, HALF_XY, -h_bed],
                    spacing: sp,
                    frozen: true,
                    rest_density: None,
                },
                SphInsertBox {
                    min: [-HALF_XY, win_lo, floor_lo],
                    max: [HALF_XY, 0.0, wall_top],
                    spacing: sp,
                    frozen: true,
                    rest_density: None,
                },
                SphInsertBox {
                    min: [-HALF_XY, HALF_XY, floor_lo],
                    max: [HALF_XY, back_hi, wall_top],
                    spacing: sp,
                    frozen: true,
                    rest_density: None,
                },
            ],
        )
    } else {
        (
            -HALF_XY,
            HALF_XY,
            -HALF_XY,
            "periodic",
            vec![SphInsertBox {
                min: [-HALF_XY, -HALF_XY, floor_lo],
                max: [HALF_XY, HALF_XY, -h_bed],
                spacing: sp,
                frozen: true,
                rest_density: None,
            }],
        )
    };
    inserts.push(SphInsertBox {
        min: [-HALF_XY, y_bed_lo, -h_bed],
        max: [HALF_XY, HALF_XY, 0.0],
        spacing: sp,
        frozen: false,
        rest_density: Some(RHO_B),
    });

    build_sph_bed_app_with_decomp(
        &SphBedConfig {
            domain_min: [-HALF_XY, y_dom_lo, floor_lo],
            domain_max: [HALF_XY, y_dom_hi, z_dom_hi],
            boundary: ["periodic", y_bc, "fixed"],
            bin_size: 3.5 * sp,
            gravity_z: -cfg.g_acc,
            material: SphBedMaterial {
                name: "sand".to_string(),
                mu_s: MU_S,
                mu_2: MU_2,
                i0: I0_RHEO,
                rho_s: RHO_S,
                rho_c: RHO_B,
                bulk_modulus: BULK_MODULUS,
                poisson: 0.3,
                d_grain: D_GRAIN,
                restitution: 0.7,
            },
            inserts,
            dt: cfg.common.dt_sph,
            run_steps: 10_000_000,
            filename: format!("metzger_scour_{}", cfg.common.tag),
            dump_dir,
        },
        decomp,
    )
}

fn metzger_crater_config(
    spacing: f64,
    h_bed: f64,
    half_window: bool,
    partial_erosion: bool,
) -> CraterConfig {
    let col_w = (1.25 * spacing).max(0.004);
    let mut c = CraterConfig::symmetric(
        HALF_XY,
        h_bed,
        0.012,
        spacing,
        0.004,
        RHO_S,
        R_PIPE.max(col_w),
    );
    if half_window {
        c.y_lo = 0.0;
        c.half_window = true;
    }
    if partial_erosion {
        c.use_tent_kernel = true;
        c.account_partial_erosion = true;
    }
    c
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
    let y_min = if half_window {
        -2.0 * spacing
    } else {
        -spacing
    };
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

fn max_sph_speed_and_nan(parent: &App, comm: &CommHandle) -> (f64, usize) {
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
    (
        comm.all_reduce_max(vmax),
        comm.all_reduce_sum(n_nan as f64).round() as usize,
    )
}

fn max_cfd_speed_and_nan(parent: &App, comm: &CommHandle) -> (f64, usize) {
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
    (
        comm.all_reduce_max(umax),
        comm.all_reduce_sum(n_nan as f64).round() as usize,
    )
}

fn measure_jet_diagnostics(parent: &App, comm: &CommHandle) -> (f64, f64, f64) {
    let mut w_near_bed = 0.0f64;
    let mut p_stag_gauge = 0.0f64;
    let mut max_mut_ratio = 0.0f64;
    inspect_subapp_resource(parent, "cfd", |mesh: &UniformMesh| {
        inspect_subapp_resource(parent, "cfd", |reg: &FieldRegistry| {
            inspect_subapp_resource(parent, "cfd", |eos_res: &EosResource| {
                let state = reg.expect::<CfdState>("CfdState");
                let por = reg.expect::<PorosityField>("PorosityField");
                let eddy = reg.get::<EddyViscosity>();
                let eos = eos_res.0.as_ref();
                let [nx, ny, nz] = mesh.dims();
                let ng = mesh.n_ghost();
                for iz in 0..nz {
                    for iy in 0..ny {
                        for ix in 0..nx {
                            let c = mesh.idx_raw(ix + ng, iy + ng, iz + ng);
                            let ctr = mesh.cell_centroid(c);
                            let eps = por.eps[c].clamp(1e-6, 1.0);
                            let prim = eos.cons_to_prim(&(state.u[c] * (1.0 / eps)));
                            let r = (ctr[0] * ctr[0] + ctr[1] * ctr[1]).sqrt();
                            if r <= 1.25 * R_PIPE && ctr[2] >= 0.004 && ctr[2] <= 0.016 {
                                w_near_bed = w_near_bed.max(-prim.w);
                            }
                            if r <= 1.5 * R_PIPE && ctr[2] >= -0.012 && ctr[2] <= 0.012 {
                                p_stag_gauge = p_stag_gauge.max(prim.p - P_AMB);
                            }
                            if let Some(ev) = eddy.as_deref() {
                                let ratio = ev.mu_t[c] / MU_GAS;
                                if ratio.is_finite() && ratio > max_mut_ratio {
                                    max_mut_ratio = ratio;
                                }
                            }
                        }
                    }
                }
            });
        });
    });
    (
        comm.all_reduce_max(w_near_bed),
        comm.all_reduce_max(p_stag_gauge),
        comm.all_reduce_max(max_mut_ratio),
    )
}

// ─── Main driver ─────────────────────────────────────────────────────────────

fn main() {
    let comm = CommHandle::new();
    let decomp = decomp_for_size(comm.size());
    let cfg = parse_metzger_args();
    let t_wall0 = Instant::now();
    let rho_amb = P_AMB / (R_GAS * T_AMB);

    let ny = if cfg.half_window {
        (cfg.common.nx / 2).max(4)
    } else {
        cfg.common.nx
    };
    let y_lo = if cfg.half_window { 0.0 } else { -HALF_XY };
    let h_bed = snapped_bed_height(cfg.common.spacing);

    let cfg_mesh = UniformMeshConfig {
        nx: cfg.common.nx,
        ny,
        nz: cfg.common.nz,
        ng: 2,
        bounds_lo: [-HALF_XY, y_lo, -h_bed],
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

    let drag_law = if cfg.common.severed_drag {
        GranularDragLaw::Zero
    } else {
        match cfg.drag_law {
            DragLawKind::DiFelice => GranularDragLaw::DiFelice { diameter: D_GRAIN },
            DragLawKind::Gidaspow => GranularDragLaw::Gidaspow { diameter: D_GRAIN },
            DragLawKind::Ergun => GranularDragLaw::Ergun { diameter: D_GRAIN },
            DragLawKind::WenYu => GranularDragLaw::WenYu { diameter: D_GRAIN },
        }
    };

    let nozzle_cfg =
        PipeJetNozzleConfig::subsonic(cfg.u_jet, R_PIPE, T_AMB, P_AMB, cfg.half_window);
    let nozzle_bc = {
        let m = UniformMesh::from_config(&cfg_mesh);
        let dx = (2.0 * HALF_XY) / (cfg.common.nx as f64);
        let dy = (HALF_XY - y_lo) / (ny as f64);
        PipeJetNozzleBc::new(&m, dx, dy, nozzle_cfg)
    };
    let shields_cfg = SubgridShieldsConfig {
        enabled: cfg.subgrid_shields && !cfg.common.severed_drag,
        grain_diameter: D_GRAIN,
        grain_density: RHO_S,
        bulk_density: RHO_B,
        parcel_spacing: cfg.common.spacing,
        gas_viscosity: MU_GAS,
        gravity: [0.0, 0.0, -cfg.g_acc],
        static_friction: MU_S,
        rate_scale: cfg.shields_rate_scale,
        apply_cfd_reaction: cfg.shields_two_way,
        partial_porosity_erosion: cfg.partial_porosity_erosion,
        decouple_pinned_detach_sink: cfg.decouple_pinned_detach_sink,
        ..SubgridShieldsConfig::default()
    };

    #[cfg(feature = "mpi-routing")]
    let global = GlobalUniformGrid::from_mesh_config(&cfg_mesh);

    let mut cfd = App::new();
    // Equivalent to `FieldDefaultPlugins`, but with a Full26 halo so the
    // edge/corner ghosts of a 2x2x1 / 2x2x2 split are refreshed for any stencil
    // that reads them. On the mpi_invariance.sh case FaceOnly and Full26 gave
    // bit-identical np = 4 CSVs, so this is a precaution, not a measured fix.
    cfd.add_plugins(CommPlugin)
        .add_plugins(FieldRegistryPlugin)
        .add_plugins(UniformMeshPlugin::new(cfg_mesh).with_halo_topology(cfg.halo_topology))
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
                include_pressure_grad: cfg.include_pressure_grad,
                include_drag_work: true,
                stage_weights: StageWeightScheme::TvdRk3,
                integration: DragIntegration::PointImplicit,
                corrupt_eps_power: false,
            },
            drag_law,
        ));
    if shields_cfg.enabled && shields_cfg.apply_cfd_reaction {
        cfd.add_plugins(SubgridShieldsSinkPlugin::new(shields_cfg));
    } else if shields_cfg.enabled && shields_cfg.partial_porosity_erosion {
        cfd.add_resource(SubgridShieldsSinkField::default());
    }
    cfd.add_plugins(QuasiSteadyAdvancePlugin::<UniformMesh>::new())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.45,
            fixed_dt: None,
            viscous: false,
        }));

    cfd.add_resource(nozzle_bc);
    cfd.add_update_system(pipe_jet_nozzle_bc_system, MeshScheduleSet::Boundary);

    if cfg.turbulence == TurbulenceMode::Sst {
        // Fully developed turbulent pipe-jet exit conditions (Re_D ≈ 18,900):
        // k_jet = 1.5 * (I * U_e)^2, l_t = 0.07 * D, omega_jet = sqrt(k_jet) / (C_mu^0.25 * l_t).
        // Ambient specific dissipation follows Menter (1994) / NASA TMR free-shear
        // guidance omega_amb = O(U_e / D) (≈ 3158 /s at U_e = 30 m/s, D = 9.5 mm)
        // so k diffusing across the jet edge into ambient air does not create an
        // unphysical mu_t / mu ~ 10^3-10^4 spike from an artificially tiny omega_amb.
        let k_jet = (1.5 * (cfg.ti * cfg.u_jet).powi(2)).max(1e-4);
        let l_t = 0.07 * D_PIPE;
        let omega_jet = k_jet.sqrt() / (0.09_f64.powf(0.25) * l_t);
        let k_amb = 1.0e-4;
        let omega_amb = (cfg.u_jet / D_PIPE).max(100.0);
        let r_pipe_sq = R_PIPE * R_PIPE;

        let mut sst_bcs = SstBoundaryRegistry::default()
            .with(BoundarySide::XLo, SstBc::Outflow)
            .with(BoundarySide::XHi, SstBc::Outflow)
            .with(BoundarySide::YHi, SstBc::Outflow)
            .with(BoundarySide::ZLo, SstBc::Outflow)
            .with(
                BoundarySide::ZHi,
                SstBc::FreestreamFn(Arc::new(move |pos: Vec3| {
                    if pos[0] * pos[0] + pos[1] * pos[1] <= r_pipe_sq {
                        (k_jet, omega_jet)
                    } else {
                        (k_amb, omega_amb)
                    }
                })),
            );
        sst_bcs = if cfg.half_window {
            sst_bcs.with(BoundarySide::YLo, SstBc::Symmetry)
        } else {
            sst_bcs.with(BoundarySide::YLo, SstBc::Outflow)
        };

        let sst_cfg = SstConfig {
            // Prevent explicit negative cross-diffusion CD_kw < 0 from collapsing
            // omega to 1e-10 (which blows up mu_t/mu -> 1e13 and freezes dt_diff).
            // Physical jet omega is O(2000-5000 /s), so 0.2 * U_e/D (~630 /s)
            // never clips physical jet dissipation.
            omega_min: 0.2 * omega_amb,
            pope_round_jet: cfg.pope_round_jet,
            ..SstConfig::default()
        };
        cfd.add_plugins(
            SstPlugin::<UniformMesh>::new(sst_cfg, k_amb, omega_amb, sst_bcs)
                .with_wall_distance(WallDistanceSpec::None),
        );
    }
    if cfg.turbulence != TurbulenceMode::Euler {
        // Added AFTER SstPlugin so PreFlux CFL clamp sees updated EddyViscosity::mu_t
        // (and runs after QuasiSteadyAdvancePlugin's PreHalo precond_cfl_system),
        // and PostUpdate porous-bed SST damping runs after sst_update_system.
        let k_amb = 1.0e-4;
        let omega_amb = (cfg.u_jet / D_PIPE).max(100.0);
        let turb_cfg = VolumeAveragedTurbulenceConfig::default().with_ambient(k_amb, omega_amb);
        cfd.add_plugins(VolumeAveragedTurbulencePlugin::<UniformMesh>::new(
            turb_cfg,
            cfg.turbulence == TurbulenceMode::Sst,
        ));
    }

    let mut sph = build_metzger_sph_bed_app(&cfg, decomp);
    if cfg.subgrid_shields {
        register_sph_subgrid_erosion_data(&mut sph);
    }
    // cfd_substeps = 0 in parent schedule because we drive CFD via quasi-steady
    // refresh every `couple_dt`, while parent Export/Import/TickSph handles SPH.
    let sph_per_couple = ((cfg.common.couple_dt / cfg.common.dt_sph).round() as usize).max(1);
    let mut parent = couple_sph_cfd_volfrac(sph, cfd, RHO_S, pcfg, 0, 0);

    #[cfg(feature = "mpi-routing")]
    {
        let subs = parent.get_resource_ref::<SubApps>().expect("SubApps");
        let cfd_sub = subs.find("cfd").expect("cfd");
        if let Some(bufs_cell) = cfd_sub.resource_cell(TypeId::of::<MpiCouplingBuffers>()) {
            let mut bufs_b = bufs_cell.borrow_mut();
            let mpi_bufs = bufs_b
                .downcast_mut::<MpiCouplingBuffers>()
                .expect("MpiCouplingBuffers");
            mpi_bufs.set_global_grid(global.clone());
        }
        if let Some(rt_cell) = cfd_sub.resource_cell(TypeId::of::<SubgridShieldsMpiRuntime>()) {
            let mut rt_b = rt_cell.borrow_mut();
            let rt = rt_b
                .downcast_mut::<SubgridShieldsMpiRuntime>()
                .expect("SubgridShieldsMpiRuntime");
            rt.ref_mpi_bufs.set_global_grid(global.clone());
        }
        if comm.size() > 1 {
            let mesh_c = cfd_sub
                .resource_cell(TypeId::of::<UniformMesh>())
                .expect("UniformMesh")
                .borrow();
            let local_mesh = mesh_c.downcast_ref::<UniformMesh>().unwrap();
            let sub_nozzle = PipeJetNozzleBc::new_for_subdomain(local_mesh, &global, nozzle_cfg);
            let noz_cell = cfd_sub
                .resource_cell(TypeId::of::<PipeJetNozzleBc>())
                .expect("PipeJetNozzleBc");
            let mut noz_b = noz_cell.borrow_mut();
            *noz_b.downcast_mut::<PipeJetNozzleBc>().unwrap() = sub_nozzle;

            // `sst_prepare_system` fills SstState / EddyViscosity ghosts on every
            // side from the SST BC registry and only skips `Periodic` sides when
            // the halo plan has links. On a rank-internal side that overwrites
            // the halo-exchanged neighbour (k, omega) with the Outflow
            // extrapolation (measured: 3e-6 rel u_max at t = 0 on 2 ranks, then
            // amplified by the threshold erosion). Marking rank-internal sides
            // `Periodic` makes the prepare system leave the exchanged ghosts
            // alone; physical sides keep their BC. `--sst-ghost-bc-on-rank-faces`
            // restores the old behaviour as a negative control.
            if !cfg.sst_ghost_bc_on_rank_faces {
                if let Some(bc_cell) = cfd_sub.resource_cell(TypeId::of::<SstBoundaryRegistry>()) {
                    let offset = global.local_offset(local_mesh);
                    let dims = local_mesh.dims();
                    let mut bc_b = bc_cell.borrow_mut();
                    let reg = bc_b
                        .downcast_mut::<SstBoundaryRegistry>()
                        .expect("SstBoundaryRegistry");
                    let mut new_reg = reg.clone();
                    for axis in 0..3 {
                        let (lo, hi) = match axis {
                            0 => (BoundarySide::XLo, BoundarySide::XHi),
                            1 => (BoundarySide::YLo, BoundarySide::YHi),
                            _ => (BoundarySide::ZLo, BoundarySide::ZHi),
                        };
                        if offset[axis] > 0 {
                            new_reg = new_reg.with(lo, SstBc::Periodic);
                        }
                        if offset[axis] + dims[axis] < global.dims[axis] {
                            new_reg = new_reg.with(hi, SstBc::Periodic);
                        }
                    }
                    *reg = new_reg;
                }
            }
        }
    }

    let mut shields_scratch = SubgridShieldsScratch::default();
    let mut porosity_scratch = PorosityRefreshScratch::default();
    let crater_cfg = metzger_crater_config(
        cfg.common.spacing,
        h_bed,
        cfg.half_window,
        shields_cfg.enabled && shields_cfg.partial_porosity_erosion,
    );

    // 1. Settle granular SPH bed under gravity to true hydrostatic equilibrium
    //    using dt-invariant physical exponential damping exp(-dt / tau_damp)
    //    with tau_damp = T_ac / (2*pi) (T_ac = 4 * H_bed / sqrt(K / rho_b)),
    //    followed by an undamped quarter-period verification window so fine-sp
    //    (sp <= 2.5 mm) beds compress cleanly without overdamped elastic rebound.
    let settle_cfg =
        HydrostaticSettleConfig::for_bed(h_bed, BULK_MODULUS, RHO_B, cfg.common.dt_sph);
    let mut settle_stats = settle_sph_bed_hydrostatic_with_config(&mut parent, settle_cfg);
    if comm.size() > 1 {
        let local_nf = settle_stats.n_free as f64;
        let total_nf = comm.all_reduce_sum(local_nf).max(1.0);
        let sum_v2 =
            comm.all_reduce_sum(local_nf * settle_stats.rms_speed * settle_stats.rms_speed);
        let sum_p = comm.all_reduce_sum(local_nf * settle_stats.mean_pressure);
        settle_stats.n_free = total_nf.round() as usize;
        settle_stats.max_speed = comm.all_reduce_max(settle_stats.max_speed);
        settle_stats.rms_speed = (sum_v2 / total_nf).sqrt();
        settle_stats.mean_pressure = sum_p / total_nf;
    }
    let z0_bed = if crater_cfg.use_tent_kernel {
        measure_initial_bed_top_surface(&parent, &crater_cfg)
    } else {
        measure_initial_bed_top(&parent)
    };
    let m0 = measure_crater(&parent, z0_bed, &crater_cfg);
    let m_init = m0.mass_free_kg;

    // 2. Pre-deposit initial settled bed porosity and scale U_ε = ε U_intr.
    predeposit_initial_porosity(&parent, RHO_S, pcfg);

    // Prepare CSV and optional video directory (root rank only)
    let mut csv_writer = if comm.is_root() {
        cfg.common.out_csv.as_ref().map(|p| {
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
        })
    } else {
        None
    };
    if comm.is_root() && comm.size() == 1 {
        if let Some(vdir) = cfg.video_dir.as_ref() {
            fs::create_dir_all(vdir).expect("create video dir");
        }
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
        max_substeps: cfg.common.cfd_init_substeps,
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
        max_substeps: cfg.common.cfd_substeps,
        min_substeps: 8,
        ..qs_init_cfg
    };

    let n_couples = (cfg.common.t_end / cfg.common.couple_dt).ceil() as usize;
    let video_every = (n_couples / 80).max(1);
    let mut frame_idx = 0usize;

    let host = std::env::var("MAC_RUN_HOST")
        .or_else(|_| std::env::var("HOSTNAME"))
        .unwrap_or_else(|_| "unknown".to_string());
    if comm.is_root() {
        println!(
            "bench_metzger_scour host={} ranks={} decomp={}x{}x{} halo={:?} tag={} turb={:?} pope={} ti={:.3} drag={:?} pgrad={} shields={} two_way={} partial_por={} decouple_detach={} rate_scale={:.2} g={:.2} u_jet={:.1} grid={}x{}x{} sp={:.4} h_bed={:.4} half_win={} severed={} n_free={} z0={:.5} settle[damped={} verify={} damp={:.5} vmax={:.4} vrms={:.4} p_mean={:.1}] couples={} sph/couple={}",
            host, comm.size(), decomp[0], decomp[1], decomp[2], cfg.halo_topology, cfg.common.tag, cfg.turbulence, cfg.pope_round_jet, cfg.ti, cfg.drag_law, cfg.include_pressure_grad,
            shields_cfg.enabled, shields_cfg.apply_cfd_reaction, shields_cfg.partial_porosity_erosion,
            shields_cfg.decouple_pinned_detach_sink, shields_cfg.rate_scale,
            cfg.g_acc, cfg.u_jet, cfg.common.nx, ny, cfg.common.nz, cfg.common.spacing, h_bed,
            cfg.half_window, cfg.common.severed_drag, m0.n_free, z0_bed,
            settle_stats.damped_steps, settle_stats.verify_steps, settle_cfg.effective_damp(),
            settle_stats.max_speed, settle_stats.rms_speed, settle_stats.mean_pressure,
            n_couples, sph_per_couple
        );
    }

    let mut t_sim = 0.0;
    for k in 0..=n_couples {
        if comm.all_reduce_max(t_wall0.elapsed().as_secs_f64()) > cfg.common.max_secs {
            if comm.is_root() {
                println!(
                    "WALL_CAP reached at t={t_sim:.4}s (cap={:.1}s)",
                    cfg.common.max_secs
                );
            }
            break;
        }

        // Export SPH -> CFD
        parent.run(); // runs Export (TickCfd=0, Import, TickSph=0)

        // Sync per-parcel Shields erosion progress (ξ_i) to CfdNs before porosity
        // refresh and RK substeps so partial-parcel porosity erosion and PostFlux
        // two-way momentum extraction see the latest erosion state.
        if shields_cfg.enabled
            && (shields_cfg.apply_cfd_reaction || shields_cfg.partial_porosity_erosion)
        {
            sync_subgrid_shields_progress_to_cfd(&parent);
        }

        // Preserve intrinsic gas state U_intr = U_eps / eps across the quasi-steady
        // porosity update so moving grains do not inject artificial Δp = -(Δε/ε) p_amb
        // pressure shocks into the low-permeability bed between steady refreshes.
        if k > 0 {
            if shields_cfg.enabled && shields_cfg.partial_porosity_erosion {
                refresh_porosity_preserve_intrinsic_partial_erosion_with_scratch(
                    &parent,
                    pcfg,
                    &mut porosity_scratch,
                );
            } else {
                refresh_porosity_preserve_intrinsic_with_scratch(
                    &parent,
                    pcfg,
                    &mut porosity_scratch,
                );
            }
        }

        // Advance CFD to quasi-steady equilibrium for current crater geometry
        let qcfg = if k == 0 { &qs_init_cfg } else { &qs_step_cfg };
        let report = {
            let cell = parent.get_mut_resource(TypeId::of::<SubApps>()).unwrap();
            let mut gd = cell.borrow_mut();
            let subs = gd.downcast_mut::<SubApps>().unwrap();
            advance_subapp_quasi_steady(subs, "cfd", cfg.common.couple_dt, qcfg)
        };

        // Import CFD forces -> SPH
        parent.run();

        // Optional sub-grid grain-scale Shields surface-erosion closure
        let shields_diag = if shields_cfg.enabled {
            apply_subgrid_shields_step(
                &mut parent,
                &shields_cfg,
                cfg.common.couple_dt,
                &mut shields_scratch,
            )
        } else {
            SubgridShieldsDiagnostics::default()
        };

        // Measure & record
        let m = measure_crater(&parent, z0_bed, &crater_cfg);
        let rel_mass_err = (m.mass_free_kg - m_init).abs() / m_init.max(1e-30);
        let (umax, cfd_nan) = max_cfd_speed_and_nan(&parent, &comm);
        let (vmax_sph, sph_nan) = max_sph_speed_and_nan(&parent, &comm);
        let wall_s = t_wall0.elapsed().as_secs_f64();

        if cfd_nan > 0 || sph_nan > 0 {
            let (w_bed, p_stag, max_mut) = measure_jet_diagnostics(&parent, &comm);
            if comm.is_root() {
                eprintln!(
                    "ERROR: non-finite state at k={k} t={t_sim:.5}s cfd_nan={cfd_nan} sph_nan={sph_nan} umax={umax:.2} vmax_sph={vmax_sph:.3} w_bed={w_bed:.2} p_stag={p_stag:.1} max_mut/mu={max_mut:.1} qs_steps={} qs_div={}",
                    report.substeps, report.diverged
                );
            }
            comm.finalize();
            std::process::exit(2);
        }

        if let Some(w) = csv_writer.as_mut() {
            writeln!(
                w,
                "{t_sim:.6},{:.6},{:.6},{:.9},{:.8},{:.3e},{},{:.4},{:.2}",
                m.depth_m,
                m.width_m,
                m.volume_m3,
                m.mass_free_kg,
                rel_mass_err,
                m.n_eroded,
                umax,
                wall_s
            )
            .unwrap();
            let _ = w.flush();
        }
        if comm.is_root() && comm.size() == 1 {
            if let Some(vdir) = cfg.video_dir.as_ref() {
                if k % video_every == 0 || k == n_couples {
                    save_slice_frame(
                        vdir,
                        frame_idx,
                        t_sim,
                        &parent,
                        cfg.common.spacing,
                        cfg.half_window,
                        &m.z_profile_x,
                    );
                    frame_idx += 1;
                }
            }
        }
        if k <= 5 || k % 25 == 0 || k == n_couples {
            let (w_bed, p_stag, max_mut) = measure_jet_diagnostics(&parent, &comm);
            if comm.is_root() {
                println!(
                    "  k={k:4}/{n_couples} t={t_sim:6.3}s d={:5.2}cm W={:5.2}cm V={:6.2}cm3 eroded={:4}/{} umax={:5.1}m/s w_bed={:4.1}m/s p_stag={:5.0}Pa mut/mu={:5.0} vsph={:5.2}m/s qs_steps={} mass_err={:.2e} wall={:.1}s{}",
                    m.depth_m * 100.0,
                    m.width_m * 100.0,
                    m.volume_m3 * 1e6,
                    m.n_eroded,
                    m.n_free,
                    umax,
                    w_bed,
                    p_stag,
                    max_mut,
                    vmax_sph,
                    report.substeps,
                    rel_mass_err,
                    wall_s,
                    if shields_cfg.enabled {
                        let f_mag_mn = (shields_diag.total_sph_force[0].powi(2)
                            + shields_diag.total_sph_force[1].powi(2)
                            + shields_diag.total_sph_force[2].powi(2))
                        .sqrt()
                            * 1e3;
                        let s_mag_mn = (shields_diag.total_cfd_sink[0].powi(2)
                            + shields_diag.total_cfd_sink[1].powi(2)
                            + shields_diag.total_cfd_sink[2].powi(2))
                        .sqrt()
                            * 1e3;
                        format!(
                            " shields[surf={} ero={} det={} tau_max={:.2}Pa tau_cr={:.2}Pa ve={:.3}m/s F={:.1}mN sink={:.1}mN]",
                            shields_diag.n_surface,
                            shields_diag.n_eroding,
                            shields_diag.n_detaching,
                            shields_diag.max_tau_b,
                            shields_diag.min_tau_cr,
                            shields_diag.max_v_e,
                            f_mag_mn,
                            s_mag_mn,
                        )
                    } else {
                        String::new()
                    }
                );
            }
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
        t_sim += cfg.common.couple_dt;
    }

    let m_end = measure_crater(&parent, z0_bed, &crater_cfg);
    let rel_mass_err = (m_end.mass_free_kg - m_init).abs() / m_init.max(1e-30);
    if comm.is_root() {
        println!(
            "DONE ranks={} tag={} t_end={:.3}s d_final={:.3}cm W_final={:.3}cm V_final={:.3}cm3 mass_err={:.3e} wall={:.1}s",
            comm.size(),
            cfg.common.tag,
            t_sim,
            m_end.depth_m * 100.0,
            m_end.width_m * 100.0,
            m_end.volume_m3 * 1e6,
            rel_mass_err,
            t_wall0.elapsed().as_secs_f64()
        );
    }
    comm.finalize();
}
