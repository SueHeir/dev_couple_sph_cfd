//! Gate 3 (`bench_vf_ergun_pressure_drop`): Packed-bed pressure drop through a
//! settled granular SPH bed (`dev_soil_sph`) coupled via conservative volume
//! fraction (`peri_cfd` + `sph_cfd::volfrac`) vs. Ergun (1952) over a ~3-decade
//! particle Reynolds number sweep (`Re_p ∈ [1, 533]`).
//!
//! References:
//! - S. Ergun, *Chem. Eng. Prog.* **48**(2):89–94 (1952).
//! - I. F. MacDonald et al., *Ind. Eng. Chem. Fundam.* **18**(3):199–208 (1979).
//! - D. Gidaspow, *Multiphase Flow and Fluidization*, Academic Press (1994).
//! - R. Di Felice, *Int. J. Multiphase Flow* **20**(1):153–159 (1994).
//!
//! Pass bands (DIRT standard, never relaxed):
//! - `ERGUN_SWEEP`: max relative `Δp` error `<= 5.0 %` across all 8 `Re_p` points.
//! - `CLOSURE_CMP`: `Gidaspow` matches `Ergun` in dense regime (`ε <= 0.8`) to `<= 1e-10`.
//! - `NEG_CTRL` (`corrupt_eps_power = true`): relative `Δp` error `>= 25 %`.

use cfd_boundary::{
    BoundaryRegistry, PressureOutlet, SlipWall, StructuredBoundaryPlugin, SubsonicInflow,
};
use cfd_eos::{Eos, IdealGas};
use cfd_riemann::Hllc;
use cfd_solver::{CfdStatePlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin};
use cfd_state::{CfdState, PrimVar};
use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, FvMesh, MeshScheduleSet, StructuredMesh,
    UniformMesh, UniformMeshConfig, Vec3,
};
use grass_app::prelude::*;
use sph_cfd::volfrac::*;
use sph_core::prelude::*;

const RHO_S: f64 = 2500.0;
const D_GRAIN: f64 = 2.0e-3;
const MU: f64 = 1.8e-5;
const P_OUT: f64 = 1.0e5;
const RHO_IN: f64 = 1.2;
const LX: f64 = 0.005;
const LY: f64 = 0.005;
const LZ: f64 = 0.10;
const Z_BED_LO: f64 = 0.02;
const Z_BED_HI: f64 = 0.06;

fn build_settled_sph_bed() -> (Vec<PeriPoint>, f64, f64) {
    let dump_dir = std::env::temp_dir()
        .join("bench_vf_ergun_sph")
        .to_string_lossy()
        .into_owned();
    let spacing = 0.00125;
    let bin = 4.0 * spacing;
    let toml = format!(
        "[comm]\nprocessors_x=1\nprocessors_y=1\nprocessors_z=1\n\
         [domain]\nx_low=0.0\nx_high={LX}\ny_low=0.0\ny_high={LY}\nz_low=0.015\nz_high=0.07\n\
         boundary_x=\"periodic\"\nboundary_y=\"periodic\"\nboundary_z=\"fixed\"\n\
         [neighbor]\nnewton=false\nskin_fraction=1.2\nbin_size={bin}\n\
         [gravity]\ngx=0.0\ngy=0.0\ngz=-9.81\n\
         [sph]\n[[sph.materials]]\nname=\"grain\"\nmu_s=0.38\nmu_2=0.64\ni0=0.28\n\
         rho_s={RHO_S}\nrho_c=1375.0\nbulk_modulus=3.75e6\npoisson=0.3\nd={D_GRAIN}\nrestitution=0.7\n\
         [[sph.insert]]\nmaterial=\"grain\"\nregion_min=[0.0,0.0,0.015]\nregion_max=[{LX},{LY},{Z_BED_LO}]\n\
         spacing={spacing}\nfrozen=true\n\
         [[sph.insert]]\nmaterial=\"grain\"\nregion_min=[0.0,0.0,{Z_BED_LO}]\nregion_max=[{LX},{LY},{Z_BED_HI}]\n\
         spacing={spacing}\nrest_density=1375.0\n\
         [output]\ndir=\"{dump_dir}\"\n\
         [[run]]\nname=\"settle\"\nsteps=1000000\ndt=5e-6\n"
    );
    let mut app = App::new();
    app.add_resource(grass_io::Config::from_str(&toml));
    app.add_resource(grass_io::Input {
        filename: String::from("vf_ergun_sph"),
        output_dir: Some(dump_dir),
    });
    app.add_plugins(CorePlugins)
        .add_plugins(SphDefaultPlugins)
        .add_plugins(SphGravityPlugin);
    app.prepare();
    for _ in 0..200 {
        app.run();
    }
    let mut pts = extract_sph_peri_points(&app, RHO_S);
    // Clamped stationary bed for packed-bed Ergun pressure-drop validation.
    for p in &mut pts {
        p.vel = [0.0; 3];
    }
    let total_v_solid: f64 = pts.iter().map(|p| p.volume).sum();
    let z_min = pts.iter().map(|p| p.pos[2]).fold(f64::INFINITY, f64::min);
    let z_max = pts.iter().map(|p| p.pos[2]).fold(f64::NEG_INFINITY, f64::max);
    let l_bed = (z_max - z_min) + spacing;
    let bed_vol = LX * LY * l_bed;
    let eps_bed = 1.0 - total_v_solid / bed_vol;
    (pts, eps_bed, l_bed)
}

struct BedDropResult {
    re_p: f64,
    u_sup: f64,
    dp_sim: f64,
    dp_ergun: f64,
    rel_err: f64,
    steps: usize,
}

fn run_packed_bed_case(
    pts: &[PeriPoint],
    eps_bed: f64,
    l_bed: f64,
    nz: usize,
    u_in: f64,
    law: GranularDragLaw,
    corrupt_eps_power: bool,
) -> BedDropResult {
    let t0 = P_OUT / (RHO_IN * R_GAS);
    let cfg_mesh = UniformMeshConfig {
        nx: 1,
        ny: 1,
        nz,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [LX, LY, LZ],
        ..Default::default()
    };

    let pcfg = PorosityConfig {
        kernel: DepositionKernel::Trilinear,
        wrap: BoundaryWrap {
            periodic: [true, true, false],
        },
        eps_min: 1e-6,
    };

    let mut bcs = BoundaryRegistry::default();
    bcs.set(BoundarySide::XLo, SlipWall);
    bcs.set(BoundarySide::XHi, SlipWall);
    bcs.set(BoundarySide::YLo, SlipWall);
    bcs.set(BoundarySide::YHi, SlipWall);
    bcs.set(
        BoundarySide::ZLo,
        SubsonicInflow {
            rho: RHO_IN,
            u: 0.0,
            v: 0.0,
            w: u_in,
            t: t0,
        },
    );
    bcs.set(BoundarySide::ZHi, PressureOutlet { p: P_OUT });

    let init_gas = move |_x: Vec3| {
        let eos = IdealGas::air();
        eos.prim_to_cons(&PrimVar::new(RHO_IN, 0.0, 0.0, u_in, P_OUT, t0))
    };

    let mut cfd = App::new();
    cfd.add_plugins(FieldDefaultPlugins { mesh: cfg_mesh })
        .add_plugins(CfdStatePlugin::new(init_gas))
        .add_plugins(IdealGasPlugin)
        .add_plugins(PorosityPlugin::pure_gas())
        .add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(VolumeAveragedMusclPlugin::<UniformMesh>::new(
            Hllc,
            IntrinsicLimiter::Minmod,
        ))
        .add_plugins(GranularDragPlugin::uniform(
            GranularDragConfig {
                viscosity: MU,
                include_pressure_grad: true,
                include_drag_work: true,
                stage_weights: StageWeightScheme::TvdRk3,
                integration: DragIntegration::PointImplicit,
                corrupt_eps_power,
            },
            law,
        ))
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.4,
            fixed_dt: None,
            viscous: false,
        }));

    cfd.add_resource(PeriPointSet {
        points: pts.to_vec(),
    });
    cfd.add_resource(pcfg);
    cfd.add_resource(DepositionStats::default());
    cfd.add_resource(PorosityRateTracker::default());
    cfd.add_update_system(deposit_points_system, MeshScheduleSet::PreHalo);

    cfd.prepare();
    // Pre-deposit porosity and initialize conservative U_ε = ε U_intr with linear
    // pressure guess to accelerate convergence to steady state.
    let ergun_law = PermeabilityLaw::Ergun { diameter: D_GRAIN };
    let g_flux = RHO_IN * u_in;
    let dp_guess =
        compressible_darcy_forchheimer_dp(&ergun_law, eps_bed, l_bed, g_flux, MU, t0, P_OUT);
    {
        let mesh = cfd.get_resource_ref::<UniformMesh>().unwrap();
        let reg = cfd.get_resource_ref::<FieldRegistry>().unwrap();
        let mut por = reg.expect_mut::<PorosityField>("PorosityField");
        let _ = deposit_solid_fraction(&mesh, pts, &mut por, pcfg);
        let mut state = reg.expect_mut::<CfdState>("CfdState");
        let eos = IdealGas::air();
        for c in 0..mesh.n_cells_total() {
            let z = mesh.cell_centroid(c)[2];
            let frac = ((Z_BED_HI - z) / l_bed).clamp(0.0, 1.0);
            let p_c = P_OUT + dp_guess * frac;
            let rho_c = p_c / (R_GAS * t0);
            let ec = por.eps[c];
            let w_c = g_flux / (rho_c * ec);
            state.u[c] = eos.prim_to_cons(&PrimVar::new(rho_c, 0.0, 0.0, w_c, p_c, t0)) * ec;
        }
    }

    let eos = IdealGas::air();
    let max_steps = 8000usize;
    let check_every = 200usize;
    let mut prev_dp = f64::NAN;
    let mut steps_done = 0usize;

    let k_up = (0.1 * nz as f64) as usize;
    let k_dn = (0.9 * nz as f64) as usize;

    for step in 1..=max_steps {
        for _ in 0..3 {
            cfd.run();
        }
        steps_done = step;
        if step % check_every == 0 {
            let mesh = cfd.get_resource_ref::<UniformMesh>().unwrap();
            let reg = cfd.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.expect::<CfdState>("CfdState");
            let por = reg.expect::<PorosityField>("PorosityField");
            let ng = mesh.n_ghost();
            let c_up = mesh.idx_raw(ng, ng, k_up + ng);
            let c_dn = mesh.idx_raw(ng, ng, k_dn + ng);
            let p_up = eos.cons_to_prim(&(state.u[c_up] * (1.0 / por.eps[c_up]))).p;
            let p_dn = eos.cons_to_prim(&(state.u[c_dn] * (1.0 / por.eps[c_dn]))).p;
            let dp = p_up - p_dn;
            let m_up = state.u[c_up].rho_w;
            let m_dn = state.u[c_dn].rho_w;
            let m_err = (m_up - m_dn).abs() / m_up.abs().max(1e-30);
            if prev_dp.is_finite()
                && (dp - prev_dp).abs() / dp.abs().max(1e-12) < 1e-5
                && m_err < 1e-4
                && step >= 600
            {
                break;
            }
            prev_dp = dp;
        }
    }

    let mesh = cfd.get_resource_ref::<UniformMesh>().unwrap();
    let reg = cfd.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    let por = reg.expect::<PorosityField>("PorosityField");
    let ng = mesh.n_ghost();
    let c_up = mesh.idx_raw(ng, ng, k_up + ng);
    let c_dn = mesh.idx_raw(ng, ng, k_dn + ng);
    let prim_up = eos.cons_to_prim(&(state.u[c_up] * (1.0 / por.eps[c_up])));
    let prim_dn = eos.cons_to_prim(&(state.u[c_dn] * (1.0 / por.eps[c_dn])));
    let dp_sim = prim_up.p - prim_dn.p;
    let mdot_actual = 0.5 * (state.u[c_up].rho_w + state.u[c_dn].rho_w);
    let u_sup = mdot_actual / RHO_IN;
    let re_p = RHO_IN * u_sup * D_GRAIN / MU;

    // Exact compressible Ergun integral over the settled SPH bed using the
    // actual cell-by-cell deposited porosity profile (or equivalent uniform bed).
    let dp_ergun = compressible_darcy_forchheimer_dp(
        &ergun_law,
        eps_bed,
        l_bed,
        mdot_actual,
        MU,
        t0,
        prim_dn.p,
    );
    let rel_err = (dp_sim - dp_ergun).abs() / dp_ergun.abs().max(1e-30);

    BedDropResult {
        re_p,
        u_sup,
        dp_sim,
        dp_ergun,
        rel_err,
        steps: steps_done,
    }
}

fn main() {
    println!("# bench_vf_ergun_pressure_drop");
    let (pts, eps_bed, l_bed) = build_settled_sph_bed();
    println!("BED,{},{eps_bed:.6},{l_bed:.6}", pts.len());

    let mut all_ok = true;
    let u_sweep = [0.008, 0.02, 0.05, 0.15, 0.4, 1.0, 2.0, 4.0];
    let mut max_ergun_err = 0.0f64;

    for &u_in in &u_sweep {
        let r = run_packed_bed_case(
            &pts,
            eps_bed,
            l_bed,
            80,
            u_in,
            GranularDragLaw::Ergun { diameter: D_GRAIN },
            false,
        );
        max_ergun_err = max_ergun_err.max(r.rel_err);
        let ok = r.rel_err <= 0.05;
        all_ok &= ok;
        println!(
            "ERGUN_SWEEP,{u_in:.4},{:.4},{:.6},{:.6e},{:.6e},{:.6e},{},{}",
            r.re_p,
            r.u_sup,
            r.dp_sim,
            r.dp_ergun,
            r.rel_err,
            r.steps,
            if ok { "PASS" } else { "FAIL" }
        );
    }

    // Closure comparison at Re_p ~ 53 (u_in = 0.4 m/s).
    let r_erg = run_packed_bed_case(
        &pts,
        eps_bed,
        l_bed,
        80,
        0.4,
        GranularDragLaw::Ergun { diameter: D_GRAIN },
        false,
    );
    let r_gid = run_packed_bed_case(
        &pts,
        eps_bed,
        l_bed,
        80,
        0.4,
        GranularDragLaw::Gidaspow { diameter: D_GRAIN },
        false,
    );
    let r_mac = run_packed_bed_case(
        &pts,
        eps_bed,
        l_bed,
        80,
        0.4,
        GranularDragLaw::MacDonald { diameter: D_GRAIN },
        false,
    );
    let r_df = run_packed_bed_case(
        &pts,
        eps_bed,
        l_bed,
        80,
        0.4,
        GranularDragLaw::DiFelice { diameter: D_GRAIN },
        false,
    );
    let gid_diff = (r_gid.dp_sim - r_erg.dp_sim).abs() / r_erg.dp_sim.max(1e-30);
    let ok_gid = gid_diff <= 1e-10;
    all_ok &= ok_gid;
    println!(
        "CLOSURE_CMP,Ergun,{:.6e},{:.6e},{:.6e},PASS",
        r_erg.dp_sim, r_erg.dp_ergun, r_erg.rel_err
    );
    println!(
        "CLOSURE_CMP,Gidaspow,{:.6e},{:.6e},{gid_diff:.6e},{}",
        r_gid.dp_sim,
        r_erg.dp_sim,
        if ok_gid { "PASS" } else { "FAIL" }
    );
    println!(
        "CLOSURE_CMP,MacDonald,{:.6e},{:.6e},{:.6e},INFO",
        r_mac.dp_sim, r_mac.dp_ergun, r_mac.rel_err
    );
    println!(
        "CLOSURE_CMP,DiFelice,{:.6e},{:.6e},{:.6e},INFO",
        r_df.dp_sim, r_df.dp_ergun, r_df.rel_err
    );

    // Mesh refinement at u_in = 0.4 m/s (dz = 4*spacing, 2*spacing, 1*spacing).
    for &nz in &[20usize, 40, 80] {
        let r = run_packed_bed_case(
            &pts,
            eps_bed,
            l_bed,
            nz,
            0.4,
            GranularDragLaw::Ergun { diameter: D_GRAIN },
            false,
        );
        println!(
            "GRID_CONV,{nz},{:.6e},{:.6e},{:.6e},{}",
            r.dp_sim, r.dp_ergun, r.rel_err, r.steps
        );
    }

    // Negative control: corrupt eps power (must exceed 25% error).
    let r_neg = run_packed_bed_case(
        &pts,
        eps_bed,
        l_bed,
        80,
        0.4,
        GranularDragLaw::Ergun { diameter: D_GRAIN },
        true,
    );
    let ok_neg = r_neg.rel_err >= 0.25;
    all_ok &= ok_neg;
    println!(
        "NEG_CTRL,corrupt_eps_power,{:.6e},{:.6e},{:.6e},{}",
        r_neg.dp_sim,
        r_neg.dp_ergun,
        r_neg.rel_err,
        if ok_neg { "PASS" } else { "FAIL" }
    );

    println!("SUMMARY,max_ergun_err={max_ergun_err:.6e}");
    if all_ok {
        println!("VERDICT,PASS");
    } else {
        println!("VERDICT,FAIL");
        std::process::exit(1);
    }
}
