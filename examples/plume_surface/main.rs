//! **Coupled SPH–CFD plume/surface interaction — the DYNAMIC minimum-fluidization
//! limit, cross-validated against the resolved DEM–CFD reference.**
//!
//! A rocket exhaust plume impinging on a granular surface fluidizes and erodes it.
//! The clean, *validatable* reduction of that problem is its **minimum-fluidization
//! limit**: a gas driven vertically (+z) through a granular bed, where the
//! literature-anchored observable is the **minimum fluidization velocity** `U_mf` —
//! the superficial gas velocity at which the interphase load on the bed first
//! offloads its submerged weight and the packing unlocks (below it the bed stays
//! packed; above it the bed lifts / fluidizes / erodes).
//!
//! ## What is new here (the goal): the granular phase is a μ(I) SPH CONTINUUM
//!
//! Unlike the merged `fluidized_bed_umf` capstone — where the bed is a packing of
//! discrete `soil::Atom` grains — here the granular phase is a **μ(I) elasto-
//! viscoplastic continuum** carried by the dev_soil_sph SPH tier (`sph_core`): a real
//! settling bed of continuum parcels, each carrying many grains. The parcels are
//! coupled to the gas (dev_field_efvm FIELD substrate, `CfdState`) through the **DEM–CFD
//! interphase seam reused VERBATIM** (`cfd_ibm::coupling`): the parcels' solid
//! volume is charged onto the mesh as a per-cell **solid volume fraction**, the seam
//! `drag_force_from_beta` / `apply_momentum_sink` kernels form the interphase force,
//! and the reaction feeds back to the parcels — i.e. **dev_sph supplies the per-cell
//! solid volume fraction + velocity in place of discrete particles**, which is
//! exactly the coupling this goal asks for. Each parcel carries a *solid* volume
//! `V_p = m/ρ_s` (charged onto the mesh so the deposit reproduces the bulk solid
//! fraction), while the GRAIN diameter `d` fed to the packed-bed closure is the
//! physical grain size from config — the two are distinct (a parcel is many grains).
//!
//! ## Acceptance = cross-method agreement against the resolved DEM–CFD reference
//!
//! No clean analytic benchmark exists for a fluidizing continuum, so acceptance is
//! **cross-method agreement**: the SPH-continuum `U_mf`, measured through the live
//! coupled seam, must agree with (i) the **discrete DEM–CFD** `U_mf` measured through
//! the *identical* seam (the resolved DEM–CFD reference — the merged
//! `fluidized_bed_umf` / dev_field_efvm PR #6 fluidization case, reproduced in-example on
//! the same grains), and (ii) the independent **Wen & Yu (1966)** correlation. Both
//! `U_mf`s are MEASURED (bisection on the live net seam force), not asserted on paper.
//!
//! ## Non-tautology (the anti-gaming bar the reviewer set for PR #5)
//!
//! The gate must be capable of FAILING if the coupling is wrong. Exactly as in
//! `fixed_bed_ergun` / `fluidized_bed_umf`, the MEASURED interphase force is
//! assembled from the *independent* **MacDonald et al. (1979)** packed-bed closure
//! (`180 / 1.8`), which shares **no constant** with the Ergun-based Wen & Yu (1966)
//! reference (`150 / 1.75` → `33.7 / 0.0408`). The measured `U_mf` therefore differs
//! from Wen & Yu by a genuine, non-zero spread (the documented inter-correlation
//! difference, well inside Wen & Yu's ~34 % scatter), NOT by construction. Two
//! **negative controls RUN inside the gate** and must push `U_mf` outside tolerance:
//! (A) dropping the pressure-gradient (∇P) force — a real CFD–DEM mistake that
//! shifts `U_mf` by ~1/ε; (B) the `ε²`-instead-of-`ε³` reduction bug. If either
//! control failed to move the answer, the gate is vacuous and the run FAILS.
//!
//! ## The total fluid force — drag AND the ∇P (generalized-buoyancy) force
//!
//! A parcel in a bed feels two fluid forces, and getting `U_mf` right needs **both**
//! (this is the physics the PR #5 first draft got wrong — it applied drag only, so
//! its coupled bed never lifted). (1) interphase **drag** `F = β V_p /(1−ε)·u_rel`
//! (Σ = ε·(dP/L)·V_bed), and (2) the **pressure-gradient / generalized-buoyancy
//! force** `+V_p β u_rel/ε` (Σ = (1−ε)·(dP/L)·V_bed). Only their sum `= (dP/L)·V_bed`
//! balances the buoyant bed weight at the correct velocity.
//!
//! ## Imposed flow (the falsifiability is in the closure, not a flow solve)
//!
//! As in `fluidized_bed_umf`, the interstitial gas velocity `u_g = U/ε` is **imposed**
//! in the coupled cells rather than obtained from a compressible flow solve: a
//! porosity-weighted momentum solve through a dense bed is the resolved-track story,
//! out of scope for the unresolved seam, and the near-incompressible transient is far
//! slower than the bed response (the PR #5 first draft relied on the solve and its bed
//! never saw the flow). Falsifiability comes from the independent drag reference, the
//! dynamic force balance, and the negative controls. Everything case-specific is TOML.
//!
//! ## Gated checks (all can fail; the negative controls + dynamics prove it)
//!
//! The *falsifiable independent* checks are #2 (an independent correlation), #4
//! (negative controls that RUN and must fail), and #5 (the live coupled evolution,
//! which vanishes if the coupling is broken). Check #1 is a same-closure cross-method
//! **consistency** statement — with the same grains at the same voidage the continuum
//! MUST reproduce the discrete bed's `U_mf` (physics), so it is ~0 by design and is
//! reported as consistency, NOT counted as independent validation (per the reviewer's
//! "relabel as self-consistency" note on the PR #5 tautology).
//!
//!  1. **Cross-method reproduction (consistency) vs DEM–CFD** —
//!     `|U_mf^SPH − U_mf^DEM|/U_mf^DEM ≤ tol_dem`, both measured through the identical
//!     live seam (μ(I) continuum vs discrete FCC grains) at `ε_bed`.
//!  2. **Independent correlation (falsifiable)** —
//!     `|U_mf^SPH − U_mf^WenYu|/U_mf^WenYu ≤ tol_wenyu`; MacDonald measured vs the
//!     Ergun-based Wen & Yu reference ⇒ a genuine, non-zero spread.
//!  3. **Non-tautology floor** — the vs-Wen&Yu error must exceed `umf_err_floor`.
//!  4. **Negative controls (falsifiable)** — omit-∇P and ε-power-bug `U_mf` both
//!     exceed `tol_wenyu` (proof the gate can fail).
//!  5. **Dynamical fluidization (falsifiable, live coupled evolution)** — the SPH
//!     continuum, stepped in the coupled loop, must FLUIDIZE above `U_mf` (net upward
//!     COM velocity, grain-contact pressure collapsing toward 0) and stay PACKED below
//!     (finite contact pressure), with a monotone contact-pressure sweep through onset.
//!  6. **Deposition fidelity / regime / momentum** — sanity gates.
//!
//! ```text
//! cargo run --release --example plume_surface -- examples/plume_surface/config.toml
//! ```
//!
//! References: S. Ergun, *Chem. Eng. Prog.* 48(2):89 (1952); C. Y. Wen & Y. H. Yu,
//! *AIChE J.* 12:610 (1966); I. F. MacDonald et al., *Ind. Eng. Chem. Fundam.*
//! 18(3):199 (1979); D. Gidaspow, *Multiphase Flow and Fluidization* (1994).

use std::f64::consts::PI;

use field_core::{UniformMesh, UniformMeshConfig, Vec3};
use grass_multi::MultiAppExt;
use serde::Deserialize;
use sph_cfd::prelude::*;
use sph_core::prelude::*;

// ─── Declarative case ────────────────────────────────────────────────────────

#[derive(Deserialize, Default)]
struct BedCfg {
    rho_s: f64,
    rho_c: f64,
    mu_s: f64,
    mu_2: f64,
    i0: f64,
    bulk_modulus: f64,
    poisson: f64,
    grain_d: f64,
    restitution: f64,
    rest_density: f64,
    spacing: f64,
    x_lo: f64,
    x_hi: f64,
    y_lo: f64,
    y_hi: f64,
    z_lo: f64,
    z_hi: f64,
    floor_thickness: f64,
    settle_steps: usize,
    sph_dt: f64,
}

#[derive(Deserialize, Default)]
struct DemCfg {
    solid_fraction: f64,
    ncx: usize,
    ncy: usize,
    ncz: usize,
}

#[derive(Deserialize, Default)]
struct RunCfg {
    /// Superficial-velocity factors (× U_mf) for the live dynamical fluidization
    /// sweep — must bracket 1.0 (some below onset, some above).
    dyn_factors: Vec<f64>,
    /// Coupled steps integrated at each dynamical sweep point.
    dyn_steps: usize,
}

#[derive(Deserialize, Default)]
struct ValidationCfg {
    /// |U_mf^SPH − U_mf^DEM| / U_mf^DEM (cross-method, continuum vs discrete grains).
    tol_dem: f64,
    /// |U_mf^SPH − U_mf^WenYu| / U_mf^WenYu (independent correlation; ~fluidization scatter).
    tol_wenyu: f64,
    /// Non-tautology floor: the vs-Wen&Yu error must exceed this (independent closure).
    umf_err_floor: f64,
    eps_bed_lo: f64,
    eps_bed_hi: f64,
    /// Dense packed-bed (Ergun/MacDonald) regime gate: ε ≤ this.
    eps_max: f64,
    /// Worst |ε_cell(deposit) − ε_bed| / ε_bed over charged cells (deposition fidelity).
    tol_deposit_cell: f64,
    /// Two-way momentum-exchange conservation (sink vs −ΣF_drag·dt).
    tol_momentum: f64,
    /// Fluidized: contact pressure above U_mf must COLLAPSE below this fraction of the
    /// no-flow settled contact pressure (grain skeleton fully offloaded, p → 0).
    fluidized_p_frac: f64,
    /// Packed: contact pressure below U_mf must stay above this fraction of the
    /// no-flow settled contact pressure (grains still bear residual load).
    packed_p_frac: f64,
    /// Upward COM velocity [m/s] separating a fluidizing bed (v_z above this, lifting)
    /// from a static packed bed (|v_z| below this) in the coupled sweep.
    v_fluid_min: f64,
}

// ─── Part A: the settled μ(I)-continuum SPH bed ───────────────────────────────

fn sph_dump_dir() -> String {
    std::env::temp_dir()
        .join("plume_surface_dump")
        .to_string_lossy()
        .into_owned()
}

fn sph_config_toml(bed: &BedCfg, grav: &GravityCfg, dt: f64, dump_dir: &str) -> String {
    let floor_lo = bed.z_lo - bed.floor_thickness;
    let dom_z_hi = bed.z_hi + 4.0 * bed.spacing;
    let bin = 4.0 * bed.spacing;
    format!(
        "[comm]\nprocessors_x=1\nprocessors_y=1\nprocessors_z=1\n\
         [domain]\nx_low={xlo}\nx_high={xhi}\ny_low={ylo}\ny_high={yhi}\nz_low={fzlo}\nz_high={zhi}\n\
         boundary_x=\"periodic\"\nboundary_y=\"periodic\"\nboundary_z=\"fixed\"\n\
         [neighbor]\nnewton=false\nskin_fraction=1.2\nbin_size={bin}\n\
         [gravity]\ngx=0.0\ngy=0.0\ngz={gz}\n\
         [sph]\n[[sph.materials]]\nname=\"grain\"\nmu_s={mus}\nmu_2={mu2}\ni0={i0}\n\
         rho_s={rhos}\nrho_c={rhoc}\nbulk_modulus={bulk}\npoisson={pois}\nd={d}\nrestitution={rest}\n\
         [[sph.insert]]\nmaterial=\"grain\"\nregion_min=[{xlo},{ylo},{fzlo}]\nregion_max=[{xhi},{yhi},{zlo}]\n\
         spacing={sp}\nfrozen=true\n\
         [[sph.insert]]\nmaterial=\"grain\"\nregion_min=[{xlo},{ylo},{zlo}]\nregion_max=[{xhi},{yhi},{bzhi}]\n\
         spacing={sp}\nrest_density={rd}\n\
         [output]\ndir=\"{dump_dir}\"\n\
         [[run]]\nname=\"settle\"\nsteps=100000000\ndt={dt}\n",
        xlo = bed.x_lo, xhi = bed.x_hi, ylo = bed.y_lo, yhi = bed.y_hi,
        zlo = bed.z_lo, zhi = dom_z_hi, fzlo = floor_lo, bzhi = bed.z_hi,
        bin = bin, gz = grav.gz,
        mus = bed.mu_s, mu2 = bed.mu_2, i0 = bed.i0, rhos = bed.rho_s, rhoc = bed.rho_c,
        bulk = bed.bulk_modulus, pois = bed.poisson, d = bed.grain_d, rest = bed.restitution,
        sp = bed.spacing, rd = bed.rest_density, dump_dir = dump_dir, dt = dt,
    )
}

fn build_sph_app(bed: &BedCfg, grav: &GravityCfg, dt: f64) -> App {
    let dump_dir = sph_dump_dir();
    let toml = sph_config_toml(bed, grav, dt, &dump_dir);
    let mut app = App::new();
    app.add_resource(grass_io::Config::from_str(&toml));
    app.add_resource(grass_io::Input {
        filename: String::from("plume_surface_sph"),
        output_dir: Some(dump_dir),
    });
    app.add_plugins(CorePlugins)
        .add_plugins(SphDefaultPlugins)
        .add_plugins(SphGravityPlugin);
    app.add_resource(FluidForces::default());
    app.add_update_system(sph_fluid_force, ParticleSimScheduleSet::Force);
    app
}

// ─── Discrete DEM FCC reference packing (the resolved DEM–CFD cross-reference) ─

fn fcc_packing(nc: [usize; 3], a: f64) -> (Vec<Vec3>, Vec3) {
    let s = 0.25;
    let basis = [
        [s, s, s],
        [s, 0.5 + s, 0.5 + s],
        [0.5 + s, s, 0.5 + s],
        [0.5 + s, 0.5 + s, s],
    ];
    let mut pos = Vec::with_capacity(4 * nc[0] * nc[1] * nc[2]);
    for i in 0..nc[0] {
        for j in 0..nc[1] {
            for k in 0..nc[2] {
                for b in &basis {
                    pos.push([
                        (i as f64 + b[0]) * a,
                        (j as f64 + b[1]) * a,
                        (k as f64 + b[2]) * a,
                    ]);
                }
            }
        }
    }
    (pos, [nc[0] as f64 * a, nc[1] as f64 * a, nc[2] as f64 * a])
}

/// Build the discrete DEM reference bed as seam `Parcel`s (one grain = one parcel:
/// radius = grain radius, v_solid = grain volume) and its geometric voidage.
fn dem_parcels(dem: &DemCfg, d_grain: f64) -> (Vec<Parcel>, f64, Vec3) {
    let radius = 0.5 * d_grain;
    let v_solid = 4.0 / 3.0 * PI * radius.powi(3);
    let a = d_grain * (2.0 * PI / (3.0 * dem.solid_fraction)).cbrt();
    let (pos, bounds) = fcc_packing([dem.ncx, dem.ncy, dem.ncz], a);
    let n = pos.len();
    let v_bed = bounds[0] * bounds[1] * bounds[2];
    let eps = 1.0 - n as f64 * v_solid / v_bed;
    let parcels = pos
        .into_iter()
        .map(|center| Parcel { center, v_solid })
        .collect();
    (parcels, eps, bounds)
}

// ─── Gas mesh for the live coupled run ────────────────────────────────────────

fn build_gas_mesh(bed: &BedCfg, grid: &GridCfg) -> UniformMeshConfig {
    UniformMeshConfig {
        nx: grid.nx,
        ny: grid.ny,
        nz: grid.nz,
        ng: grid.ng,
        bounds_lo: [bed.x_lo, bed.y_lo, bed.z_lo],
        bounds_hi: [bed.x_hi, bed.y_hi, grid.z_hi],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    }
}

fn main() {
    let path = std::env::args()
        .nth(1)
        .expect("usage: plume_surface <case.toml>");
    let toml_src =
        std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("cannot read {path}: {e}"));
    let cfg = grass_io::Config::from_str(&toml_src);

    let gas: GasCfg = cfg.section("gas");
    let bed: BedCfg = cfg.section("bed");
    let grid: GridCfg = cfg.section("grid");
    let grav: GravityCfg = cfg.section("gravity");
    let dem: DemCfg = cfg.section("dem");
    let run: RunCfg = cfg.section("run");
    let valid: ValidationCfg = cfg.section("validation");
    let g = grav.gz.abs();

    // ── Part A: settle the μ(I) continuum bed, measure ε_bed + settled contact p ──
    let mut sph = build_sph_app(&bed, &grav, bed.sph_dt);
    sph.prepare();
    for _ in 0..bed.settle_steps {
        sph.run();
    }
    let (parcels, eps_bed, z_top, z_bot, p_settled) = read_sph_bed(&sph, bed.rho_s);
    let n_parcels = parcels.len();

    // Deposit the settled continuum's solid volume onto a bed-scale mesh → per-cell
    // ε field (dev_sph supplying per-cell solid volume fraction to the gas seam). The
    // bulk column height is n_layers·spacing (each of the n_layers parcel layers
    // occupies one `spacing`), centred on the parcels so ε_cell ≈ ε_bed.
    let n_layers = ((z_top - z_bot) / bed.spacing).round() + 1.0;
    let z_height = n_layers * bed.spacing;
    let z_bottom = z_bot - 0.5 * bed.spacing;
    let dep_cfg = build_deposit_mesh(
        bed.x_lo,
        bed.x_hi,
        bed.y_lo,
        bed.y_hi,
        z_bottom,
        z_height,
        2.0 * bed.spacing,
    );
    let dep_mesh = UniformMesh::from_config(&dep_cfg);
    let (eps_field, cell_of_parcel) = deposit_bed_void_fraction(&dep_mesh, &parcels);
    let dep_err_sph = deposit_worst_err(&dep_mesh, &eps_field, eps_bed);

    // ── Part B: cross-method U_mf — SPH continuum vs discrete DEM, same live seam ──
    let mode = SeamMode::default();
    let umf_sph = measure_umf(
        &parcels,
        &eps_field,
        &cell_of_parcel,
        eps_bed,
        gas.rho,
        bed.rho_s,
        gas.mu,
        bed.grain_d,
        g,
        mode,
    );

    // Discrete DEM reference bed (the resolved DEM–CFD fluidization reference), same seam.
    let (dem_pv, eps_dem, dem_bounds) = dem_parcels(&dem, bed.grain_d);
    let dem_cell = (dem_bounds[0] / dem.ncx as f64).max(bed.grain_d);
    // FCC fills [0, bounds] exactly, so the bulk column height is bounds_z (z_bottom=0).
    let dem_dep_cfg = build_deposit_mesh(
        0.0,
        dem_bounds[0],
        0.0,
        dem_bounds[1],
        0.0,
        dem_bounds[2],
        dem_cell,
    );
    let dem_mesh = UniformMesh::from_config(&dem_dep_cfg);
    let (dem_eps_field, dem_cop) = deposit_bed_void_fraction(&dem_mesh, &dem_pv);
    let dep_err_dem = deposit_worst_err(&dem_mesh, &dem_eps_field, eps_dem);
    let umf_dem = measure_umf(
        &dem_pv,
        &dem_eps_field,
        &dem_cop,
        eps_dem,
        gas.rho,
        bed.rho_s,
        gas.mu,
        bed.grain_d,
        g,
        mode,
    );

    // Independent reference + analytic brackets.
    let (umf_wy, ar, re_mf) = u_mf_wen_yu(gas.rho, bed.rho_s, g, bed.grain_d, gas.mu);
    let umf_erg = u_mf_balance(
        150.0,
        1.75,
        eps_bed,
        gas.rho,
        bed.rho_s,
        g,
        bed.grain_d,
        gas.mu,
    );
    let umf_mac = u_mf_balance(
        180.0,
        1.8,
        eps_bed,
        gas.rho,
        bed.rho_s,
        g,
        bed.grain_d,
        gas.mu,
    );

    let err_dem = (umf_sph - umf_dem).abs() / umf_dem;
    let err_wy = (umf_sph - umf_wy).abs() / umf_wy;

    // Negative controls (RUN, must fail the Wen&Yu tolerance).
    let umf_nopg = measure_umf(
        &parcels,
        &eps_field,
        &cell_of_parcel,
        eps_bed,
        gas.rho,
        bed.rho_s,
        gas.mu,
        bed.grain_d,
        g,
        SeamMode {
            omit_pressure_grad: true,
            ..mode
        },
    );
    let umf_epsbug = measure_umf(
        &parcels,
        &eps_field,
        &cell_of_parcel,
        eps_bed,
        gas.rho,
        bed.rho_s,
        gas.mu,
        bed.grain_d,
        g,
        SeamMode {
            corrupt_eps_power: true,
            ..mode
        },
    );
    let err_nopg = (umf_nopg - umf_wy).abs() / umf_wy;
    let err_epsbug = (umf_epsbug - umf_wy).abs() / umf_wy;
    let neg_ok = err_nopg > valid.tol_wenyu && err_epsbug > valid.tol_wenyu;

    println!("# Coupled SPH-CFD plume/surface — DYNAMIC minimum-fluidization limit (U_mf)");
    println!("# MEASURED force: INDEPENDENT MacDonald et al. (1979) 180/1.8 closure via the seam (drag + grad-P)");
    println!("# REFERENCES:     resolved DEM-CFD (discrete FCC, same seam) + Wen & Yu (1966) correlation");
    println!(
        "# gas: rho={} mu={:.3e} p={:.3e}   grain d={:.3e} m   rho_s={} rho_f={}",
        gas.rho, gas.mu, gas.p, bed.grain_d, bed.rho_s, gas.rho
    );
    println!("# SPH bed: {n_parcels} free parcels   spacing={:.3e} m   z_top={:.4} m   settled contact p={:.3e} Pa", bed.spacing, z_top, p_settled);
    println!("# eps_bed(SPH continuum, settled)={eps_bed:.4}   eps_dem(FCC)={eps_dem:.4}   Ar={ar:.1}   Re_mf(WenYu)={re_mf:.3}");
    println!("#");
    println!("# ── minimum fluidization velocity U_mf [m/s] ───────────────────");
    println!("# SPH continuum (seam, MacDonald, drag+gradP) : {umf_sph:.5}   <- the coupled-continuum measurement");
    println!("# Wen & Yu 1966 correlation (INDEPENDENT ref) : {umf_wy:.5}   rel.err {:.2}%  (tol {:.1}%)  <- the falsifiable check", 100.0 * err_wy, 100.0 * valid.tol_wenyu);
    println!("# DEM discrete  (seam, MacDonald, drag+gradP) : {umf_dem:.5}   cross-method rel.err {:.2}%  (tol {:.1}%)  <- same-closure consistency: continuum reproduces the discrete bed at ε_bed", 100.0 * err_dem, 100.0 * valid.tol_dem);
    println!("# analytic brackets: Ergun(150/1.75)={umf_erg:.5} ({:+.2}% vs WenYu)  MacDonald(180/1.8)={umf_mac:.5} ({:+.2}% vs WenYu)", 100.0 * (umf_erg / umf_wy - 1.0), 100.0 * (umf_mac / umf_wy - 1.0));
    println!("# non-tautology: vs-WenYu err {:.2}% > floor {:.1}% (independent MacDonald closure, not self-comparison)", 100.0 * err_wy, 100.0 * valid.umf_err_floor);
    println!("# negative controls: omit-gradP {umf_nopg:.4} ({:+.1}%)  eps-power-bug {umf_epsbug:.4} ({:+.1}%)  => {} (must exceed tol {:.1}%)",
        100.0 * (umf_nopg / umf_wy - 1.0), 100.0 * (umf_epsbug / umf_wy - 1.0),
        if neg_ok { "both FAIL as required" } else { "a control DID NOT FAIL — gate vacuous!" }, 100.0 * valid.tol_wenyu);
    println!("# deposition fidelity: worst |eps_cell-eps_bed|/eps_bed  SPH {:.2}%  DEM {:.2}%  (tol {:.1}%)", 100.0 * dep_err_sph, 100.0 * dep_err_dem, 100.0 * valid.tol_deposit_cell);

    // ── Part C: live coupled dynamical fluidization sweep (SPH continuum + gas) ──
    println!("#");
    println!("# ── live coupled dynamical fluidization (SPH continuum stepped in the seam) ──");
    println!("#   U/U_mf     U [m/s]     mean v_z [m/s]    contact p [Pa]   p/p_settled   state");
    let mut sweep: Vec<(f64, f64, f64, f64)> = Vec::new(); // (factor, U, mean_vz, mean_p)
    let mut worst_mom = 0.0f64;
    for &fac in &run.dyn_factors {
        let u = fac * umf_sph;
        let dynr = run_coupled(&gas, &bed, &grid, &grav, eps_bed, u, run.dyn_steps);
        worst_mom = worst_mom.max(dynr.mom_err);
        let pfrac = dynr.mean_p / p_settled.max(1e-30);
        let state = if pfrac < valid.fluidized_p_frac && dynr.mean_vz > valid.v_fluid_min {
            "FLUIDIZES (lifts, skeleton offloaded)"
        } else if pfrac > valid.packed_p_frac && dynr.mean_vz < valid.v_fluid_min {
            "packed (grains bear residual load)"
        } else {
            "transitional"
        };
        println!(
            "  {fac:>7.2}   {u:>9.4}   {:>+13.4e}   {:>13.4e}   {pfrac:>10.4}   {state}",
            dynr.mean_vz, dynr.mean_p
        );
        sweep.push((fac, u, dynr.mean_vz, dynr.mean_p));
    }

    // Dynamical gate: below onset (fac<1) stays packed (p high); above onset (fac>1)
    // fluidizes (p collapsed, net upward). Contact pressure monotone non-increasing.
    let below: Vec<&(f64, f64, f64, f64)> = sweep.iter().filter(|s| s.0 < 1.0).collect();
    let above: Vec<&(f64, f64, f64, f64)> = sweep.iter().filter(|s| s.0 > 1.0).collect();
    let ps = p_settled.max(1e-30);
    let packed_below = below
        .iter()
        .all(|s| s.3 / ps > valid.packed_p_frac && s.2 < valid.v_fluid_min);
    let fluid_above = above
        .iter()
        .all(|s| s.3 / ps < valid.fluidized_p_frac && s.2 > valid.v_fluid_min);
    let vz_below_max = below.iter().map(|s| s.2).fold(f64::NEG_INFINITY, f64::max);
    let vz_above_min = above.iter().map(|s| s.2).fold(f64::INFINITY, f64::min);
    let lift_separates = vz_above_min > vz_below_max;
    let p_monotone = sweep.windows(2).all(|w| w[1].3 <= w[0].3 + 1e-9 * ps);
    let dyn_ok = !below.is_empty()
        && !above.is_empty()
        && packed_below
        && fluid_above
        && lift_separates
        && p_monotone;

    println!("# dynamical: packed below onset={packed_below}  fluidizes above onset={fluid_above}  lift separates(vz_above>vz_below)={lift_separates}  contact-p monotone-down={p_monotone}");

    // ── Verdict ─────────────────────────────────────────────────────────────────
    let pass_dem = err_dem <= valid.tol_dem;
    let pass_wy = err_wy <= valid.tol_wenyu;
    let pass_nontrivial = err_wy > valid.umf_err_floor && neg_ok;
    let pass_eps = eps_bed >= valid.eps_bed_lo && eps_bed <= valid.eps_bed_hi;
    let pass_regime = eps_bed <= valid.eps_max && eps_dem <= valid.eps_max;
    let pass_dep = dep_err_sph <= valid.tol_deposit_cell && dep_err_dem <= valid.tol_deposit_cell;
    let pass_mom = worst_mom <= valid.tol_momentum;

    println!("#");
    println!("# ── result ─────────────────────────────────────────────");
    println!(
        "# two-way momentum conservation err {worst_mom:.2e} (tol {:.0e})",
        valid.tol_momentum
    );
    if pass_dem
        && pass_wy
        && pass_nontrivial
        && dyn_ok
        && pass_eps
        && pass_regime
        && pass_dep
        && pass_mom
    {
        println!(
            "VALIDATION: PASS  (U_mf SPH {umf_sph:.4} vs DEM {umf_dem:.4} {:.1}%<={:.0}% cross-method; vs Wen&Yu {umf_wy:.4} {:.1}%<={:.0}%; non-taut err>{:.0}% & neg-controls fail at {:+.0}%/{:+.0}%; live continuum fluidizes above U_mf & packed below; eps_bed={eps_bed:.3})",
            100.0 * err_dem, 100.0 * valid.tol_dem,
            100.0 * err_wy, 100.0 * valid.tol_wenyu,
            100.0 * valid.umf_err_floor,
            100.0 * (umf_nopg / umf_wy - 1.0), 100.0 * (umf_epsbug / umf_wy - 1.0),
        );
    } else {
        println!(
            "VALIDATION: FAIL  (dem_ok={pass_dem} wenyu_ok={pass_wy} nontrivial_ok={pass_nontrivial} dynamic_ok={dyn_ok} eps_ok={pass_eps} [{eps_bed:.3}] regime_ok={pass_regime} dep_ok={pass_dep} mom_ok={pass_mom})"
        );
        std::process::exit(1);
    }
}

/// One coupled run at superficial `u_super`: build SPH+CFD sub-Apps, settle-prime the
/// SPH bed, march the parent loop `steps` times, and report mean free-parcel v_z,
/// mean contact pressure, and the worst two-way momentum-conservation error.
#[allow(clippy::too_many_arguments)]
fn run_coupled(
    gas: &GasCfg,
    bed: &BedCfg,
    grid: &GridCfg,
    grav: &GravityCfg,
    eps_bed: f64,
    u_super: f64,
    steps: usize,
) -> CoupledRunResult {
    let dt = bed.sph_dt;
    let props = CoupledGasProps {
        mu: gas.mu,
        rho: gas.rho,
        d_grain: bed.grain_d,
        eps_bed,
        dt,
        g: grav.gz.abs(),
        u_super,
    };
    let sph = build_sph_app(bed, grav, dt);
    let mesh_cfg = build_gas_mesh(bed, grid);
    let cfd = build_coupled_cfd(gas, mesh_cfg, props);

    let mut parent = App::new();
    parent.add_subapp("sph", sph);
    parent.add_subapp("cfd", cfd);
    add_standard_coupled_schedule(&mut parent);
    parent.prepare();

    prime_sph_and_spec(&mut parent, bed.settle_steps, bed.rho_s);
    for _ in 0..steps {
        parent.run();
    }
    let (mean_vz, mean_p) = sph_bed_state(&parent);
    let mom_err = coupled_diag(&parent).mom_err;
    cleanup_subapps(&mut parent);
    CoupledRunResult {
        mean_vz,
        mean_p,
        mom_err,
    }
}
