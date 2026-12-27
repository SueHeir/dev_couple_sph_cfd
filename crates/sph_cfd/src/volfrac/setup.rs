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
//! - [`coupled_mass_inventory`]: intact bed, eroded ejecta and gas mass of a
//!   coupled parent App.
//! - [`SphBedConfig`] / [`SphBedMaterial`] / [`build_sph_bed_app`]:
//!   declarative builder for μ(I) granular SPH bed sub-Apps.
//! - [`RunArgs`] / [`parse_args`] / [`parse_args_with`]: shared CLI argument
//!   struct and parser for volume-fraction PSI benchmarks.

use std::any::TypeId;
use std::path::PathBuf;

use cfd_state::{CfdState, SolidMask};
use cfd_turbulence::SstState;
#[cfg(feature = "mpi-routing")]
use field_core::UniformMeshConfig;
use field_core::{FieldRegistry, FvMesh, StructuredMesh, UniformMesh};
use grass_app::prelude::*;
#[cfg(feature = "mpi-routing")]
use grass_mpi::CommResource;
use grass_multi::SubApps;
use sph_core::prelude::*;

#[cfg(feature = "mpi-routing")]
use super::{deposit_solid_fraction_mpi, GlobalUniformGrid, MpiCouplingBuffers};
use super::{
    deposit_solid_fraction, for_each_free_parcel, inspect_subapp_resource, read_subapp_resource,
    DepositionKernel, PeriPoint, PeriPointSet, PorosityConfig, PorosityField, PorosityRateTracker,
    SphPartialErosion,
    SphVolFracSpec,
};

/// Reusable buffer for allocation-free porosity refreshes.
#[derive(Clone, Debug, Default)]
pub struct PorosityRefreshScratch {
    /// Cell porosity `ε_old` before re-depositing the solid fraction.
    pub eps_old: Vec<f64>,
}

impl PorosityRefreshScratch {
    /// Pre-allocate for `n_cells` CFD cells.
    pub fn with_capacity(n_cells: usize) -> Self {
        Self {
            eps_old: Vec::with_capacity(n_cells),
        }
    }
}

/// What one porosity refresh added to this rank's owned cells (negative = removed).
///
/// Holding the intrinsic gas state fixed while the void grows takes gas from outside
/// the box, so a closed gas budget must include these terms.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct PorosityRefreshBalance {
    /// Deposited solid volume added \[m³\].
    pub solid_volume_added: f64,
    /// Gas mass added \[kg\].
    pub gas_mass_added: f64,
    /// Gas total energy added \[J\].
    pub gas_energy_added: f64,
}

/// Rank-local solid and gas mass of a coupled parent App.
///
/// `intact_kg + eroded_kg` is the free SPH mass. Eroded mass stays on its parcel as
/// ejecta that occupies no gas volume, and rejoins the bed if its progress resets.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct CoupledMassInventory {
    /// Solid mass that the gas sees as bed \[kg\].
    pub intact_kg: f64,
    /// Solid mass eroded from the bed but still carried by its parcel \[kg\].
    pub eroded_kg: f64,
    /// Gas mass in owned cells \[kg\].
    pub gas_kg: f64,
}

/// Measure the [`CoupledMassInventory`] of an App built by [`super::couple_sph_cfd_volfrac`].
pub fn coupled_mass_inventory(parent: &App) -> CoupledMassInventory {
    let mut inv = CoupledMassInventory::default();
    inspect_subapp_resource(parent, "sph", |atoms: &Atom| {
        inspect_subapp_resource(parent, "sph", |reg: &AtomDataRegistry| {
            let spec: SphVolFracSpec = read_subapp_resource(parent, "sph");
            let sph = reg.expect::<SphAtom>("SphAtom");
            for_each_free_parcel(atoms, reg, spec.rho_s, spec.partial_erosion, |i, p| {
                let intact = p.volume * spec.rho_s;
                inv.intact_kg += intact;
                inv.eroded_kg += sph.particle_mass[i] - intact;
            });
        });
    });
    inspect_subapp_resource(parent, "cfd", |mesh: &UniformMesh| {
        inspect_subapp_resource(parent, "cfd", |reg: &FieldRegistry| {
            let state = reg.expect::<CfdState>("CfdState");
            for c in (0..mesh.n_cells_total()).filter(|&c| mesh.is_local_cell(c)) {
                inv.gas_kg += state.u[c].rho * mesh.cell_volume(c);
            }
        });
    });
    inv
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
            let fallback_grid = || {
                if comm.size() <= 1 {
                    return GlobalUniformGrid::from_serial_mesh(mesh);
                }
                let cfg_cell = cfd_sub
                    .resource_cell(TypeId::of::<UniformMeshConfig>())
                    .expect("a decomposed deposit needs UniformMeshConfig or a global grid")
                    .borrow();
                GlobalUniformGrid::from_mesh_config(
                    cfg_cell
                        .downcast_ref::<UniformMeshConfig>()
                        .expect("UniformMeshConfig downcast failed"),
                )
            };
            if let Some(bufs_cell) = cfd_sub.resource_cell(TypeId::of::<MpiCouplingBuffers>()) {
                let mut bufs_b = bufs_cell.borrow_mut();
                let mpi_bufs = bufs_b
                    .downcast_mut::<MpiCouplingBuffers>()
                    .expect("MpiCouplingBuffers downcast failed");
                let global = mpi_bufs.global_grid.clone().unwrap_or_else(fallback_grid);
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
            let global = fallback_grid();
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

fn owned_solid_volume(mesh: &UniformMesh, por: &PorosityField) -> f64 {
    (0..mesh.n_cells_total())
        .filter(|&c| mesh.is_local_cell(c))
        .map(|c| por.phi[c] * mesh.cell_volume(c))
        .sum()
}

fn rescale_state_preserve_intrinsic(
    mesh: &UniformMesh,
    reg: &FieldRegistry,
    por: &mut PorosityField,
    eps_old: &[f64],
    pcfg: PorosityConfig,
) -> (f64, f64) {
    let n = mesh.n_cells_total();
    let mut state = reg.expect_mut::<CfdState>("CfdState");
    let mask_opt = reg.get::<SolidMask>();
    let (mut mass_added, mut energy_added) = (0.0, 0.0);

    for (c, old) in eps_old.iter().enumerate().take(n) {
        if let Some(ref mask) = mask_opt {
            if mask.solid[c] {
                por.eps[c] = 1.0;
                por.phi[c] = 0.0;
                continue;
            }
        }
        let eo = old.clamp(pcfg.eps_min, 1.0);
        let en = por.eps[c].clamp(pcfg.eps_min, 1.0);
        let before = state.u[c];
        state.u[c] = before * (en / eo);
        if mesh.is_local_cell(c) {
            let vc = mesh.cell_volume(c);
            mass_added += (state.u[c].rho - before.rho) * vc;
            energy_added += (state.u[c].rho_e - before.rho_e) * vc;
        }
    }

    if let Some(mut sst) = reg.get_mut::<SstState>() {
        for (c, old) in eps_old.iter().enumerate().take(n) {
            if let Some(ref mask) = mask_opt {
                if mask.solid[c] {
                    continue;
                }
            }
            let eo = old.clamp(pcfg.eps_min, 1.0);
            let en = por.eps[c].clamp(pcfg.eps_min, 1.0);
            sst.q[c] = sst.q[c] * (en / eo);
        }
    }
    (mass_added, energy_added)
}

/// Deposit the initial settled free SPH bed porosity into the `"cfd"` sub-App
/// and scale conservative CFD state `U_ε = ε U_intr` (and optional `SstState`
/// `Q_ε = ε Q_intr` when registered).
pub fn predeposit_initial_porosity(
    parent: &App,
    rho_s: f64,
    pcfg: PorosityConfig,
) -> Option<BedPorosity> {
    predeposit_initial_porosity_in(parent, "sph", "cfd", rho_s, pcfg)
}

/// Sub-App-name-parameterized variant of [`predeposit_initial_porosity`].
pub fn predeposit_initial_porosity_in(
    parent: &App,
    sph_name: &str,
    cfd_name: &str,
    rho_s: f64,
    pcfg: PorosityConfig,
) -> Option<BedPorosity> {
    let subs = parent
        .get_resource_ref::<SubApps>()
        .expect("parent App missing SubApps resource");
    let sph_sub = subs
        .find(sph_name)
        .unwrap_or_else(|| panic!("sub-App '{sph_name}' not found in SubApps"));
    let partial_erosion = sph_sub
        .resource_cell(TypeId::of::<SphPartialErosion>())
        .is_some();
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
        let mut v = Vec::new();
        for_each_free_parcel(atoms, reg, rho_s, partial_erosion, |_, p| v.push(p));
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
    }
    let bed = BedPorosity::inside(mesh, &pts, &por.phi, pcfg.kernel);
    if let Some(bed) = bed {
        println!("BED POROSITY inside the bed: {bed}");
        if bed.is_uneven() {
            println!(
                "WARNING: the gas cells do not fit the parcel spacing, so a uniform bed looks \
                 patchy to the gas and the forces on it are wrong"
            );
        } else if bed.strays_by(0.05) {
            println!(
                "NOTICE: the gas sees a uniform bed as slightly patchy; in places this changes \
                 how easily it flows by up to a factor of three"
            );
        }
    }
    bed
}

/// Porosity the gas sees inside the bed, before any clamp.
#[derive(Clone, Copy, Debug)]
pub struct BedPorosity {
    pub min: f64,
    pub mean: f64,
    pub max: f64,
}

impl BedPorosity {
    /// Cells whose stencil ends within the outermost parcels, or `None` if there are none.
    fn inside(
        mesh: &UniformMesh,
        points: &[PeriPoint],
        phi: &[f64],
        kernel: DepositionKernel,
    ) -> Option<Self> {
        let reach = match kernel {
            DepositionKernel::QuadraticBSpline => 1.5,
            _ => 1.0,
        };
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for p in points {
            for d in 0..3 {
                lo[d] = lo[d].min(p.pos[d]);
                hi[d] = hi[d].max(p.pos[d]);
            }
        }
        let (dims, ng) = (mesh.dims(), mesh.n_ghost());
        let at = |i: [usize; 3]| mesh.idx_raw(i[0] + ng, i[1] + ng, i[2] + ng);
        let (mut min, mut max, mut sum, mut n) = (f64::INFINITY, f64::NEG_INFINITY, 0.0, 0.0);
        for k in 0..dims[2] {
            for j in 0..dims[1] {
                for i in 0..dims[0] {
                    let c = at([i, j, k]);
                    let x = mesh.cell_centroid(c);
                    let width = |d: usize| {
                        let mut next = [i, j, k];
                        next[d] = if next[d] + 1 < dims[d] { next[d] + 1 } else { next[d] - 1 };
                        reach * (mesh.cell_centroid(at(next))[d] - x[d]).abs()
                    };
                    let inside = (0..3).all(|d| {
                        dims[d] == 1 || (x[d] - width(d) >= lo[d] && x[d] + width(d) <= hi[d])
                    });
                    if inside {
                        let eps = 1.0 - phi[c];
                        min = min.min(eps);
                        max = max.max(eps);
                        sum += eps;
                        n += 1.0;
                    }
                }
            }
        }
        (n > 0.0).then_some(Self { min, mean: sum / n, max })
    }

    fn strays_by(&self, limit: f64) -> bool {
        self.max - self.mean > limit || self.mean - self.min > limit
    }

    /// Whether the porosity strays from its mean by more than 0.10.
    ///
    /// The recorded plume runs that do not fit stray by 0.10 to 0.45 or more, the grids of
    /// the Stubbs pilot by up to 0.09. At 0.10 gas flows up to about three times too easily
    /// or too hard in places.
    pub fn is_uneven(&self) -> bool {
        self.strays_by(0.10)
    }
}

impl std::fmt::Display for BedPorosity {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        write!(f, "{:.3} to {:.3}, mean {:.3}", self.min, self.max, self.mean)
    }
}

/// Re-deposit `PorosityField` from the CFD sub-App's exported [`PeriPointSet`]
/// while preserving intrinsic gas state `U_intr = U_ε / ε` (and optional
/// `SstState` when registered). If an IBM [`SolidMask`] is registered, solid
/// body cells are held at `eps = 1.0, phi = 0.0` without rescaling.
///
/// Allocates temporary scratch storage per call; prefer
/// [`refresh_porosity_preserve_intrinsic_with_scratch`] inside coupling loops.
pub fn refresh_porosity_preserve_intrinsic(
    parent: &App,
    pcfg: PorosityConfig,
) -> PorosityRefreshBalance {
    refresh_porosity_preserve_intrinsic_in(parent, "cfd", pcfg)
}

/// Sub-App-name-parameterized variant of [`refresh_porosity_preserve_intrinsic`].
pub fn refresh_porosity_preserve_intrinsic_in(
    parent: &App,
    cfd_name: &str,
    pcfg: PorosityConfig,
) -> PorosityRefreshBalance {
    let mut scratch = PorosityRefreshScratch::default();
    refresh_porosity_preserve_intrinsic_with_scratch_in(parent, cfd_name, pcfg, &mut scratch)
}

/// Scratch-reusing variant of [`refresh_porosity_preserve_intrinsic`] that
/// eliminates per-coupling-step `eps_old` heap allocations.
pub fn refresh_porosity_preserve_intrinsic_with_scratch(
    parent: &App,
    pcfg: PorosityConfig,
    scratch: &mut PorosityRefreshScratch,
) -> PorosityRefreshBalance {
    refresh_porosity_preserve_intrinsic_with_scratch_in(parent, "cfd", pcfg, scratch)
}

/// Sub-App-name-parameterized variant of
/// [`refresh_porosity_preserve_intrinsic_with_scratch`].
///
/// The rescale already accounts for the whole porosity change, so the
/// [`PorosityRateTracker`] is rebased and adds no `-p ∂ε/∂t` work for it.
pub fn refresh_porosity_preserve_intrinsic_with_scratch_in(
    parent: &App,
    cfd_name: &str,
    pcfg: PorosityConfig,
    scratch: &mut PorosityRefreshScratch,
) -> PorosityRefreshBalance {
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
    let solid_before = owned_solid_volume(mesh, &por);
    deposit_porosity(&subs, cfd_name, mesh, &pts.points, &mut por, pcfg);
    let (gas_mass_added, gas_energy_added) =
        rescale_state_preserve_intrinsic(mesh, reg, &mut por, &scratch.eps_old, pcfg);

    if let Some(cell) = cfd_sub.resource_cell(TypeId::of::<PorosityRateTracker>()) {
        let mut tracker_b = cell.borrow_mut();
        let tracker = tracker_b
            .downcast_mut::<PorosityRateTracker>()
            .expect("PorosityRateTracker downcast failed");
        if tracker.initialized {
            tracker.eps_prev.clone_from(&por.eps);
            tracker.eps_curr.clone_from(&por.eps);
            tracker.step_dt = 0.0;
        }
    }

    PorosityRefreshBalance {
        solid_volume_added: owned_solid_volume(mesh, &por) - solid_before,
        gas_mass_added,
        gas_energy_added,
    }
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
        // The lattice rounds the number of layers down. Without this margin a box of
        // exactly two spacings can come out as one layer.
        let max = bx.max.map(|x| x + 1e-9 * bx.spacing);
        insert_blocks.push_str(&format!(
            "[[sph.insert]]\nmaterial=\"{mat}\"\n\
             region_min=[{x0},{y0},{z0}]\n\
             region_max=[{x1},{y1},{z1}]\n\
             spacing={sp}\n",
            mat = cfg.material.name,
            x0 = bx.min[0],
            y0 = bx.min[1],
            z0 = bx.min[2],
            x1 = max[0],
            y1 = max[1],
            z1 = max[2],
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

/// SPH steps per exchange and the time they cover \[s\], nearest to `couple_dt`.
///
/// Drivers must advance their clock by the returned time, not by `couple_dt`.
pub fn exchange_steps(couple_dt: f64, dt_sph: f64) -> (usize, f64) {
    let steps = (couple_dt / dt_sph).round().max(1.0);
    (steps as usize, steps * dt_sph)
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
    use super::super::{intact_fraction, SubgridShieldsSinkField};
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
                .points = points
                .iter()
                .enumerate()
                .map(|(k, p)| {
                    let xi = progress.and_then(|x| x.get(k)).copied().unwrap_or(0.0);
                    PeriPoint {
                        volume: p.volume * intact_fraction(xi),
                        ..*p
                    }
                })
                .collect();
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
        };

        // Step 0: 16 points, progress shorter than points (tail defaults to xi = 0)
        // and includes out-of-range values (< 0 and > 1) to exercise clamping.
        let pts0 = make_sample_points(16, 0.0, 0.0);
        let prog0 = vec![
            -0.25, 0.0, 0.15, 0.35, 0.5, 0.72, 0.95, 1.0, 1.35, 0.2, 0.6, 0.8,
        ];
        set_points_and_progress(&app_alloc, "cfd", &pts0, Some(&prog0));
        set_points_and_progress(&app_scratch, "cfd", &pts0, Some(&prog0));

        refresh_porosity_preserve_intrinsic(&app_alloc, pcfg);
        refresh_porosity_preserve_intrinsic_with_scratch(&app_scratch, pcfg, &mut scratch);
        assert_cfd_state_bit_exact(&app_alloc, &app_scratch, "cfd", "step0");

        let cap_eps = scratch.eps_old.capacity();
        let ptr_eps = scratch.eps_old.as_ptr();
        assert!(cap_eps > 0);

        // Step 1: same point count, moved particles & evolved progress -> zero realloc.
        let pts1 = make_sample_points(16, 0.0017, 0.0009);
        let prog1: Vec<f64> = (0..16).map(|k| (k as f64 * 0.08).min(1.0)).collect();
        set_points_and_progress(&app_alloc, "cfd", &pts1, Some(&prog1));
        set_points_and_progress(&app_scratch, "cfd", &pts1, Some(&prog1));

        refresh_porosity_preserve_intrinsic(&app_alloc, pcfg);
        refresh_porosity_preserve_intrinsic_with_scratch(&app_scratch, pcfg, &mut scratch);
        assert_cfd_state_bit_exact(&app_alloc, &app_scratch, "cfd", "step1");
        assert_eq!(scratch.eps_old.capacity(), cap_eps);
        assert_eq!(scratch.eps_old.as_ptr(), ptr_eps);

        // Step 2: shrink point count (9 < 16) -> no stale tail points deposited, zero realloc.
        let pts2 = make_sample_points(9, 0.0031, 0.0014);
        let prog2 = vec![0.1, 0.4, 0.9, 1.0, 0.0, 0.25, 0.55, 0.75, 0.3];
        set_points_and_progress(&app_alloc, "cfd", &pts2, Some(&prog2));
        set_points_and_progress(&app_scratch, "cfd", &pts2, Some(&prog2));

        refresh_porosity_preserve_intrinsic(&app_alloc, pcfg);
        refresh_porosity_preserve_intrinsic_with_scratch(&app_scratch, pcfg, &mut scratch);
        assert_cfd_state_bit_exact(&app_alloc, &app_scratch, "cfd", "step2_shrink");
        assert_eq!(scratch.eps_old.capacity(), cap_eps);
        assert_eq!(scratch.eps_old.as_ptr(), ptr_eps);

        // Step 3: fully eroded (xi = 1.0 for all parcels) -> eps = 1.0, phi = 0.0 everywhere.
        let pts3 = make_sample_points(14, 0.0005, 0.002);
        let prog3 = vec![1.0; 14];
        set_points_and_progress(&app_alloc, "cfd", &pts3, Some(&prog3));
        set_points_and_progress(&app_scratch, "cfd", &pts3, Some(&prog3));

        refresh_porosity_preserve_intrinsic(&app_alloc, pcfg);
        refresh_porosity_preserve_intrinsic_with_scratch(&app_scratch, pcfg, &mut scratch);
        assert_cfd_state_bit_exact(&app_alloc, &app_scratch, "cfd", "step3_full_erosion");
        assert_eq!(scratch.eps_old.capacity(), cap_eps);
        assert_eq!(scratch.eps_old.as_ptr(), ptr_eps);

        let subs = app_scratch.get_resource_ref::<SubApps>().unwrap();
        let cfd = subs.find("cfd").unwrap();
        let reg_c = cfd.resource_cell(TypeId::of::<FieldRegistry>()).unwrap().borrow();
        let reg = reg_c.downcast_ref::<FieldRegistry>().unwrap();
        let por = reg.expect::<PorosityField>("PorosityField");
        for c in 0..por.eps.len() {
            assert!((por.eps[c] - 1.0).abs() < 1e-15);
            assert!(por.phi[c].abs() < 1e-15);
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
        let mut scratch = PorosityRefreshScratch::with_capacity(64);

        let pts0 = make_sample_points(12, 0.0, 0.0);
        set_points_and_progress(&app_alloc, sub_name, &pts0, None);
        set_points_and_progress(&app_scratch, sub_name, &pts0, None);

        refresh_porosity_preserve_intrinsic_in(&app_alloc, sub_name, pcfg);
        refresh_porosity_preserve_intrinsic_with_scratch_in(
            &app_scratch,
            sub_name,
            pcfg,
            &mut scratch,
        );
        assert_cfd_state_bit_exact(&app_alloc, &app_scratch, sub_name, "no_sink_first");

        let cap_eps = scratch.eps_old.capacity();
        let ptr_eps = scratch.eps_old.as_ptr();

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
