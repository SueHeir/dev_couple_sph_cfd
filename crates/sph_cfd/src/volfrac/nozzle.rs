//! Reusable momentum-conserving sub-cell circular pipe-jet nozzle boundary
//! condition for volume-averaged compressible CFD (`sph_cfd::volfrac`).
//!
//! Designed for 3-D Cartesian [`UniformMesh`] plume–surface interaction (PSI)
//! benchmarks (e.g., Metzger 2009 subsonic pipe-jet scour, Stubbs & Mehta 2025
//! sonic/supersonic cratering, and rocket landing demos) where a circular
//! nozzle on the top (`ZHi`) boundary spans only a few Cartesian cells.
//!
//! ## Momentum-Flux Conservation
//!
//! Each top-face cell `(ix, iy)` is sampled on an `nsub × nsub` midpoint
//! sub-grid to compute its circular-nozzle area-overlap fraction `f(ix, iy)`.
//! The raw fractions are normalized by
//!
//! ```text
//! norm = sqrt(A_target / Σ f(ix, iy)² dx dy)
//! vel_scale(ix, iy) = min(f(ix, iy) * norm, max_vel_scale)
//! ```
//!
//! so that, whenever unclamped, the discrete jet momentum flux
//! `Σ ρ (U_e · vel_scale)² dx dy` equals the exact circular-pipe momentum flux
//! `ρ U_e² A_target` on any Cartesian grid (full 3-D circle `A_target = π R²`
//! or half-domain viewing-window `A_target = ½ π R²`).
//!
//! ## GPU-Ready SoA Layout
//!
//! Active nozzle columns (`vel_scale > 1e-6`) are pre-packed at construction
//! time into flat Structure-of-Arrays (SoA) buffers (`active_int_cells`,
//! `active_ghost_cells`, `active_vel_scale`). The hot boundary system
//! [`pipe_jet_nozzle_bc_system`] performs zero heap allocations per step and
//! writes disjoint ghost cells per active column with no atomics, ready for a
//! future device kernel path.

use std::f64::consts::PI;

use cfd_eos::{Eos, EosResource};
use cfd_state::{CfdState, PrimVar};
use field_core::{FieldRegistry, FvMesh, MeshScheduleSet, StructuredMesh, UniformMesh};
use grass_app::prelude::*;
use grass_scheduler::Res;

use super::{PorosityField, R_GAS};

/// Threshold below which a top-face cell is considered outside the nozzle
/// footprint and left to the ambient `ZHi` boundary condition.
const ACTIVE_SCALE_EPS: f64 = 1e-6;

/// Configuration for [`PipeJetNozzleBc`].
#[derive(Clone, Copy, Debug)]
pub struct PipeJetNozzleConfig {
    /// Target exit velocity magnitude `U_e` \[m/s\] (directed downward along `-z`).
    pub u_jet: f64,
    /// Circular nozzle inner radius `R_pipe` \[m\].
    pub r_pipe: f64,
    /// Static gas temperature at the nozzle exit `T_jet` \[K\].
    pub t_jet: f64,
    /// Optional prescribed exit static pressure `p_jet` \[Pa\].
    ///
    /// - `None`: subsonic inflow — static pressure is extrapolated from the
    ///   adjacent interior cell and floored at `p_min`.
    /// - `Some(p)`: supersonic / pressure-prescribed inflow — static pressure
    ///   is set to `p.max(p_min)`.
    pub p_jet: Option<f64>,
    /// Minimum static pressure floor \[Pa\] (e.g., `0.5 * p_amb`).
    pub p_min: f64,
    /// Specific gas constant `R` \[J/(kg·K)\] for `ρ = p / (R T_jet)`.
    pub r_gas: f64,
    /// Nozzle axis horizontal center `[x_c, y_c]` \[m\] on the `ZHi` face.
    pub center_xy: [f64; 2],
    /// Half-domain viewing-window flag (`true` sets target area to `0.5 π R²`;
    /// `false` sets target area to `π R²`).
    pub half_window: bool,
    /// Sub-cell quadrature samples per horizontal axis (`nsub × nsub` points).
    pub subcell_samples: usize,
    /// Upper clamp on per-cell velocity scale `f * norm`.
    pub max_vel_scale: f64,
}

impl PipeJetNozzleConfig {
    /// Construct a subsonic circular pipe-jet configuration (pressure
    /// extrapolated from interior cells, floored at `0.5 * p_amb`, dry-air
    /// [`R_GAS`], centered at `[0.0, 0.0]`, 8×8 sub-cell quadrature,
    /// `max_vel_scale = 1.5`).
    pub fn subsonic(
        u_jet: f64,
        r_pipe: f64,
        t_jet: f64,
        p_amb: f64,
        half_window: bool,
    ) -> Self {
        Self {
            u_jet,
            r_pipe,
            t_jet,
            p_jet: None,
            p_min: 0.5 * p_amb,
            r_gas: R_GAS,
            center_xy: [0.0, 0.0],
            half_window,
            subcell_samples: 8,
            max_vel_scale: 1.5,
        }
    }

    /// Construct a supersonic / pressure-prescribed circular nozzle
    /// configuration (`p_jet = Some(p_exit)`, dry-air [`R_GAS`], centered at
    /// `[0.0, 0.0]`, 8×8 sub-cell quadrature, `max_vel_scale = 1.5`).
    pub fn supersonic(
        u_jet: f64,
        r_pipe: f64,
        t_jet: f64,
        p_exit: f64,
        half_window: bool,
    ) -> Self {
        Self {
            u_jet,
            r_pipe,
            t_jet,
            p_jet: Some(p_exit),
            p_min: 0.0,
            r_gas: R_GAS,
            center_xy: [0.0, 0.0],
            half_window,
            subcell_samples: 8,
            max_vel_scale: 1.5,
        }
    }
}

/// Momentum-conserving sub-cell circular pipe-jet boundary condition on `ZHi`.
///
/// Stores both the dense `nx × ny` velocity-scale map (for inspection) and
/// contiguous SoA active-column buffers (`active_int_cells`,
/// `active_ghost_cells`, `active_vel_scale`) for allocation-free updates.
#[derive(Clone, Debug)]
pub struct PipeJetNozzleBc {
    /// Target exit velocity magnitude \[m/s\] (downward along `-z`).
    /// May be mutated between steps (e.g., throttle ramp) without rebuilding.
    pub u_jet: f64,
    /// Static temperature \[K\].
    pub t_jet: f64,
    /// Optional prescribed exit static pressure \[Pa\] (`None` = subsonic
    /// interior pressure extrapolation).
    pub p_jet: Option<f64>,
    /// Minimum static pressure floor \[Pa\].
    pub p_min: f64,
    /// Specific gas constant `R` \[J/(kg·K)\].
    pub r_gas: f64,
    /// Dense per-`(ix, iy)` velocity scale (`iy * nx + ix`), length `nx * ny`.
    vel_scale: Vec<f64>,
    /// Precomputed interior top-layer cell index for each active column.
    active_int_cells: Vec<usize>,
    /// Precomputed `ZHi` ghost cell indices laid out as `k * ng + g`.
    active_ghost_cells: Vec<usize>,
    /// Precomputed velocity scale for each active column.
    active_vel_scale: Vec<f64>,
    /// Discrete effective momentum area `Σ vel_scale² dx dy` \[m²\].
    effective_momentum_area: f64,
    /// Target circular-pipe area inside the domain \[m²\].
    target_area: f64,
    nx: usize,
    ny: usize,
    ng: usize,
}

impl PipeJetNozzleBc {
    /// Build a [`PipeJetNozzleBc`] for `mesh` with explicit horizontal cell
    /// widths `dx`, `dy` and [`PipeJetNozzleConfig`].
    pub fn new(mesh: &UniformMesh, dx: f64, dy: f64, cfg: PipeJetNozzleConfig) -> Self {
        let [nx, ny, nz] = mesh.dims();
        let ng = mesh.n_ghost();
        let nsub = cfg.subcell_samples.max(1);
        let sub_w = 1.0 / ((nsub * nsub) as f64);
        let r2 = cfg.r_pipe * cfg.r_pipe;
        let [xc, yc] = cfg.center_xy;

        let mut frac = vec![0.0; nx * ny];
        let mut mom_sum = 0.0;
        for iy in 0..ny {
            for ix in 0..nx {
                let c = mesh.idx_raw(ix + ng, iy + ng, ng);
                let ctr = mesh.cell_centroid(c);
                let x0 = ctr[0] - 0.5 * dx;
                let y0 = ctr[1] - 0.5 * dy;
                let mut f = 0.0;
                for sy in 0..nsub {
                    let yy = y0 + (sy as f64 + 0.5) * dy / (nsub as f64) - yc;
                    for sx in 0..nsub {
                        let xx = x0 + (sx as f64 + 0.5) * dx / (nsub as f64) - xc;
                        if xx * xx + yy * yy <= r2 {
                            f += sub_w;
                        }
                    }
                }
                frac[iy * nx + ix] = f;
                mom_sum += f * f * dx * dy;
            }
        }

        let target_area = if cfg.half_window {
            0.5 * PI * r2
        } else {
            PI * r2
        };
        let norm = if mom_sum > 0.0 {
            (target_area / mom_sum).sqrt()
        } else {
            1.0
        };

        let vel_scale: Vec<f64> = frac
            .into_iter()
            .map(|f| (f * norm).min(cfg.max_vel_scale))
            .collect();

        let mut active_int_cells = Vec::new();
        let mut active_ghost_cells = Vec::new();
        let mut active_vel_scale = Vec::new();
        let mut effective_momentum_area = 0.0;

        for iy in 0..ny {
            for ix in 0..nx {
                let scale = vel_scale[iy * nx + ix];
                effective_momentum_area += scale * scale * dx * dy;
                if scale <= ACTIVE_SCALE_EPS {
                    continue;
                }
                let c_int = mesh.idx_raw(ix + ng, iy + ng, ng + nz - 1);
                active_int_cells.push(c_int);
                active_vel_scale.push(scale);
                for g in 0..ng {
                    active_ghost_cells.push(mesh.idx_raw(ix + ng, iy + ng, ng + nz + g));
                }
            }
        }

        Self {
            u_jet: cfg.u_jet,
            t_jet: cfg.t_jet,
            p_jet: cfg.p_jet,
            p_min: cfg.p_min,
            r_gas: cfg.r_gas,
            vel_scale,
            active_int_cells,
            active_ghost_cells,
            active_vel_scale,
            effective_momentum_area,
            target_area,
            nx,
            ny,
            ng,
        }
    }

    /// Horizontal mesh dimensions `(nx, ny)`.
    #[inline]
    pub fn dims(&self) -> (usize, usize) {
        (self.nx, self.ny)
    }

    /// Number of ghost layers `ng` on `ZHi`.
    #[inline]
    pub fn n_ghost(&self) -> usize {
        self.ng
    }

    /// Dense per-`(ix, iy)` velocity-scale grid (row-major `iy * nx + ix`).
    #[inline]
    pub fn vel_scale_grid(&self) -> &[f64] {
        &self.vel_scale
    }

    /// Velocity scale for top-face cell `(ix, iy)`.
    #[inline]
    pub fn vel_scale(&self, ix: usize, iy: usize) -> f64 {
        self.vel_scale[iy * self.nx + ix]
    }

    /// Number of active top-face columns overlapping the nozzle footprint.
    #[inline]
    pub fn n_active(&self) -> usize {
        self.active_int_cells.len()
    }

    /// Contiguous SoA slice of active top-layer interior cell indices.
    #[inline]
    pub fn active_int_cells(&self) -> &[usize] {
        &self.active_int_cells
    }

    /// Contiguous SoA slice of active `ZHi` ghost cell indices (`k * ng + g`).
    #[inline]
    pub fn active_ghost_cells(&self) -> &[usize] {
        &self.active_ghost_cells
    }

    /// Contiguous SoA slice of active per-column velocity scales.
    #[inline]
    pub fn active_vel_scale(&self) -> &[f64] {
        &self.active_vel_scale
    }

    /// Discrete effective momentum area `Σ vel_scale² dx dy` \[m²\].
    #[inline]
    pub fn effective_momentum_area(&self) -> f64 {
        self.effective_momentum_area
    }

    /// Target circular-pipe area inside the domain \[m²\].
    #[inline]
    pub fn target_area(&self) -> f64 {
        self.target_area
    }

    /// Apply the circular pipe-jet inflow directly to `state` using `por` and
    /// `eos`. Performs zero heap allocations and writes disjoint ghost cells.
    pub fn apply(&self, state: &mut CfdState, por: &PorosityField, eos: &dyn Eos) {
        let ng = self.ng;
        let rt = self.r_gas * self.t_jet;
        for (k, (&c_int, &scale)) in self
            .active_int_cells
            .iter()
            .zip(self.active_vel_scale.iter())
            .enumerate()
        {
            let eps = por.eps[c_int].clamp(1e-6, 1.0);
            let p_ext = match self.p_jet {
                Some(p_exit) => p_exit.max(self.p_min),
                None => {
                    let u_intr = state.u[c_int] * (1.0 / eps);
                    eos.pressure(&u_intr).max(self.p_min)
                }
            };
            let rho = p_ext / rt;
            let w_jet = -self.u_jet * scale;
            let ghost_intr =
                eos.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, w_jet, p_ext, self.t_jet));
            let ghost_eps = ghost_intr * eps;
            let base = k * ng;
            for g in 0..ng {
                let c_ghost = self.active_ghost_cells[base + g];
                state.u[c_ghost] = ghost_eps;
            }
        }
    }
}

/// Apply circular pipe-jet inflow on `ZHi` ghost cells where the nozzle
/// overlaps the top boundary.
///
/// Register in [`MeshScheduleSet::Boundary`] **after**
/// [`super::VolumeAveragedBoundaryPlugin`] so ambient `ZHi` cells retain their
/// outer boundary condition (e.g., [`super::BackPressureOutlet`]) while active
/// nozzle cells receive the momentum-conserving jet inflow state.
pub fn pipe_jet_nozzle_bc_system(
    mesh: Res<UniformMesh>,
    reg: Res<FieldRegistry>,
    eos_res: Res<EosResource>,
    nozzle: Res<PipeJetNozzleBc>,
) {
    debug_assert_eq!(mesh.dims()[0], nozzle.nx);
    debug_assert_eq!(mesh.dims()[1], nozzle.ny);
    debug_assert_eq!(mesh.n_ghost(), nozzle.ng);
    let mut state = reg.expect_mut::<CfdState>("CfdState");
    let por = reg.expect::<PorosityField>("PorosityField");
    let eos = eos_res.0.as_ref();
    nozzle.apply(&mut state, &por, eos);
}

/// GRASS [`Plugin`] that registers a [`PipeJetNozzleBc`] resource and schedules
/// [`pipe_jet_nozzle_bc_system`] in [`MeshScheduleSet::Boundary`].
///
/// Add this plugin **after** [`super::VolumeAveragedBoundaryPlugin`] so the
/// nozzle inflow overwrites only the active `ZHi` footprint cells.
#[derive(Clone, Debug)]
pub struct PipeJetNozzlePlugin {
    pub bc: PipeJetNozzleBc,
}

impl PipeJetNozzlePlugin {
    pub fn new(bc: PipeJetNozzleBc) -> Self {
        Self { bc }
    }
}

impl Plugin for PipeJetNozzlePlugin {
    fn build(&self, app: &mut App) {
        app.add_resource(self.bc.clone());
        app.add_update_system(pipe_jet_nozzle_bc_system, MeshScheduleSet::Boundary);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashSet;

    use cfd_boundary::{BoundaryRegistry, SlipWall};
    use cfd_eos::IdealGas;
    use cfd_solver::{CfdStatePlugin, IdealGasPlugin};
    use cfd_state::ConsVar;
    use field_core::{BoundarySide, FieldDefaultPlugins, UniformMeshConfig, Vec3};

    use crate::volfrac::{BackPressureOutlet, PorosityPlugin, VolumeAveragedBoundaryPlugin};

    fn make_mesh(nx: usize, ny: usize, nz: usize, ng: usize, half_window: bool) -> (UniformMesh, f64, f64) {
        let half_xy = 0.05;
        let y_lo = if half_window { 0.0 } else { -half_xy };
        let cfg = UniformMeshConfig {
            nx,
            ny,
            nz,
            ng,
            bounds_lo: [-half_xy, y_lo, -0.048],
            bounds_hi: [half_xy, half_xy, 0.0762],
            ..Default::default()
        };
        let dx = (2.0 * half_xy) / (nx as f64);
        let dy = (half_xy - y_lo) / (ny as f64);
        (UniformMesh::from_config(&cfg), dx, dy)
    }

    #[test]
    fn momentum_flux_conservation_full_and_half_window() {
        let r_pipe = 0.5 * 0.0095;
        let u_jet = 30.0;
        let t_amb = 293.0;
        let p_amb = 101_325.0;
        let eos = IdealGas::air();
        let rho_amb = p_amb / (R_GAS * t_amb);

        for (nx, ny, nz, half_window) in [
            (24, 24, 28, false),
            (32, 32, 36, false),
            (24, 12, 28, true),
            (32, 16, 36, true),
        ] {
            let (mesh, dx, dy) = make_mesh(nx, ny, nz, 2, half_window);
            let cfg = PipeJetNozzleConfig::subsonic(u_jet, r_pipe, t_amb, p_amb, half_window);
            let bc = PipeJetNozzleBc::new(&mesh, dx, dy, cfg);

            assert!(bc.n_active() > 0);
            let rel_area_err =
                (bc.effective_momentum_area() - bc.target_area()).abs() / bc.target_area();
            assert!(
                rel_area_err < 1e-12,
                "momentum area mismatch (nx={nx}, ny={ny}, half={half_window}): rel_err={rel_area_err:.3e}"
            );

            // Apply to uniform ambient state and verify discrete momentum flux matches ρ U_e² A_target.
            let n_tot = mesh.n_cells_total();
            let u0 = eos.prim_to_cons(&PrimVar::new(rho_amb, 0.0, 0.0, 0.0, p_amb, t_amb));
            let mut state = CfdState {
                u: vec![u0; n_tot],
                u0: vec![u0; n_tot],
                rhs: vec![ConsVar::ZERO; n_tot],
            };
            let por = PorosityField {
                eps: vec![1.0; n_tot],
                ..PorosityField::default()
            };

            bc.apply(&mut state, &por, &eos);

            let ng = mesh.n_ghost();
            let mut discrete_mom_flux = 0.0;
            for iy in 0..ny {
                for ix in 0..nx {
                    let c_g = mesh.idx_raw(ix + ng, iy + ng, ng + nz);
                    let prim = eos.cons_to_prim(&state.u[c_g]);
                    discrete_mom_flux += prim.rho * prim.w * prim.w * dx * dy;
                }
            }
            let exact_mom_flux = rho_amb * u_jet * u_jet * bc.target_area();
            let rel_mom_err = (discrete_mom_flux - exact_mom_flux).abs() / exact_mom_flux;
            assert!(
                rel_mom_err < 1e-12,
                "momentum flux mismatch (nx={nx}, ny={ny}, half={half_window}): rel_err={rel_mom_err:.3e}"
            );
        }
    }

    #[test]
    fn subsonic_pressure_extrapolation_floor_and_porosity_scaling() {
        let (mesh, dx, dy) = make_mesh(24, 24, 28, 2, false);
        let p_amb = 101_325.0;
        let t_jet = 293.0;
        let u_jet = 30.0;
        let cfg = PipeJetNozzleConfig::subsonic(u_jet, 0.00475, t_jet, p_amb, false);
        let bc = PipeJetNozzleBc::new(&mesh, dx, dy, cfg);
        let eos = IdealGas::air();

        let n_tot = mesh.n_cells_total();
        let rho_amb = p_amb / (R_GAS * t_jet);
        let u_amb = eos.prim_to_cons(&PrimVar::new(rho_amb, 0.0, 0.0, 0.0, p_amb, t_jet));
        let mut state = CfdState {
            u: vec![u_amb; n_tot],
            u0: vec![u_amb; n_tot],
            rhs: vec![ConsVar::ZERO; n_tot],
        };
        let mut por = PorosityField {
            eps: vec![1.0; n_tot],
            ..PorosityField::default()
        };

        // Pick first active column with elevated pressure & partial porosity,
        // and second active column with pressure below p_min floor.
        assert!(bc.n_active() >= 2);
        let c0 = bc.active_int_cells()[0];
        let c1 = bc.active_int_cells()[1];
        let eps0 = 0.72;
        let p0 = 115_000.0;
        por.eps[c0] = eps0;
        state.u[c0] =
            eos.prim_to_cons(&PrimVar::new(p0 / (R_GAS * t_jet), 0.0, 0.0, -5.0, p0, t_jet)) * eps0;

        let p_low = 0.2 * p_amb; // below default 0.5 * p_amb floor
        state.u[c1] = eos.prim_to_cons(&PrimVar::new(
            p_low / (R_GAS * t_jet),
            0.0,
            0.0,
            0.0,
            p_low,
            t_jet,
        ));

        bc.apply(&mut state, &por, &eos);

        let ng = bc.n_ghost();
        // Column 0: extrapolated p0, scaled by eps0 in all ghost layers.
        for g in 0..ng {
            let cg = bc.active_ghost_cells()[g];
            let prim = eos.cons_to_prim(&(state.u[cg] * (1.0 / eps0)));
            assert!((prim.p - p0).abs() < 1e-6);
            assert!((prim.rho - p0 / (R_GAS * t_jet)).abs() < 1e-10);
            assert!((prim.w + u_jet * bc.active_vel_scale()[0]).abs() < 1e-12);
        }
        // Column 1: floored at 0.5 * p_amb.
        let expected_p1 = 0.5 * p_amb;
        for g in 0..ng {
            let cg = bc.active_ghost_cells()[ng + g];
            let prim = eos.cons_to_prim(&state.u[cg]);
            assert!((prim.p - expected_p1).abs() < 1e-6);
            assert!((prim.rho - expected_p1 / (R_GAS * t_jet)).abs() < 1e-10);
            assert!((prim.w + u_jet * bc.active_vel_scale()[1]).abs() < 1e-12);
        }

        // Inactive corner cell on ZHi must remain completely untouched.
        let c_corner_ghost = mesh.idx_raw(ng, ng, ng + 28);
        assert_eq!(state.u[c_corner_ghost].rho, u_amb.rho);
        assert_eq!(eos.cons_to_prim(&state.u[c_corner_ghost]).w, 0.0);
    }

    #[test]
    fn supersonic_prescribed_pressure_ignores_interior_pressure() {
        let (mesh, dx, dy) = make_mesh(24, 24, 28, 2, false);
        let p_exit = 25_000.0;
        let t_exit = 210.0;
        let u_exit = 310.0;
        let cfg = PipeJetNozzleConfig::supersonic(u_exit, 0.00475, t_exit, p_exit, false);
        let bc = PipeJetNozzleBc::new(&mesh, dx, dy, cfg);
        let eos = IdealGas::air();

        let n_tot = mesh.n_cells_total();
        let u_amb = eos.prim_to_cons(&PrimVar::new(1.2, 0.0, 0.0, 0.0, 101_325.0, 293.0));
        let mut state = CfdState {
            u: vec![u_amb; n_tot],
            u0: vec![u_amb; n_tot],
            rhs: vec![ConsVar::ZERO; n_tot],
        };
        let por = PorosityField {
            eps: vec![1.0; n_tot],
            ..PorosityField::default()
        };

        bc.apply(&mut state, &por, &eos);

        let cg = bc.active_ghost_cells()[0];
        let prim = eos.cons_to_prim(&state.u[cg]);
        assert!((prim.p - p_exit).abs() < 1e-6);
        assert!((prim.rho - p_exit / (R_GAS * t_exit)).abs() < 1e-10);
        assert!((prim.w + u_exit * bc.active_vel_scale()[0]).abs() < 1e-11);
    }

    #[test]
    fn off_center_nozzle_and_dynamic_throttle_update() {
        let (mesh, dx, dy) = make_mesh(24, 24, 28, 2, false);
        let mut cfg = PipeJetNozzleConfig::subsonic(20.0, 0.006, 293.0, 101_325.0, false);
        cfg.center_xy = [0.015, -0.012];
        let mut bc = PipeJetNozzleBc::new(&mesh, dx, dy, cfg);

        let rel_area_err =
            (bc.effective_momentum_area() - bc.target_area()).abs() / bc.target_area();
        assert!(rel_area_err < 1e-12);

        // Mean centroid of active cells should lie near [0.015, -0.012].
        let mut sx = 0.0;
        let mut sy = 0.0;
        let mut sw = 0.0;
        for (&c_int, &scale) in bc.active_int_cells().iter().zip(bc.active_vel_scale().iter()) {
            let ctr = mesh.cell_centroid(c_int);
            sx += ctr[0] * scale;
            sy += ctr[1] * scale;
            sw += scale;
        }
        assert!((sx / sw - 0.015).abs() < dx);
        assert!((sy / sw + 0.012).abs() < dy);

        // Dynamic throttle update (e.g., rocket landing ramp) takes effect immediately.
        let eos = IdealGas::air();
        let n_tot = mesh.n_cells_total();
        let u_amb = eos.prim_to_cons(&PrimVar::new(1.2, 0.0, 0.0, 0.0, 101_325.0, 293.0));
        let mut state = CfdState {
            u: vec![u_amb; n_tot],
            u0: vec![u_amb; n_tot],
            rhs: vec![ConsVar::ZERO; n_tot],
        };
        let por = PorosityField {
            eps: vec![1.0; n_tot],
            ..PorosityField::default()
        };

        bc.u_jet = 45.0;
        bc.apply(&mut state, &por, &eos);
        let cg = bc.active_ghost_cells()[0];
        let prim = eos.cons_to_prim(&state.u[cg]);
        assert!((prim.w + 45.0 * bc.active_vel_scale()[0]).abs() < 1e-12);
    }

    #[test]
    fn soa_active_arrays_match_dense_grid_and_are_disjoint() {
        let (mesh, dx, dy) = make_mesh(8, 8, 10, 2, false);
        let cfg = PipeJetNozzleConfig::subsonic(30.0, 0.00475, 293.0, 101_325.0, false);
        let bc = PipeJetNozzleBc::new(&mesh, dx, dy, cfg);

        let dense_active = bc
            .vel_scale_grid()
            .iter()
            .filter(|&&s| s > ACTIVE_SCALE_EPS)
            .count();
        assert_eq!(bc.n_active(), dense_active);
        assert_eq!(bc.active_vel_scale().len(), bc.n_active());
        assert_eq!(bc.active_ghost_cells().len(), bc.n_active() * bc.n_ghost());

        // All ghost cell indices must be unique (atomic-free GPU parallel write safety).
        let unique_ghosts: HashSet<usize> = bc.active_ghost_cells().iter().copied().collect();
        assert_eq!(unique_ghosts.len(), bc.active_ghost_cells().len());

        // Coarse grid clamp is respected.
        for &s in bc.vel_scale_grid() {
            assert!(s <= cfg.max_vel_scale + 1e-15);
        }
    }

    #[test]
    fn plugin_overwrites_nozzle_footprint_after_ambient_boundary() {
        let p_amb = 101_325.0;
        let t_amb = 293.0;
        let rho_amb = p_amb / (R_GAS * t_amb);
        let cfg_mesh = UniformMeshConfig {
            nx: 16,
            ny: 16,
            nz: 16,
            ng: 2,
            bounds_lo: [-0.05, -0.05, -0.048],
            bounds_hi: [0.05, 0.05, 0.0762],
            ..Default::default()
        };
        let dx = 0.10 / 16.0;
        let dy = 0.10 / 16.0;
        let m = UniformMesh::from_config(&cfg_mesh);
        let bc = PipeJetNozzleBc::new(
            &m,
            dx,
            dy,
            PipeJetNozzleConfig::subsonic(30.0, 0.00475, t_amb, p_amb, false),
        );

        let mut bcs = BoundaryRegistry::default();
        let outlet = BackPressureOutlet {
            p_out: p_amb,
            r_gas: R_GAS,
        };
        bcs.set(BoundarySide::XLo, outlet);
        bcs.set(BoundarySide::XHi, outlet);
        bcs.set(BoundarySide::YLo, outlet);
        bcs.set(BoundarySide::YHi, outlet);
        bcs.set(BoundarySide::ZLo, SlipWall);
        bcs.set(BoundarySide::ZHi, outlet);

        let mut app = App::new();
        app.add_plugins(FieldDefaultPlugins { mesh: cfg_mesh })
            .add_plugins(CfdStatePlugin::new(move |_x: Vec3| {
                IdealGas::air().prim_to_cons(&PrimVar::new(rho_amb, 0.0, 0.0, 0.0, p_amb, t_amb))
            }))
            .add_plugins(IdealGasPlugin)
            .add_plugins(PorosityPlugin::pure_gas())
            .add_plugins(VolumeAveragedBoundaryPlugin::<UniformMesh>::new(bcs))
            .add_plugins(PipeJetNozzlePlugin::new(bc.clone()));
        app.prepare();
        {
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let mut por = reg.expect_mut::<PorosityField>("PorosityField");
            por.eps.fill(1.0);
        }
        app.run();

        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let eos_res = app.get_resource_ref::<EosResource>().unwrap();
        let eos = eos_res.0.as_ref();
        let state = reg.expect::<CfdState>("CfdState");

        // Active nozzle ghost cells have downward jet velocity and ambient density/pressure.
        for (&cg, &scale) in bc
            .active_ghost_cells()
            .iter()
            .step_by(bc.n_ghost())
            .zip(bc.active_vel_scale().iter())
        {
            let prim = eos.cons_to_prim(&state.u[cg]);
            assert!(
                (prim.w + 30.0 * scale).abs() < 1e-10,
                "expected w={}, got {}",
                -30.0 * scale,
                prim.w
            );
            assert!((prim.p - p_amb).abs() < 1e-6);
            assert!((prim.rho - rho_amb).abs() < 1e-10);
        }
        // Ambient ZHi corner ghost cell stays at zero velocity from BackPressureOutlet.
        let ng = mesh.n_ghost();
        let c_amb = mesh.idx_raw(ng, ng, ng + 16);
        let prim_amb = eos.cons_to_prim(&state.u[c_amb]);
        assert!(
            prim_amb.w.abs() < 1e-12 && (prim_amb.p - p_amb).abs() < 1e-6,
            "expected ambient w=0, p={p_amb}, got prim_amb={prim_amb:?}"
        );
    }
}
