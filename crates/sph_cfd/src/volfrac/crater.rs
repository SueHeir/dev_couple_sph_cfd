//! Reusable 3-D crater surface extraction and geometry diagnostics for granular
//! SPH beds (`sph_cfd::volfrac::crater`).
//!
//! Provides two vertical deposition modes over a 2-D `(x, y)` column grid:
//! - **Discrete bin counts** (`use_tent_kernel = false`, `dz_b = spacing`) with
//!   sub-cell linear interpolation at `phi_thresh`, matching the original
//!   `bench_metzger_scour` and `bench_stubbs_sonic` diagnostics.
//! - **Partition-of-unity linear tent kernel** (`use_tent_kernel = true`,
//!   `dz_b = 0.5 * spacing`), eliminating integer-count stair-stepping while
//!   conserving exact solid volume, matching `bench_rocket_landing`.

use std::any::TypeId;
use std::f64::consts::PI;

use grass_app::prelude::*;
use grass_multi::SubApps;
use sph_core::prelude::{Atom, AtomDataRegistry, SphAtom};

use super::SphSubgridErosionData;

/// Configuration for 3-D SPH bed crater surface extraction and metrics.
#[derive(Clone, Copy, Debug)]
pub struct CraterConfig {
    /// Domain lower/upper `x` bounds \[m\].
    pub x_lo: f64,
    pub x_hi: f64,
    /// Domain lower/upper `y` bounds \[m\].
    pub y_lo: f64,
    pub y_hi: f64,
    /// Bed floor elevation `z_bed_lo` \[m\] (e.g. `-H_BED`).
    pub z_bed_lo: f64,
    /// Maximum vertical elevation `z_bed_hi` \[m\] included in the column grid
    /// (typically `0.0 + headroom`, e.g. `0.012`, `0.020`, or `0.12`).
    pub z_bed_hi: f64,
    /// Initial SPH particle spacing \[m\].
    pub spacing: f64,
    /// Minimum horizontal column width \[m\] (`col_w = (1.25 * spacing).max(min_col_w)`).
    pub min_col_w: f64,
    /// Intrinsic solid grain density `ρ_s` \[kg/m³\].
    pub rho_s: f64,
    /// Solid-volume-fraction threshold defining the dense bed surface (default `0.18`).
    pub phi_thresh: f64,
    /// Search radius around `(x_center, 0.0)` for centerline crater depth \[m\].
    pub r_center: f64,
    /// Nozzle/jet centerline `x` coordinate \[m\] (default `0.0`).
    pub x_center: f64,
    /// If `true`, domain covers `y >= y_lo` (half-domain viewing window):
    /// doubles integrated crater volume and extracts the centerline profile at `iy = 0`.
    pub half_window: bool,
    /// Speed threshold \[m/s\] above which a free particle is counted as eroded.
    pub eroded_speed_thresh: f64,
    /// Minimum depression cutoff as a multiple of `spacing`
    /// (`dep_cut = (0.15 * depth_m).max(dep_cut_spacing_frac * spacing)`).
    pub dep_cut_spacing_frac: f64,
    /// Use partition-of-unity linear tent kernel on `dz_b = 0.5 * spacing` bins
    /// instead of discrete bin counts on `dz_b = spacing`.
    pub use_tent_kernel: bool,
    /// When `true` and [`SphSubgridErosionData`] is registered on the SPH sub-App,
    /// weight each parcel's intact bed volume in `z_bed` extraction by
    /// `(1 - ξ_i).clamp(0, 1)` while still summing full `particle_mass` for
    /// exact mass conservation (`mass_free_kg`). Default: `false`.
    pub account_partial_erosion: bool,
    /// Fallback solid fraction used only if `n_free == 0` in discrete-count mode.
    pub default_phi_fallback: f64,
    /// Optional maximum radial distance from `(x_center, 0.0)` \[m\] included in
    /// crater volume, equivalent radius, and outer-width integration.
    ///
    /// When `None` (default), all columns in `[x_lo, x_hi] × [y_lo, y_hi]` are
    /// integrated (preserving existing behavior). Setting `Some(r_max)` restricts
    /// integration to the crater footprint `r <= r_max`, preventing far-field
    /// domain-edge column truncation or boundary noise from inflating `volume_m3`.
    pub r_volume_max: Option<f64>,
    /// Name of the SPH sub-App inside [`SubApps`] (default `"sph"`).
    pub subapp_name: &'static str,
}

impl CraterConfig {
    /// Construct a `CraterConfig` with standard defaults for a symmetric
    /// `[-half_xy, +half_xy]^2` bed of depth `h_bed` (`z ∈ [-h_bed, 0]`).
    pub fn symmetric(
        half_xy: f64,
        h_bed: f64,
        headroom: f64,
        spacing: f64,
        min_col_w: f64,
        rho_s: f64,
        r_center: f64,
    ) -> Self {
        Self {
            x_lo: -half_xy,
            x_hi: half_xy,
            y_lo: -half_xy,
            y_hi: half_xy,
            z_bed_lo: -h_bed,
            z_bed_hi: headroom,
            spacing,
            min_col_w,
            rho_s,
            phi_thresh: 0.18,
            r_center,
            x_center: 0.0,
            half_window: false,
            eroded_speed_thresh: 0.05,
            dep_cut_spacing_frac: 0.30,
            use_tent_kernel: false,
            account_partial_erosion: false,
            default_phi_fallback: 0.60,
            r_volume_max: None,
            subapp_name: "sph",
        }
    }
}

/// Measured crater geometry, mass inventory, and centerline profile.
#[derive(Clone, Debug)]
pub struct CraterMetrics {
    /// Centerline crater depth `z0_bed - min_z_center` \[m\].
    pub depth_m: f64,
    /// Outer crater diameter `2 * r_outer` \[m\] (maximum radial extent with `dep > dep_cut`).
    pub width_m: f64,
    /// Equivalent circular radius `sqrt(area_crater / π)` \[m\].
    pub radius_m: f64,
    /// Integrated crater volume \[m³\] (doubled when `half_window == true`).
    pub volume_m3: f64,
    /// Total mass of finite free SPH particles \[kg\].
    pub mass_free_kg: f64,
    /// Count of finite free SPH particles.
    pub n_free: usize,
    /// Count of eroded free particles (`z > z0_bed + spacing` or `|v| > eroded_speed_thresh`).
    pub n_eroded: usize,
    /// Maximum free SPH particle speed \[m/s\].
    pub v_max_sph: f64,
    /// Count of free SPH particles with non-finite position or velocity.
    pub n_nan_sph: usize,
    /// Centerline `x`-profile `(x_col, z_bed)` along `y ≈ 0`.
    pub z_profile_x: Vec<(f64, f64)>,
}

struct BedSurface {
    nx_b: usize,
    ny_b: usize,
    col_w: f64,
    z_bed: Vec<f64>,
    mass_free_kg: f64,
    n_free: usize,
    v_max_sph: f64,
    n_nan_sph: usize,
}

fn inspect_sph_with_reg<R>(
    parent: &App,
    subapp_name: &str,
    f: impl FnOnce(&Atom, &SphAtom, &AtomDataRegistry) -> R,
) -> R {
    let subs = parent
        .get_resource_ref::<SubApps>()
        .expect("parent App missing SubApps resource");
    let sph_sub = subs
        .find(subapp_name)
        .unwrap_or_else(|| panic!("sub-App '{subapp_name}' not found in SubApps"));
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
    f(atoms, &sph, reg)
}

fn inspect_sph<R>(
    parent: &App,
    subapp_name: &str,
    f: impl FnOnce(&Atom, &SphAtom) -> R,
) -> R {
    inspect_sph_with_reg(parent, subapp_name, |atoms, sph, _reg| f(atoms, sph))
}

fn extract_bed_surface(parent: &App, cfg: &CraterConfig) -> BedSurface {
    let col_w = (1.25 * cfg.spacing).max(cfg.min_col_w);
    let nx_b = ((cfg.x_hi - cfg.x_lo) / col_w).round().max(1.0) as usize;
    let ny_b = ((cfg.y_hi - cfg.y_lo) / col_w).round().max(1.0) as usize;
    let dz_b = if cfg.use_tent_kernel {
        0.5 * cfg.spacing
    } else {
        cfg.spacing
    };
    let nz_b = ((cfg.z_bed_hi - cfg.z_bed_lo) / dz_b).ceil().max(1.0) as usize;
    let cell_vol = col_w * col_w * dz_b;
    let inv_rho_s = 1.0 / cfg.rho_s;

    let mut mass_free_kg = 0.0;
    let mut n_free = 0usize;
    let mut v_max_sph = 0.0_f64;
    let mut n_nan_sph = 0usize;

    let z_bed = if cfg.use_tent_kernel {
        let mut vol_bins = vec![0.0_f64; nx_b * ny_b * nz_b];
        let inv_sp = 1.0 / cfg.spacing;
        inspect_sph_with_reg(parent, cfg.subapp_name, |atoms, sph, reg| {
            let erosion_opt = if cfg.account_partial_erosion {
                reg.get::<SphSubgridErosionData>()
            } else {
                None
            };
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
                    n_nan_sph += 1;
                    continue;
                }
                let m = sph.particle_mass[i];
                let intact = erosion_opt
                    .as_ref()
                    .and_then(|e| e.progress.get(i).copied())
                    .map(|xi| (1.0 - xi).clamp(0.0, 1.0))
                    .unwrap_or(1.0);
                let vp = m * inv_rho_s * intact;
                mass_free_kg += m;
                let spd = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                if spd > v_max_sph {
                    v_max_sph = spd;
                }
                n_free += 1;

                let ix = ((p[0] - cfg.x_lo) / col_w).floor() as isize;
                let iy = ((p[1] - cfg.y_lo) / col_w).floor() as isize;
                if ix >= 0 && (ix as usize) < nx_b && iy >= 0 && (iy as usize) < ny_b {
                    let base = (iy as usize * nx_b + ix as usize) * nz_b;
                    let iz_lo = (((p[2] - cfg.spacing - cfg.z_bed_lo) / dz_b) - 0.5).ceil() as isize;
                    let iz_hi = (((p[2] + cfg.spacing - cfg.z_bed_lo) / dz_b) - 0.5).floor() as isize;
                    for iz in iz_lo..=iz_hi {
                        if iz >= 0 && (iz as usize) < nz_b {
                            let z_bin = cfg.z_bed_lo + (iz as f64 + 0.5) * dz_b;
                            let w = (1.0 - (p[2] - z_bin).abs() * inv_sp).max(0.0) * 0.5;
                            vol_bins[base + iz as usize] += vp * w;
                        }
                    }
                }
            }
        });

        let mut z_bed = vec![cfg.z_bed_lo; nx_b * ny_b];
        for iy in 0..ny_b {
            for ix in 0..nx_b {
                let base = (iy * nx_b + ix) * nz_b;
                let mut top_z = cfg.z_bed_lo;
                let mut prev_phi = 0.0;
                let mut entered_bed = false;
                for iz in 0..nz_b {
                    let phi = vol_bins[base + iz] / cell_vol;
                    if phi >= cfg.phi_thresh {
                        top_z = cfg.z_bed_lo + (iz as f64 + 0.5) * dz_b;
                        prev_phi = phi;
                        entered_bed = true;
                    } else if entered_bed {
                        let denom = (prev_phi - phi).max(1e-12);
                        let frac = ((prev_phi - cfg.phi_thresh) / denom).clamp(0.0, 1.0);
                        top_z = cfg.z_bed_lo + ((iz as f64 - 0.5) + frac) * dz_b;
                        break;
                    }
                }
                z_bed[iy * nx_b + ix] = top_z;
            }
        }
        z_bed
    } else {
        let mut counts = vec![0usize; nx_b * ny_b * nz_b];
        let mut v_p_sum = 0.0;
        inspect_sph(parent, cfg.subapp_name, |atoms, sph| {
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
                    n_nan_sph += 1;
                    continue;
                }
                let m = sph.particle_mass[i];
                mass_free_kg += m;
                v_p_sum += m * inv_rho_s;
                let spd = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                if spd > v_max_sph {
                    v_max_sph = spd;
                }
                n_free += 1;

                let ix = ((p[0] - cfg.x_lo) / col_w).floor() as isize;
                let iy = ((p[1] - cfg.y_lo) / col_w).floor() as isize;
                let iz = ((p[2] - cfg.z_bed_lo) / dz_b).floor() as isize;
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

        let mean_vp = if n_free > 0 {
            v_p_sum / (n_free as f64)
        } else {
            cfg.spacing.powi(3) * cfg.default_phi_fallback
        };
        let mut z_bed = vec![cfg.z_bed_lo; nx_b * ny_b];
        for iy in 0..ny_b {
            for ix in 0..nx_b {
                let base = (iy * nx_b + ix) * nz_b;
                let mut top_z = cfg.z_bed_lo;
                let mut prev_phi = 0.0;
                for iz in 0..nz_b {
                    let phi = (counts[base + iz] as f64) * mean_vp / cell_vol;
                    if phi >= cfg.phi_thresh {
                        top_z = cfg.z_bed_lo + (iz as f64 + 0.5) * dz_b;
                        prev_phi = phi;
                    } else if iz > 0 {
                        let denom = (prev_phi - phi).max(1e-12);
                        let frac = ((prev_phi - cfg.phi_thresh) / denom).clamp(0.0, 1.0);
                        top_z = cfg.z_bed_lo + ((iz as f64 - 0.5) + frac) * dz_b;
                        break;
                    }
                }
                z_bed[iy * nx_b + ix] = top_z;
            }
        }
        z_bed
    };

    BedSurface {
        nx_b,
        ny_b,
        col_w,
        z_bed,
        mass_free_kg,
        n_free,
        v_max_sph,
        n_nan_sph,
    }
}

/// Measure initial settled bed top elevation as the 98th percentile of free SPH
/// particle `z` coordinates (in the `"sph"` sub-App).
pub fn measure_initial_bed_top(parent: &App) -> f64 {
    measure_initial_bed_top_in(parent, "sph")
}

/// Sub-App-name-parameterized variant of [`measure_initial_bed_top`].
pub fn measure_initial_bed_top_in(parent: &App, subapp_name: &str) -> f64 {
    let mut zs = Vec::new();
    inspect_sph(parent, subapp_name, |atoms, sph| {
        for i in 0..atoms.nlocal() as usize {
            if sph.is_boundary[i] <= 0.5 {
                zs.push(atoms.pos[i][2]);
            }
        }
    });
    if zs.is_empty() {
        return 0.0;
    }
    zs.sort_by(|a, b| a.total_cmp(b));
    let idx = ((zs.len() as f64) * 0.98) as usize;
    zs[idx.min(zs.len() - 1)]
}

/// Measure initial settled bed top elevation as the median column elevation of
/// the extracted 2-D bed surface (used with `use_tent_kernel = true`).
pub fn measure_initial_bed_top_surface(parent: &App, cfg: &CraterConfig) -> f64 {
    let mut surf = extract_bed_surface(parent, cfg);
    if surf.z_bed.is_empty() {
        return 0.0;
    }
    surf.z_bed.sort_by(|a, b| a.total_cmp(b));
    surf.z_bed[surf.z_bed.len() / 2]
}

/// Measure 3-D crater depth, outer width, equivalent radius, volume, mass
/// conservation inventory, eroded particle count, and centerline `x`-profile.
pub fn measure_crater(parent: &App, z0_bed: f64, cfg: &CraterConfig) -> CraterMetrics {
    let surf = extract_bed_surface(parent, cfg);
    let nx_b = surf.nx_b;
    let ny_b = surf.ny_b;
    let col_w = surf.col_w;

    let mut n_eroded = 0usize;
    inspect_sph(parent, cfg.subapp_name, |atoms, sph| {
        for i in 0..atoms.nlocal() as usize {
            if sph.is_boundary[i] > 0.5 {
                continue;
            }
            let p = atoms.pos[i];
            let v = atoms.vel[i];
            let speed = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            if p[2] > z0_bed + cfg.spacing || speed > cfg.eroded_speed_thresh {
                n_eroded += 1;
            }
        }
    });

    // Centerline depth: minimum z_bed within r <= r_center of (x_center, 0.0).
    let mut min_z_center = z0_bed;
    for iy in 0..ny_b {
        let cy = cfg.y_lo + (iy as f64 + 0.5) * col_w;
        for ix in 0..nx_b {
            let cx = cfg.x_lo + (ix as f64 + 0.5) * col_w;
            let dx = cx - cfg.x_center;
            if (dx * dx + cy * cy).sqrt() <= cfg.r_center {
                min_z_center = min_z_center.min(surf.z_bed[iy * nx_b + ix]);
            }
        }
    }
    let depth_m = (z0_bed - min_z_center).max(0.0);

    // Crater volume, outer width, and equivalent circular radius.
    let dep_cut = (0.15 * depth_m).max(cfg.dep_cut_spacing_frac * cfg.spacing);
    let mut vol_raw = 0.0;
    let mut area_crater = 0.0;
    let mut r_outer = 0.0_f64;
    for iy in 0..ny_b {
        let cy = cfg.y_lo + (iy as f64 + 0.5) * col_w;
        for ix in 0..nx_b {
            let cx = cfg.x_lo + (ix as f64 + 0.5) * col_w;
            let dx = cx - cfg.x_center;
            let r = (dx * dx + cy * cy).sqrt();
            if let Some(r_max) = cfg.r_volume_max {
                if r > r_max {
                    continue;
                }
            }
            let dep = z0_bed - surf.z_bed[iy * nx_b + ix];
            if dep > dep_cut {
                vol_raw += dep * col_w * col_w;
                area_crater += col_w * col_w;
                if r > r_outer {
                    r_outer = r;
                }
            }
        }
    }
    let volume_m3 = if cfg.half_window {
        2.0 * vol_raw
    } else {
        vol_raw
    };
    let width_m = 2.0 * r_outer;
    let radius_m = (area_crater / PI).sqrt();

    // Centerline x-profile (row closest to y = 0).
    let iy0 = if cfg.half_window { 0 } else { ny_b / 2 };
    let mut z_profile_x = Vec::with_capacity(nx_b);
    for ix in 0..nx_b {
        let cx = cfg.x_lo + (ix as f64 + 0.5) * col_w;
        z_profile_x.push((cx, surf.z_bed[iy0 * nx_b + ix]));
    }

    CraterMetrics {
        depth_m,
        width_m,
        radius_m,
        volume_m3,
        mass_free_kg: surf.mass_free_kg,
        n_free: surf.n_free,
        n_eroded,
        v_max_sph: surf.v_max_sph,
        n_nan_sph: surf.n_nan_sph,
        z_profile_x,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use grass_multi::MultiAppExt;
    use sph_core::prelude::SphAtom;

    fn make_synthetic_bed(crater_radius: f64, crater_depth: f64) -> App {
        let mut sph_app = App::new();
        let mut atoms = Atom::new();

        let sp: f64 = 0.005;
        let half_xy: f64 = 0.04;
        let h_bed: f64 = 0.03;
        let rho_b: f64 = 1590.0;
        let m_p = rho_b * sp * sp * sp;

        let nx = ((2.0 * half_xy) / sp).round() as usize;
        let nz = (h_bed / sp).round() as usize;
        let mut tag = 1u32;
        for ix in 0..nx {
            let x = -half_xy + (ix as f64 + 0.5) * sp;
            for iy in 0..nx {
                let y = -half_xy + (iy as f64 + 0.5) * sp;
                let r = (x * x + y * y).sqrt();
                let z_top = if crater_radius > 0.0 && r < crater_radius {
                    -crater_depth * (1.0 - (r / crater_radius).powi(2))
                } else {
                    0.0
                };
                for iz in 0..nz {
                    let z = -h_bed + (iz as f64 + 0.5) * sp;
                    if z <= z_top {
                        // SAFETY: test-only synthetic Atom populated before registering SphAtom.
                        unsafe {
                            atoms.push_test_atom(tag, [x, y, z], 0.5 * sp, m_p);
                        }
                        tag += 1;
                    }
                }
            }
        }
        let n = tag - 1;
        unsafe {
            atoms.set_layout_unchecked(n, 0, u64::from(n));
        }
        sph_app.add_resource(atoms);
        sph_app.add_resource(AtomDataRegistry::new());
        soil_core::register_atom_data_in_app(&mut sph_app, SphAtom::new());
        {
            let reg = sph_app.get_resource_ref::<AtomDataRegistry>().unwrap();
            let mut sph = reg.expect_mut::<SphAtom>("SphAtom");
            for i in 0..n as usize {
                sph.is_boundary[i] = 0.0;
                sph.particle_mass[i] = m_p;
            }
        }

        let mut parent = App::new();
        parent.add_subapp("sph", sph_app);
        parent.prepare();
        parent
    }

    #[test]
    fn flat_bed_has_zero_crater_depth_and_volume() {
        let parent = make_synthetic_bed(0.0, 0.0);
        let z0 = measure_initial_bed_top(&parent);
        assert!(z0 < 0.0 && z0 > -0.005, "unexpected z0={z0}");

        let cfg = CraterConfig::symmetric(0.04, 0.03, 0.012, 0.005, 0.005, 2650.0, 0.010);
        let m = measure_crater(&parent, z0, &cfg);
        assert!(m.depth_m < 1e-3, "flat bed depth={}", m.depth_m);
        assert_eq!(m.volume_m3, 0.0);
        assert_eq!(m.n_eroded, 0);
        assert_eq!(m.n_nan_sph, 0);
        assert!(m.mass_free_kg > 0.0);
    }

    #[test]
    fn carved_parabolic_crater_detected_in_both_modes() {
        let parent = make_synthetic_bed(0.020, 0.015);
        let z0_pct = measure_initial_bed_top(&parent);

        let mut cfg_disc = CraterConfig::symmetric(0.04, 0.03, 0.012, 0.005, 0.005, 2650.0, 0.010);
        let m_disc = measure_crater(&parent, z0_pct, &cfg_disc);
        assert!(m_disc.depth_m > 0.008 && m_disc.depth_m < 0.020, "disc depth={}", m_disc.depth_m);
        assert!(m_disc.volume_m3 > 0.0);
        assert!(m_disc.width_m > 0.015);
        assert!(m_disc.radius_m > 0.005);

        cfg_disc.use_tent_kernel = true;
        let z0_surf = measure_initial_bed_top_surface(&parent, &cfg_disc);
        let m_tent = measure_crater(&parent, z0_surf, &cfg_disc);
        assert!(m_tent.depth_m > 0.008 && m_tent.depth_m < 0.020, "tent depth={}", m_tent.depth_m);
        assert!(m_tent.volume_m3 > 0.0);

        // Footprint-restricted volume integration preserves an interior crater
        // when r_volume_max encloses it, and shrinks volume when r_volume_max
        // clips the outer rim.
        let mut cfg_enclose = cfg_disc;
        cfg_enclose.r_volume_max = Some(0.035);
        let m_enclose = measure_crater(&parent, z0_surf, &cfg_enclose);
        assert!(
            (m_enclose.volume_m3 - m_tent.volume_m3).abs() < 1e-12,
            "enclosing r_volume_max should preserve volume: {} vs {}",
            m_enclose.volume_m3,
            m_tent.volume_m3
        );

        let mut cfg_clip = cfg_disc;
        cfg_clip.r_volume_max = Some(0.010);
        let m_clip = measure_crater(&parent, z0_surf, &cfg_clip);
        assert!(m_clip.volume_m3 > 0.0 && m_clip.volume_m3 < m_tent.volume_m3);
        assert!(m_clip.width_m <= 0.020 + 1e-9);
    }
}
