//! Partial erosion and porosity refresh in a closed periodic/slip-wall box, on any number of ranks.
//!
//! ```bash
//! cargo test -p sph_cfd --features mpi-routing --test mpi_partial_erosion_closed_box --no-run
//! mpirun -np 4 <test-bin> --nocapture
//! ```

use std::any::TypeId;

use cfd_boundary::{BoundaryRegistry, Periodic, SlipWall, StructuredBoundaryPlugin};
use cfd_eos::{Eos, IdealGas};
use cfd_riemann::Hllc;
use cfd_solver::{CfdStatePlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin};
use cfd_state::{CfdState, PrimVar};
use field_core::*;
use grass_app::prelude::*;
use grass_multi::SubApps;
use sph_cfd::volfrac::*;
use sph_core::prelude::*;

const RHO_S: f64 = 2650.0;
const P0: f64 = 101_325.0;
const T0: f64 = 300.0;
const EXCHANGE_DT: f64 = 1.0e-6;
const PCFG: PorosityConfig = PorosityConfig {
    kernel: DepositionKernel::Trilinear,
    wrap: BoundaryWrap {
        periodic: [true, true, false],
    },
    eps_min: 0.1,
};

#[derive(Clone, Copy, Debug, PartialEq)]
enum Driver {
    Transient,
    QuasiSteady,
}

fn decomposition(size: i32) -> [i32; 3] {
    match size {
        1 => [1, 1, 1],
        2 => [2, 1, 1],
        4 => [2, 2, 1],
        n => [n, 1, 1],
    }
}

#[derive(Clone, Copy)]
struct Case {
    driver: Driver,
    law: GranularDragLaw,
    gas_u: f64,
    bed_density: f64,
    restart: &'static str,
    shields: Option<SubgridShieldsConfig>,
    partial_erosion: bool,
    mean_force: bool,
}

impl Case {
    fn new(driver: Driver) -> Self {
        Self {
            driver,
            law: GranularDragLaw::Zero,
            gas_u: 0.0,
            bed_density: 1590.0,
            restart: "",
            shields: None,
            partial_erosion: true,
            mean_force: false,
        }
    }
}

fn output_dir(comm: &CommHandle) -> std::path::PathBuf {
    std::env::temp_dir().join(format!("sph_cfd_closed_box_np{}", comm.size()))
}

fn build_parent(comm: &CommHandle, case: Case) -> App {
    let Case {
        driver,
        law,
        gas_u,
        bed_density,
        restart,
        shields,
        partial_erosion,
        mean_force,
    } = case;
    let [px, py, pz] = decomposition(comm.size());
    let dir = output_dir(comm).to_string_lossy().into_owned();
    let mut sph = App::new();
    sph.add_resource(grass_io::Config::from_str(&format!(
        "[comm]\nprocessors_x={px}\nprocessors_y={py}\nprocessors_z={pz}\n\
         [domain]\nx_low=0.0\nx_high=0.04\ny_low=0.0\ny_high=0.04\nz_low=0.0\nz_high=0.08\n\
         boundary_x=\"periodic\"\nboundary_y=\"periodic\"\nboundary_z=\"fixed\"\n\
         [neighbor]\nnewton=false\nskin_fraction=1.15\nbin_size=0.015\n\
         [gravity]\ngx=0.0\ngy=0.0\ngz=0.0\n\
         [sph]\n[[sph.materials]]\nname=\"s\"\nmu_s=0.38\nmu_2=0.64\ni0=0.28\n\
         rho_s={RHO_S}\nrho_c=1590.0\nbulk_modulus=1.0e5\npoisson=0.3\nd=3.0e-4\nrestitution=0.7\n\
         [[sph.insert]]\nmaterial=\"s\"\nregion_min=[0.0,0.0,0.02]\nregion_max=[0.04,0.04,0.04]\n\
         spacing=0.005\nrest_density={bed_density}\nvelocity=[2.5,-2.2,0.0]\n\
         {restart}[output]\ndir=\"{dir}\"\n[[run]]\nname=\"box\"\nsteps=1000000\ndt=1.0e-5\n"
    )));
    sph.add_resource(grass_io::Input {
        filename: "closed_box".into(),
        output_dir: Some(dir),
    });
    sph.add_plugins(CorePlugins)
        .add_plugins(SphDefaultPlugins)
        .add_plugins(SphGravityPlugin);
    if partial_erosion {
        register_sph_partial_erosion(&mut sph);
    }

    let mut bcs = BoundaryRegistry::default();
    for side in [
        BoundarySide::XLo,
        BoundarySide::XHi,
        BoundarySide::YLo,
        BoundarySide::YHi,
    ] {
        bcs.set(side, Periodic);
    }
    bcs.set(BoundarySide::ZLo, SlipWall);
    bcs.set(BoundarySide::ZHi, SlipWall);
    let mesh = UniformMeshConfig {
        nx: 8,
        ny: 8,
        nz: 8,
        ng: 2,
        bounds_lo: [0.0; 3],
        bounds_hi: [0.04, 0.04, 0.08],
        ..Default::default()
    };
    let mut cfd = App::new();
    cfd.add_plugins(CommPlugin)
        .add_plugins(FieldRegistryPlugin)
        .add_plugins(
            UniformMeshPlugin::new(mesh)
                .with_halo_periodicity(HaloPeriodicity::on([true, true, false])),
        )
        .add_plugins(CfdStatePlugin::new(move |_x: Vec3| {
            let rho = P0 / (R_GAS * T0);
            IdealGas::air().prim_to_cons(&PrimVar::new(rho, gas_u, 0.0, 0.0, P0, T0))
        }))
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
                include_pressure_grad: false,
                ..Default::default()
            },
            law,
        ));
    if let Some(cfg) = shields {
        cfd.add_plugins(SubgridShieldsSinkPlugin::new(cfg));
    }
    if mean_force {
        cfd.add_plugins(ExchangeMeanPlugin);
    }
    if driver == Driver::QuasiSteady {
        cfd.add_plugins(QuasiSteadyAdvancePlugin::<UniformMesh>::new());
    }
    cfd.add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
        cfl: 0.4,
        fixed_dt: Some(EXCHANGE_DT),
        viscous: false,
    }));

    let parent = couple_sph_cfd_volfrac(sph, cfd, RHO_S, PCFG, 0, 0);
    predeposit_initial_porosity(&parent, RHO_S, PCFG);
    parent
}

fn tick(parent: &mut App, name: &str, n: usize) {
    let cell = parent.get_mut_resource(TypeId::of::<SubApps>()).unwrap();
    let mut guard = cell.borrow_mut();
    let subs = guard.downcast_mut::<SubApps>().unwrap();
    for _ in 0..n {
        subs.tick(name);
    }
}

fn advance_gas(parent: &mut App, driver: Driver) {
    if driver == Driver::Transient {
        return tick(parent, "cfd", 6);
    }
    let cfg = QuasiSteadyConfig {
        preconditioning: LowMachPrecond::WeissSmith(WeissSmithPrecondConfig {
            min_mach: 0.12,
            min_velocity: 2.0,
            cfl_pseudo: Some(0.35),
            local_time_stepping: false,
            max_local_dt_ratio: 1.0,
            anderson_depth: 0,
            anderson_interval: 10,
            anderson_reg: 1e-10,
            ..Default::default()
        }),
        max_substeps: 20,
        min_substeps: 8,
        ..Default::default()
    };
    let cell = parent.get_mut_resource(TypeId::of::<SubApps>()).unwrap();
    let mut guard = cell.borrow_mut();
    let subs = guard.downcast_mut::<SubApps>().unwrap();
    advance_subapp_quasi_steady(subs, "cfd", 5.0e-3, &cfg);
}

fn set_progress(parent: &App, xi: impl Fn(u32) -> f64) {
    inspect_subapp_resource(parent, "sph", |atoms: &Atom| {
        inspect_subapp_resource(parent, "sph", |reg: &AtomDataRegistry| {
            let mut col = reg.get_mut::<SphSubgridErosionData>().unwrap();
            for i in 0..atoms.nlocal() as usize {
                col.progress[i] = xi(atoms.tag[i]);
            }
        });
    });
}

#[derive(Clone, Copy, Debug)]
struct Gas {
    solid_volume: f64,
    mass: f64,
    momentum_x: f64,
    p_min: f64,
    p_max: f64,
}

fn gas(comm: &CommHandle, parent: &App) -> Gas {
    let mut g = Gas {
        solid_volume: 0.0,
        mass: 0.0,
        momentum_x: 0.0,
        p_min: f64::INFINITY,
        p_max: f64::NEG_INFINITY,
    };
    inspect_subapp_resource(parent, "cfd", |mesh: &UniformMesh| {
        inspect_subapp_resource(parent, "cfd", |reg: &FieldRegistry| {
            let state = reg.expect::<CfdState>("CfdState");
            let por = reg.expect::<PorosityField>("PorosityField");
            for c in (0..mesh.n_cells_total()).filter(|&c| mesh.is_local_cell(c)) {
                let v = mesh.cell_volume(c);
                let p = IdealGas::air().pressure(&(state.u[c] * (1.0 / por.eps[c])));
                g.solid_volume += (1.0 - por.eps[c]) * v;
                g.mass += state.u[c].rho * v;
                g.momentum_x += state.u[c].rho_u * v;
                g.p_min = g.p_min.min(p);
                g.p_max = g.p_max.max(p);
            }
        });
    });
    Gas {
        solid_volume: comm.all_reduce_sum(g.solid_volume),
        mass: comm.all_reduce_sum(g.mass),
        momentum_x: comm.all_reduce_sum(g.momentum_x),
        p_min: comm.all_reduce_min(g.p_min),
        p_max: comm.all_reduce_max(g.p_max),
    }
}

fn expected_solid_volume(comm: &CommHandle, parent: &App, xi: impl Fn(u32) -> f64) -> f64 {
    let mut v = 0.0;
    inspect_subapp_resource(parent, "sph", |atoms: &Atom| {
        inspect_subapp_resource(parent, "sph", |reg: &AtomDataRegistry| {
            let sph = reg.expect::<SphAtom>("SphAtom");
            for i in 0..atoms.nlocal() as usize {
                let intact = (1.0 - xi(atoms.tag[i])).clamp(0.0, 1.0);
                v += sph.particle_mass[i] / RHO_S * intact;
            }
        });
    });
    comm.all_reduce_sum(v)
}

fn assert_close(label: &str, a: f64, b: f64, rel: f64) {
    assert!(
        (a - b).abs() <= rel * b.abs().max(1e-300),
        "{label}: got {a:.12e}, expected {b:.12e}"
    );
}

fn exchange(parent: &mut App, driver: Driver, scratch: &mut PorosityRefreshScratch) -> f64 {
    parent.run();
    sync_subgrid_shields_progress_to_cfd(parent);
    let added = refresh_porosity_preserve_intrinsic_with_scratch(parent, PCFG, scratch);
    advance_gas(parent, driver);
    added.gas_mass_added
}

fn uneven_progress(tag: u32) -> f64 {
    [0.0, 0.3, 0.6, 1.0, 1.7][tag as usize % 5]
}

fn gas_at_rest_stays_at_rest(comm: &CommHandle, driver: Driver) {
    let label = format!("{driver:?} np={}", comm.size());
    let mut parent = build_parent(comm, Case::new(driver));
    let mut scratch = PorosityRefreshScratch::default();
    exchange(&mut parent, driver, &mut scratch);
    let before = gas(comm, &parent);
    set_progress(&parent, uneven_progress);
    let solid = expected_solid_volume(comm, &parent, uneven_progress);
    let added = comm.all_reduce_sum(exchange(&mut parent, driver, &mut scratch));
    for k in 1..=5 {
        let g = gas(comm, &parent);
        if comm.is_root() {
            println!(
                "{label} exchange {k}: solid={:.6e} gas={:.6e} p=[{:.3}, {:.3}]",
                g.solid_volume, g.mass, g.p_min, g.p_max
            );
        }
        assert_close(
            &format!("{label} solid volume"),
            g.solid_volume,
            solid,
            1e-11,
        );
        assert_close(
            &format!("{label} gas mass"),
            g.mass,
            before.mass + added,
            1e-11,
        );
        assert_close(&format!("{label} p_min"), g.p_min, P0, 1e-9);
        assert_close(&format!("{label} p_max"), g.p_max, P0, 1e-9);
        let again = comm.all_reduce_sum(exchange(&mut parent, driver, &mut scratch));
        assert!(
            again.abs() <= 1e-12 * g.mass,
            "{label}: refresh added {again:e} kg"
        );
    }
}

fn moving_bed_does_no_work_on_gas_at_rest(comm: &CommHandle, driver: Driver) {
    let label = format!("{driver:?} np={} moving bed", comm.size());
    let mut parent = build_parent(
        comm,
        Case {
            partial_erosion: false,
            ..Case::new(driver)
        },
    );
    let mut scratch = PorosityRefreshScratch::default();
    exchange(&mut parent, driver, &mut scratch);
    let mut expected = gas(comm, &parent).mass;
    for k in 1..=5 {
        with_subapp_resource(&parent, "sph", |atoms: &mut Atom| {
            for i in 0..atoms.nlocal() as usize {
                atoms.pos[i][2] += 5.0e-4;
            }
        });
        expected += comm.all_reduce_sum(exchange(&mut parent, driver, &mut scratch));
        let g = gas(comm, &parent);
        if comm.is_root() {
            println!("{label} {k}: p=[{:.3}, {:.3}]", g.p_min, g.p_max);
        }
        assert_close(&format!("{label} gas mass"), g.mass, expected, 1e-11);
        assert_close(&format!("{label} p_min"), g.p_min, P0, 1e-9);
        assert_close(&format!("{label} p_max"), g.p_max, P0, 1e-9);
    }
}

fn flow_sees_the_eroded_bed(comm: &CommHandle) {
    let driver = Driver::Transient;
    let momentum_loss = |xi: f64, bed_density: f64| {
        let mut parent = build_parent(
            comm,
            Case {
                law: GranularDragLaw::Gidaspow { diameter: 3.0e-4 },
                gas_u: 50.0,
                bed_density,
                ..Case::new(driver)
            },
        );
        set_progress(&parent, |_| xi);
        let mut scratch = PorosityRefreshScratch::default();
        parent.run();
        sync_subgrid_shields_progress_to_cfd(&parent);
        refresh_porosity_preserve_intrinsic_with_scratch(&parent, PCFG, &mut scratch);
        let start = gas(comm, &parent).momentum_x;
        advance_gas(&mut parent, driver);
        1.0 - gas(comm, &parent).momentum_x / start
    };
    let intact = momentum_loss(0.0, 1590.0);
    let half = momentum_loss(0.5, 1590.0);
    let half_mass_bed = momentum_loss(0.0, 795.0);
    let gone = momentum_loss(1.0, 1590.0);
    if comm.is_root() {
        println!(
            "np={} momentum loss: {intact:.4e} {half:.4e} {half_mass_bed:.4e} {gone:.4e}",
            comm.size()
        );
    }
    assert!(half < intact, "a half-eroded bed must slow the gas less");
    assert_close("half-eroded bed drag", half, half_mass_bed, 1e-10);
    assert!(gone.abs() < 1e-12, "a fully eroded bed must not slow it");
}

fn mass_balances_through_growth_reset_sort_and_removal(comm: &CommHandle, driver: Driver) {
    let label = format!("{driver:?} np={}", comm.size());
    let mut parent = build_parent(comm, Case::new(driver));
    let mut scratch = PorosityRefreshScratch::default();
    exchange(&mut parent, driver, &mut scratch);
    let total = |parent: &App| {
        let m = coupled_mass_inventory(parent);
        [m.intact_kg, m.eroded_kg, m.gas_kg].map(|v| comm.all_reduce_sum(v))
    };
    let [intact0, eroded0, gas0] = total(&parent);
    assert_eq!(eroded0, 0.0);
    let (mut gas_added, mut removed) = (0.0, 0.0);
    for k in 0..6u32 {
        let xi = move |tag: u32| match k {
            0..=2 => (0.13 * f64::from(k + 1) * f64::from(tag % 7)).min(2.0),
            3 => 0.0,
            _ => uneven_progress(tag + k),
        };
        set_progress(&parent, xi);
        tick(&mut parent, "sph", 20);
        if k == 5 && comm.is_root() {
            with_subapp_resource(&parent, "sph", |atoms: &mut Atom| {
                inspect_subapp_resource(&parent, "sph", |reg: &AtomDataRegistry| {
                    let mut store = soil_core::ParticleStore::new(atoms, reg);
                    store.discard_ghosts().unwrap();
                    removed = reg.expect::<SphAtom>("SphAtom").particle_mass[3];
                    store.swap_remove(3).unwrap();
                });
            });
        }
        gas_added += comm.all_reduce_sum(exchange(&mut parent, driver, &mut scratch));
        let [intact, eroded, gas_kg] = total(&parent);
        let removed_all = comm.all_reduce_sum(removed);
        assert_close(
            &format!("{label} solid"),
            intact + eroded + removed_all,
            intact0,
            1e-12,
        );
        assert_close(&format!("{label} gas"), gas_kg - gas_added, gas0, 1e-11);
        let seen = gas(comm, &parent).solid_volume * RHO_S;
        let expected = expected_solid_volume(comm, &parent, xi) * RHO_S;
        assert_close(&format!("{label} intact {k}"), intact, expected, 1e-12);
        assert_close(
            &format!("{label} bed seen by gas {k}"),
            seen,
            expected,
            1e-11,
        );
        if comm.is_root() {
            println!(
                "{label} k={k}: intact={intact:.6e} eroded={eroded:.6e} removed={removed_all:.3e} \
                 gas={gas_kg:.6e} gas_added={gas_added:+.6e}"
            );
        }
    }
}

fn restart_keeps_the_eroded_bed(comm: &CommHandle) {
    let driver = Driver::Transient;
    if comm.is_root() {
        let _ = std::fs::remove_dir_all(output_dir(comm).join("restart"));
    }
    comm.barrier();
    let mut first = build_parent(
        comm,
        Case {
            restart: "[restart]\ninterval=1\n",
            ..Case::new(driver)
        },
    );
    set_progress(&first, uneven_progress);
    tick(&mut first, "sph", 1);
    comm.barrier();

    let mut parent = build_parent(
        comm,
        Case {
            restart: "[restart]\nread=true\n",
            ..Case::new(driver)
        },
    );
    let solid = expected_solid_volume(comm, &parent, uneven_progress);
    let start = gas(comm, &parent);
    assert_close("restarted bed", start.solid_volume, solid, 1e-11);
    let mut scratch = PorosityRefreshScratch::default();
    for _ in 0..3 {
        exchange(&mut parent, driver, &mut scratch);
        let g = gas(comm, &parent);
        assert_close("restarted solid volume", g.solid_volume, solid, 1e-11);
        assert_close("restarted gas mass", g.mass, start.mass, 1e-11);
        assert_close("restarted p_min", g.p_min, P0, 1e-9);
        assert_close("restarted p_max", g.p_max, P0, 1e-9);
    }
}

fn shields_force_acts_on_the_whole_parcel(comm: &CommHandle) {
    let cfg = SubgridShieldsConfig {
        partial_porosity_erosion: true,
        parcel_spacing: 0.005,
        ..Default::default()
    };
    let mut parent = build_parent(
        comm,
        Case {
            gas_u: 50.0,
            shields: Some(cfg),
            ..Case::new(Driver::Transient)
        },
    );
    let is_top_layer = |z: f64| z > 0.035;
    inspect_subapp_resource(&parent, "sph", |atoms: &Atom| {
        inspect_subapp_resource(&parent, "sph", |reg: &AtomDataRegistry| {
            let mut col = reg.get_mut::<SphSubgridErosionData>().unwrap();
            for i in 0..atoms.nlocal() as usize {
                col.progress[i] = f64::from(u8::from(is_top_layer(atoms.pos[i][2])));
            }
        });
    });
    let mut scratch = PorosityRefreshScratch::default();
    exchange(&mut parent, Driver::Transient, &mut scratch);
    parent.run();
    let (mut eroded_force, mut volume) = (0.0, 0.0);
    inspect_subapp_resource(&parent, "cfd", |points: &PeriPointSet| {
        inspect_subapp_resource(&parent, "cfd", |sink: &SubgridShieldsSinkField| {
            for (p, f) in points.points.iter().zip(&sink.step_forces) {
                if is_top_layer(p.pos[2]) {
                    volume += p.volume;
                    eroded_force += f[0];
                }
            }
        });
    });
    assert_eq!(comm.all_reduce_sum(volume), 0.0);
    assert!(
        comm.all_reduce_sum(eroded_force) > 0.0,
        "eroded parcels must still be entrained"
    );
    let diag = apply_subgrid_shields_step(
        &mut parent,
        &cfg,
        EXCHANGE_DT,
        &mut SubgridShieldsScratch::default(),
    );
    assert!(comm.all_reduce_sum(diag.n_detaching as f64) > 0.0);

    let mismatched = SubgridShieldsConfig {
        partial_porosity_erosion: false,
        ..cfg
    };
    let misuse = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        apply_subgrid_shields_step(
            &mut parent,
            &mismatched,
            EXCHANGE_DT,
            &mut SubgridShieldsScratch::default(),
        )
    }));
    assert!(
        misuse.is_err(),
        "mismatched partial-erosion settings must stop"
    );
}

fn fully_eroded_parcels_are_carried_by_drag(comm: &CommHandle) {
    let cfg = SubgridShieldsConfig {
        partial_porosity_erosion: true,
        decouple_pinned_detach_sink: true,
        parcel_spacing: 0.005,
        ..Default::default()
    };
    let mut parent = build_parent(
        comm,
        Case {
            law: GranularDragLaw::DiFelice { diameter: 3.0e-4 },
            gas_u: 50.0,
            shields: Some(cfg),
            ..Case::new(Driver::Transient)
        },
    );
    inspect_subapp_resource(&parent, "sph", |atoms: &Atom| {
        inspect_subapp_resource(&parent, "sph", |reg: &AtomDataRegistry| {
            let mut col = reg.get_mut::<SphSubgridErosionData>().unwrap();
            for i in 0..atoms.nlocal() as usize {
                col.progress[i] = if atoms.pos[i][2] > 0.035 { 1.0 } else { 0.4 };
            }
        });
    });
    parent.run();
    refresh_porosity_preserve_intrinsic(&parent, PCFG);
    let start = gas(comm, &parent).momentum_x;
    tick(&mut parent, "cfd", 3);
    let lost = start - gas(comm, &parent).momentum_x;
    parent.run();
    apply_subgrid_shields_step(
        &mut parent,
        &cfg,
        EXCHANGE_DT,
        &mut SubgridShieldsScratch::default(),
    );

    let (mut given, mut weakest, mut eroded) = (0.0, f64::INFINITY, 0.0);
    inspect_subapp_resource(&parent, "sph", |atoms: &Atom| {
        inspect_subapp_resource(&parent, "sph", |reg: &AtomDataRegistry| {
            let sph = reg.expect::<SphAtom>("SphAtom");
            let force = reg.expect::<SphVolFracForceData>("SphVolFracForceData");
            let progress = reg.expect::<SphSubgridErosionData>("SphSubgridErosionData");
            for i in 0..atoms.nlocal() as usize {
                given += force.force[i][0] * EXCHANGE_DT;
                if progress.progress[i] >= 1.0 {
                    eroded += 1.0;
                    weakest = f64::min(weakest, force.force[i][0] / sph.particle_mass[i]);
                }
            }
        });
    });
    let (given, weakest) = (comm.all_reduce_sum(given), comm.all_reduce_min(weakest));
    let eroded = comm.all_reduce_sum(eroded);
    if comm.is_root() {
        println!(
            "np={} {eroded} eroded parcels: weakest drag {weakest:.6e} m/s2, \
             gas lost {lost:.12e}, parcels given {given:.12e}",
            comm.size()
        );
    }
    assert!(eroded > 0.0);
    assert!(weakest > 9.81, "an eroded parcel is not carried: {weakest:e} m/s2");
    assert_close("impulse given to the parcels", given, lost, 1e-9);
}

/// Mean acceleration of the top layer at erosion progress `xi` over an exchange of
/// `steps` gas steps. The impulse must match what the gas lost over all of them.
fn blended_acceleration(comm: &CommHandle, xi: f64, steps: usize) -> f64 {
    let cfg = SubgridShieldsConfig {
        partial_porosity_erosion: true,
        blend_eroded_drag: true,
        parcel_spacing: 0.005,
        ..Default::default()
    };
    let mut parent = build_parent(
        comm,
        Case {
            law: GranularDragLaw::DiFelice { diameter: 3.0e-4 },
            gas_u: 50.0,
            shields: Some(cfg),
            mean_force: true,
            ..Case::new(Driver::Transient)
        },
    );
    allow_unequal_exchange_intervals(&mut parent, "several gas steps, bed at rest");
    let is_top_layer = |z: f64| z > 0.035;
    inspect_subapp_resource(&parent, "sph", |atoms: &Atom| {
        inspect_subapp_resource(&parent, "sph", |reg: &AtomDataRegistry| {
            let mut col = reg.get_mut::<SphSubgridErosionData>().unwrap();
            for i in 0..atoms.nlocal() as usize {
                col.progress[i] = if is_top_layer(atoms.pos[i][2]) { xi } else { 0.0 };
            }
        });
    });
    parent.run();
    refresh_porosity_preserve_intrinsic(&parent, PCFG);
    let start = gas(comm, &parent).momentum_x;
    tick(&mut parent, "cfd", 3 * steps);
    let lost = start - gas(comm, &parent).momentum_x;
    let time = take_exchange_mean(&parent);
    assert_close("gas time", time, steps as f64 * EXCHANGE_DT, 1e-12);
    parent.run();
    apply_subgrid_shields_step(&mut parent, &cfg, time, &mut SubgridShieldsScratch::default());
    let (mut all, mut top, mut mass) = (0.0, 0.0, 0.0);
    inspect_subapp_resource(&parent, "sph", |atoms: &Atom| {
        inspect_subapp_resource(&parent, "sph", |reg: &AtomDataRegistry| {
            let sph = reg.expect::<SphAtom>("SphAtom");
            let force = reg.expect::<SphVolFracForceData>("SphVolFracForceData");
            for i in 0..atoms.nlocal() as usize {
                all += force.force[i][0];
                if is_top_layer(atoms.pos[i][2]) {
                    top += force.force[i][0];
                    mass += sph.particle_mass[i];
                }
            }
        });
    });
    assert_close("impulse of an exchange", comm.all_reduce_sum(all) * time, lost, 1e-9);
    comm.all_reduce_sum(top) / comm.all_reduce_sum(mass)
}

fn blended_drag_is_continuous(comm: &CommHandle) {
    let a = [0.0, 0.5, 0.999, 1.0].map(|xi| blended_acceleration(comm, xi, 5));
    if comm.is_root() {
        println!("np={} blended acceleration at xi = 0, 0.5, 0.999, 1: {a:.4?}", comm.size());
    }
    assert!(a[0] > a[1] && a[1] > a[2], "force must fall with erosion: {a:?}");
    assert!((a[3] / a[2] - 1.0).abs() < 0.01, "force jumps at full erosion: {a:?}");
}

#[test]
fn partial_erosion_is_consistent_in_a_closed_box() {
    let comm = CommHandle::new();
    for driver in [Driver::Transient, Driver::QuasiSteady] {
        gas_at_rest_stays_at_rest(&comm, driver);
        moving_bed_does_no_work_on_gas_at_rest(&comm, driver);
        mass_balances_through_growth_reset_sort_and_removal(&comm, driver);
    }
    flow_sees_the_eroded_bed(&comm);
    restart_keeps_the_eroded_bed(&comm);
    shields_force_acts_on_the_whole_parcel(&comm);
    fully_eroded_parcels_are_carried_by_drag(&comm);
    blended_drag_is_continuous(&comm);
    comm.finalize();
}
