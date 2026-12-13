use cfd_eos::{Eos, IdealGas};
use cfd_state::{CfdState, ConsVar, PrimVar};
use field_core::{FvMesh, StructuredMesh, UniformMesh, UniformMeshConfig};
use sph_cfd::volfrac::{
    assemble_granular_exchange_with_dt, BoundaryWrap, DepositionKernel, DragIntegration,
    GranularDragConfig, GranularDragLaw, PeriPoint, PointGranularDrag, PorosityConfig,
    PorosityField, R_GAS,
};

type Vector = [f64; 3];
const GAS: Vector = [0.75, -0.25, 0.5];
const EPS: f64 = 0.5;
const TOL: f64 = 1e-11;

fn dot(a: Vector, b: Vector) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross([x, y, z]: Vector, [u, v, w]: Vector) -> Vector {
    [y * w - z * v, z * u - x * w, x * v - y * u]
}

fn probe([x, y, z]: Vector) -> Vector {
    [y * z, x * z, x * y]
}

fn force(p: &PeriPoint) -> Vector {
    let slip: Vector = std::array::from_fn(|i| GAS[i] - p.vel[i]);
    let scale = p.volume * (1.5 + 3.5 * dot(slip, slip).sqrt());
    slip.map(|s| scale * s)
}

fn exchange() -> (UniformMesh, CfdState, [PeriPoint; 2]) {
    let mesh = UniformMesh::from_config(&UniformMeshConfig {
        nx: 6,
        ny: 6,
        nz: 6,
        ng: 1,
        bounds_lo: [0.0; 3],
        bounds_hi: [6.0, 12.0, 18.0],
        ..Default::default()
    });
    let points = [
        PeriPoint {
            id: 1,
            pos: [2.25, 5.75, 8.25],
            vel: [-0.5, 0.25, 0.75],
            volume: 0.08,
        },
        PeriPoint {
            id: 2,
            pos: [2.875, 6.25, 9.75],
            vel: [0.5, -0.75, -0.5],
            volume: 0.05,
        },
    ];
    let n = mesh.n_cells_total();
    let eos = IdealGas::air();
    let gas = eos.prim_to_cons(&PrimVar::new(
        2.0,
        GAS[0],
        GAS[1],
        GAS[2],
        1e5,
        1e5 / (2.0 * R_GAS),
    )) * EPS;
    let mut state = CfdState {
        u: vec![gas; n],
        u0: vec![gas; n],
        rhs: vec![ConsVar::ZERO; n],
    };
    let porosity = PorosityField {
        eps: vec![EPS; n],
        ..Default::default()
    };
    assemble_granular_exchange_with_dt(
        &mesh,
        &mut state,
        &porosity,
        &eos,
        &points,
        &PointGranularDrag::uniform(GranularDragLaw::Ergun { diameter: 1.0 }),
        PorosityConfig {
            kernel: DepositionKernel::Trilinear,
            wrap: BoundaryWrap::ALL,
            eps_min: 1e-6,
        },
        GranularDragConfig {
            viscosity: 0.01,
            include_pressure_grad: false,
            include_drag_work: true,
            integration: DragIntegration::Explicit,
            ..Default::default()
        },
        0.01,
        &mut Vec::new(),
    );
    (mesh, state, points)
}

fn for_each_owned(
    mesh: &UniformMesh,
    state: &CfdState,
    mut visit: impl FnMut(Vector, Vector, f64),
) {
    let ng = mesh.n_ghost();
    let [nx, ny, nz] = mesh.dims();
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let c = mesh.idx_raw(i + ng, j + ng, k + ng);
                let center = [i as f64 + 0.5, 2.0 * j as f64 + 1.0, 3.0 * k as f64 + 1.5];
                let rhs = &state.rhs[c];
                let volume = mesh.cell_volume(c);
                visit(
                    center,
                    [rhs.rho_u, rhs.rho_v, rhs.rho_w].map(|m| volume * m),
                    volume * rhs.rho_e,
                );
            }
        }
    }
}

#[test]
fn drag_balances_moment_about_origin() {
    let (mesh, state, points) = exchange();
    let mut particle = [0.0; 3];
    for p in &points {
        let moment = cross(p.pos, force(p));
        for i in 0..3 {
            particle[i] += moment[i];
        }
    }
    let mut fluid = [0.0; 3];
    for_each_owned(&mesh, &state, |center, momentum, _| {
        let moment = cross(center, momentum);
        for i in 0..3 {
            fluid[i] += moment[i];
        }
    });
    for i in 0..3 {
        assert!(particle[i].abs() > TOL);
        let residual = fluid[i] + particle[i];
        assert!(
            residual.abs() <= TOL,
            "moment axis {i}: residual {residual:e}"
        );
    }
}

#[test]
fn drag_preserves_virtual_work_and_weighted_energy() {
    let (mesh, state, points) = exchange();
    let mut particle_work = 0.0;
    let mut particle_energy = 0.0;
    for p in &points {
        let b = probe(p.pos);
        let f = force(p);
        particle_work += dot(b, f);
        particle_energy += b[0] * dot(f, p.vel);
    }
    assert!(particle_work.abs() > TOL);
    assert!(particle_energy.abs() > TOL);
    let mut fluid_work = 0.0;
    let mut fluid_energy = 0.0;
    for_each_owned(&mesh, &state, |center, momentum, energy| {
        let b = probe(center);
        fluid_work += dot(b, momentum);
        fluid_energy += b[0] * energy;
    });
    let work_residual = fluid_work + particle_work;
    let energy_residual = fluid_energy + particle_energy;
    assert!(
        work_residual.abs() <= TOL,
        "virtual work residual {work_residual:e}"
    );
    assert!(
        energy_residual.abs() <= TOL,
        "weighted energy residual {energy_residual:e}"
    );
}
