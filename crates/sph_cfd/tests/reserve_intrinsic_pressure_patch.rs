use cfd_eos::{Eos, IdealGas};
use cfd_state::{CfdState, ConsVar, PrimVar};
use field_core::{FvMesh, StructuredMesh, UniformMesh, UniformMeshConfig};
use sph_cfd::volfrac::{
    assemble_granular_exchange_with_dt, BoundaryWrap, DepositionKernel, DragIntegration,
    GranularDragConfig, GranularDragLaw, PeriPoint, PointGranularDrag, PorosityConfig,
    PorosityField,
};

fn parcel(id: u64, pos: [f64; 3], volume: f64) -> PeriPoint {
    PeriPoint {
        id,
        pos,
        vel: [1.0, -2.0, 3.0],
        volume,
    }
}

fn assert_force(actual: [f64; 3], expected: [f64; 3]) {
    for d in 0..3 {
        assert!(
            (actual[d] - expected[d]).abs() <= 1e-11,
            "axis {d}: got {actual:?}, expected {expected:?}"
        );
    }
}

fn check_patch(
    pressure: impl Fn(f64, f64, f64) -> f64,
    points: &[PeriPoint],
    expected: &[[f64; 3]],
) {
    let mesh = UniformMesh::from_config(&UniformMeshConfig {
        nx: 6,
        ny: 6,
        nz: 6,
        ng: 1,
        bounds_lo: [0.0; 3],
        bounds_hi: [6.0, 12.0, 18.0],
        ..Default::default()
    });
    let eos = IdealGas::air();
    let n = mesh.n_cells_total();
    let mut u = vec![ConsVar::ZERO; n];
    let mut porosity = PorosityField {
        eps: vec![0.0; n],
        phi: vec![0.0; n],
        solid_vol: vec![0.0; n],
        deps_dt: vec![0.0; n],
    };
    for k in 0..8 {
        for j in 0..8 {
            for i in 0..8 {
                let c = mesh.idx_raw(i, j, k);
                let x = i as f64 - 0.5;
                let y = (j as f64 - 0.5) * 2.0;
                let z = (k as f64 - 0.5) * 3.0;
                let eps = if (i + j + k) % 2 == 0 { 0.5 } else { 0.75 };
                porosity.eps[c] = eps;
                porosity.phi[c] = 1.0 - eps;
                porosity.solid_vol[c] = (1.0 - eps) * mesh.cell_volume(c);
                let p = pressure(x, y, z);
                let gas = PrimVar::new(1.0, 0.0, 0.0, 0.0, p, p / 287.0);
                u[c] = eos.prim_to_cons(&gas) * eps;
            }
        }
    }
    let mut state = CfdState {
        u0: u.clone(),
        u,
        rhs: vec![ConsVar::ZERO; n],
    };
    let mut forces = Vec::new();
    let totals = assemble_granular_exchange_with_dt(
        &mesh,
        &mut state,
        &porosity,
        &eos,
        points,
        &PointGranularDrag::uniform(GranularDragLaw::Zero),
        PorosityConfig {
            kernel: DepositionKernel::Trilinear,
            wrap: BoundaryWrap {
                periodic: [false; 3],
            },
            eps_min: 0.25,
        },
        GranularDragConfig {
            integration: DragIntegration::Explicit,
            include_pressure_grad: true,
            include_drag_work: true,
            ..Default::default()
        },
        0.01,
        &mut forces,
    );

    assert_eq!(forces.len(), points.len());
    assert_eq!(expected.len(), points.len());
    for (force, &target) in forces.iter().zip(expected) {
        assert_force(force.pressure_grad, target);
        assert_eq!(force.drag, [0.0; 3]);
    }
    assert_force(
        totals.pd_pgrad_force,
        std::array::from_fn(|d| expected.iter().map(|f| f[d]).sum()),
    );
    assert_eq!(totals.pd_drag_force, [0.0; 3]);
    assert_eq!(totals.cfd_drag_sink, [0.0; 3]);
    assert_eq!(state.rhs.len(), n);
    for (c, r) in state.rhs.iter().enumerate() {
        assert_eq!(
            [r.rho, r.rho_u, r.rho_v, r.rho_w, r.rho_e],
            [0.0; 5],
            "RHS cell {c}"
        );
    }
}

#[test]
fn mixed_intrinsic_pressure_loads_off_center_parcels() {
    let points = [
        parcel(1, [2.25, 5.75, 8.25], 1.0 / 8.0),
        parcel(2, [2.875, 6.25, 9.75], 1.0 / 16.0),
    ];
    let expected = points.each_ref().map(|point| {
        let [x, y, z] = point.pos;
        [2.0 * y + z, 2.0 * x - 3.0 * z, x - 3.0 * y].map(|g| -point.volume * g)
    });
    check_patch(
        |x, y, z| 1024.0 + 2.0 * x * y - 3.0 * y * z + x * z,
        &points,
        &expected,
    );
}

#[test]
fn cubic_intrinsic_pressure_retains_centered_midpoint_correction() {
    // Centered differencing adds h² and midpoint averaging adds another 3h²/4.
    check_patch(
        |x, y, z| 1024.0 + x.powi(3) + y.powi(3) + z.powi(3),
        &[parcel(1, [3.0, 6.0, 9.0], 1.0 / 8.0)],
        &[[-28.75 / 8.0, -115.0 / 8.0, -258.75 / 8.0]],
    );
}
