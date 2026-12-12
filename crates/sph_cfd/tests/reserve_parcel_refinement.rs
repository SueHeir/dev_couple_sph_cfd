use field_core::{StructuredMesh, UniformMesh, UniformMeshConfig};
use sph_cfd::bed::{bed_fluid_force_z, deposit_bed_void_fraction, Parcel};
use sph_cfd::drag::SeamMode;

const RHO_F: f64 = 1.2;
const RHO_S: f64 = 2500.0;
const MU: f64 = 1.8e-5;
const D: f64 = 5.0e-4;
const G: f64 = 9.81;
const EPS_BED: f64 = 0.625;

fn beds() -> ([Parcel; 3], [Parcel; 5]) {
    let a = Parcel {
        center: [0.25, 0.5, 0.5],
        v_solid: 0.375,
    };
    let b = Parcel {
        center: [1.5, 0.5, 0.5],
        v_solid: 0.25,
    };
    let c = Parcel {
        center: [0.75, 0.5, 0.5],
        v_solid: 0.125,
    };
    let split = |p: Parcel| {
        let small = Parcel {
            v_solid: p.v_solid / 4.0,
            ..p
        };
        let large = Parcel {
            v_solid: p.v_solid - small.v_solid,
            ..p
        };
        assert_eq!(small.v_solid + large.v_solid, p.v_solid);
        assert_eq!(
            RHO_S * small.v_solid + RHO_S * large.v_solid,
            RHO_S * p.v_solid
        );
        [small, large]
    };
    let [a1, a2] = split(a);
    let [b1, b2] = split(b);
    ([a, b, c], [a1, b1, c, a2, b2])
}

fn load(parcels: &[Parcel], u_super: f64) -> f64 {
    let mesh = UniformMesh::from_config(&UniformMeshConfig {
        nx: 2,
        ny: 1,
        nz: 1,
        ng: 1,
        bounds_lo: [0.0; 3],
        bounds_hi: [2.0, 1.0, 1.0],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    });
    let (eps, cells) = deposit_bed_void_fraction(&mesh, parcels);
    let left = mesh.idx_raw(1, 1, 1);
    let right = mesh.idx_raw(2, 1, 1);
    assert_eq!((eps[left], eps[right]), (0.5, 0.75));
    assert_eq!(cells.len(), parcels.len());
    for (p, &cell) in parcels.iter().zip(&cells) {
        assert_eq!(cell, if p.center[0] < 1.0 { left } else { right });
    }
    bed_fluid_force_z(
        parcels,
        &eps,
        &cells,
        EPS_BED,
        u_super,
        RHO_F,
        MU,
        D,
        G,
        SeamMode::default(),
    )
}

fn assert_load(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 32.0 * f64::EPSILON * expected.abs(),
        "actual {actual:e}, expected {expected:e}"
    );
}

#[test]
fn unequal_coincident_splits_preserve_heterogeneous_bed_load() {
    let (coarse, refined) = beds();
    let u_super = 0.25;
    let u = u_super / EPS_BED;
    // MacDonald drag plus pressure gradient, reduced per unit solid volume.
    let cell_load = |solid: f64| {
        let eps = 1.0 - solid;
        solid
            * (180.0 * MU * solid * u / (D * eps).powi(2)
                + 1.8 * RHO_F * u.powi(2) / (D * eps)
                + RHO_F * G)
    };
    let expected = cell_load(0.5) + cell_load(0.25);
    let before = load(&coarse, u_super);
    let after = load(&refined, u_super);
    assert_load(before, expected);
    assert_load(after, expected);
    assert_load(after, before);
}

#[test]
fn zero_flow_load_equals_displaced_fluid_weight() {
    let (coarse, refined) = beds();
    let displaced_weight = coarse.iter().map(|p| RHO_F * p.v_solid * G).sum();
    assert_load(load(&coarse, 0.0), displaced_weight);
    assert_load(load(&refined, 0.0), displaced_weight);
}
