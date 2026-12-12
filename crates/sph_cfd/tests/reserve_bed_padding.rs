use field_core::{StructuredMesh, UniformMesh};
use sph_cfd::bed::{axis_centers, build_deposit_mesh, containing_cell};

fn check_bed(lo: [f64; 3], hi: [f64; 3], width: f64, xs: &[f64], ys: &[f64]) {
    let cfg = build_deposit_mesh(lo[0], hi[0], lo[1], hi[1], lo[2], hi[2] - lo[2], width);
    assert_eq!([cfg.nx, cfg.ny, cfg.nz], [xs.len(), ys.len(), 1]);
    assert_eq!(cfg.ng, 1);
    assert_eq!(cfg.bounds_lo, [lo[0] - width, lo[1] - width, lo[2]]);
    assert_eq!(cfg.bounds_hi, [hi[0] + width, hi[1] + width, hi[2]]);

    let mesh = UniformMesh::from_config(&cfg);
    let (centers, ng) = axis_centers(&mesh);
    let z = (lo[2] + hi[2]) / 2.0;
    assert_eq!(ng, 1);
    assert_eq!(centers[0], xs);
    assert_eq!(centers[1], ys);
    assert_eq!(centers[2], [z]);

    let check = |x, y, i: usize, j: usize| {
        assert_eq!(
            containing_cell(&mesh, &centers, ng, [x, y, z]),
            mesh.idx_raw(i + 1, j + 1, 1),
            "point ({x}, {y}, {z}), expected padded cell ({i}, {j}, 0)"
        );
    };
    let offset = width / 4.0;
    for (j, &y) in ys.iter().enumerate() {
        for (i, pair) in xs.windows(2).enumerate() {
            let face = (pair[0] + pair[1]) / 2.0;
            check(face - offset, y, i, j);
            check(face + offset, y, i + 1, j);
        }
    }
    for (i, &x) in xs.iter().enumerate() {
        for (j, pair) in ys.windows(2).enumerate() {
            let face = (pair[0] + pair[1]) / 2.0;
            check(x, face - offset, i, j);
            check(x, face + offset, i, j + 1);
        }
    }
}

#[test]
fn wide_bed_with_thick_z_layer() {
    check_bed(
        [-3.0, 2.0, -1.5],
        [-1.0, 3.0, -0.25],
        0.5,
        &[-3.25, -2.75, -2.25, -1.75, -1.25, -0.75],
        &[1.75, 2.25, 2.75, 3.25],
    );
}

#[test]
fn long_y_bed_with_thin_z_layer() {
    check_bed(
        [1.25, -2.0, 0.5],
        [1.75, -1.25, 0.625],
        0.25,
        &[1.125, 1.375, 1.625, 1.875],
        &[-2.125, -1.875, -1.625, -1.375, -1.125],
    );
}
