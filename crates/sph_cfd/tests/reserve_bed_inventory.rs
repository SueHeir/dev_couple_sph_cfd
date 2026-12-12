use field_core::{FvMesh, StructuredMesh, UniformMesh, UniformMeshConfig};
use sph_cfd::bed::{deposit_bed_void_fraction, Parcel};

fn fixture() -> (UniformMesh, [Parcel; 5]) {
    let mesh = UniformMesh::from_config(&UniformMeshConfig {
        nx: 4,
        ny: 3,
        nz: 2,
        ng: 2,
        bounds_lo: [-6.0, 5.0, 10.0],
        bounds_hi: [2.0, 6.5, 18.0],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    });
    let parcel = |center, v_solid| Parcel { center, v_solid };
    let parcels = [
        parcel([-1.75, 5.625, 11.0], 0.125),
        parcel([1.5, 5.125, 17.0], 0.75),
        parcel([-0.25, 5.875, 13.5], 0.5),
        parcel([-5.5, 6.375, 14.5], 1.25),
        parcel([-1.0, 5.75, 12.0], 0.25),
    ];
    (mesh, parcels)
}

#[test]
fn translated_mesh_recovers_solid_inventory_and_leaves_empty_and_ghost_cells_void() {
    let (mesh, parcels) = fixture();
    let (eps, cells) = deposit_bed_void_fraction(&mesh, &parcels);
    let shared = mesh.idx_raw(4, 3, 2);
    let east = mesh.idx_raw(5, 2, 3);
    let west = mesh.idx_raw(2, 4, 3);
    assert_eq!(cells, [shared, east, shared, west, shared]);
    assert_eq!(eps.len(), mesh.n_cells_total());

    let cell_volume = 2.0 * 0.5 * 4.0;
    let mut integrated = 0.0;
    for (c, &void) in eps.iter().enumerate() {
        if !mesh.is_local_cell(c) {
            assert_eq!(void, 1.0, "ghost cell {c}");
            continue;
        }
        let expected = match c {
            _ if c == shared => 0.875,
            _ if c == east => 0.75,
            _ if c == west => 1.25,
            _ => 0.0,
        };
        let solid = (1.0 - void) * cell_volume;
        assert_eq!(solid, expected, "local cell {c}");
        integrated += solid;
    }
    assert_eq!(integrated, parcels.iter().map(|p| p.v_solid).sum::<f64>());
}

#[test]
fn permutation_preserves_inventory_and_maps_cells_back_to_original_parcels() {
    let (mesh, parcels) = fixture();
    let order = [3, 4, 1, 0, 2];
    let shuffled = order.map(|i| parcels[i]);
    let (original, _) = deposit_bed_void_fraction(&mesh, &parcels);
    let (eps, cells) = deposit_bed_void_fraction(&mesh, &shuffled);
    assert_eq!(eps, original);
    assert_eq!(cells.len(), order.len());

    let mut restored = [usize::MAX; 5];
    for (i, cell) in order.into_iter().zip(cells) {
        restored[i] = cell;
    }
    let shared = mesh.idx_raw(4, 3, 2);
    assert_eq!(
        restored,
        [
            shared,
            mesh.idx_raw(5, 2, 3),
            shared,
            mesh.idx_raw(2, 4, 3),
            shared
        ]
    );
}
