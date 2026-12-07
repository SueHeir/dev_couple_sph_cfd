# jet_crater (EXPLORATORY — no validation claim)

This is an **exploratory** coupled CFD impinging-jet and granular-SPH
free-surface case. The gas begins quiescent; a localized downward planar nozzle
inflow at `ZHi` (`|x - x_center| <= nozzle_half_width`, ambient-pressure outlet
outside the nozzle and at `XLo`/`XHi`) is advanced through the CFD MUSCL-HLLC
flux, boundary, CFL, and RK3 plugins (`dev_field_efvm`). It is not written into
CFD interior cells or prescribed at the granular surface. The evolving CFD state
is sampled at local SPH free-surface parcels and returns Schiller–Naumann drag
through the GRASS exchange-port seam (`grass_multi::Port`).

The Bagnold/Iversen–White and Roberts material is modelling context, **not** a
quantitative PSI validation: this repository does not contain digitized
published crater-growth data at matching geometry and gas conditions. A
severed-drag-port run is a coupling fault control, not external validation.

## Exploratory diagnostics and 1080p cratering video

- **1080p MP4 (1920×1080, 30 fps, H.264):**
  [plots/jet_crater.mp4](plots/jet_crater.mp4) — 60 ms (`3000` coupled steps at
  `U_peak = 12 × u_gc = 88.9 m/s`) showing the planar jet impinging on the
  settled μ(I) granular SPH bed, turning into symmetric outward wall jets, and
  excavating a ~9.3 mm centerline crater with raised rims.

![Measured Bagnold coefficient and live exploratory response](plots/jet_crater_validation.png)

The graph and video are **exploratory diagnostics** and must not be read as
measured-vs-reference PSI evidence or as a validation PASS.

## Running

```bash
# Run exploratory sweep and regenerate plots/jet_crater_validation.png
python3 examples/jet_crater/sweep.py

# Regenerate the 1080p MP4 (writes frames to $TMPDIR, renders plots/jet_crater.mp4)
cargo run --release --example jet_crater -- examples/jet_crater/config.toml \
  --movie-only --movie-steps 3000 --frames-dir "$TMPDIR/jet_crater_frames"
uv run --with matplotlib --with numpy --with imageio --with imageio-ffmpeg \
  python3 examples/jet_crater/render_movie.py "$TMPDIR/jet_crater_frames" \
  examples/jet_crater/plots/jet_crater.mp4
```

References: Bagnold (1941); Shields (1936); Iversen & White (1982); Roberts, IAS
Paper 63-50 (1963); Schiller & Naumann (1935).

The reference provenance and the limits of this case are recorded in
[data/references.md](data/references.md).

## Provenance and validation limits

Originally authored by **Liz Suehr** (2026-07-10, recovered from the untracked
`jet_crater` snapshot alongside `rescue/dev_soil_sph-cfd-plume-coupling` @
`c2b9a4b`) and ported onto current `main` (`sph_cfd::config` / `sph_cfd::seam`,
current `dev_soil_sph` and `dev_field_efvm`).

This example is explicitly **EXPLORATORY**: it demonstrates an executable
SPH↔CFD impinging-jet seam and fault controls, and does **not** claim
quantitative validation of crater growth, ejecta, or erosion rate against an
external PSI experiment. Those claims remain withheld until a traceable
experimental series, matching boundary conditions, grid/convergence evidence,
and an adversarial quantitative comparison are added.
