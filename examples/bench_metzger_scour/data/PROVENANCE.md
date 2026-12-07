# Zenodo 10611667 Data Provenance

- **Dataset:** Philip Metzger, *"Reduced Gravity Experiment Data for Scour Hole Formation Including Raw Videos"* (2024-02-02), University of Central Florida.
- **DOI:** `10.5281/zenodo.10611667`
- **Public API:** `https://zenodo.org/api/records/10611667`
- **License:** CC-BY-4.0
- **Primary publications describing the apparatus and dataset:**
  1. P. T. Metzger, R. C. Latta III, J. M. Schuler, and C. D. Immer, *"Craters Formed in Granular Beds by Impinging Jets of Gas,"* AIP Conf. Proc. **1145**(1):767–770 (2009), doi:10.1063/1.3180041, arXiv:0905.4851.
  2. P. T. Metzger et al., *"Scaling of Erosion Rate in Subsonic Jet Experiments and Apollo Lunar Module Landings,"* Earth and Space 2010, arXiv:2104.10038.
  3. T. Stubbs and M. Mehta, *"Scaling of Plume-Surface Interaction Crater Formation to Flight Scale,"* NASA NTRS 20250011216 (2025), Sec. III.D (cites Zenodo 10611667 and specifies the reduced-gravity test parameters: 0.95 cm constant-diameter pipe, 7.62 cm height, 30 m/s exit velocity, 101 kPa ambient pressure, 250–300 µm sand, g = 1.67 / 3.73 / 9.81 / 17.66 m/s²).

## Committed files

Only the 22 small per-run `.txt` tabular data files (`Sand <Earth|Mars|Lunar|Hyper> grav *.txt`, total ~312 KB) are committed under `zenodo_10611667/`, along with `zenodo_10611667/checksums.json` recording exact byte sizes, Zenodo-verified MD5 hashes, and SHA-256 hashes. Raw `.mp4` videos and JSC-Mars-1A `.xls` files are intentionally not committed.

## Verified units and frame rate

- **Frame rate:** `30.000 fps` (`sample_delta = 333333` at `timescale = 10,000,000` in the `mdhd`/`stts` atoms of both Earth and Lunar Zenodo MP4 files; `479` frames = `15.967 s` for `Sand Earth grav 2008-05-21 16.41.41.mp4`, `239` frames = `7.967 s` for `Sand Lunar grav 2008-05-22 09.43.50.mp4`).
- **Length columns (`Depth_Total`, `Depth_Inner`, `Width_Outer`, `Width_Inner`):** inches (`1 in = 2.54 cm = 0.0254 m`), matching Metzger 2009 P&G Figs. 2–3 (`× 2.54 cm`).
- **Volume columns (`Volume_Crater`, `Volume_Ejecta`):** cubic inches (`1 in³ = 16.387064 cm³ = 1.6387064e-5 m³`). Negative values indicate excavated volume below the original surface; two runs (`Mars 11.01.26` and `Hyper 10.24.22`) have inverted sign/angle convention in the automated tracker (`Angle_Right ≈ 217°` instead of `37°`, positive `Volume_Crater`).
- **Angle columns (`Angle_Left`, `Angle_Right`):** degrees (`Angle_Right ≈ 36°–38°` and `Angle_Left - 180° ≈ 36°` at Earth gravity, indicating an effective outer crater wall angle of ~36° behind the viewing window).
