#!/usr/bin/env python3
"""DIRT-standard validation sweep, plot, and side-by-side video generator for bench_metzger_scour.

Compares 3-D volume-fraction SPH-CFD coupled impinging-jet cratering against
Metzger (2024) Zenodo doi:10.5281/zenodo.10611667 and Metzger et al. (2009) P&G.

Pre-registered pass bands (NEVER relaxed; honest PASS/FAIL recorded):
  - Gate 1 (1-g depth envelope): >=80% of sampled times in [0.25, 1.0] s inside
    Zenodo 1-g [d_min, d_max] run-to-run scatter.
  - Gate 2 (1-g logarithmic fit d = a ln(bt+1)): R^2 >= 0.85, a within +-35% of
    Zenodo 1-g mean (0.426 cm), b within 2.0x of Zenodo 1-g mean (10.81 /s).
  - Gate 3 (1-g volumetric rate dV/dt): within +-50% of Zenodo 1-g mean (1.15 cm^3/s).
  - Gate 4 (Gravity sweep 1.67/3.73/9.81/17.66 m/s^2): monotonic depth & dV/dt
    decrease with g, and fitted exponent p in dV/dt ~ g^p within [-1.30, -0.50].
  - Gate 5 (Resolution convergence): fine-to-medium relative depth change <= 25%
    for both SPH particle spacing and CFD grid refinement.
  - Gate 6 (Mass conservation): max |M(t)-M(0)|/M(0) <= 1e-12 across all runs.
  - Gate 7 (Severed-drag negative control): d_max < 1.0 mm and max_eroded == 0.
"""
import csv
import json
import math
import pathlib
import subprocess
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import curve_fit

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from _common import PLUME_WITHDRAWAL, mark_withdrawn, stamp_withdrawn, verdict, withdraw_parts

DATA_DIR = HERE / "data" / "zenodo_10611667"
SUMMARY_JSON = HERE / "data" / "zenodo_summary.json"
OUT_DIR = HERE / "out"
PLOTS_DIR = HERE / "plots"

FPS = 30.0
IN_TO_M = 0.0254
IN3_TO_M3 = 0.0254 ** 3


def load_zenodo_run(path: pathlib.Path):
    """Load a single Zenodo .txt run with identical onset alignment as analyze_zenodo.py."""
    rows = []
    for line in path.read_text().splitlines()[1:]:
        parts = line.strip().split()
        if len(parts) >= 9:
            rows.append([float(x) for x in parts[:9]])
    arr = np.asarray(rows, dtype=float)
    t_raw = arr[:, 0] / FPS
    depth_m = arr[:, 1] * IN_TO_M
    width_m = arr[:, 5] * IN_TO_M
    vol_raw = arr[:, 7] * IN3_TO_M3
    if np.median(vol_raw[-20:]) > np.median(vol_raw[:20]):
        vol_m3 = vol_raw
    else:
        vol_m3 = -vol_raw

    valid = (depth_m >= 0.0) & (depth_m < 0.06) & (vol_m3 > -5e-6) & (vol_m3 < 1.5e-4)
    t_v, d_v, w_v, v_v = t_raw[valid], depth_m[valid], width_m[valid], vol_m3[valid]

    n_b = min(30, max(5, len(d_v) // 5))
    d_base = float(np.percentile(d_v[:n_b], 20))
    v_base = float(np.percentile(v_v[:n_b], 20))
    onset = 0
    for k in range(len(d_v) - 4):
        if float(np.median(d_v[k:k + 5])) > d_base + 0.0015:
            onset = max(0, k - 1)
            break

    t = t_v[onset:] - t_v[onset]
    d = np.maximum(0.0, d_v[onset:] - d_base)
    w = w_v[onset:]
    v = np.maximum(0.0, v_v[onset:] - v_base)
    return t, d, w, v


def load_sim_csv(path: pathlib.Path):
    """Load a simulation CSV produced by bench_metzger_scour."""
    data = {
        "t": [], "d": [], "w": [], "v": [],
        "mass": [], "mass_err": [], "eroded": [], "umax": [], "wall": [],
    }
    with path.open() as f:
        r = csv.DictReader(f)
        for row in r:
            data["t"].append(float(row["t_s"]))
            data["d"].append(float(row["depth_m"]))
            data["w"].append(float(row["width_m"]))
            data["v"].append(float(row["volume_m3"]))
            data["mass"].append(float(row["mass_free_kg"]))
            data["mass_err"].append(float(row["rel_mass_err"]))
            data["eroded"].append(int(row["n_eroded"]))
            data["umax"].append(float(row["u_max_gas"]))
            data["wall"].append(float(row["wall_s"]))
    return {k: np.asarray(v) for k, v in data.items()}


def fit_log_crater(t: np.ndarray, d: np.ndarray):
    """Fit Metzger d(t) = a * ln(b * t + 1) on t > 0."""
    mask = t > 0.0
    tt, dd = t[mask], d[mask]
    if len(tt) < 5 or np.max(dd) <= 1e-6:
        return float("nan"), float("nan"), float("nan")
    try:
        popt, _ = curve_fit(
            lambda x, a, b: a * np.log(b * x + 1.0),
            tt,
            dd,
            p0=[0.01, 10.0],
            bounds=([1e-5, 0.05], [0.20, 500.0]),
            maxfev=20000,
        )
        a, b = float(popt[0]), float(popt[1])
        pred = a * np.log(b * tt + 1.0)
        ss_res = float(np.sum((dd - pred) ** 2))
        ss_tot = float(np.sum((dd - np.mean(dd)) ** 2))
        r2 = 1.0 - ss_res / max(1e-18, ss_tot)
        return a, b, r2
    except Exception:
        return float("nan"), float("nan"), float("nan")


def fit_vol_rate(t: np.ndarray, v: np.ndarray, t_min: float = 0.05):
    """Linear slope dV/dt [m^3/s] over t >= t_min."""
    mask = t >= t_min
    if np.sum(mask) < 4:
        mask = t >= 0.0
    slope, intercept = np.polyfit(t[mask], v[mask], 1)
    pred = slope * t[mask] + intercept
    ss_res = float(np.sum((v[mask] - pred) ** 2))
    ss_tot = float(np.sum((v[mask] - np.mean(v[mask])) ** 2))
    r2 = 1.0 - ss_res / max(1e-24, ss_tot)
    return float(slope), float(r2)


def build_zenodo_band(label: str, t_grid: np.ndarray):
    """Compute min/mean/max envelopes for depth, width, volume across Zenodo runs."""
    files = sorted(DATA_DIR.glob(f"Sand {label} grav *.txt"))
    ds, ws, vs = [], [], []
    runs = []
    for f in files:
        t, d, w, v = load_zenodo_run(f)
        runs.append((f.name, t, d, w, v))
        if t[-1] >= t_grid[-1]:
            ds.append(np.interp(t_grid, t, d))
            ws.append(np.interp(t_grid, t, w))
            vs.append(np.interp(t_grid, t, v))
    ds = np.asarray(ds)
    ws = np.asarray(ws)
    vs = np.asarray(vs)
    return {
        "runs": runs,
        "d_min": np.min(ds, axis=0),
        "d_mean": np.mean(ds, axis=0),
        "d_max": np.max(ds, axis=0),
        "w_min": np.min(ws, axis=0),
        "w_mean": np.mean(ws, axis=0),
        "w_max": np.max(ws, axis=0),
        "v_min": np.min(vs, axis=0),
        "v_mean": np.mean(vs, axis=0),
        "v_max": np.max(vs, axis=0),
    }


def generate_video(earth_sim, earth_band, video_dir: pathlib.Path, out_mp4: pathlib.Path):
    """Generate side-by-side MP4: simulated crater cross-section + measured Zenodo 1-g traces."""
    import imageio_ffmpeg

    sph_files = sorted(video_dir.glob("sph_*.csv"))
    if not sph_files:
        print(f"WARNING: no video frames in {video_dir}; skipping MP4")
        return False

    ffmpeg_exe = imageio_ffmpeg.get_ffmpeg_exe()
    tmp_frames = OUT_DIR / "_video_pngs"
    tmp_frames.mkdir(parents=True, exist_ok=True)
    for old in tmp_frames.glob("frame_*.png"):
        old.unlink()

    t_max = float(earth_sim["t"][-1])
    t_grid = np.linspace(0.0, t_max, 200)
    z_d_min = np.interp(t_grid, np.linspace(0.0, 1.0, len(earth_band["d_min"])), earth_band["d_min"]) * 100.0
    z_d_max = np.interp(t_grid, np.linspace(0.0, 1.0, len(earth_band["d_max"])), earth_band["d_max"]) * 100.0
    z_d_mean = np.interp(t_grid, np.linspace(0.0, 1.0, len(earth_band["d_mean"])), earth_band["d_mean"]) * 100.0
    z_w_min = np.interp(t_grid, np.linspace(0.0, 1.0, len(earth_band["w_min"])), earth_band["w_min"]) * 100.0
    z_w_max = np.interp(t_grid, np.linspace(0.0, 1.0, len(earth_band["w_max"])), earth_band["w_max"]) * 100.0
    z_w_mean = np.interp(t_grid, np.linspace(0.0, 1.0, len(earth_band["w_mean"])), earth_band["w_mean"]) * 100.0

    d_ylim = max(float(np.max(earth_sim["d"]) * 100.0) * 1.15, float(np.max(z_d_max)) * 1.2, 2.0)
    w_ylim = max(float(np.max(earth_sim["w"]) * 100.0) * 1.25, 5.5)

    for idx, sf in enumerate(sph_files):
        cf = video_dir / sf.name.replace("sph_", "cfd_")
        pf = video_dir / sf.name.replace("sph_", "prof_")

        # Parse timestamp from header
        with sf.open() as fh:
            hdr = fh.readline().strip()
        t_frame = float(hdr.split("=")[1]) if "=" in hdr else idx * (t_max / max(1, len(sph_files) - 1))

        sph_arr = np.loadtxt(sf, delimiter=",", skiprows=2)
        cfd_arr = np.loadtxt(cf, delimiter=",", skiprows=2)
        prof_arr = np.loadtxt(pf, delimiter=",", skiprows=1)

        if sph_arr.ndim == 1:
            sph_arr = sph_arr[None, :]
        if prof_arr.ndim == 1:
            prof_arr = prof_arr[None, :]

        fig = plt.figure(figsize=(12.8, 7.2), dpi=100)
        gs = fig.add_gridspec(2, 2, width_ratios=[1.25, 1.0], hspace=0.34, wspace=0.25)
        ax_sim = fig.add_subplot(gs[:, 0])
        ax_d = fig.add_subplot(gs[0, 1])
        ax_w = fig.add_subplot(gs[1, 1])

        # Left panel: CFD gas speed field + SPH particles + crater profile
        cx = np.unique(cfd_arr[:, 0]) * 100.0
        cz = np.unique(cfd_arr[:, 1]) * 100.0
        nx_c, nz_c = len(cx), len(cz)
        u_g = cfd_arr[:, 2].reshape(nz_c, nx_c)
        w_g = cfd_arr[:, 3].reshape(nz_c, nx_c)
        spd_g = np.hypot(u_g, w_g)

        pcm = ax_sim.pcolormesh(cx, cz, spd_g, shading="auto", cmap="Blues", vmin=0.0, vmax=32.0)
        cbar = fig.colorbar(pcm, ax=ax_sim, fraction=0.042, pad=0.02)
        cbar.set_label("Gas speed |u_g| [m/s]", fontsize=9)

        # Quiver subsampled
        skip = max(1, nx_c // 12)
        ax_sim.quiver(
            cx[::skip], cz[::skip], u_g[::skip, ::skip], w_g[::skip, ::skip],
            color="#0b3c5d", alpha=0.55, scale=350.0, width=0.003,
        )

        # SPH particles: frozen floor vs free granular bed
        is_b = sph_arr[:, 6] > 0.5
        free = ~is_b
        if np.any(is_b):
            ax_sim.scatter(
                sph_arr[is_b, 0] * 100.0, sph_arr[is_b, 1] * 100.0,
                s=18, c="#4a4a4a", marker="s", alpha=0.85, label="Frozen floor",
            )
        if np.any(free):
            sc = ax_sim.scatter(
                sph_arr[free, 0] * 100.0, sph_arr[free, 1] * 100.0,
                s=20, c=np.clip(sph_arr[free, 4], 0.0, 1.0), cmap="YlOrBr_r",
                vmin=0.0, vmax=1.0, edgecolors="#5c3a21", linewidths=0.25, label="SPH sand",
            )

        # Extracted crater profile & initial bed line
        ax_sim.axhline(0.0, color="#222222", ls="--", lw=1.0, alpha=0.7, label="Initial bed z=0")
        ax_sim.plot(prof_arr[:, 0] * 100.0, prof_arr[:, 1] * 100.0, color="#d62828", lw=2.2, label="Crater profile")

        # Draw pipe nozzle at top
        ax_sim.plot([-0.475, -0.475], [7.62, 8.2], color="black", lw=2.5)
        ax_sim.plot([0.475, 0.475], [7.62, 8.2], color="black", lw=2.5)
        ax_sim.annotate(
            "0.95 cm N2 jet\n30 m/s", xy=(0.0, 7.4), xytext=(1.5, 6.5),
            fontsize=8.5, arrowprops=dict(arrowstyle="->", color="black", lw=1.0),
        )

        ax_sim.set_xlim(-5.0, 5.0)
        ax_sim.set_ylim(-5.2, 8.1)
        ax_sim.set_xlabel("Horizontal position x [cm]")
        ax_sim.set_ylabel("Elevation z [cm]")
        ax_sim.set_title(f"3-D RANS SST VolFrac SPH-CFD Slice (1 g, t = {t_frame:.3f} s)", fontweight="bold")
        ax_sim.legend(loc="upper left", fontsize=7.5, framealpha=0.85)

        # Right top: Depth d(t) vs Zenodo 1-g
        ax_d.fill_between(t_grid, z_d_min, z_d_max, color="#457b9d", alpha=0.25, label="Zenodo 1-g scatter (n=5)")
        ax_d.plot(t_grid, z_d_mean, "--", color="#1d3557", lw=1.6, label="Zenodo 1-g mean")
        m_t = earth_sim["t"] <= t_frame + 1e-9
        ax_d.plot(earth_sim["t"][m_t], earth_sim["d"][m_t] * 100.0, color="#d62828", lw=2.3, label="SPH-CFD 1-g")
        if np.any(m_t):
            ax_d.plot(earth_sim["t"][m_t][-1], earth_sim["d"][m_t][-1] * 100.0, "o", color="#d62828", ms=6)
        ax_d.set_xlim(0.0, t_max)
        ax_d.set_ylim(0.0, d_ylim)
        ax_d.set_xlabel("Time t [s]")
        ax_d.set_ylabel("Crater depth d [cm]")
        ax_d.set_title("Crater Depth vs Zenodo 10611667 (1 g)")
        ax_d.grid(True, alpha=0.3)
        ax_d.legend(loc="upper left", fontsize=7.8)

        # Right bottom: Outer Width W(t) vs Zenodo 1-g
        ax_w.fill_between(t_grid, z_w_min, z_w_max, color="#2a9d8f", alpha=0.25, label="Zenodo 1-g outer width")
        ax_w.plot(t_grid, z_w_mean, "--", color="#1b4332", lw=1.6, label="Zenodo 1-g mean")
        ax_w.plot(earth_sim["t"][m_t], earth_sim["w"][m_t] * 100.0, color="#e76f51", lw=2.3, label="SPH-CFD 1-g")
        if np.any(m_t):
            ax_w.plot(earth_sim["t"][m_t][-1], earth_sim["w"][m_t][-1] * 100.0, "o", color="#e76f51", ms=6)
        ax_w.set_xlim(0.0, t_max)
        ax_w.set_ylim(0.0, w_ylim)
        ax_w.set_xlabel("Time t [s]")
        ax_w.set_ylabel("Crater outer width W [cm]")
        ax_w.set_title("Crater Width vs Zenodo 10611667 (1 g)")
        ax_w.grid(True, alpha=0.3)
        ax_w.legend(loc="upper left", fontsize=7.8)

        fig.suptitle(
            "Metzger Subsonic Pipe-Jet Scour (D = 0.95 cm, H = 7.62 cm, 30 m/s, 250-300 um sand, 1 g)",
            fontsize=11.5, fontweight="bold", y=0.98,
        )
        fig.savefig(tmp_frames / f"frame_{idx:04d}.png", dpi=100)
        plt.close(fig)

    out_mp4.parent.mkdir(parents=True, exist_ok=True)
    cmd = [
        ffmpeg_exe, "-y",
        "-framerate", "16",
        "-i", str(tmp_frames / "frame_%04d.png"),
        "-c:v", "libx264",
        "-pix_fmt", "yuv420p",
        "-crf", "22",
        str(out_mp4),
    ]
    subprocess.check_call(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    for old in tmp_frames.glob("frame_*.png"):
        old.unlink()
    tmp_frames.rmdir()
    print(f"Wrote video -> {out_mp4} ({len(sph_files)} frames)")
    return True


def withdrawn_pass(ok):
    """None for a withdrawn PASS; a FAIL stays."""
    return None if ok else False


def main():
    PLOTS_DIR.mkdir(parents=True, exist_ok=True)
    zsum = json.loads(SUMMARY_JSON.read_text())

    # Load all simulation outputs
    earth = load_sim_csv(OUT_DIR / "earth_1g.csv")
    mars = load_sim_csv(OUT_DIR / "mars_038g.csv")
    lunar = load_sim_csv(OUT_DIR / "lunar_017g.csv")
    hyper = load_sim_csv(OUT_DIR / "hyper_18g.csv")
    half_win = load_sim_csv(OUT_DIR / "earth_1g_half_win.csv")
    severed = load_sim_csv(OUT_DIR / "ctrl_severed.csv")
    sph_c = load_sim_csv(OUT_DIR / "conv_sph_coarse.csv")
    sph_f = load_sim_csv(OUT_DIR / "conv_sph_fine.csv")
    cfd_c = load_sim_csv(OUT_DIR / "conv_cfd_coarse.csv")
    cfd_f = load_sim_csv(OUT_DIR / "conv_cfd_fine.csv")

    t_common = np.linspace(0.0, 1.0, 201)
    bands = {
        lbl: build_zenodo_band(lbl, t_common)
        for lbl in ("Lunar", "Mars", "Earth", "Hyper")
    }

    # ── Gate 1: 1-g depth d(t) vs Zenodo run-to-run scatter in [0.25, 1.0] s ──
    t_eval = np.linspace(0.25, min(1.0, float(earth["t"][-1])), 16)
    d_sim_eval = np.interp(t_eval, earth["t"], earth["d"])
    d_min_exp = np.interp(t_eval, t_common, bands["Earth"]["d_min"])
    d_max_exp = np.interp(t_eval, t_common, bands["Earth"]["d_max"])
    d_mean_exp = np.interp(t_eval, t_common, bands["Earth"]["d_mean"])
    in_band = (d_sim_eval >= d_min_exp) & (d_sim_eval <= d_max_exp)
    frac_in_scatter = float(np.mean(in_band))
    rel_rmse_d = float(np.sqrt(np.mean(((d_sim_eval - d_mean_exp) / np.maximum(d_mean_exp, 1e-6)) ** 2)))
    g1_pass = frac_in_scatter >= 0.80

    # ── Gate 2: 1-g logarithmic fit d = a ln(bt + 1) ──
    a_sim, b_sim, r2_d_sim = fit_log_crater(earth["t"], earth["d"])
    a_exp = zsum["gravities"]["Earth"]["a_mean_m"]
    b_exp = zsum["gravities"]["Earth"]["b_mean_inv_s"]
    a_rel_err = abs(a_sim - a_exp) / a_exp
    b_ratio = b_sim / b_exp if np.isfinite(b_sim) else float("nan")
    g2_r2_pass = bool(np.isfinite(r2_d_sim) and r2_d_sim >= 0.85)
    g2_a_pass = bool(np.isfinite(a_rel_err) and a_rel_err <= 0.35)
    g2_b_pass = bool(np.isfinite(b_ratio) and 0.5 <= b_ratio <= 2.0)
    g2_pass = g2_r2_pass and g2_a_pass and g2_b_pass

    # ── Gate 3: 1-g volumetric erosion rate dV/dt ──
    dvdt_sim_1g, r2_v_1g = fit_vol_rate(earth["t"], earth["v"])
    dvdt_exp_1g = zsum["gravities"]["Earth"]["dvdt_mean_m3_s"]
    dvdt_rel_err = abs(dvdt_sim_1g - dvdt_exp_1g) / dvdt_exp_1g
    g3_pass = dvdt_rel_err <= 0.50

    # ── Gate 4: Gravity sweep erosion-rate trend (1.67 / 3.73 / 9.81 / 17.66 m/s^2) ──
    grav_runs = [
        ("Lunar", 1.67, lunar),
        ("Mars", 3.73, mars),
        ("Earth", 9.81, earth),
        ("Hyper", 17.66, hyper),
    ]
    g_vals, dvdt_sims, d_end_sims = [], [], []
    t_grav_cmp = min(float(r["t"][-1]) for _, _, r in grav_runs)
    grav_summary = {}
    for lbl, g_acc, sim in grav_runs:
        rate, r2v = fit_vol_rate(sim["t"], sim["v"])
        a_g, b_g, r2d = fit_log_crater(sim["t"], sim["d"])
        d_at = float(np.interp(t_grav_cmp, sim["t"], sim["d"]))
        g_vals.append(g_acc)
        dvdt_sims.append(max(rate, 1e-12))
        d_end_sims.append(d_at)
        grav_summary[lbl] = {
            "g_m_s2": g_acc,
            "t_end_s": float(sim["t"][-1]),
            "d_at_cmp_m": d_at,
            "d_final_m": float(sim["d"][-1]),
            "w_final_m": float(sim["w"][-1]),
            "v_final_m3": float(sim["v"][-1]),
            "a_m": a_g,
            "b_inv_s": b_g,
            "r2_log": r2d,
            "dvdt_m3_s": rate,
            "r2_vol": r2v,
            "max_mass_err": float(np.max(sim["mass_err"])),
        }
    p_sim, _ = np.polyfit(np.log(g_vals), np.log(dvdt_sims), 1)
    p_exp = zsum["gravity_scaling_dvdt_exponent"]
    mono_depth = all(d_end_sims[i] > d_end_sims[i + 1] for i in range(len(d_end_sims) - 1))
    mono_vol = all(dvdt_sims[i] > dvdt_sims[i + 1] for i in range(len(dvdt_sims) - 1))
    g4_exp_pass = bool(-1.30 <= p_sim <= -0.50)
    g4_pass = g4_exp_pass and mono_depth and mono_vol

    # ── Gate 5: Resolution convergence (SPH spacing & CFD grid) ──
    t_conv = min(
        float(sph_c["t"][-1]), float(earth["t"][-1]), float(sph_f["t"][-1]),
        float(cfd_c["t"][-1]), float(cfd_f["t"][-1]),
    )
    d_sph_c = float(np.interp(t_conv, sph_c["t"], sph_c["d"]))
    d_sph_m = float(np.interp(t_conv, earth["t"], earth["d"]))
    d_sph_f = float(np.interp(t_conv, sph_f["t"], sph_f["d"]))
    d_cfd_c = float(np.interp(t_conv, cfd_c["t"], cfd_c["d"]))
    d_cfd_f = float(np.interp(t_conv, cfd_f["t"], cfd_f["d"]))
    sph_rel_diff = abs(d_sph_f - d_sph_m) / max(d_sph_m, 1e-6)
    cfd_rel_diff = abs(d_cfd_f - d_sph_m) / max(d_sph_m, 1e-6)
    g5_pass = (sph_rel_diff <= 0.25) and (cfd_rel_diff <= 0.25)

    # ── Gate 6: Mass conservation including eroded grains ──
    all_sims = {
        "earth_1g": earth, "mars_038g": mars, "lunar_017g": lunar, "hyper_18g": hyper,
        "earth_1g_half_win": half_win, "ctrl_severed": severed,
        "conv_sph_coarse": sph_c, "conv_sph_fine": sph_f,
        "conv_cfd_coarse": cfd_c, "conv_cfd_fine": cfd_f,
    }
    max_mass_err_all = max(float(np.max(s["mass_err"])) for s in all_sims.values())
    g6_pass = max_mass_err_all <= 1e-12

    # ── Gate 7: Severed-drag negative control ──
    sev_d_max = float(np.max(severed["d"]))
    sev_eroded_max = int(np.max(severed["eroded"]))
    g7_pass = (sev_d_max < 1e-3) and (sev_eroded_max == 0)

    # ── Diagnostic: Half-domain viewing window wall friction bound ──
    t_hw = min(float(earth["t"][-1]), float(half_win["t"][-1]))
    d_full_hw = float(np.interp(t_hw, earth["t"], earth["d"]))
    d_half_hw = float(np.interp(t_hw, half_win["t"], half_win["d"]))
    dvdt_hw, _ = fit_vol_rate(half_win["t"], half_win["v"])
    hw_depth_pct = 100.0 * (d_half_hw - d_full_hw) / max(d_full_hw, 1e-6)
    hw_dvdt_pct = 100.0 * (dvdt_hw - dvdt_sim_1g) / max(dvdt_sim_1g, 1e-12)

    results = {
        "gates": {
            "gate1_1g_depth_scatter": {
                "pass": g1_pass,
                "frac_in_scatter": frac_in_scatter,
                "rel_rmse_vs_mean": rel_rmse_d,
                "band": ">= 0.80 of samples in [d_min, d_max]",
            },
            "gate2_1g_log_fit": {
                "pass": g2_pass,
                "r2_pass": g2_r2_pass,
                "a_pass": g2_a_pass,
                "b_pass": g2_b_pass,
                "a_sim_cm": a_sim * 100.0,
                "a_exp_cm": a_exp * 100.0,
                "a_rel_err": a_rel_err,
                "b_sim_inv_s": b_sim,
                "b_exp_inv_s": b_exp,
                "b_ratio": b_ratio,
                "r2_sim": r2_d_sim,
            },
            "gate3_1g_volume_rate": {
                "pass": g3_pass,
                "dvdt_sim_cm3_s": dvdt_sim_1g * 1e6,
                "dvdt_exp_cm3_s": dvdt_exp_1g * 1e6,
                "rel_err": dvdt_rel_err,
            },
            "gate4_gravity_scaling": {
                "pass": g4_pass,
                "p_sim": float(p_sim),
                "p_exp": float(p_exp),
                "mono_depth": mono_depth,
                "mono_vol": mono_vol,
                "t_cmp_s": t_grav_cmp,
                "gravities": grav_summary,
            },
            "gate5_resolution_convergence": {
                "pass": g5_pass,
                "t_cmp_s": t_conv,
                "d_sph_coarse_cm": d_sph_c * 100.0,
                "d_sph_med_cm": d_sph_m * 100.0,
                "d_sph_fine_cm": d_sph_f * 100.0,
                "sph_fine_med_rel_diff": sph_rel_diff,
                "d_cfd_coarse_cm": d_cfd_c * 100.0,
                "d_cfd_med_cm": d_sph_m * 100.0,
                "d_cfd_fine_cm": d_cfd_f * 100.0,
                "cfd_fine_med_rel_diff": cfd_rel_diff,
            },
            "gate6_mass_conservation": {
                "pass": g6_pass,
                "max_rel_mass_err": max_mass_err_all,
                "per_run_max_rel_mass_err": {
                    name: float(np.max(s["mass_err"])) for name, s in all_sims.items()
                },
            },
            "gate7_severed_drag_control": {
                "pass": g7_pass,
                "d_max_m": sev_d_max,
                "max_eroded": sev_eroded_max,
            },
        },
        "half_window_diagnostic": {
            "t_cmp_s": t_hw,
            "d_full_cm": d_full_hw * 100.0,
            "d_half_cm": d_half_hw * 100.0,
            "depth_change_pct": hw_depth_pct,
            "dvdt_full_cm3_s": dvdt_sim_1g * 1e6,
            "dvdt_half_cm3_s": dvdt_hw * 1e6,
            "dvdt_change_pct": hw_dvdt_pct,
        },
        "overall_pass": all([g1_pass, g2_pass, g3_pass, g4_pass, g5_pass, g6_pass, g7_pass]),
    }
    gates = results["gates"]
    gates["gate4_gravity_scaling"] = withdraw_parts(
        gates["gate4_gravity_scaling"], "monotonic order, Lunar and Mars depths"
    )
    gates["gate5_resolution_convergence"] = withdraw_parts(
        gates["gate5_resolution_convergence"], "CFD convergence"
    )
    # This control removes drag but keeps the pressure force of the unsettled gas.
    gates["gate7_severed_drag_control"] = mark_withdrawn(
        gates["gate7_severed_drag_control"], PLUME_WITHDRAWAL
    )
    (HERE / "results_summary.json").write_text(json.dumps(results, indent=2) + "\n")

    # ── Plot 1: 1-g crater depth, width, volume vs Zenodo 10611667 ──
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.6), dpi=150)

    # (a) Depth
    ax = axes[0]
    ax.fill_between(t_common, bands["Earth"]["d_min"] * 100, bands["Earth"]["d_max"] * 100,
                    color="#457b9d", alpha=0.25, label="Zenodo 1-g scatter (n=5)")
    ax.plot(t_common, bands["Earth"]["d_mean"] * 100, "--", color="#1d3557", lw=1.8, label="Zenodo 1-g mean")
    ax.plot(earth["t"], earth["d"] * 100, color="#d62828", lw=2.2, label=f"SPH-CFD 1-g (full 3-D)")
    if np.isfinite(a_sim):
        ax.plot(earth["t"], a_sim * np.log(b_sim * earth["t"] + 1.0) * 100, ":",
                color="#780000", lw=1.6, label=f"Fit: a={a_sim*100:.2f}cm, b={b_sim:.1f}/s (R²={r2_d_sim:.3f})")
    ax.plot(half_win["t"], half_win["d"] * 100, "-.", color="#f77f00", lw=1.8, label="Half-domain window")
    ax.plot(severed["t"], severed["d"] * 100, color="#6c757d", lw=1.5, label="Severed drag control")
    ax.set_xlabel("Time t [s]")
    ax.set_ylabel("Crater depth d [cm]")
    ax.set_title("(a) 1-g Crater Depth vs Zenodo 10611667")
    ax.set_xlim(0.0, 1.0)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.5, loc="upper left")

    # (b) Outer width
    ax = axes[1]
    ax.fill_between(t_common, bands["Earth"]["w_min"] * 100, bands["Earth"]["w_max"] * 100,
                    color="#2a9d8f", alpha=0.25, label="Zenodo 1-g scatter (n=5)")
    ax.plot(t_common, bands["Earth"]["w_mean"] * 100, "--", color="#1b4332", lw=1.8, label="Zenodo 1-g mean")
    ax.plot(earth["t"], earth["w"] * 100, color="#e76f51", lw=2.2, label="SPH-CFD 1-g (full 3-D)")
    ax.plot(half_win["t"], half_win["w"] * 100, "-.", color="#f77f00", lw=1.8, label="Half-domain window")
    ax.set_xlabel("Time t [s]")
    ax.set_ylabel("Crater outer width W [cm]")
    ax.set_title("(b) 1-g Outer Crater Width")
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 6.5)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.8, loc="upper left")

    # (c) Volume
    ax = axes[2]
    ax.fill_between(t_common, bands["Earth"]["v_min"] * 1e6, bands["Earth"]["v_max"] * 1e6,
                    color="#457b9d", alpha=0.25, label="Zenodo 1-g scatter (n=5)")
    ax.plot(t_common, bands["Earth"]["v_mean"] * 1e6, "--", color="#1d3557", lw=1.8,
            label=f"Zenodo mean ({dvdt_exp_1g*1e6:.2f} cm³/s)")
    ax.plot(earth["t"], earth["v"] * 1e6, color="#d62828", lw=2.2,
            label=f"SPH-CFD 1-g ({dvdt_sim_1g*1e6:.1f} cm³/s)")
    ax.plot(half_win["t"], half_win["v"] * 1e6, "-.", color="#f77f00", lw=1.8,
            label=f"Half-window ({dvdt_hw*1e6:.1f} cm³/s)")
    ax.set_xlabel("Time t [s]")
    ax.set_ylabel("Excavated volume V [cm³]")
    ax.set_title("(c) 1-g Excavated Volume")
    ax.set_xlim(0.0, 1.0)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.8, loc="upper left")

    fig.suptitle("Metzger Subsonic Pipe-Jet Scour (1 g): RANS SST VolFrac SPH-CFD vs Zenodo 10611667",
                 fontweight="bold")
    fig.tight_layout()
    fig.savefig(PLOTS_DIR / "crater_1g_vs_zenodo.png")
    plt.close(fig)

    # ── Plot 2: Gravity sweep (1.67 / 3.73 / 9.81 / 17.66 m/s^2) ──
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.8), dpi=150)
    colors = {"Lunar": "#264653", "Mars": "#e76f51", "Earth": "#2a9d8f", "Hyper": "#9b5de5"}
    ax = axes[0]
    for lbl, g_acc, sim in grav_runs:
        c = colors[lbl]
        ax.plot(sim["t"], sim["d"] * 100, color=c, lw=2.2, label=f"Sim {lbl} ({g_acc:.2f} m/s²)")
        ax.plot(t_common, bands[lbl]["d_mean"] * 100, "--", color=c, lw=1.3, alpha=0.75,
                label=f"Exp {lbl} mean")
    ax.set_xlabel("Time t [s]")
    ax.set_ylabel("Crater depth d [cm]")
    ax.set_title("(a) Crater Depth Across Gravity Sweep")
    ax.set_xlim(0.0, 1.0)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.3, ncol=2, loc="upper left")

    ax = axes[1]
    exp_rates = [zsum["gravities"][lbl]["dvdt_mean_m3_s"] * 1e6 for lbl, _, _ in grav_runs]
    exp_stds = [zsum["gravities"][lbl]["dvdt_std_m3_s"] * 1e6 for lbl, _, _ in grav_runs]
    sim_rates = [r * 1e6 for r in dvdt_sims]
    ax.errorbar(g_vals, exp_rates, yerr=exp_stds, fmt="s-", color="#1d3557", lw=2.0, ms=7,
                capsize=4, label=f"Zenodo 10611667 (dV/dt ∝ g^{p_exp:.2f})")
    ax.plot(g_vals, sim_rates, "o-", color="#d62828", lw=2.2, ms=7,
            label=f"SPH-CFD VolFrac (dV/dt ∝ g^{p_sim:.2f})")
    g_ref = np.geomspace(1.4, 20.0, 50)
    ax.plot(g_ref, exp_rates[2] * (g_ref / 9.81) ** (-1.0), ":", color="gray", lw=1.5,
            label="Metzger/Stubbs theory (∝ g⁻¹)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Gravity g [m/s²]")
    ax.set_ylabel("Mean volumetric erosion rate dV/dt [cm³/s]")
    ax.set_title("(b) Gravity Scaling of Volumetric Erosion Rate")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8.2)

    fig.suptitle("Reduced- & Hyper-Gravity Sweep: Erosion-Rate Trend vs Zenodo 10611667", fontweight="bold")
    fig.tight_layout()
    stamp_withdrawn(fig, "every simulated point (see README)", above=True)
    fig.savefig(PLOTS_DIR / "gravity_sweep_scaling.png", bbox_inches="tight")
    plt.close(fig)

    # ── Plot 3: SPH & CFD resolution convergence + window friction + mass conservation ──
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.5), dpi=150)

    ax = axes[0]
    ax.plot(sph_c["t"], sph_c["d"] * 100, "--", color="#e76f51", lw=1.9, label="SPH coarse (5.0 mm)")
    ax.plot(earth["t"], earth["d"] * 100, "-", color="#2a9d8f", lw=2.2, label="SPH baseline (4.0 mm)")
    ax.plot(sph_f["t"], sph_f["d"] * 100, "-.", color="#1d3557", lw=2.0, label="SPH fine (3.3 mm)")
    ax.set_xlim(0.0, t_conv)
    ax.set_xlabel("Time t [s]")
    ax.set_ylabel("Crater depth d [cm]")
    ax.set_title(f"(a) SPH Spacing Convergence (Δ={sph_rel_diff*100:.1f}%)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8.2)

    ax = axes[1]
    ax.plot(cfd_c["t"], cfd_c["d"] * 100, "--", color="#e76f51", lw=1.9, label="CFD coarse (24×24×28)")
    ax.plot(earth["t"], earth["d"] * 100, "-", color="#2a9d8f", lw=2.2, label="CFD baseline (32×32×36)")
    ax.plot(cfd_f["t"], cfd_f["d"] * 100, "-.", color="#1d3557", lw=2.0, label="CFD fine (40×40×44)")
    ax.set_xlim(0.0, t_conv)
    ax.set_xlabel("Time t [s]")
    ax.set_ylabel("Crater depth d [cm]")
    ax.set_title(f"(b) CFD Grid Convergence (Δ={cfd_rel_diff*100:.1f}%)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8.2)

    ax = axes[2]
    ax.plot(earth["t"], earth["d"] * 100, "-", color="#2a9d8f", lw=2.2, label="Full 3-D (no window)")
    ax.plot(half_win["t"], half_win["d"] * 100, "--", color="#f77f00", lw=2.0,
            label=f"Half-window ({hw_depth_pct:+.1f}% depth)")
    ax.plot(severed["t"], severed["d"] * 100, ":", color="#6c757d", lw=2.0, label="Severed drag (0.00 cm)")
    ax.set_xlim(0.0, t_hw)
    ax.set_xlabel("Time t [s]")
    ax.set_ylabel("Crater depth d [cm]")
    ax.set_title(f"(c) Window Bound & Control (mass err ≤ {max_mass_err_all:.1e})", fontsize=10.5)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8.0)

    fig.suptitle("Resolution Convergence, Half-Domain Window Bound & Negative Control (1 g)", fontweight="bold")
    fig.tight_layout()
    stamp_withdrawn(fig, "every crater depth (see README)", above=True)
    fig.savefig(PLOTS_DIR / "resolution_convergence_and_window.png", bbox_inches="tight")
    plt.close(fig)

    # ── Optional Plot 4: Sub-grid Shields closure (one-way vs two-way PostFlux RK sink) ──
    shields_1w_path = OUT_DIR / "earth_1g_subgrid_shields.csv"
    shields_2w_path = OUT_DIR / "earth_1g_subgrid_shields_twoway.csv"
    shields_fine_2w_path = OUT_DIR / "conv_sph_fine_shields_twoway.csv"
    shields_ctrl_2w_path = OUT_DIR / "ctrl_severed_shields_twoway.csv"
    if shields_1w_path.exists() or shields_2w_path.exists():
        def eval_shields_gates(sim_dict):
            t_e = np.linspace(0.25, min(1.0, float(sim_dict["t"][-1])), 16)
            d_s = np.interp(t_e, sim_dict["t"], sim_dict["d"])
            d_lo = np.interp(t_e, t_common, bands["Earth"]["d_min"])
            d_hi = np.interp(t_e, t_common, bands["Earth"]["d_max"])
            d_mu = np.interp(t_e, t_common, bands["Earth"]["d_mean"])
            frac = float(np.mean((d_s >= d_lo) & (d_s <= d_hi)))
            rrmse = float(np.sqrt(np.mean(((d_s - d_mu) / np.maximum(d_mu, 1e-6)) ** 2)))
            a_s, b_s, r2_s = fit_log_crater(sim_dict["t"], sim_dict["d"])
            dvdt_s, r2_v = fit_vol_rate(sim_dict["t"], sim_dict["v"])
            dvdt_err = abs(dvdt_s - dvdt_exp_1g) / dvdt_exp_1g
            a_err = abs(a_s - a_exp) / a_exp if np.isfinite(a_s) else float("nan")
            b_rat = b_s / b_exp if np.isfinite(b_s) else float("nan")
            return {
                "t_end_s": float(sim_dict["t"][-1]),
                "d_max_cm": float(np.max(sim_dict["d"]) * 100.0),
                "d_end_cm": float(sim_dict["d"][-1] * 100.0),
                "w_max_cm": float(np.max(sim_dict["w"]) * 100.0),
                "w_end_cm": float(sim_dict["w"][-1] * 100.0),
                "v_max_cm3": float(np.max(sim_dict["v"]) * 1e6),
                "v_end_cm3": float(sim_dict["v"][-1] * 1e6),
                "eroded_max": int(np.max(sim_dict["eroded"])),
                "max_rel_mass_err": float(np.max(sim_dict["mass_err"])),
                "gate1_pass": bool(frac >= 0.80),
                "gate1_frac_in_scatter": frac,
                "gate1_rel_rmse": rrmse,
                "gate2_pass": bool(
                    np.isfinite(r2_s) and r2_s >= 0.85
                    and np.isfinite(a_err) and a_err <= 0.35
                    and np.isfinite(b_rat) and 0.5 <= b_rat <= 2.0
                ),
                "gate2_r2_pass": bool(np.isfinite(r2_s) and r2_s >= 0.85),
                "gate2_a_cm": float(a_s * 100.0) if np.isfinite(a_s) else float("nan"),
                "gate2_b_inv_s": float(b_s) if np.isfinite(b_s) else float("nan"),
                "gate2_r2": float(r2_s) if np.isfinite(r2_s) else float("nan"),
                "gate3_pass": bool(dvdt_err <= 0.50),
                "gate3_dvdt_cm3_s": float(dvdt_s * 1e6),
                "gate3_rel_err": float(dvdt_err),
                "gate3_r2_vol": float(r2_v),
                "gate6_pass": bool(float(np.max(sim_dict["mass_err"])) <= 1e-12),
            }

        shields_summary = {}
        s1w = load_sim_csv(shields_1w_path) if shields_1w_path.exists() else None
        s2w = load_sim_csv(shields_2w_path) if shields_2w_path.exists() else None
        sf2w = load_sim_csv(shields_fine_2w_path) if shields_fine_2w_path.exists() else None
        sc2w = load_sim_csv(shields_ctrl_2w_path) if shields_ctrl_2w_path.exists() else None

        if s1w is not None:
            shields_summary["one_way_sp4mm"] = eval_shields_gates(s1w)
        if s2w is not None:
            shields_summary["two_way_rk_sink_sp4mm"] = eval_shields_gates(s2w)
        if sf2w is not None:
            shields_summary["two_way_rk_sink_sp3_3mm"] = eval_shields_gates(sf2w)
        if sc2w is not None:
            shields_summary["two_way_severed_control"] = {
                "t_end_s": float(sc2w["t"][-1]),
                "d_max_cm": float(np.max(sc2w["d"]) * 100.0),
                "eroded_max": int(np.max(sc2w["eroded"])),
                "max_rel_mass_err": float(np.max(sc2w["mass_err"])),
                "gate6_pass": bool(float(np.max(sc2w["mass_err"])) <= 1e-12),
                "gate7_pass": withdrawn_pass(float(np.max(sc2w["d"])) < 1e-3 and int(np.max(sc2w["eroded"])) == 0),
            }
        results["subgrid_shields_comparison"] = shields_summary
        (HERE / "results_summary.json").write_text(json.dumps(results, indent=2) + "\n")

        fig, axes = plt.subplots(1, 3, figsize=(15.4, 4.7), dpi=150)
        # (a) Depth
        ax = axes[0]
        ax.fill_between(t_common, bands["Earth"]["d_min"] * 100, bands["Earth"]["d_max"] * 100,
                        color="#457b9d", alpha=0.25, label="Zenodo 1-g scatter (n=5)")
        ax.plot(t_common, bands["Earth"]["d_mean"] * 100, "--", color="#1d3557", lw=1.7, label="Zenodo 1-g mean")
        ax.plot(earth["t"], earth["d"] * 100, ":", color="#6c757d", lw=1.7, label="Baseline RANS SST (no closure)")
        if s1w is not None:
            ax.plot(s1w["t"], s1w["d"] * 100, "-.", color="#f77f00", lw=1.9, label="Shields one-way (sp=4 mm)")
        if s2w is not None:
            ax.plot(s2w["t"], s2w["d"] * 100, "-", color="#d62828", lw=2.3, label="Shields two-way RK sink (sp=4 mm)")
        if sf2w is not None:
            ax.plot(sf2w["t"], sf2w["d"] * 100, "-", color="#2a9d8f", lw=1.8, label="Shields two-way (sp=3.3 mm)")
        ax.set_xlabel("Time t [s]")
        ax.set_ylabel("Crater depth d [cm]")
        ax.set_title("(a) 1-g Crater Depth")
        ax.set_xlim(0.0, 1.0)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=7.3, loc="upper left")

        # (b) Outer width
        ax = axes[1]
        ax.fill_between(t_common, bands["Earth"]["w_min"] * 100, bands["Earth"]["w_max"] * 100,
                        color="#2a9d8f", alpha=0.25, label="Zenodo 1-g scatter (n=5)")
        ax.plot(t_common, bands["Earth"]["w_mean"] * 100, "--", color="#1b4332", lw=1.7, label="Zenodo 1-g mean")
        ax.plot(earth["t"], earth["w"] * 100, ":", color="#6c757d", lw=1.7, label="Baseline RANS SST")
        if s1w is not None:
            ax.plot(s1w["t"], s1w["w"] * 100, "-.", color="#f77f00", lw=1.9,
                    label=f"Shields one-way (W_end={s1w['w'][-1]*100:.2f} cm)")
        if s2w is not None:
            ax.plot(s2w["t"], s2w["w"] * 100, "-", color="#d62828", lw=2.3,
                    label=f"Shields two-way (W_end={s2w['w'][-1]*100:.2f} cm)")
        if sf2w is not None:
            ax.plot(sf2w["t"], sf2w["w"] * 100, "-", color="#2a9d8f", lw=1.8, label="Shields two-way (sp=3.3 mm)")
        ax.set_xlabel("Time t [s]")
        ax.set_ylabel("Crater outer width W [cm]")
        ax.set_title("(b) 1-g Outer Scour Width")
        ax.set_xlim(0.0, 1.0)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=7.3, loc="upper left")

        # (c) Volume
        ax = axes[2]
        ax.fill_between(t_common, bands["Earth"]["v_min"] * 1e6, bands["Earth"]["v_max"] * 1e6,
                        color="#457b9d", alpha=0.25, label="Zenodo 1-g scatter (n=5)")
        ax.plot(t_common, bands["Earth"]["v_mean"] * 1e6, "--", color="#1d3557", lw=1.7,
                label=f"Zenodo mean ({dvdt_exp_1g*1e6:.2f} cm³/s)")
        ax.plot(earth["t"], earth["v"] * 1e6, ":", color="#6c757d", lw=1.7, label="Baseline RANS SST")
        if s1w is not None:
            r1 = shields_summary["one_way_sp4mm"]["gate3_dvdt_cm3_s"]
            ax.plot(s1w["t"], s1w["v"] * 1e6, "-.", color="#f77f00", lw=1.9,
                    label=f"Shields one-way ({r1:.2f} cm³/s)")
        if s2w is not None:
            r2 = shields_summary["two_way_rk_sink_sp4mm"]["gate3_dvdt_cm3_s"]
            ax.plot(s2w["t"], s2w["v"] * 1e6, "-", color="#d62828", lw=2.3,
                    label=f"Shields two-way ({r2:.2f} cm³/s)")
        if sf2w is not None:
            ax.plot(sf2w["t"], sf2w["v"] * 1e6, "-", color="#2a9d8f", lw=1.8, label="Shields two-way (sp=3.3 mm)")
        ax.set_xlabel("Time t [s]")
        ax.set_ylabel("Excavated volume V [cm³]")
        ax.set_title("(c) 1-g Excavated Volume")
        ax.set_xlim(0.0, 1.0)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=7.3, loc="upper left")

        fig.suptitle(
            "Metzger 1-g Sub-Grid Shields Closure: One-Way vs Two-Way PostFlux RK Momentum Sink",
            fontweight="bold",
        )
        fig.tight_layout()
        fig.savefig(PLOTS_DIR / "crater_1g_subgrid_shields.png")
        plt.close(fig)

    # ── Optional Plot 5: Pope (1978) round-jet SST + continuous partial-parcel erosion & fine sp ──
    pope_noshields_path = OUT_DIR / "earth_1g_pope.csv"
    pope_partial_4mm_path = OUT_DIR / "earth_1g_pope_shields_partial.csv"
    pope_partial_2p5mm_path = OUT_DIR / "earth_1g_pope_sp2_5mm.csv"
    pope_noshields_2p5mm_path = OUT_DIR / "earth_1g_pope_sp2_5mm_noshields.csv"
    pope_ctrl_path = OUT_DIR / "ctrl_severed_pope_partial.csv"
    if any(p.exists() for p in (pope_noshields_path, pope_partial_4mm_path, pope_partial_2p5mm_path)):
        def eval_1g_gates(sim_dict):
            t_e = np.linspace(0.25, min(1.0, float(sim_dict["t"][-1])), 16)
            d_s = np.interp(t_e, sim_dict["t"], sim_dict["d"])
            d_lo = np.interp(t_e, t_common, bands["Earth"]["d_min"])
            d_hi = np.interp(t_e, t_common, bands["Earth"]["d_max"])
            d_mu = np.interp(t_e, t_common, bands["Earth"]["d_mean"])
            frac = float(np.mean((d_s >= d_lo) & (d_s <= d_hi)))
            rrmse = float(np.sqrt(np.mean(((d_s - d_mu) / np.maximum(d_mu, 1e-6)) ** 2)))
            a_s, b_s, r2_s = fit_log_crater(sim_dict["t"], sim_dict["d"])
            dvdt_s, r2_v = fit_vol_rate(sim_dict["t"], sim_dict["v"])
            dvdt_err = abs(dvdt_s - dvdt_exp_1g) / dvdt_exp_1g
            a_err = abs(a_s - a_exp) / a_exp if np.isfinite(a_s) else float("nan")
            b_rat = b_s / b_exp if np.isfinite(b_s) else float("nan")
            return {
                "t_end_s": float(sim_dict["t"][-1]),
                "d_max_cm": float(np.max(sim_dict["d"]) * 100.0),
                "d_end_cm": float(sim_dict["d"][-1] * 100.0),
                "w_max_cm": float(np.max(sim_dict["w"]) * 100.0),
                "w_end_cm": float(sim_dict["w"][-1] * 100.0),
                "v_max_cm3": float(np.max(sim_dict["v"]) * 1e6),
                "v_end_cm3": float(sim_dict["v"][-1] * 1e6),
                "eroded_max": int(np.max(sim_dict["eroded"])),
                "max_rel_mass_err": float(np.max(sim_dict["mass_err"])),
                "gate1_pass": bool(frac >= 0.80),
                "gate1_frac_in_scatter": frac,
                "gate1_rel_rmse": rrmse,
                "gate2_pass": bool(
                    np.isfinite(r2_s) and r2_s >= 0.85
                    and np.isfinite(a_err) and a_err <= 0.35
                    and np.isfinite(b_rat) and 0.5 <= b_rat <= 2.0
                ),
                "gate2_r2_pass": bool(np.isfinite(r2_s) and r2_s >= 0.85),
                "gate2_a_cm": float(a_s * 100.0) if np.isfinite(a_s) else float("nan"),
                "gate2_b_inv_s": float(b_s) if np.isfinite(b_s) else float("nan"),
                "gate2_r2": float(r2_s) if np.isfinite(r2_s) else float("nan"),
                "gate3_pass": bool(dvdt_err <= 0.50),
                "gate3_dvdt_cm3_s": float(dvdt_s * 1e6),
                "gate3_rel_err": float(dvdt_err),
                "gate3_r2_vol": float(r2_v),
                "gate6_pass": bool(float(np.max(sim_dict["mass_err"])) <= 1e-12),
            }

        pope_summary = {}
        p_ns = load_sim_csv(pope_noshields_path) if pope_noshields_path.exists() else None
        p_par4 = load_sim_csv(pope_partial_4mm_path) if pope_partial_4mm_path.exists() else None
        p_par25 = load_sim_csv(pope_partial_2p5mm_path) if pope_partial_2p5mm_path.exists() else None
        p_ns25 = load_sim_csv(pope_noshields_2p5mm_path) if pope_noshields_2p5mm_path.exists() else None
        p_ctrl = load_sim_csv(pope_ctrl_path) if pope_ctrl_path.exists() else None

        if p_ns is not None:
            pope_summary["pope_sst_noshields_sp4mm"] = eval_1g_gates(p_ns)
        if p_ns25 is not None:
            pope_summary["pope_sst_noshields_sp2_5mm"] = eval_1g_gates(p_ns25)
        if p_par4 is not None:
            pope_summary["pope_sst_partial_shields_sp4mm"] = eval_1g_gates(p_par4)
        if p_par25 is not None:
            pope_summary["pope_sst_partial_shields_sp2_5mm"] = eval_1g_gates(p_par25)
        if p_ctrl is not None:
            pope_summary["pope_partial_severed_control"] = {
                "t_end_s": float(p_ctrl["t"][-1]),
                "d_max_cm": float(np.max(p_ctrl["d"]) * 100.0),
                "eroded_max": int(np.max(p_ctrl["eroded"])),
                "max_rel_mass_err": float(np.max(p_ctrl["mass_err"])),
                "gate6_pass": bool(float(np.max(p_ctrl["mass_err"])) <= 1e-12),
                "gate7_pass": withdrawn_pass(float(np.max(p_ctrl["d"])) < 1e-3 and int(np.max(p_ctrl["eroded"])) == 0),
            }
        still_valid = ("pope_sst_noshields_sp4mm", "pope_sst_noshields_sp2_5mm", "pope_partial_severed_control")
        pope_summary = {k: v if k in still_valid else mark_withdrawn(v) for k, v in pope_summary.items()}
        results["pope_and_partial_erosion_comparison"] = pope_summary
        (HERE / "results_summary.json").write_text(json.dumps(results, indent=2) + "\n")

        s2w_ref = load_sim_csv(shields_2w_path) if shields_2w_path.exists() else None

        fig, axes = plt.subplots(1, 3, figsize=(15.4, 4.7), dpi=150)
        # (a) Depth
        ax = axes[0]
        ax.fill_between(t_common, bands["Earth"]["d_min"] * 100, bands["Earth"]["d_max"] * 100,
                        color="#457b9d", alpha=0.25, label="Zenodo 1-g scatter (n=5)")
        ax.plot(t_common, bands["Earth"]["d_mean"] * 100, "--", color="#1d3557", lw=1.7, label="Zenodo 1-g mean")
        if s2w_ref is not None:
            ax.plot(s2w_ref["t"], s2w_ref["d"] * 100, ":", color="#6c757d", lw=1.7,
                    label="Prior SST discrete Shields (sp=4 mm)")
        if p_ns is not None:
            ax.plot(p_ns["t"], p_ns["d"] * 100, "-.", color="#f77f00", lw=1.8,
                    label="Pope SST no closure (sp=4 mm)")
        if p_ns25 is not None:
            ax.plot(p_ns25["t"], p_ns25["d"] * 100, "-.", color="#9b5de5", lw=1.8,
                    label="Pope SST no closure (sp=2.5 mm)")
        if p_par4 is not None:
            ax.plot(p_par4["t"], p_par4["d"] * 100, "-", color="#2a9d8f", lw=2.2,
                    label="Pope SST + partial Shields (sp=4 mm)")
        if p_par25 is not None:
            ax.plot(p_par25["t"], p_par25["d"] * 100, "-", color="#d62828", lw=2.3,
                    label="Pope SST + partial Shields (sp=2.5 mm)")
        ax.set_xlabel("Time t [s]")
        ax.set_ylabel("Crater depth d [cm]")
        ax.set_title("(a) 1-g Crater Depth")
        ax.set_xlim(0.0, 1.0)
        ax.set_ylim(0.0, 1.8)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=7.0, loc="upper left")

        # (b) Outer width
        ax = axes[1]
        ax.fill_between(t_common, bands["Earth"]["w_min"] * 100, bands["Earth"]["w_max"] * 100,
                        color="#2a9d8f", alpha=0.25, label="Zenodo 1-g scatter (n=5)")
        ax.plot(t_common, bands["Earth"]["w_mean"] * 100, "--", color="#1b4332", lw=1.7, label="Zenodo 1-g mean")
        if s2w_ref is not None:
            ax.plot(s2w_ref["t"], s2w_ref["w"] * 100, ":", color="#6c757d", lw=1.7,
                    label="Prior discrete Shields (sp=4 mm)")
        if p_ns is not None:
            ax.plot(p_ns["t"], p_ns["w"] * 100, "-.", color="#f77f00", lw=1.8, label="Pope no closure (sp=4 mm)")
        if p_ns25 is not None:
            ax.plot(p_ns25["t"], p_ns25["w"] * 100, "-.", color="#9b5de5", lw=1.8, label="Pope no closure (sp=2.5 mm)")
        if p_par4 is not None:
            ax.plot(p_par4["t"], p_par4["w"] * 100, "-", color="#2a9d8f", lw=2.2,
                    label=f"Pope partial (sp=4 mm, W_end={p_par4['w'][-1]*100:.2f} cm)")
        if p_par25 is not None:
            ax.plot(p_par25["t"], p_par25["w"] * 100, "-", color="#d62828", lw=2.3,
                    label=f"Pope partial (sp=2.5 mm, W_end={p_par25['w'][-1]*100:.2f} cm)")
        ax.set_xlabel("Time t [s]")
        ax.set_ylabel("Crater outer width W [cm]")
        ax.set_title("(b) 1-g Outer Scour Width")
        ax.set_xlim(0.0, 1.0)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=7.0, loc="upper left")

        # (c) Volume
        ax = axes[2]
        ax.fill_between(t_common, bands["Earth"]["v_min"] * 1e6, bands["Earth"]["v_max"] * 1e6,
                        color="#457b9d", alpha=0.25, label="Zenodo 1-g scatter (n=5)")
        ax.plot(t_common, bands["Earth"]["v_mean"] * 1e6, "--", color="#1d3557", lw=1.7,
                label=f"Zenodo mean ({dvdt_exp_1g*1e6:.2f} cm³/s)")
        if s2w_ref is not None:
            ax.plot(s2w_ref["t"], s2w_ref["v"] * 1e6, ":", color="#6c757d", lw=1.7,
                    label="Prior discrete Shields (sp=4 mm)")
        if p_ns is not None:
            r0 = pope_summary["pope_sst_noshields_sp4mm"]["gate3_dvdt_cm3_s"]
            ax.plot(p_ns["t"], p_ns["v"] * 1e6, "-.", color="#f77f00", lw=1.8,
                    label=f"Pope no closure 4 mm ({r0:.2f} cm³/s)")
        if p_ns25 is not None:
            r05 = pope_summary["pope_sst_noshields_sp2_5mm"]["gate3_dvdt_cm3_s"]
            ax.plot(p_ns25["t"], p_ns25["v"] * 1e6, "-.", color="#9b5de5", lw=1.8,
                    label=f"Pope no closure 2.5 mm ({r05:.2f} cm³/s)")
        if p_par4 is not None:
            r4 = pope_summary["pope_sst_partial_shields_sp4mm"]["gate3_dvdt_cm3_s"]
            ax.plot(p_par4["t"], p_par4["v"] * 1e6, "-", color="#2a9d8f", lw=2.2,
                    label=f"Pope partial 4 mm ({r4:.2f} cm³/s)")
        if p_par25 is not None:
            r25 = pope_summary["pope_sst_partial_shields_sp2_5mm"]["gate3_dvdt_cm3_s"]
            ax.plot(p_par25["t"], p_par25["v"] * 1e6, "-", color="#d62828", lw=2.3,
                    label=f"Pope partial 2.5 mm ({r25:.2f} cm³/s)")
        ax.set_xlabel("Time t [s]")
        ax.set_ylabel("Excavated volume V [cm³]")
        ax.set_title("(c) 1-g Excavated Volume")
        ax.set_xlim(0.0, 1.0)
        ax.set_ylim(0.0, 16.0)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=7.0, loc="upper left")

        fig.suptitle(
            "Metzger 1-g: Pope (1978) Round-Jet SST + Continuous Partial-Parcel Erosion & Fine SPH Spacing",
            fontweight="bold",
        )
        fig.tight_layout()
        stamp_withdrawn(fig, "the partial-erosion curves (see README)")
        fig.savefig(PLOTS_DIR / "crater_1g_pope_and_fine_sp.png")
        plt.close(fig)

    # ── Optional Plot 6: Half-window Pope + partial erosion 4-gravity sweep & snapped H_BED ──
    hw_earth_path = OUT_DIR / "earth_1g_half_win_pope_partial.csv"
    hw_lunar_path = OUT_DIR / "lunar_017g_half_win_pope_partial.csv"
    hw_mars_path = OUT_DIR / "mars_038g_half_win_pope_partial.csv"
    hw_hyper_path = OUT_DIR / "hyper_18g_half_win_pope_partial.csv"
    hw_sp25_path = OUT_DIR / "earth_1g_half_win_pope_partial_sp2_5mm.csv"
    ns25_snap_path = OUT_DIR / "earth_1g_pope_sp2_5mm_noshields_snapped.csv"
    hw_ctrl_path = OUT_DIR / "ctrl_severed_half_win_pope_partial.csv"

    f3d_lunar_path = OUT_DIR / "lunar_017g_pope_partial.csv"
    f3d_mars_path = OUT_DIR / "mars_038g_pope_partial.csv"
    f3d_hyper_path = OUT_DIR / "hyper_18g_pope_partial.csv"

    if any(
        p.exists()
        for p in (hw_earth_path, hw_lunar_path, hw_mars_path, hw_hyper_path, hw_sp25_path, ns25_snap_path)
    ):
        def eval_1g_gates_hw(sim_dict):
            t_e = np.linspace(0.25, min(1.0, float(sim_dict["t"][-1])), 16)
            d_s = np.interp(t_e, sim_dict["t"], sim_dict["d"])
            d_lo = np.interp(t_e, t_common, bands["Earth"]["d_min"])
            d_hi = np.interp(t_e, t_common, bands["Earth"]["d_max"])
            d_mu = np.interp(t_e, t_common, bands["Earth"]["d_mean"])
            frac = float(np.mean((d_s >= d_lo) & (d_s <= d_hi)))
            rrmse = float(np.sqrt(np.mean(((d_s - d_mu) / np.maximum(d_mu, 1e-6)) ** 2)))
            a_s, b_s, r2_s = fit_log_crater(sim_dict["t"], sim_dict["d"])
            dvdt_s, r2_v = fit_vol_rate(sim_dict["t"], sim_dict["v"])
            dvdt_err = abs(dvdt_s - dvdt_exp_1g) / dvdt_exp_1g
            a_err = abs(a_s - a_exp) / a_exp if np.isfinite(a_s) else float("nan")
            b_rat = b_s / b_exp if np.isfinite(b_s) else float("nan")
            early_mask = sim_dict["t"] <= 0.05
            d_early_max = float(np.max(sim_dict["d"][early_mask]) * 100.0) if np.any(early_mask) else float("nan")
            return {
                "t_end_s": float(sim_dict["t"][-1]),
                "d_max_cm": float(np.max(sim_dict["d"]) * 100.0),
                "d_end_cm": float(sim_dict["d"][-1] * 100.0),
                "d_early_0p05s_max_cm": d_early_max,
                "w_max_cm": float(np.max(sim_dict["w"]) * 100.0),
                "w_end_cm": float(sim_dict["w"][-1] * 100.0),
                "v_max_cm3": float(np.max(sim_dict["v"]) * 1e6),
                "v_end_cm3": float(sim_dict["v"][-1] * 1e6),
                "eroded_max": int(np.max(sim_dict["eroded"])),
                "max_rel_mass_err": float(np.max(sim_dict["mass_err"])),
                "gate1_pass": bool(frac >= 0.80),
                "gate1_frac_in_scatter": frac,
                "gate1_rel_rmse": rrmse,
                "gate2_pass": bool(
                    np.isfinite(r2_s) and r2_s >= 0.85
                    and np.isfinite(a_err) and a_err <= 0.35
                    and np.isfinite(b_rat) and 0.5 <= b_rat <= 2.0
                ),
                "gate2_r2_pass": bool(np.isfinite(r2_s) and r2_s >= 0.85),
                "gate2_a_cm": float(a_s * 100.0) if np.isfinite(a_s) else float("nan"),
                "gate2_b_inv_s": float(b_s) if np.isfinite(b_s) else float("nan"),
                "gate2_r2": float(r2_s) if np.isfinite(r2_s) else float("nan"),
                "gate3_pass": bool(dvdt_err <= 0.50),
                "gate3_dvdt_cm3_s": float(dvdt_s * 1e6),
                "gate3_rel_err": float(dvdt_err),
                "gate3_r2_vol": float(r2_v),
                "gate6_pass": bool(float(np.max(sim_dict["mass_err"])) <= 1e-12),
            }

        def eval_gate4_sweep(run_list):
            g_v, r_v, d_v = [], [], []
            t_c = min(float(r["t"][-1]) for _, _, r in run_list)
            g_sum = {}
            for lbl, g_acc, sim in run_list:
                rate, r2v = fit_vol_rate(sim["t"], sim["v"])
                a_g, b_g, r2d = fit_log_crater(sim["t"], sim["d"])
                d_at = float(np.interp(t_c, sim["t"], sim["d"]))
                g_v.append(g_acc)
                r_v.append(max(rate, 1e-12))
                d_v.append(d_at)
                g_sum[lbl] = {
                    "g_m_s2": g_acc,
                    "t_end_s": float(sim["t"][-1]),
                    "d_at_cmp_m": d_at,
                    "d_final_m": float(sim["d"][-1]),
                    "w_final_m": float(sim["w"][-1]),
                    "v_final_m3": float(sim["v"][-1]),
                    "a_m": a_g,
                    "b_inv_s": b_g,
                    "r2_log": r2d,
                    "dvdt_m3_s": rate,
                    "r2_vol": r2v,
                    "max_mass_err": float(np.max(sim["mass_err"])),
                }
            p_val, _ = np.polyfit(np.log(g_v), np.log(r_v), 1)
            m_d = all(d_v[i] > d_v[i + 1] for i in range(len(d_v) - 1))
            m_v = all(r_v[i] > r_v[i + 1] for i in range(len(r_v) - 1))
            p_pass = bool(-1.30 <= p_val <= -0.50)
            return {
                "pass": bool(p_pass and m_d and m_v),
                "exponent_pass": p_pass,
                "p_sim": float(p_val),
                "p_exp": float(p_exp),
                "mono_depth": m_d,
                "mono_vol": m_v,
                "t_cmp_s": t_c,
                "gravities": g_sum,
            }, g_v, r_v

        hw_summary = {}
        hw_e = load_sim_csv(hw_earth_path) if hw_earth_path.exists() else None
        hw_l = load_sim_csv(hw_lunar_path) if hw_lunar_path.exists() else None
        hw_m = load_sim_csv(hw_mars_path) if hw_mars_path.exists() else None
        hw_h = load_sim_csv(hw_hyper_path) if hw_hyper_path.exists() else None
        hw_25 = load_sim_csv(hw_sp25_path) if hw_sp25_path.exists() else None
        ns25_snap = load_sim_csv(ns25_snap_path) if ns25_snap_path.exists() else None
        hw_ctrl = load_sim_csv(hw_ctrl_path) if hw_ctrl_path.exists() else None
        f3d_e = load_sim_csv(pope_partial_4mm_path) if pope_partial_4mm_path.exists() else None

        if hw_e is not None:
            hw_summary["earth_1g_half_win_sp4mm"] = eval_1g_gates_hw(hw_e)
            if f3d_e is not None:
                e_hw = hw_summary["earth_1g_half_win_sp4mm"]
                e_3d = eval_1g_gates_hw(f3d_e)
                hw_summary["gate3_confinement_half_vs_full_sp4mm"] = {
                    "w_end_full_cm": e_3d["w_end_cm"],
                    "w_end_half_cm": e_hw["w_end_cm"],
                    "w_end_change_pct": 100.0 * (e_hw["w_end_cm"] - e_3d["w_end_cm"]) / max(e_3d["w_end_cm"], 1e-9),
                    "w_max_full_cm": e_3d["w_max_cm"],
                    "w_max_half_cm": e_hw["w_max_cm"],
                    "v_end_full_cm3": e_3d["v_end_cm3"],
                    "v_end_half_cm3": e_hw["v_end_cm3"],
                    "v_end_change_pct": 100.0 * (e_hw["v_end_cm3"] - e_3d["v_end_cm3"]) / max(e_3d["v_end_cm3"], 1e-9),
                    "dvdt_full_cm3_s": e_3d["gate3_dvdt_cm3_s"],
                    "dvdt_half_cm3_s": e_hw["gate3_dvdt_cm3_s"],
                    "dvdt_change_pct": 100.0 * (e_hw["gate3_dvdt_cm3_s"] - e_3d["gate3_dvdt_cm3_s"]) / max(e_3d["gate3_dvdt_cm3_s"], 1e-9),
                }

        hw_grav_runs = []
        hw_g_vals, hw_dvdt_vals = None, None
        if all(x is not None for x in (hw_l, hw_m, hw_e, hw_h)):
            hw_grav_runs = [
                ("Lunar", 1.67, hw_l),
                ("Mars", 3.73, hw_m),
                ("Earth", 9.81, hw_e),
                ("Hyper", 17.66, hw_h),
            ]
            hw_summary["gate4_half_win_gravity_sweep"], hw_g_vals, hw_dvdt_vals = eval_gate4_sweep(hw_grav_runs)

        f3d_l = load_sim_csv(f3d_lunar_path) if f3d_lunar_path.exists() else None
        f3d_m = load_sim_csv(f3d_mars_path) if f3d_mars_path.exists() else None
        f3d_h = load_sim_csv(f3d_hyper_path) if f3d_hyper_path.exists() else None
        f3d_g_vals, f3d_dvdt_vals = None, None
        if all(x is not None for x in (f3d_l, f3d_m, f3d_e, f3d_h)):
            f3d_grav_runs = [
                ("Lunar", 1.67, f3d_l),
                ("Mars", 3.73, f3d_m),
                ("Earth", 9.81, f3d_e),
                ("Hyper", 17.66, f3d_h),
            ]
            hw_summary["gate4_full3d_gravity_sweep"], f3d_g_vals, f3d_dvdt_vals = eval_gate4_sweep(f3d_grav_runs)

        if hw_25 is not None:
            hw_summary["earth_1g_half_win_sp2_5mm_snapped"] = eval_1g_gates_hw(hw_25)
        if ns25_snap is not None:
            hw_summary["earth_1g_full3d_noshields_sp2_5mm_snapped"] = eval_1g_gates_hw(ns25_snap)
        if hw_ctrl is not None:
            hw_summary["ctrl_severed_half_win_pope_partial"] = {
                "t_end_s": float(hw_ctrl["t"][-1]),
                "d_max_cm": float(np.max(hw_ctrl["d"]) * 100.0),
                "eroded_max": int(np.max(hw_ctrl["eroded"])),
                "max_rel_mass_err": float(np.max(hw_ctrl["mass_err"])),
                "gate6_pass": bool(float(np.max(hw_ctrl["mass_err"])) <= 1e-12),
                "gate7_pass": withdrawn_pass(float(np.max(hw_ctrl["d"])) < 1e-3 and int(np.max(hw_ctrl["eroded"])) == 0),
            }

        still_valid = ("earth_1g_full3d_noshields_sp2_5mm_snapped", "ctrl_severed_half_win_pope_partial")
        hw_summary = {k: v if k in still_valid else mark_withdrawn(v) for k, v in hw_summary.items()}
        results["half_window_and_gravity_pope_partial"] = hw_summary
        (HERE / "results_summary.json").write_text(json.dumps(results, indent=2) + "\n")

        # 2x2 summary figure
        fig, axes = plt.subplots(2, 2, figsize=(13.6, 9.6), dpi=150)

        # (a) 1-g Depth: Full 3-D vs Half-Window (4 mm & 2.5 mm snapped)
        ax = axes[0, 0]
        ax.fill_between(t_common, bands["Earth"]["d_min"] * 100, bands["Earth"]["d_max"] * 100,
                        color="#457b9d", alpha=0.25, label="Zenodo 1-g scatter (n=5)")
        ax.plot(t_common, bands["Earth"]["d_mean"] * 100, "--", color="#1d3557", lw=1.7, label="Zenodo 1-g mean")
        if f3d_e is not None:
            ax.plot(f3d_e["t"], f3d_e["d"] * 100, ":", color="#6c757d", lw=1.9,
                    label="Full 3-D Pope+partial (sp=4 mm)")
        if hw_e is not None:
            ax.plot(hw_e["t"], hw_e["d"] * 100, "-", color="#2a9d8f", lw=2.3,
                    label="Half-window Pope+partial (sp=4 mm)")
        if hw_25 is not None:
            ax.plot(hw_25["t"], hw_25["d"] * 100, "-", color="#d62828", lw=2.3,
                    label="Half-window Pope+partial (sp=2.5 mm, H_bed=4.75 cm)")
        if hw_ctrl is not None:
            ax.plot(hw_ctrl["t"], hw_ctrl["d"] * 100, color="#495057", lw=1.3, label="Half-window severed control")
        ax.set_xlabel("Time t [s]")
        ax.set_ylabel("Crater depth d [cm]")
        ax.set_title("(a) 1-g Depth: Full 3-D vs Half-Window & Snapped sp=2.5 mm")
        ax.set_xlim(0.0, 1.0)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=7.4, loc="upper left")

        # (b) 1-g Volume & Width Confinement (Gate 3)
        ax = axes[0, 1]
        ax.fill_between(t_common, bands["Earth"]["v_min"] * 1e6, bands["Earth"]["v_max"] * 1e6,
                        color="#457b9d", alpha=0.25, label="Zenodo 1-g V scatter")
        ax.plot(t_common, bands["Earth"]["v_mean"] * 1e6, "--", color="#1d3557", lw=1.7,
                label=f"Zenodo mean ({dvdt_exp_1g*1e6:.2f} cm³/s)")
        if f3d_e is not None:
            r3 = eval_1g_gates_hw(f3d_e)["gate3_dvdt_cm3_s"]
            ax.plot(f3d_e["t"], f3d_e["v"] * 1e6, ":", color="#6c757d", lw=1.9,
                    label=f"Full 3-D 4 mm ({r3:.2f} cm³/s)")
        if hw_e is not None:
            rh = hw_summary["earth_1g_half_win_sp4mm"]["gate3_dvdt_cm3_s"]
            ax.plot(hw_e["t"], hw_e["v"] * 1e6, "-", color="#2a9d8f", lw=2.3,
                    label=f"Half-win 4 mm ({rh:.2f} cm³/s)")
        if hw_25 is not None:
            r25 = hw_summary["earth_1g_half_win_sp2_5mm_snapped"]["gate3_dvdt_cm3_s"]
            ax.plot(hw_25["t"], hw_25["v"] * 1e6, "-", color="#d62828", lw=2.3,
                    label=f"Half-win 2.5 mm ({r25:.2f} cm³/s)")
        ax.set_xlabel("Time t [s]")
        ax.set_ylabel("Excavated volume V [cm³]")
        ax.set_title("(b) Gate 3 Confinement: Excavated Volume V(t)")
        ax.set_xlim(0.0, 1.0)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=7.4, loc="upper left")

        # (c) 4-gravity depth in half-window Pope + partial mode
        ax = axes[1, 0]
        for lbl, g_acc, sim in hw_grav_runs:
            c = colors[lbl]
            ax.plot(sim["t"], sim["d"] * 100, color=c, lw=2.2, label=f"HW {lbl} ({g_acc:.2f} m/s²)")
            ax.plot(t_common, bands[lbl]["d_mean"] * 100, "--", color=c, lw=1.3, alpha=0.75,
                    label=f"Exp {lbl} mean")
        ax.set_xlabel("Time t [s]")
        ax.set_ylabel("Crater depth d [cm]")
        ax.set_title("(c) Half-Window Pope + Partial Erosion: 4-Gravity Depth")
        ax.set_xlim(0.0, 1.0)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=7.3, ncol=2, loc="upper left")

        # (d) Gate 4 log-log gravity scaling exponent
        ax = axes[1, 1]
        exp_rates_hw = [zsum["gravities"][lbl]["dvdt_mean_m3_s"] * 1e6 for lbl, _, _ in grav_runs]
        exp_stds_hw = [zsum["gravities"][lbl]["dvdt_std_m3_s"] * 1e6 for lbl, _, _ in grav_runs]
        ax.errorbar(g_vals, exp_rates_hw, yerr=exp_stds_hw, fmt="s-", color="#1d3557", lw=2.0, ms=7,
                    capsize=4, label=f"Zenodo 10611667 (p = {p_exp:.2f})")
        if hw_g_vals is not None and hw_dvdt_vals is not None:
            p_hw = hw_summary["gate4_half_win_gravity_sweep"]["p_sim"]
            ax.plot(hw_g_vals, [r * 1e6 for r in hw_dvdt_vals], "o-", color="#2a9d8f", lw=2.3, ms=7,
                    label=f"Half-win Pope+partial (p = {p_hw:.2f})")
        if f3d_g_vals is not None and f3d_dvdt_vals is not None:
            p_f3 = hw_summary["gate4_full3d_gravity_sweep"]["p_sim"]
            ax.plot(f3d_g_vals, [r * 1e6 for r in f3d_dvdt_vals], "^--", color="#e76f51", lw=2.0, ms=7,
                    label=f"Full 3-D Pope+partial (p = {p_f3:.2f})")
        g_ref = np.geomspace(1.4, 20.0, 50)
        ax.plot(g_ref, exp_rates_hw[2] * (g_ref / 9.81) ** (-1.0), ":", color="gray", lw=1.5,
                label="Metzger/Stubbs theory (p = -1.0)")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("Gravity g [m/s²]")
        ax.set_ylabel("Mean volumetric erosion rate dV/dt [cm³/s]")
        ax.set_title("(d) Gate 4: Gravity Scaling Exponent dV/dt ∝ g^p")
        ax.grid(True, which="both", alpha=0.3)
        ax.legend(fontsize=7.8)

        fig.suptitle(
            "Metzger Scour: Half-Window Pope (1978) + Partial-Parcel Erosion, 4-Gravity Sweep & Integer H_BED",
            fontweight="bold",
        )
        fig.tight_layout()
        stamp_withdrawn(fig, "the partial-erosion curves (see README)")
        fig.savefig(PLOTS_DIR / "crater_half_window_and_gravity_pope_partial.png")
        plt.close(fig)

    # ── Optional Plot 7: 4-gravity half-window Pope + partial erosion sweep at sp = 2.5 mm ──
    hw25_lunar_path = OUT_DIR / "lunar_017g_half_win_pope_partial_sp2_5mm.csv"
    hw25_mars_path = OUT_DIR / "mars_038g_half_win_pope_partial_sp2_5mm.csv"
    hw25_earth_path = OUT_DIR / "earth_1g_half_win_pope_partial_sp2_5mm.csv"
    hw25_hyper_path = OUT_DIR / "hyper_18g_half_win_pope_partial_sp2_5mm.csv"

    if any(p.exists() for p in (hw25_lunar_path, hw25_mars_path, hw25_earth_path, hw25_hyper_path)):
        hw25_l = load_sim_csv(hw25_lunar_path) if hw25_lunar_path.exists() else None
        hw25_m = load_sim_csv(hw25_mars_path) if hw25_mars_path.exists() else None
        hw25_e = load_sim_csv(hw25_earth_path) if hw25_earth_path.exists() else None
        hw25_h = load_sim_csv(hw25_hyper_path) if hw25_hyper_path.exists() else None

        sp25_summary = {}
        if hw25_e is not None:
            sp25_summary["earth_1g_half_win_sp2_5mm"] = eval_1g_gates_hw(hw25_e)

        hw25_grav_runs = []
        hw25_g_vals, hw25_dvdt_vals = None, None
        if all(x is not None for x in (hw25_l, hw25_m, hw25_e, hw25_h)):
            hw25_grav_runs = [
                ("Lunar", 1.67, hw25_l),
                ("Mars", 3.73, hw25_m),
                ("Earth", 9.81, hw25_e),
                ("Hyper", 17.66, hw25_h),
            ]
            sp25_summary["gate4_half_win_sp2_5mm_gravity_sweep"], hw25_g_vals, hw25_dvdt_vals = (
                eval_gate4_sweep(hw25_grav_runs)
            )
            max_m_err_25 = max(
                float(np.max(sim["mass_err"])) for _, _, sim in hw25_grav_runs
            )
            sp25_summary["gate6_pass"] = bool(max_m_err_25 <= 1e-12)
            sp25_summary["max_rel_mass_err"] = max_m_err_25

        results["half_window_sp2_5mm_dt_invariant_settle"] = mark_withdrawn(sp25_summary)
        (HERE / "results_summary.json").write_text(json.dumps(results, indent=2) + "\n")

        fig, axes = plt.subplots(2, 2, figsize=(13.6, 9.6), dpi=150)

        # (a) 4-gravity crater depth at sp = 2.5 mm vs Zenodo
        max_t_25 = max((float(sim["t"][-1]) for _, _, sim in hw25_grav_runs), default=0.6)
        xlim_25 = min(1.05, max(0.65, max_t_25 + 0.05))
        ax = axes[0, 0]
        for lbl, g_acc, sim in hw25_grav_runs:
            c = colors[lbl]
            ax.plot(sim["t"], sim["d"] * 100, color=c, lw=2.3, label=f"sp=2.5 mm {lbl} ({g_acc:.2f} m/s²)")
            ax.plot(t_common, bands[lbl]["d_mean"] * 100, "--", color=c, lw=1.3, alpha=0.75,
                    label=f"Exp {lbl} mean")
        ax.set_xlabel("Time t [s]")
        ax.set_ylabel("Crater depth d [cm]")
        ax.set_title("(a) Half-Window sp = 2.5 mm: 4-Gravity Crater Depth")
        ax.set_xlim(0.0, xlim_25)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=7.3, ncol=2, loc="upper left")

        # (b) 4-gravity excavated volume at sp = 2.5 mm
        ax = axes[0, 1]
        for lbl, g_acc, sim in hw25_grav_runs:
            c = colors[lbl]
            ax.plot(sim["t"], sim["v"] * 1e6, color=c, lw=2.3, label=f"sp=2.5 mm {lbl} ({g_acc:.2f} m/s²)")
            ax.plot(t_common, bands[lbl]["v_mean"] * 1e6, "--", color=c, lw=1.3, alpha=0.75,
                    label=f"Exp {lbl} mean")
        ax.set_xlabel("Time t [s]")
        ax.set_ylabel("Excavated volume V [cm³]")
        ax.set_title("(b) Half-Window sp = 2.5 mm: 4-Gravity Excavated Volume")
        ax.set_xlim(0.0, xlim_25)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=7.3, ncol=2, loc="upper left")

        # (c) Hyper-g comparison: sp = 4.0 mm vs sp = 2.5 mm vs Zenodo Hyper-g
        ax = axes[1, 0]
        ax.fill_between(t_common, bands["Hyper"]["d_min"] * 100, bands["Hyper"]["d_max"] * 100,
                        color="#9b5de5", alpha=0.20, label="Zenodo Hyper-g scatter")
        ax.plot(t_common, bands["Hyper"]["d_mean"] * 100, "--", color="#5a189a", lw=1.7,
                label="Zenodo Hyper-g mean")
        if hw_h is not None:
            ax.plot(hw_h["t"], hw_h["d"] * 100, "-.", color="#2a9d8f", lw=2.0,
                    label="Half-win sp = 4.0 mm (Hyper-g)")
        if hw25_h is not None:
            ax.plot(hw25_h["t"], hw25_h["d"] * 100, "-", color="#d62828", lw=2.4,
                    label="Half-win sp = 2.5 mm (Hyper-g)")
        ax.set_xlabel("Time t [s]")
        ax.set_ylabel("Crater depth d [cm]")
        ax.set_title("(c) Hyper-g (17.66 m/s²) Resolution Sensitivity")
        ax.set_xlim(0.0, xlim_25)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=7.8, loc="upper left")

        # (d) Gate 4 log-log gravity scaling: sp = 4.0 mm vs sp = 2.5 mm vs Zenodo
        ax = axes[1, 1]
        exp_rates_25 = [zsum["gravities"][lbl]["dvdt_mean_m3_s"] * 1e6 for lbl, _, _ in grav_runs]
        exp_stds_25 = [zsum["gravities"][lbl]["dvdt_std_m3_s"] * 1e6 for lbl, _, _ in grav_runs]
        ax.errorbar(g_vals, exp_rates_25, yerr=exp_stds_25, fmt="s-", color="#1d3557", lw=2.0, ms=7,
                    capsize=4, label=f"Zenodo 10611667 (p = {p_exp:.2f})")
        if hw_g_vals is not None and hw_dvdt_vals is not None:
            p_hw4 = hw_summary["gate4_half_win_gravity_sweep"]["p_sim"]
            ax.plot(hw_g_vals, [r * 1e6 for r in hw_dvdt_vals], "o--", color="#2a9d8f", lw=2.0, ms=6,
                    label=f"Half-win sp = 4.0 mm (p = {p_hw4:.2f})")
        if hw25_g_vals is not None and hw25_dvdt_vals is not None:
            p_hw25 = sp25_summary["gate4_half_win_sp2_5mm_gravity_sweep"]["p_sim"]
            ax.plot(hw25_g_vals, [r * 1e6 for r in hw25_dvdt_vals], "D-", color="#d62828", lw=2.4, ms=7,
                    label=f"Half-win sp = 2.5 mm (p = {p_hw25:.3f})")
        g_ref = np.geomspace(1.4, 20.0, 50)
        ax.plot(g_ref, exp_rates_25[2] * (g_ref / 9.81) ** (-1.0), ":", color="gray", lw=1.5,
                label="Metzger/Stubbs theory (p = -1.0)")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("Gravity g [m/s²]")
        ax.set_ylabel("Mean volumetric erosion rate dV/dt [cm³/s]")
        ax.set_title("(d) Gate 4: Gravity Scaling Exponent (sp = 4.0 vs 2.5 mm)")
        ax.grid(True, which="both", alpha=0.3)
        ax.legend(fontsize=7.6)

        fig.suptitle(
            "Metzger Scour: dt-Invariant Physical Settling & 4-Gravity Half-Window Sweep at sp = 2.5 mm",
            fontweight="bold",
        )
        fig.tight_layout()
        stamp_withdrawn(fig, "all partial-erosion runs shown (see README)")
        fig.savefig(PLOTS_DIR / "crater_half_window_sp2_5mm_gravity.png")
        plt.close(fig)

    # ── Optional Plot 8: Fine sp = 2.0 mm vs extended sp = 2.5 mm half-window (1-g & Hyper-g) ──
    hw20_earth_path = OUT_DIR / "earth_1g_half_win_pope_partial_sp2_0mm.csv"
    hw20_hyper_path = OUT_DIR / "hyper_18g_half_win_pope_partial_sp2_0mm.csv"
    hw20_hyper_scale5_path = OUT_DIR / "hyper_18g_half_win_pope_partial_sp2_0mm_scale5.csv"
    hw20_hyper_finejet_path = OUT_DIR / "hyper_18g_half_win_pope_partial_sp2_0mm_finejet.csv"

    def summarize_hyper(sim):
        r_h, r2v_h = fit_vol_rate(sim["t"], sim["v"])
        a_h, b_h, r2d_h = fit_log_crater(sim["t"], sim["d"])
        return {
            "t_end_s": float(sim["t"][-1]),
            "d_max_cm": float(np.max(sim["d"]) * 100.0),
            "d_end_cm": float(sim["d"][-1] * 100.0),
            "w_end_cm": float(sim["w"][-1] * 100.0),
            "v_max_cm3": float(np.max(sim["v"]) * 1e6),
            "v_end_cm3": float(sim["v"][-1] * 1e6),
            "eroded_max": int(np.max(sim["eroded"])),
            "max_rel_mass_err": float(np.max(sim["mass_err"])),
            "a_cm": float(a_h * 100.0) if np.isfinite(a_h) else float("nan"),
            "b_inv_s": float(b_h) if np.isfinite(b_h) else float("nan"),
            "r2_log": float(r2d_h) if np.isfinite(r2d_h) else float("nan"),
            "dvdt_cm3_s": float(r_h * 1e6),
            "r2_vol": float(r2v_h),
            "gate6_pass": bool(float(np.max(sim["mass_err"])) <= 1e-12),
        }

    if any(p.exists() for p in (hw20_earth_path, hw20_hyper_path, hw20_hyper_scale5_path, hw20_hyper_finejet_path)):
        hw20_e = load_sim_csv(hw20_earth_path) if hw20_earth_path.exists() else None
        hw20_h = load_sim_csv(hw20_hyper_path) if hw20_hyper_path.exists() else None
        hw20_h_s5 = load_sim_csv(hw20_hyper_scale5_path) if hw20_hyper_scale5_path.exists() else None
        hw20_h_fj = load_sim_csv(hw20_hyper_finejet_path) if hw20_hyper_finejet_path.exists() else None
        hw25_e_ref = load_sim_csv(hw25_earth_path) if hw25_earth_path.exists() else None
        hw25_h_ref = load_sim_csv(hw25_hyper_path) if hw25_hyper_path.exists() else None

        sp20_summary = {}
        if hw20_e is not None:
            sp20_summary["earth_1g_half_win_sp2_0mm"] = eval_1g_gates_hw(hw20_e)
        if hw20_h is not None:
            sp20_summary["hyper_18g_half_win_sp2_0mm"] = summarize_hyper(hw20_h)
        if hw20_h_s5 is not None:
            sp20_summary["hyper_18g_half_win_sp2_0mm_scale5"] = summarize_hyper(hw20_h_s5)
        if hw20_h_fj is not None:
            sp20_summary["hyper_18g_half_win_sp2_0mm_finejet"] = summarize_hyper(hw20_h_fj)
        m_errs_20 = [
            float(np.max(s["mass_err"])) for s in (hw20_e, hw20_h, hw20_h_s5, hw20_h_fj) if s is not None
        ]
        if m_errs_20:
            sp20_summary["gate6_pass"] = bool(max(m_errs_20) <= 1e-12)
            sp20_summary["max_rel_mass_err"] = max(m_errs_20)

        results["half_window_sp2_0mm_fine"] = mark_withdrawn(sp20_summary)
        (HERE / "results_summary.json").write_text(json.dumps(results, indent=2) + "\n")

        fig, axes = plt.subplots(2, 2, figsize=(13.6, 9.6), dpi=150)

        # (a) 1-g crater depth: sp = 4.0 vs 2.5 (t=1.0s) vs 2.0 mm vs Zenodo
        ax = axes[0, 0]
        ax.fill_between(t_common, bands["Earth"]["d_min"] * 100, bands["Earth"]["d_max"] * 100,
                        color="#457b9d", alpha=0.22, label="Zenodo 1-g scatter (n=5)")
        ax.plot(t_common, bands["Earth"]["d_mean"] * 100, "--", color="#1d3557", lw=1.8,
                label="Zenodo 1-g mean")
        if hw_e is not None:
            ax.plot(hw_e["t"], hw_e["d"] * 100, "-.", color="#2a9d8f", lw=1.8,
                    label=f"sp=4.0 mm (R²={hw_summary['earth_1g_half_win_sp4mm']['gate2_r2']:.3f})")
        if hw25_e_ref is not None:
            e25 = sp25_summary["earth_1g_half_win_sp2_5mm"]
            ax.plot(hw25_e_ref["t"], hw25_e_ref["d"] * 100, "-", color="#d62828", lw=2.3,
                    label=f"sp=2.5 mm t={e25['t_end_s']:.2f}s (R²={e25['gate2_r2']:.3f})")
        if hw20_e is not None:
            e20 = sp20_summary["earth_1g_half_win_sp2_0mm"]
            ax.plot(hw20_e["t"], hw20_e["d"] * 100, "-", color="#f77f00", lw=2.4,
                    label=f"sp=2.0 mm t={e20['t_end_s']:.2f}s (R²={e20['gate2_r2']:.3f})")
        ax.set_xlabel("Time t [s]")
        ax.set_ylabel("Crater depth d [cm]")
        ax.set_title("(a) 1-g Half-Window Crater Depth: sp = 4.0 / 2.5 / 2.0 mm")
        ax.set_xlim(0.0, 1.02)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=7.6, loc="upper left")

        # (b) 1-g excavated volume: sp = 4.0 vs 2.5 vs 2.0 mm vs Zenodo
        ax = axes[0, 1]
        ax.fill_between(t_common, bands["Earth"]["v_min"] * 1e6, bands["Earth"]["v_max"] * 1e6,
                        color="#457b9d", alpha=0.22, label="Zenodo 1-g scatter")
        ax.plot(t_common, bands["Earth"]["v_mean"] * 1e6, "--", color="#1d3557", lw=1.8,
                label="Zenodo 1-g mean")
        if hw_e is not None:
            ax.plot(hw_e["t"], hw_e["v"] * 1e6, "-.", color="#2a9d8f", lw=1.8,
                    label="sp=4.0 mm (1-g)")
        if hw25_e_ref is not None:
            ax.plot(hw25_e_ref["t"], hw25_e_ref["v"] * 1e6, "-", color="#d62828", lw=2.3,
                    label="sp=2.5 mm (1-g)")
        if hw20_e is not None:
            ax.plot(hw20_e["t"], hw20_e["v"] * 1e6, "-", color="#f77f00", lw=2.4,
                    label="sp=2.0 mm (1-g)")
        ax.set_xlabel("Time t [s]")
        ax.set_ylabel("Excavated volume V [cm³]")
        ax.set_title("(b) 1-g Half-Window Excavated Volume")
        ax.set_xlim(0.0, 1.02)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=7.8, loc="upper left")

        # (c) Hyper-g depth: sp = 4.0 vs 2.5 vs 2.0 mm vs Zenodo
        ax = axes[1, 0]
        ax.fill_between(t_common, bands["Hyper"]["d_min"] * 100, bands["Hyper"]["d_max"] * 100,
                        color="#9b5de5", alpha=0.20, label="Zenodo Hyper-g scatter")
        ax.plot(t_common, bands["Hyper"]["d_mean"] * 100, "--", color="#5a189a", lw=1.7,
                label="Zenodo Hyper-g mean")
        if hw_h is not None:
            ax.plot(hw_h["t"], hw_h["d"] * 100, "-.", color="#2a9d8f", lw=1.8,
                    label="sp=4.0 mm (Hyper-g)")
        if hw25_h_ref is not None:
            ax.plot(hw25_h_ref["t"], hw25_h_ref["d"] * 100, "-", color="#d62828", lw=2.3,
                    label=f"sp=2.5 mm t={hw25_h_ref['t'][-1]:.2f}s (Hyper-g)")
        if hw20_h is not None:
            ax.plot(hw20_h["t"], hw20_h["d"] * 100, "-", color="#f77f00", lw=2.4,
                    label=f"sp=2.0 mm base t={hw20_h['t'][-1]:.2f}s (Hyper-g)")
        if hw20_h_s5 is not None:
            ax.plot(hw20_h_s5["t"], hw20_h_s5["d"] * 100, "--", color="#e63946", lw=2.1,
                    label=f"sp=2.0 mm scale=5x t={hw20_h_s5['t'][-1]:.2f}s")
        if hw20_h_fj is not None:
            ax.plot(hw20_h_fj["t"], hw20_h_fj["d"] * 100, "-", color="#0077b6", lw=2.2,
                    label=f"sp=2.0 mm 40x20x44 ti=2% t={hw20_h_fj['t'][-1]:.2f}s")
        ax.set_xlabel("Time t [s]")
        ax.set_ylabel("Crater depth d [cm]")
        ax.set_title("(c) Hyper-g (17.66 m/s²) Depth: sp = 4.0 / 2.5 / 2.0 mm & Closures")
        ax.set_xlim(0.0, 1.02)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=7.3, loc="upper left")

        # (d) Hyper-g excavated volume: sp = 4.0 vs 2.5 vs 2.0 mm vs Zenodo
        ax = axes[1, 1]
        ax.fill_between(t_common, bands["Hyper"]["v_min"] * 1e6, bands["Hyper"]["v_max"] * 1e6,
                        color="#9b5de5", alpha=0.20, label="Zenodo Hyper-g scatter")
        ax.plot(t_common, bands["Hyper"]["v_mean"] * 1e6, "--", color="#5a189a", lw=1.7,
                label="Zenodo Hyper-g mean")
        if hw_h is not None:
            ax.plot(hw_h["t"], hw_h["v"] * 1e6, "-.", color="#2a9d8f", lw=1.8,
                    label="sp=4.0 mm (Hyper-g)")
        if hw25_h_ref is not None:
            ax.plot(hw25_h_ref["t"], hw25_h_ref["v"] * 1e6, "-", color="#d62828", lw=2.3,
                    label="sp=2.5 mm (Hyper-g)")
        if hw20_h is not None:
            ax.plot(hw20_h["t"], hw20_h["v"] * 1e6, "-", color="#f77f00", lw=2.4,
                    label="sp=2.0 mm base (Hyper-g)")
        if hw20_h_s5 is not None:
            ax.plot(hw20_h_s5["t"], hw20_h_s5["v"] * 1e6, "--", color="#e63946", lw=2.1,
                    label="sp=2.0 mm scale=5x")
        if hw20_h_fj is not None:
            ax.plot(hw20_h_fj["t"], hw20_h_fj["v"] * 1e6, "-", color="#0077b6", lw=2.2,
                    label="sp=2.0 mm 40x20x44 ti=2%")
        ax.set_xlabel("Time t [s]")
        ax.set_ylabel("Excavated volume V [cm³]")
        ax.set_title("(d) Hyper-g (17.66 m/s²) Excavated Volume")
        ax.set_xlim(0.0, 1.02)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=7.3, loc="upper left")

        fig.suptitle(
            "Metzger Scour: Half-Window Resolution & Window-Length Study (sp = 4.0 / 2.5 / 2.0 mm)",
            fontweight="bold",
        )
        fig.tight_layout()
        stamp_withdrawn(fig, "all partial-erosion runs shown (see README)")
        fig.savefig(PLOTS_DIR / "crater_half_window_sp2_0mm_vs_sp2_5mm.png")
        plt.close(fig)

    # ── Optional Plot 9: decoupled pinned -F_detach sink at sp = 2.0 mm (1-g & Hyper-g) ──
    # Closure test for the sp = 2.0 mm Hyper-g 1-layer stall: `--decouple-fdetach-sink`
    # (`SubgridShieldsConfig::decouple_pinned_detach_sink`) removes the ramped
    # `-F_detach` sink of pinned fully-eroded (`xi >= 1`) top-layer parcels. Compared
    # against the coupled sp = 2.0 mm baselines over the matched time window, with the
    # unchanged Gate 3 band (`|dV/dt - 1.15| / 1.15 <= 0.50`) and the Zenodo Hyper-g
    # depth envelopes at t = 0.25 s and 0.5 s (same scatter-band construction as Gate 1).
    dec_specs = [
        ("earth_1g_sp2_0mm_decoupled_scale1", "Earth", OUT_DIR / "earth_1g_half_win_pope_partial_sp2_0mm_decoupled.csv",
         hw20_earth_path),
        ("earth_1g_sp2_0mm_decoupled_scale2_5", "Earth",
         OUT_DIR / "earth_1g_half_win_pope_partial_sp2_0mm_decoupled_scale2_5.csv", hw20_earth_path),
        ("hyper_18g_sp2_0mm_decoupled_scale1", "Hyper", OUT_DIR / "hyper_18g_half_win_pope_partial_sp2_0mm_decoupled.csv",
         hw20_hyper_path),
        ("hyper_18g_sp2_0mm_decoupled_scale2_5", "Hyper",
         OUT_DIR / "hyper_18g_half_win_pope_partial_sp2_0mm_decoupled_scale2_5.csv", hw20_hyper_path),
    ]
    dec_loaded = [(k, lbl, load_sim_csv(p), load_sim_csv(bp) if bp.exists() else None)
                  for k, lbl, p, bp in dec_specs if p.exists()]
    if dec_loaded:
        dec_summary = {}
        for key, lbl, sim, base in dec_loaded:
            s = summarize_hyper(sim)
            t_win = float(min(sim["t"][-1], base["t"][-1])) if base is not None else float(sim["t"][-1])
            m = sim["t"] <= t_win + 1e-9
            r_win, _ = fit_vol_rate(sim["t"][m], sim["v"][m])
            s["t_matched_s"] = t_win
            s["dvdt_matched_cm3_s"] = r_win * 1e6
            if base is not None:
                mb = base["t"] <= t_win + 1e-9
                rb, _ = fit_vol_rate(base["t"][mb], base["v"][mb])
                s["baseline_coupled_dvdt_matched_cm3_s"] = rb * 1e6
                s["baseline_coupled_d_at_t_matched_cm"] = float(np.interp(t_win, base["t"], base["d"]) * 100.0)
                s["baseline_coupled_v_at_t_matched_cm3"] = float(np.interp(t_win, base["t"], base["v"]) * 1e6)
                s["dvdt_change_vs_coupled_pct"] = 100.0 * (r_win - rb) / max(abs(rb), 1e-12)
            s["d_at_t_matched_cm"] = float(np.interp(t_win, sim["t"], sim["d"]) * 100.0)
            s["v_at_t_matched_cm3"] = float(np.interp(t_win, sim["t"], sim["v"]) * 1e6)
            dvdt_exp = zsum["gravities"][lbl]["dvdt_mean_m3_s"] * 1e6
            s["dvdt_exp_cm3_s"] = dvdt_exp
            s["dvdt_rel_err"] = abs(s["dvdt_matched_cm3_s"] - dvdt_exp) / dvdt_exp
            if lbl == "Earth":
                s["gate3_pass"] = bool(s["dvdt_rel_err"] <= 0.50)
            else:
                env = zsum["gravities"]["Hyper"]["depth_envelope"]["0.25"]
                s["zenodo_d025_min_cm"] = env["d_min_m"] * 100.0
                s["zenodo_d025_mean_cm"] = env["d_mean_m"] * 100.0
                s["zenodo_d025_max_cm"] = env["d_max_m"] * 100.0
                if sim["t"][-1] >= 0.25 - 1e-9:
                    d025 = float(np.interp(0.25, sim["t"], sim["d"]) * 100.0)
                    s["d_at_0p25_cm"] = d025
                    s["hyper_depth_0p25_in_envelope"] = bool(
                        env["d_min_m"] * 100.0 <= d025 <= env["d_max_m"] * 100.0)
                env5 = zsum["gravities"]["Hyper"]["depth_envelope"]["0.5"]
                s["zenodo_d05_min_cm"] = env5["d_min_m"] * 100.0
                s["zenodo_d05_max_cm"] = env5["d_max_m"] * 100.0
                if sim["t"][-1] >= 0.5 - 1e-9:
                    d05 = float(np.interp(0.5, sim["t"], sim["d"]) * 100.0)
                    s["d_at_0p5_cm"] = d05
                    s["hyper_depth_0p5_in_envelope"] = bool(
                        env5["d_min_m"] * 100.0 <= d05 <= env5["d_max_m"] * 100.0)
                if base is not None and base["t"][-1] >= 0.25 - 1e-9:
                    s["baseline_coupled_d_at_0p25_cm"] = float(np.interp(0.25, base["t"], base["d"]) * 100.0)
                s["stall_broken_d_gt_1p25_sp"] = bool(np.max(sim["d"]) > 1.25 * 0.002)
            dec_summary[key] = s
        m_errs_dec = [float(np.max(sim["mass_err"])) for _, _, sim, _ in dec_loaded]
        dec_summary["gate6_pass"] = bool(max(m_errs_dec) <= 1e-12)
        dec_summary["max_rel_mass_err"] = max(m_errs_dec)
        results["half_window_sp2_0mm_decoupled_fdetach_sink"] = mark_withdrawn(dec_summary)
        (HERE / "results_summary.json").write_text(json.dumps(results, indent=2) + "\n")

        fig, axes = plt.subplots(1, 2, figsize=(13.6, 5.2), dpi=150)
        styles = {
            "earth_1g_sp2_0mm_decoupled_scale1": ("#2a9d8f", "-"),
            "earth_1g_sp2_0mm_decoupled_scale2_5": ("#264653", "-."),
            "hyper_18g_sp2_0mm_decoupled_scale1": ("#9b5de5", "-"),
            "hyper_18g_sp2_0mm_decoupled_scale2_5": ("#5a189a", "-."),
        }
        for ax, lbl, title in ((axes[0], "Earth", "(a) 1-g sp = 2.0 mm"),
                               (axes[1], "Hyper", "(b) Hyper-g sp = 2.0 mm")):
            ax.fill_between(t_common, bands[lbl]["d_min"] * 100, bands[lbl]["d_max"] * 100,
                            color="#457b9d", alpha=0.22, label=f"Zenodo {lbl} scatter")
            ax.plot(t_common, bands[lbl]["d_mean"] * 100, "--", color="#1d3557", lw=1.6,
                    label=f"Zenodo {lbl} mean")
            base_path = hw20_earth_path if lbl == "Earth" else hw20_hyper_path
            if base_path.exists():
                b = load_sim_csv(base_path)
                ax.plot(b["t"], b["d"] * 100, ":", color="#e63946", lw=2.0, label="coupled -F_detach (baseline)")
            if lbl == "Hyper" and hw20_hyper_scale5_path.exists():
                b5 = load_sim_csv(hw20_hyper_scale5_path)
                ax.plot(b5["t"], b5["d"] * 100, ":", color="#f4a261", lw=1.6, label="coupled, rate_scale=5")
            for key, l2, sim, _ in dec_loaded:
                if l2 != lbl:
                    continue
                c, ls = styles[key]
                s = dec_summary[key]
                ax.plot(sim["t"], sim["d"] * 100, ls, color=c, lw=2.2,
                        label=f"decoupled {key.split('decoupled_')[1]} (dV/dt={s['dvdt_matched_cm3_s']:.2f} cm³/s)")
            ax.axhline(0.2, color="grey", lw=0.8, alpha=0.6)
            ax.set_xlim(0.0, 0.62)
            ax.set_xlabel("Time t [s]")
            ax.set_ylabel("Crater depth d [cm]")
            ax.set_title(title)
            ax.grid(True, alpha=0.3)
            ax.legend(fontsize=7.2, loc="upper left")
        fig.suptitle("Metzger Scour: Decoupled Pinned -F_detach Sink (half-window, sp = 2.0 mm; grey line = 1 sp)",
                     fontweight="bold")
        fig.tight_layout()
        stamp_withdrawn(fig, "all partial-erosion runs shown (see README)")
        fig.savefig(PLOTS_DIR / "crater_sp2_0mm_decoupled_fdetach_sink.png")
        plt.close(fig)

    # ── Side-by-side MP4 video ──
    vid_dir = OUT_DIR / "video_earth_1g"
    if vid_dir.exists():
        generate_video(earth, bands["Earth"], vid_dir, PLOTS_DIR / "metzger_scour_comparison.mp4")

    # ── Print concise PASS/FAIL report ──
    print("\n=== bench_metzger_scour VALIDATION SUMMARY ===")
    for k, v in results["gates"].items():
        print(f"  {k:32s}: {verdict(v)}  {v}")
    print(f"  half_window_diagnostic          : {results['half_window_diagnostic']}")
    if "subgrid_shields_comparison" in results:
        print("  subgrid_shields_comparison      :")
        for k, v in results["subgrid_shields_comparison"].items():
            print(f"    {k:28s}: {v}")
    if "pope_and_partial_erosion_comparison" in results:
        print("  pope_and_partial_erosion_comparison:")
        for k, v in results["pope_and_partial_erosion_comparison"].items():
            print(f"    {k:32s}: {v}")
    if "half_window_and_gravity_pope_partial" in results:
        print("  half_window_and_gravity_pope_partial:")
        for k, v in results["half_window_and_gravity_pope_partial"].items():
            print(f"    {k:36s}: {v}")
    if "half_window_sp2_5mm_dt_invariant_settle" in results:
        print("  half_window_sp2_5mm_dt_invariant_settle:")
        for k, v in results["half_window_sp2_5mm_dt_invariant_settle"].items():
            print(f"    {k:36s}: {v}")
    if "half_window_sp2_0mm_fine" in results:
        print("  half_window_sp2_0mm_fine:")
        for k, v in results["half_window_sp2_0mm_fine"].items():
            print(f"    {k:36s}: {v}")
    if "half_window_sp2_0mm_decoupled_fdetach_sink" in results:
        print("  half_window_sp2_0mm_decoupled_fdetach_sink:")
        for k, v in results["half_window_sp2_0mm_decoupled_fdetach_sink"].items():
            print(f"    {k:36s}: {v}")
    print(f"  OVERALL                         : {'PASS' if results['overall_pass'] else 'FAIL (honest)'}")


if __name__ == "__main__":
    main()
