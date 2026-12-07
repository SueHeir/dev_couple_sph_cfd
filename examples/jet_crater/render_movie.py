#!/usr/bin/env python3
"""Render a 1080p (1920x1080) MP4 of the exploratory SPH-CFD jet cratering the bed.

Usage:
    uv run --with matplotlib --with numpy --with imageio --with imageio-ffmpeg \
        python3 examples/jet_crater/render_movie.py <frames_dir> [output.mp4]
"""
from __future__ import annotations

import csv
import glob
import math
import pathlib
import re
import subprocess
import sys

import imageio_ffmpeg
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.gridspec import GridSpec

HERE = pathlib.Path(__file__).resolve().parent
DEFAULT_OUT = HERE / "plots" / "jet_crater.mp4"


def read_header_time(path: pathlib.Path) -> tuple[int, float]:
    with path.open("r", encoding="utf-8") as fh:
        line = fh.readline().strip()
    m_step = re.search(r"step=(\d+)", line)
    m_time = re.search(r"time=([0-9.eE+-]+)", line)
    return (int(m_step.group(1)) if m_step else 0, float(m_time.group(1)) if m_time else 0.0)


def load_particles(path: pathlib.Path) -> tuple[int, float, np.ndarray]:
    step, t = read_header_time(path)
    data = np.loadtxt(path, delimiter=",", skiprows=2)
    if data.ndim == 1:
        data = data[None, :]
    return step, t, data


def load_gas(path: pathlib.Path) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    data = np.loadtxt(path, delimiter=",", skiprows=2)
    xs = np.unique(data[:, 0])
    zs = np.unique(data[:, 1])
    nx, nz = len(xs), len(zs)
    u = data[:, 2].reshape(nz, nx)
    w = data[:, 3].reshape(nz, nx)
    return xs, zs, u, w


def surface_profile(p_data: np.ndarray, x_edges: np.ndarray) -> np.ndarray:
    free = p_data[p_data[:, 5] < 0.5]
    nb = len(x_edges) - 1
    z_top = np.full(nb, np.nan)
    idx = np.clip(np.digitize(free[:, 0], x_edges) - 1, 0, nb - 1)
    for b in range(nb):
        m = idx == b
        if np.any(m):
            z_top[b] = np.max(free[m, 2])
    return z_top


def main() -> None:
    if len(sys.argv) < 2:
        raise SystemExit(f"usage: {sys.argv[0]} <frames_dir> [output.mp4]")
    frames_dir = pathlib.Path(sys.argv[1])
    out_mp4 = pathlib.Path(sys.argv[2]) if len(sys.argv) >= 3 else DEFAULT_OUT
    out_mp4.parent.mkdir(parents=True, exist_ok=True)

    p_files = sorted(frames_dir.glob("particles_*.csv"))
    g_files = sorted(frames_dir.glob("gas_*.csv"))
    if not p_files or len(p_files) != len(g_files):
        raise SystemExit(f"expected matching particles/gas CSVs in {frames_dir}")

    # Baseline settled bed profile from frame 0.
    x_edges = np.linspace(0.0, 0.24, 31)
    x_centers = 0.5 * (x_edges[:-1] + x_edges[1:])
    _, _, p0 = load_particles(p_files[0])
    z0_prof = surface_profile(p0, x_edges)
    center_mask = np.abs(x_centers - 0.12) <= 0.03

    # Pre-scan times and crater depths for the live time-series panel.
    times_ms: list[float] = []
    depths_mm: list[float] = []
    profiles: list[np.ndarray] = []
    for pf in p_files:
        _, t, pdata = load_particles(pf)
        zp = surface_profile(pdata, x_edges)
        dz_center = z0_prof[center_mask] - zp[center_mask]
        depth = float(np.nanmax(dz_center)) * 1e3 if np.any(np.isfinite(dz_center)) else 0.0
        times_ms.append(t * 1e3)
        depths_mm.append(max(0.0, depth))
        profiles.append(zp)

    max_depth_plot = max(5.0, max(depths_mm) * 1.18)
    t_end_ms = max(times_ms[-1], 1.0)

    # Custom sand-to-ejecta colormap for free SPH granular parcels.
    sand_cmap = LinearSegmentedColormap.from_list(
        "regolith_speed",
        ["#c8a97e", "#d99b52", "#f59e0b", "#ef4444", "#fef08a"],
    )

    ffmpeg_exe = imageio_ffmpeg.get_ffmpeg_exe()
    fps = 30
    cmd = [
        ffmpeg_exe,
        "-y",
        "-f",
        "rawvideo",
        "-vcodec",
        "rawvideo",
        "-s",
        "1920x1080",
        "-pix_fmt",
        "rgb24",
        "-r",
        str(fps),
        "-i",
        "-",
        "-an",
        "-vcodec",
        "libx264",
        "-pix_fmt",
        "yuv420p",
        "-crf",
        "18",
        "-preset",
        "medium",
        "-movflags",
        "+faststart",
        str(out_mp4),
    ]
    proc = subprocess.Popen(cmd, stdin=subprocess.PIPE, stderr=subprocess.PIPE)
    assert proc.stdin is not None

    # Exact 1920x1080 figure (19.2 x 10.8 in @ 100 dpi).
    fig = plt.figure(figsize=(19.2, 10.8), dpi=100, facecolor="#0b1020")
    gs = GridSpec(2, 2, figure=fig, height_ratios=[2.7, 1.0], hspace=0.28, wspace=0.18,
                  left=0.055, right=0.92, top=0.88, bottom=0.075)
    ax_main = fig.add_subplot(gs[0, :])
    ax_prof = fig.add_subplot(gs[1, 0])
    ax_depth = fig.add_subplot(gs[1, 1])

    # Load first gas frame to initialize geometry.
    xs, zs, u0, w0 = load_gas(g_files[0])
    X, Z = np.meshgrid(xs * 100.0, zs * 100.0)
    spd0 = np.hypot(u0, w0)

    # Static styling
    fig.suptitle(
        "dev_couple_sph_cfd :: jet_crater — Exploratory Coupled SPH–CFD Impinging Jet Crater",
        color="#f8fafc",
        fontsize=20,
        fontweight="bold",
        y=0.965,
    )
    fig.text(
        0.5,
        0.922,
        "Localized planar nozzle (MUSCL-HLLC CFD) ↔ μ(I) granular SPH via GRASS exchange ports  |  EXPLORATORY (not external PSI validation)",
        color="#94a3b8",
        fontsize=12.5,
        ha="center",
    )

    im = ax_main.pcolormesh(
        X,
        Z,
        spd0,
        shading="gouraud",
        cmap="inferno",
        vmin=0.0,
        vmax=90.0,
        zorder=1,
    )
    cbar_ax = fig.add_axes([0.932, 0.355, 0.015, 0.525])
    cbar = fig.colorbar(im, cax=cbar_ax)
    cbar.set_label("Gas speed |u| [m/s]", color="#e2e8f0", fontsize=12)
    cbar.ax.yaxis.set_tick_params(color="#cbd5e1", labelcolor="#cbd5e1", labelsize=10.5)

    # Quiver subsampling
    qx, qz = X[::2, ::3], Z[::2, ::3]
    quiv = ax_main.quiver(
        qx,
        qz,
        u0[::2, ::3],
        w0[::2, ::3],
        color="#e2e8f0",
        alpha=0.55,
        scale=900.0,
        width=0.0018,
        zorder=2,
    )

    # Initial bed top reference line
    ax_main.plot(
        x_centers * 100.0,
        z0_prof * 100.0,
        "--",
        color="#38bdf8",
        lw=1.5,
        alpha=0.85,
        label="initial settled surface",
        zorder=4,
    )
    # Nozzle exit marker at z = 7.2 cm, x in [10, 14] cm
    ax_main.plot([10.0, 14.0], [7.18, 7.18], color="#38bdf8", lw=5.0, solid_capstyle="butt", zorder=6)
    ax_main.text(12.0, 7.35, "Planar Nozzle (ZHi)", color="#7dd3fc", fontsize=11, ha="center", fontweight="bold")

    # Separate boundary and free particles
    b0 = p0[p0[:, 5] > 0.5]
    f0 = p0[p0[:, 5] < 0.5]
    ax_main.scatter(
        b0[:, 0] * 100.0,
        b0[:, 2] * 100.0,
        s=28,
        c="#334155",
        marker="s",
        edgecolors="none",
        zorder=3,
        label="frozen floor",
    )
    scat_free = ax_main.scatter(
        f0[:, 0] * 100.0,
        f0[:, 2] * 100.0,
        s=34,
        c=np.hypot(f0[:, 3], f0[:, 4]),
        cmap=sand_cmap,
        vmin=0.0,
        vmax=0.8,
        edgecolors="#1e293b",
        linewidths=0.3,
        zorder=5,
        label="SPH granular bed",
    )

    ax_main.set_xlim(0.0, 24.0)
    ax_main.set_ylim(-1.2, 7.6)
    ax_main.set_aspect("equal", adjustable="box")
    ax_main.set_facecolor("#0f172a")
    ax_main.set_xlabel("x [cm]", color="#e2e8f0", fontsize=12)
    ax_main.set_ylabel("z [cm]", color="#e2e8f0", fontsize=12)
    ax_main.tick_params(colors="#cbd5e1", labelsize=10.5)
    for sp in ax_main.spines.values():
        sp.set_color("#334155")
    ax_main.legend(loc="upper right", facecolor="#0f172a", edgecolor="#334155", labelcolor="#e2e8f0", fontsize=10.5)

    hud = ax_main.text(
        0.015,
        0.95,
        "",
        transform=ax_main.transAxes,
        color="#f8fafc",
        fontsize=12.5,
        va="top",
        family="monospace",
        bbox=dict(boxstyle="round,pad=0.4", facecolor="#0f172a", edgecolor="#38bdf8", alpha=0.88),
        zorder=7,
    )

    # Bottom-left: crater surface elevation change Δz(x)
    ax_prof.set_facecolor("#0f172a")
    ax_prof.axhline(0.0, color="#38bdf8", ls="--", lw=1.2, alpha=0.8)
    (line_prof,) = ax_prof.plot(x_centers * 100.0, np.zeros_like(x_centers), color="#f59e0b", lw=2.2)
    ax_prof.set_xlim(0.0, 24.0)
    ax_prof.set_ylim(-max_depth_plot, max(4.0, max_depth_plot * 0.6))
    ax_prof.set_xlabel("x [cm]", color="#e2e8f0", fontsize=11)
    ax_prof.set_ylabel("Δz surface [mm]", color="#e2e8f0", fontsize=11)
    ax_prof.set_title("Instantaneous crater profile (z_surf − z_0)", color="#e2e8f0", fontsize=12)
    ax_prof.tick_params(colors="#cbd5e1", labelsize=10)
    ax_prof.grid(color="#1e293b", lw=0.7)
    for sp in ax_prof.spines.values():
        sp.set_color("#334155")

    # Bottom-right: crater depth vs time
    ax_depth.set_facecolor("#0f172a")
    ax_depth.plot(times_ms, depths_mm, color="#334155", lw=1.5, ls=":")
    (line_depth,) = ax_depth.plot([], [], color="#ef4444", lw=2.4)
    (dot_depth,) = ax_depth.plot([], [], "o", color="#fef08a", ms=7)
    ax_depth.set_xlim(0.0, t_end_ms * 1.03)
    ax_depth.set_ylim(0.0, max_depth_plot)
    ax_depth.set_xlabel("time [ms]", color="#e2e8f0", fontsize=11)
    ax_depth.set_ylabel("max crater depth [mm]", color="#e2e8f0", fontsize=11)
    ax_depth.set_title("Centerline crater excavation depth vs time", color="#e2e8f0", fontsize=12)
    ax_depth.tick_params(colors="#cbd5e1", labelsize=10)
    ax_depth.grid(color="#1e293b", lw=0.7)
    for sp in ax_depth.spines.values():
        sp.set_color("#334155")

    # Hold the final frame for 1.5s (45 frames) so viewers can inspect the crater.
    frame_indices = list(range(len(p_files))) + [len(p_files) - 1] * 45

    for idx_i, fi in enumerate(frame_indices):
        step, t, pdata = load_particles(p_files[fi])
        _, _, u, w = load_gas(g_files[fi])
        spd = np.hypot(u, w)
        im.set_array(spd.ravel())
        quiv.set_UVC(u[::2, ::3], w[::2, ::3])

        free = pdata[pdata[:, 5] < 0.5]
        v_mag = np.hypot(free[:, 3], free[:, 4])
        scat_free.set_offsets(np.column_stack([free[:, 0] * 100.0, free[:, 2] * 100.0]))
        scat_free.set_array(v_mag)

        n_erode = int(np.sum(free[:, 6] > 0.5))
        hud.set_text(
            f"t = {t*1e3:5.1f} ms  (step {step:4d})\n"
            f"crater depth = {depths_mm[fi]:4.1f} mm\n"
            f"entrained    = {n_erode:3d} parcels"
        )

        dz_mm = (profiles[fi] - z0_prof) * 1e3
        line_prof.set_ydata(dz_mm)
        line_depth.set_data(times_ms[: fi + 1], depths_mm[: fi + 1])
        dot_depth.set_data([times_ms[fi]], [depths_mm[fi]])

        fig.canvas.draw()
        buf = np.asarray(fig.canvas.buffer_rgba())[:, :, :3]
        assert buf.shape == (1080, 1920, 3), f"unexpected frame shape {buf.shape}"
        proc.stdin.write(buf.tobytes())

    proc.stdin.close()
    err = proc.stderr.read().decode("utf-8", errors="replace") if proc.stderr else ""
    rc = proc.wait()
    if rc != 0:
        raise RuntimeError(f"ffmpeg failed (rc={rc}):\n{err}")
    plt.close(fig)
    size_mb = out_mp4.stat().st_size / (1024 * 1024)
    print(f"Wrote 1080p MP4: {out_mp4} ({len(frame_indices)} frames @ {fps} fps, {size_mb:.2f} MB)")


if __name__ == "__main__":
    main()
