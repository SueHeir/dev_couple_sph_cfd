#!/usr/bin/env python3
"""Render 1080p MP4 video of a granular SPH bed fluidizing under upward
compressible gas flow (volume-fraction coupling, Gidaspow drag + -V_p grad(p)).

Usage:
    python3 examples/bench_vf_umf_fluidization/render_video.py <frames_dir> <out_mp4>
"""
import csv
import os
import subprocess
import sys
from pathlib import Path

import imageio_ffmpeg
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def load_csv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def main():
    if len(sys.argv) < 3:
        print("Usage: render_video.py <frames_dir> <out_mp4>", file=sys.stderr)
        sys.exit(2)
    frames_dir = Path(sys.argv[1])
    out_mp4 = Path(sys.argv[2])
    out_mp4.parent.mkdir(parents=True, exist_ok=True)
    png_dir = frames_dir / "_pngs"
    png_dir.mkdir(parents=True, exist_ok=True)

    ts = load_csv(frames_dir / "timeseries.csv")
    times = np.array([float(r["time_s"]) * 1e3 for r in ts])  # ms
    u_ratio = np.array([float(r["u_over_umf"]) for r in ts])
    dp_ratio = np.array([float(r["dp_over_weight"]) for r in ts])
    p_ratio = np.array([float(r["p_contact_ratio"]) for r in ts])
    dz_mm = np.array([float(r["dz_com_m"]) * 1e3 for r in ts])

    for idx, row in enumerate(ts):
        cfd = load_csv(frames_dir / f"cfd_{idx:04d}.csv")
        sph = load_csv(frames_dir / f"sph_{idx:04d}.csv")

        xs = sorted(set(float(r["x"]) for r in cfd))
        zs = sorted(set(float(r["z"]) for r in cfd))
        nx, nz = len(xs), len(zs)
        eps_grid = np.zeros((nz, nx))
        w_grid = np.zeros((nz, nx))
        x_idx = {v: i for i, v in enumerate(xs)}
        z_idx = {v: k for k, v in enumerate(zs)}
        for r in cfd:
            i = x_idx[float(r["x"])]
            k = z_idx[float(r["z"])]
            eps_grid[k, i] = float(r["eps"])
            w_grid[k, i] = float(r["w"])

        px = np.array([float(r["x"]) * 1e3 for r in sph])
        pz = np.array([float(r["z"]) * 1e3 for r in sph])
        pvz = np.array([float(r["vz"]) for r in sph])

        fig = plt.figure(figsize=(16, 9), dpi=120, facecolor="#0f1117")
        gs = fig.add_gridspec(2, 2, width_ratios=[1.25, 1.0], hspace=0.32, wspace=0.25,
                              left=0.06, right=0.96, top=0.90, bottom=0.08)
        ax_bed = fig.add_subplot(gs[:, 0])
        ax_dp = fig.add_subplot(gs[0, 1])
        ax_kin = fig.add_subplot(gs[1, 1])

        for ax in (ax_bed, ax_dp, ax_kin):
            ax.set_facecolor("#161a24")
            ax.tick_params(colors="#d8dee9", labelsize=10)
            for spine in ax.spines.values():
                spine.set_color("#3b4252")

        # Left: CFD void fraction background + SPH grains colored by v_z
        extent = [0.0, max(xs) * 1e3 + 2.0, 0.0, max(zs) * 1e3 + 2.0]
        im = ax_bed.imshow(
            eps_grid,
            origin="lower",
            extent=[0.0, 60.0, 0.0, 90.0],
            aspect="equal",
            cmap="Blues_r",
            vmin=0.35,
            vmax=1.0,
            alpha=0.55,
        )
        # Gas velocity quiver (subsampled)
        Xg, Zg = np.meshgrid(np.array(xs) * 1e3, np.array(zs) * 1e3)
        ax_bed.quiver(
            Xg[::2, ::2], Zg[::2, ::2],
            np.zeros_like(w_grid[::2, ::2]), w_grid[::2, ::2],
            color="#88c0d0", alpha=0.55, scale=8.0, width=0.004,
        )
        sc = ax_bed.scatter(
            px, pz, c=pvz, cmap="turbo", vmin=-0.05, vmax=0.35,
            s=42, edgecolors="#0f1117", linewidths=0.35, zorder=5,
        )
        ax_bed.axhline(10.0, color="#4c566a", ls="--", lw=1.2, label="Distributor plate (z = 10 mm)")
        ax_bed.set_xlim(0, 60)
        ax_bed.set_ylim(0, 90)
        ax_bed.set_xlabel("x [mm]", color="#eceff4", fontsize=12)
        ax_bed.set_ylabel("z [mm]", color="#eceff4", fontsize=12)
        regime = "PACKED BED" if u_ratio[idx] < 1.0 else "FLUIDIZING BED"
        ax_bed.set_title(
            f"SPH–CFD Volume-Fraction Fluidization  |  {regime}",
            color="#eceff4", fontsize=13, fontweight="bold", pad=10,
        )
        cb = fig.colorbar(sc, ax=ax_bed, fraction=0.042, pad=0.02)
        cb.set_label("Grain vertical velocity $v_z$ [m/s]", color="#eceff4", fontsize=10)
        cb.ax.yaxis.set_tick_params(color="#d8dee9", labelcolor="#d8dee9")

        # Top-right: U / U_mf and Δp / W_bed
        ax_dp.plot(times[: idx + 1], u_ratio[: idx + 1], color="#88c0d0", lw=2.2, label=r"$U_{\mathrm{in}} / U_{\mathrm{mf}}$")
        ax_dp.plot(times[: idx + 1], dp_ratio[: idx + 1], color="#ebcb8b", lw=2.2, label=r"$\Delta p / (\Delta p_{\mathrm{weight}})$")
        ax_dp.axhline(1.0, color="#bf616a", ls="--", lw=1.2, alpha=0.85, label="Onset ($1.0$)")
        ax_dp.set_xlim(0, times[-1])
        ax_dp.set_ylim(0, max(2.5, float(np.max(u_ratio)) * 1.1))
        ax_dp.set_ylabel("Normalized flow / Δp", color="#eceff4", fontsize=11)
        ax_dp.set_title("Inlet Velocity Ramp & Bed Pressure Drop", color="#eceff4", fontsize=12)
        ax_dp.legend(loc="upper left", facecolor="#161a24", edgecolor="#3b4252", labelcolor="#eceff4", fontsize=9)
        ax_dp.grid(color="#2e3440", alpha=0.6)

        # Bottom-right: Bed COM lift and grain-contact pressure collapse
        ax_kin.plot(times[: idx + 1], dz_mm[: idx + 1], color="#a3be8c", lw=2.2, label=r"Bed COM lift $\Delta z_{\mathrm{COM}}$ [mm]")
        ax_kin2 = ax_kin.twinx()
        ax_kin2.plot(times[: idx + 1], np.clip(p_ratio[: idx + 1], 0.0, 1.5), color="#d08770", lw=2.0, ls="-.", label=r"Contact pressure $p_c / p_{c,0}$")
        ax_kin2.tick_params(colors="#d08770", labelsize=10)
        ax_kin2.set_ylabel(r"$p_c / p_{c,0}$", color="#d08770", fontsize=11)
        ax_kin2.set_ylim(-0.05, 1.25)
        ax_kin.set_xlim(0, times[-1])
        ax_kin.set_ylim(-0.5, max(12.0, float(np.max(dz_mm)) * 1.15))
        ax_kin.set_xlabel("Time [ms]", color="#eceff4", fontsize=11)
        ax_kin.set_ylabel(r"$\Delta z_{\mathrm{COM}}$ [mm]", color="#a3be8c", fontsize=11)
        ax_kin.set_title("Bed Expansion & Grain-Contact Offloading", color="#eceff4", fontsize=12)
        ax_kin.grid(color="#2e3440", alpha=0.6)
        lines1, labels1 = ax_kin.get_legend_handles_labels()
        lines2, labels2 = ax_kin2.get_legend_handles_labels()
        ax_kin.legend(lines1 + lines2, labels1 + labels2, loc="upper left",
                      facecolor="#161a24", edgecolor="#3b4252", labelcolor="#eceff4", fontsize=9)

        fig.suptitle(
            f"dev_couple_sph_cfd — Volume-Fraction Coupled Granular SPH Bed Fluidization  "
            f"(t = {times[idx]:5.1f} ms,  U/U_mf = {u_ratio[idx]:.2f})",
            color="#eceff4", fontsize=15, fontweight="bold", y=0.965,
        )
        fig.savefig(png_dir / f"frame_{idx:04d}.png", facecolor=fig.get_facecolor())
        plt.close(fig)

    ffmpeg_exe = imageio_ffmpeg.get_ffmpeg_exe()
    cmd = [
        ffmpeg_exe, "-y", "-framerate", "20",
        "-i", str(png_dir / "frame_%04d.png"),
        "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "20",
        "-vf", "scale=1920:1080:force_original_aspect_ratio=decrease,pad=1920:1080:(ow-iw)/2:(oh-ih)/2",
        str(out_mp4),
    ]
    subprocess.run(cmd, check=True)
    print(f"Rendered {out_mp4} ({len(ts)} frames)")


if __name__ == "__main__":
    main()
