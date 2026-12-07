#!/usr/bin/env python3
"""Gate 1 sweep & plot generator: bench_vf_volume_conservation.

Parses results.csv (produced by `cargo run --release --example bench_vf_volume_conservation`),
verifies all pass bands, and generates plots/volume_conservation.png.
"""
import csv
import subprocess
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
PLOTS = HERE / "plots"
CSV_PATH = HERE / "results.csv"


def ensure_results():
    if not CSV_PATH.exists() or "--run" in sys.argv:
        out = subprocess.check_output(
            ["cargo", "run", "--release", "--example", "bench_vf_volume_conservation"],
            cwd=ROOT,
            text=True,
        )
        lines = [
            l for l in out.splitlines()
            if l.startswith(("MOVING,", "DECOMP,", "ADJOINT,", "VERDICT,"))
        ]
        CSV_PATH.write_text("\n".join(lines) + "\n")
    return CSV_PATH.read_text().splitlines()


def main():
    lines = ensure_results()
    PLOTS.mkdir(parents=True, exist_ok=True)

    moving, decomp, adjoint = [], [], []
    verdict = None
    for l in lines:
        parts = l.split(",")
        if parts[0] == "MOVING":
            moving.append((int(parts[1]), parts[2], float(parts[3]), int(parts[6]), parts[8]))
        elif parts[0] == "DECOMP":
            decomp.append((parts[1], int(parts[2]), float(parts[3]), float(parts[4]), parts[5]))
        elif parts[0] == "ADJOINT":
            adjoint.append((parts[1], float(parts[2]), parts[3]))
        elif parts[0] == "VERDICT":
            verdict = parts[1]

    assert verdict == "PASS", f"Expected PASS, got {verdict}"
    assert all(e <= 1e-13 and cl == 0 and s == "PASS" for _, _, e, cl, s in moving)
    assert all(e <= 1e-13 and d <= 1e-14 and s == "PASS" for _, _, e, d, s in decomp)
    assert all(e <= 1e-13 and s == "PASS" for _, e, s in adjoint)

    fig, axes = plt.subplots(1, 3, figsize=(14, 4.2), dpi=150)

    # Panel 1: Moving SPH particles volume error
    kernels = ["NearestCell", "Trilinear", "QuadraticBSpline"]
    nzs = sorted(set(r[0] for r in moving))
    for k in kernels:
        ys = [r[2] for r in moving if r[1] == k]
        axes[0].semilogy(nzs, ys, "o-", label=k, lw=2)
    axes[0].axhline(1e-13, color="crimson", ls="--", lw=1.2, label="Pass band (1e-13)")
    axes[0].set_xlabel(r"$N_z$ (coupled SPH + CFD mesh)")
    axes[0].set_ylabel("Max relative solid-volume error")
    axes[0].set_title("Moving Granular SPH Bed (20 steps)")
    axes[0].set_ylim(1e-16, 1e-11)
    axes[0].grid(True, which="both", alpha=0.3)
    axes[0].legend(fontsize=8)

    # Panel 2: Multi-rank decomposition invariance
    labels = [r[0] for r in decomp]
    vol_errs = [r[2] for r in decomp]
    phi_diffs = [max(r[3], 1e-16) for r in decomp]
    x = np.arange(len(labels))
    w = 0.35
    axes[1].bar(x - w / 2, vol_errs, w, label="Global vol err")
    axes[1].bar(x + w / 2, phi_diffs, w, label=r"Max $|\Delta\phi|$ vs serial")
    axes[1].set_yscale("log")
    axes[1].axhline(1e-13, color="crimson", ls="--", lw=1.2, label="Pass band (1e-13)")
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(labels, rotation=20)
    axes[1].set_ylabel("Error")
    axes[1].set_title("MPI Rank-Decomposition Invariance")
    axes[1].set_ylim(1e-16, 1e-11)
    axes[1].grid(True, which="both", alpha=0.3)
    axes[1].legend(fontsize=8)

    # Panel 3: Discrete adjointness
    ak = [r[0] for r in adjoint]
    ae = [r[1] for r in adjoint]
    axes[2].bar(ak, ae, color="#2a9d8f")
    axes[2].set_yscale("log")
    axes[2].axhline(1e-13, color="crimson", ls="--", lw=1.2, label="Pass band (1e-13)")
    axes[2].set_ylabel(r"$|\langle Ip, V\rangle - \langle p, DV\rangle| / |\langle p, DV\rangle|$")
    axes[2].set_title("Discrete Adjoint Interpolation")
    axes[2].set_ylim(1e-16, 1e-11)
    axes[2].tick_params(axis="x", rotation=15)
    axes[2].grid(True, which="both", alpha=0.3)
    axes[2].legend(fontsize=8)

    fig.suptitle("Gate 1: Conservative SPH Volume Deposition, MPI Invariance & Adjointness", fontweight="bold")
    fig.tight_layout()
    out_png = PLOTS / "volume_conservation.png"
    fig.savefig(out_png)
    plt.close(fig)
    print(f"Gate 1 PASS -> {out_png}")


if __name__ == "__main__":
    main()
