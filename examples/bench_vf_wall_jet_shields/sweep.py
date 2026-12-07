#!/usr/bin/env python3
"""Gate 6 sweep & plot generator: bench_vf_wall_jet_shields."""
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
            ["cargo", "run", "--release", "--example", "bench_vf_wall_jet_shields"],
            cwd=ROOT,
            text=True,
        )
        lines = [
            l for l in out.splitlines()
            if l.startswith(("SHIELDS,", "SCALING,", "ONSET,", "NEG_CTRL,", "VERDICT,"))
        ]
        CSV_PATH.write_text("\n".join(lines) + "\n")
    return CSV_PATH.read_text().splitlines()


def main():
    lines = ensure_results()
    PLOTS.mkdir(parents=True, exist_ok=True)
    shields, scaling, onset, negs = [], None, [], []
    verdict = None
    for l in lines:
        p = l.split(",")
        if p[0] == "SHIELDS":
            shields.append((p[1], float(p[2]), float(p[3]), float(p[4]), float(p[5]), float(p[6]), float(p[7]), float(p[8]), float(p[10]), p[11]))
        elif p[0] == "SCALING":
            scaling = (float(p[2]), p[4])
        elif p[0] == "ONSET":
            onset.append((p[1], float(p[2]), float(p[3]), float(p[4]), p[5]))
        elif p[0] == "NEG_CTRL":
            negs.append(p)
        elif p[0] == "VERDICT":
            verdict = p[1]

    # Always generate the diagnostic plot first so both PASS and honest FAIL
    # findings are visually documented (never relax pass bands).
    gs = np.array([s[1] for s in shields])
    d_stars = np.array([s[2] for s in shields])
    tau_meas = np.array([s[4] for s in shields])
    tau_sw = np.array([s[5] for s in shields])
    theta_meas = np.array([s[6] for s in shields])
    theta_sw = np.array([s[7] for s in shields])

    fig, axes = plt.subplots(1, 2, figsize=(13, 4.5), dpi=150)

    # Panel 1: Critical bed shear stress vs gravity (Shields linear scaling)
    axes[0].loglog(gs, tau_meas, "o-", color="#2a9d8f", ms=8, lw=2,
                   label=f"SPH–CFD wall jet (slope $p = {scaling[0]:.3f}$)")
    axes[0].loglog(gs, tau_sw, "s--", color="#264653", ms=7, lw=1.8,
                   label="Soulsby & Whitehouse (1997) Shields")
    for s in shields:
        axes[0].annotate(s[0], (s[1], s[4]), textcoords="offset points", xytext=(6, 4), fontsize=9)
    axes[0].set_xlabel(r"Gravity $g$ [m/s$^2$]")
    axes[0].set_ylabel(r"Critical bed shear stress $\tau_{b,\mathrm{cr}}$ [Pa]")
    axes[0].set_title(r"Incipient Motion Shear Stress vs. Gravity ($\tau_{b,\mathrm{cr}} \propto g^1$)")
    axes[0].grid(True, which="both", alpha=0.3)
    axes[0].legend(fontsize=8.5)

    # Panel 2: Shields curve theta_cr(D_*)
    ds_curve = np.logspace(0.5, 3.0, 200)
    th_curve = 0.30 / (1.0 + 1.2 * ds_curve) + 0.055 * (1.0 - np.exp(-0.020 * ds_curve))
    axes[1].loglog(ds_curve, th_curve, "k-", lw=2, label="Soulsby & Whitehouse (1997) Shields curve")
    axes[1].fill_between(ds_curve, 0.5 * th_curve, 3.5 * th_curve, color="#2a9d8f", alpha=0.15,
                         label=r"Pre-registered band $[0.5, 3.5]\,\theta_{\mathrm{cr,SW}}$")
    axes[1].axhline(0.38 * 0.60, color="#e76f51", ls=":", lw=1.6,
                    label=r"$\mu(I)$ continuum sheet yield $\mu_s(1-\varepsilon) = 0.228$")
    axes[1].loglog(d_stars, theta_meas, "o", color="#2a9d8f", ms=8, label="Emergent SPH–CFD wall jet")
    for s in shields:
        axes[1].annotate(s[0], (s[2], s[6]), textcoords="offset points", xytext=(6, 4), fontsize=9)
    axes[1].set_xlabel(r"Dimensionless grain size $D_*$")
    axes[1].set_ylabel(r"Critical Shields parameter $\theta_{\mathrm{cr}}$")
    axes[1].set_title("Emergent Incipient Motion on the Shields Diagram")
    axes[1].grid(True, which="both", alpha=0.3)
    axes[1].legend(fontsize=7.8, loc="lower left")

    fig.suptitle("Gate 6: Surface-Grain Incipient Motion Under Compressible Wall Jet vs. Shields (1936)", fontweight="bold")
    fig.tight_layout()
    out_png = PLOTS / "wall_jet_shields.png"
    fig.savefig(out_png)
    plt.close(fig)
    print(f"Gate 6 verdict={verdict} -> {out_png}")
    if verdict != "PASS":
        sys.exit(1)


if __name__ == "__main__":
    main()
