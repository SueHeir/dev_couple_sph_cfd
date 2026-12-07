#!/usr/bin/env python3
"""Gate 3 sweep & plot generator: bench_vf_ergun_pressure_drop."""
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
            ["cargo", "run", "--release", "--example", "bench_vf_ergun_pressure_drop"],
            cwd=ROOT,
            text=True,
        )
        lines = [
            l for l in out.splitlines()
            if l.startswith(("BED,", "ERGUN_SWEEP,", "CLOSURE_CMP,", "GRID_CONV,", "NEG_CTRL,", "SUMMARY,", "VERDICT,"))
        ]
        CSV_PATH.write_text("\n".join(lines) + "\n")
    return CSV_PATH.read_text().splitlines()


def main():
    lines = ensure_results()
    PLOTS.mkdir(parents=True, exist_ok=True)
    sweep, grid, neg = [], [], None
    verdict = None
    for l in lines:
        p = l.split(",")
        if p[0] == "ERGUN_SWEEP":
            sweep.append((float(p[2]), float(p[4]), float(p[5]), float(p[6]), p[8]))
        elif p[0] == "GRID_CONV":
            grid.append((int(p[1]), float(p[4])))
        elif p[0] == "NEG_CTRL":
            neg = (p[1], float(p[4]), p[5])
        elif p[0] == "VERDICT":
            verdict = p[1]

    assert verdict == "PASS", f"Expected PASS, got {verdict}"
    assert all(e <= 0.05 and s == "PASS" for *_, e, s in sweep)
    assert neg is not None and neg[1] >= 0.25 and neg[2] == "PASS"

    re_p = np.array([r[0] for r in sweep])
    dp_sim = np.array([r[1] for r in sweep])
    dp_erg = np.array([r[2] for r in sweep])
    rel_err = np.array([r[3] * 100.0 for r in sweep])

    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.5), dpi=150)
    axes[0].loglog(re_p, dp_erg, "k-", lw=2.0, label="Compressible Ergun (1952) analytic")
    axes[0].loglog(re_p, dp_sim, "o", color="#2a9d8f", ms=7, label="Volume-fraction SPH–CFD")
    axes[0].set_xlabel(r"Particle Reynolds number $\mathrm{Re}_p = \rho U_{\mathrm{sup}} d / \mu$")
    axes[0].set_ylabel(r"Packed-bed pressure drop $\Delta p$ [Pa]")
    axes[0].set_title(r"Packed-Bed $\Delta p$ Across 3 Decades of $\mathrm{Re}_p$")
    axes[0].grid(True, which="both", alpha=0.3)
    axes[0].legend()

    axes[1].semilogx(re_p, rel_err, "o-", color="#264653", lw=2, label="Ergun sweep error [%]")
    axes[1].axhline(5.0, color="crimson", ls="--", lw=1.2, label="Pass band (5.0%)")
    axes[1].scatter([52.7], [neg[1] * 100.0], color="#e76f51", marker="X", s=100,
                    label=f"Neg. control ({neg[1]*100:.1f}%)")
    axes[1].set_xlabel(r"Particle Reynolds number $\mathrm{Re}_p$")
    axes[1].set_ylabel(r"Relative error $|\Delta p_{\mathrm{sim}} - \Delta p_{\mathrm{Ergun}}| / \Delta p_{\mathrm{Ergun}}$ [%]")
    axes[1].set_title(f"Relative Error (Max = {rel_err.max():.2f}%) & Negative Control")
    axes[1].set_yscale("log")
    axes[1].set_ylim(1e-3, 300)
    axes[1].grid(True, which="both", alpha=0.3)
    axes[1].legend(fontsize=8.5)

    fig.suptitle("Gate 3: Packed Granular SPH Bed Pressure Drop vs. Ergun (1952)", fontweight="bold")
    fig.tight_layout()
    out_png = PLOTS / "ergun_re_sweep.png"
    fig.savefig(out_png)
    plt.close(fig)
    print(f"Gate 3 PASS -> {out_png}")


if __name__ == "__main__":
    main()
