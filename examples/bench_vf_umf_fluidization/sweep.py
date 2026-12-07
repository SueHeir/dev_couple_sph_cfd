#!/usr/bin/env python3
"""Gate 4 sweep & plot generator: bench_vf_umf_fluidization."""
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
            ["cargo", "run", "--release", "--example", "bench_vf_umf_fluidization"],
            cwd=ROOT,
            text=True,
        )
        lines = [
            l for l in out.splitlines()
            if l.startswith(("REF,", "BED,", "UMF,", "NEG_CTRL,", "DYN,", "VERDICT,"))
        ]
        CSV_PATH.write_text("\n".join(lines) + "\n")
    return CSV_PATH.read_text().splitlines()


def main():
    lines = ensure_results()
    PLOTS.mkdir(parents=True, exist_ok=True)
    refs, umfs, neg, dyns = {}, [], None, []
    verdict = None
    for l in lines:
        p = l.split(",")
        if p[0] == "REF":
            refs[p[1]] = float(p[2])
        elif p[0] == "UMF":
            umfs.append((p[1], float(p[2]), float(p[3]), float(p[4]), p[5]))
        elif p[0] == "NEG_CTRL":
            neg = (p[1], float(p[2]), float(p[3]), p[4])
        elif p[0] == "DYN":
            dyns.append((float(p[1]), float(p[2]), float(p[3]), float(p[4]), float(p[5]), p[6]))
        elif p[0] == "VERDICT":
            verdict = p[1]

    assert verdict == "PASS", f"Expected PASS, got {verdict}"
    assert all(s == "PASS" for *_, s in umfs)
    assert neg is not None and neg[3] == "PASS"
    assert all(s == "PASS" for *_, s in dyns)

    fig, axes = plt.subplots(1, 2, figsize=(13, 4.5), dpi=150)

    # Panel 1: U_mf comparison vs Wen & Yu (1966), plume_surface, and negative control
    labels = ["Wen & Yu\n(1966)", "plume_surface\n(recovered)"] + [f"VolFrac\n{u[0]}" for u in umfs] + ["Neg. ctrl\n(omit ∇p)"]
    vals = [refs["WenYu"], refs["plume_surface"]] + [u[1] for u in umfs] + [neg[1]]
    cols = ["#457b9d", "#1d3557"] + ["#2a9d8f"] * len(umfs) + ["#e76f51"]
    x = np.arange(len(labels))
    axes[0].bar(x, vals, color=cols)
    axes[0].axhspan(refs["WenYu"] * 0.8, refs["WenYu"] * 1.2, color="#2a9d8f", alpha=0.15, label="±20% Wen–Yu band")
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(labels, fontsize=8.5)
    axes[0].set_ylabel(r"Minimum fluidization velocity $U_{\mathrm{mf}}$ [m/s]")
    axes[0].set_title(r"$U_{\mathrm{mf}}$ via Live Volume-Averaged Compressible CFD")
    axes[0].grid(True, axis="y", alpha=0.3)
    axes[0].legend(fontsize=8.5)

    # Panel 2: Live two-way dynamical fluidization sweep
    facs = np.array([d[0] for d in dyns])
    vzs = np.array([d[2] * 1e3 for d in dyns])  # mm/s
    pr = np.array([d[3] for d in dyns])
    ax2 = axes[1].twinx()
    l1 = axes[1].plot(facs, vzs, "o-", color="#2a9d8f", lw=2.2, ms=7, label=r"Bed COM velocity $v_z$ [mm/s]")
    l2 = ax2.plot(facs, pr, "s--", color="#e76f51", lw=2.0, ms=7, label=r"Contact pressure $p_c / p_{c,0}$")
    axes[1].axvline(1.0, color="gray", ls=":", lw=1.4, label=r"Onset ($U / U_{\mathrm{mf}} = 1$)")
    axes[1].set_xlabel(r"Superficial velocity ratio $U_{\mathrm{in}} / U_{\mathrm{mf}}$")
    axes[1].set_ylabel(r"Net COM lift velocity $v_z$ [mm/s]", color="#2a9d8f")
    ax2.set_ylabel(r"Normalized grain-contact pressure $p_c / p_{c,0}$", color="#e76f51")
    axes[1].set_title("Live Two-Way Coupled Dynamical Fluidization Sweep")
    axes[1].grid(True, alpha=0.3)
    lines_all = l1 + l2
    axes[1].legend(lines_all, [l.get_label() for l in lines_all], loc="center left", fontsize=8.5)

    fig.suptitle("Gate 4: Minimum Fluidization Velocity & Live Bed Fluidization", fontweight="bold")
    fig.tight_layout()
    out_png = PLOTS / "umf_fluidization.png"
    fig.savefig(out_png)
    plt.close(fig)
    print(f"Gate 4 PASS -> {out_png}")


if __name__ == "__main__":
    main()
