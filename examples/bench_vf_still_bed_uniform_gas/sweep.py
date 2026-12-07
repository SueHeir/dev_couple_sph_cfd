#!/usr/bin/env python3
"""Gate 2 sweep & plot generator: bench_vf_still_bed_uniform_gas."""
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
            ["cargo", "run", "--release", "--example", "bench_vf_still_bed_uniform_gas"],
            cwd=ROOT,
            text=True,
        )
        lines = [l for l in out.splitlines() if l.startswith(("CASE,", "VERDICT,"))]
        CSV_PATH.write_text("\n".join(lines) + "\n")
    return CSV_PATH.read_text().splitlines()


def main():
    lines = ensure_results()
    PLOTS.mkdir(parents=True, exist_ok=True)
    cases = []
    verdict = None
    for l in lines:
        p = l.split(",")
        if p[0] == "CASE":
            cases.append((p[1], p[2] == "true", float(p[3]), float(p[4]), float(p[5]), p[8]))
        elif p[0] == "VERDICT":
            verdict = p[1]

    assert verdict == "PASS", f"Expected PASS, got {verdict}"
    assert all(s == "PASS" for *_, s in cases)

    names = [c[0].replace("_", "\n") for c in cases]
    dp = [c[3] for c in cases]
    du = [c[4] for c in cases]
    colors = ["#2a9d8f" if c[1] else "#e76f51" for c in cases]

    fig, axes = plt.subplots(1, 2, figsize=(13, 4.5), dpi=150)
    x = np.arange(len(cases))
    axes[0].bar(x, dp, color=colors)
    axes[0].set_yscale("log")
    axes[0].axhline(1e-12, color="#2a9d8f", ls="--", lw=1.2, label="Positive pass band (1e-12)")
    axes[0].axhline(1e-2, color="#e76f51", ls=":", lw=1.2, label="Neg. control floor (1e-2)")
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(names, fontsize=7.5)
    axes[0].set_ylabel(r"Max $|\Delta p| / p_0$")
    axes[0].set_title("Pressure Preservation (100 RK3 steps)")
    axes[0].grid(True, which="both", alpha=0.3)
    axes[0].legend(fontsize=8)

    axes[1].bar(x, du, color=colors)
    axes[1].set_yscale("log")
    axes[1].axhline(1e-10, color="#2a9d8f", ls="--", lw=1.2, label="Positive pass band (1e-10 m/s)")
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(names, fontsize=7.5)
    axes[1].set_ylabel(r"Max $|\Delta u|$ [m/s]")
    axes[1].set_title("Velocity Preservation (Well-Balanced $p\\nabla\\varepsilon$)")
    axes[1].grid(True, which="both", alpha=0.3)
    axes[1].legend(fontsize=8)

    fig.suptitle("Gate 2: Still Granular SPH Bed Preserves Uniform Gas State", fontweight="bold")
    fig.tight_layout()
    out_png = PLOTS / "still_bed_uniform_gas.png"
    fig.savefig(out_png)
    plt.close(fig)
    print(f"Gate 2 PASS -> {out_png}")


if __name__ == "__main__":
    main()
