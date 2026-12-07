#!/usr/bin/env python3
"""Gate 5 sweep & plot generator: bench_vf_momentum_conservation."""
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
            ["cargo", "run", "--release", "--example", "bench_vf_momentum_conservation"],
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
            cases.append((p[1], p[2] == "true", float(p[3]), float(p[4]), p[6]))
        elif p[0] == "VERDICT":
            verdict = p[1]

    assert verdict == "PASS", f"Expected PASS, got {verdict}"
    assert all(s == "PASS" for *_, s in cases)

    names = [c[0].replace("_", "\n") for c in cases]
    errs = [c[2] for c in cases]
    colors = ["#2a9d8f" if c[1] else "#e76f51" for c in cases]

    fig, ax = plt.subplots(figsize=(10.5, 4.5), dpi=150)
    x = np.arange(len(cases))
    ax.bar(x, errs, color=colors)
    ax.set_yscale("log")
    ax.axhline(1e-12, color="#2a9d8f", ls="--", lw=1.2, label="Positive pass band (1e-12)")
    ax.axhline(1e-3, color="#e76f51", ls=":", lw=1.2, label="Neg. control floor (1e-3)")
    ax.set_xticks(x)
    ax.set_xticklabels(names, fontsize=8.5)
    ax.set_ylabel(r"Relative total momentum error $|\Delta P_{\mathrm{tot}}| / |P_0|$")
    ax.set_title("Gate 5: Two-Way Gas + SPH Momentum Conservation (40 coupled steps)")
    ax.set_ylim(1e-17, 1e-1)
    ax.grid(True, which="both", alpha=0.3)
    ax.legend()

    fig.tight_layout()
    out_png = PLOTS / "momentum_conservation.png"
    fig.savefig(out_png)
    plt.close(fig)
    print(f"Gate 5 PASS -> {out_png}")


if __name__ == "__main__":
    main()
