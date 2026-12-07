#!/usr/bin/env python3
"""Run the jet-crater validation and render its falsifiable checks."""
from __future__ import annotations

import pathlib
import re
import subprocess

import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE / "plots" / "jet_crater_validation.png"


def grab(pattern: str, text: str) -> re.Match[str]:
    match = re.search(pattern, text, re.MULTILINE)
    if not match:
        raise RuntimeError(f"missing validation datum: {pattern}")
    return match


def main() -> None:
    proc = subprocess.run(
        ["cargo", "run", "--release", "--example", "jet_crater", "--", "examples/jet_crater/config.toml"],
        cwd=ROOT, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, check=False,
    )
    print(proc.stdout)
    if proc.returncode:
        raise SystemExit(proc.returncode)
    verdict = grab(r"EXPLORATORY CONTROLS: (PASS|FAIL)", proc.stdout).group(1)
    a = grab(r"Bagnold A_meas=([0-9.]+).*band \[([0-9.]+),([0-9.]+)\]", proc.stdout)
    exponent = grab(r"exponent p=([0-9.]+).*cohesive-control p=([0-9.]+)", proc.stdout)
    rows = re.findall(r"^\s*([0-9.]+)\s+([0-9.]+)\s+(\d+)/(\d+).*?\s+([0-9.]+)\s+(?:packed|ERODES)", proc.stdout, re.MULTILINE)
    if not rows:
        raise RuntimeError("missing live erosion sweep")
    factors = [float(row[0]) for row in rows]
    eroded = [int(row[2]) for row in rows]
    surface = [int(row[3]) for row in rows]
    offsets = [float(row[4]) for row in rows]
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.5), constrained_layout=True)
    ax = axes[0]
    ref, lo, hi = 0.10, float(a.group(2)), float(a.group(3))
    ax.axhspan(lo, hi, color="#dbeafe", label="Bagnold/Iversen–White band")
    ax.axhline(ref, color="#7c3aed", ls="--", label="published A≈0.10")
    ax.scatter(["coupled onset"], [float(a.group(1))], color="#2563eb", s=65, zorder=3)
    ax.set_ylim(0, max(0.23, hi * 1.15)); ax.set_ylabel("Bagnold coefficient A")
    ax.set_title(f"Mechanism diagnostic: {verdict}\n g exponent {exponent.group(1)}; cohesive control {exponent.group(2)}")
    ax.legend(fontsize=8, loc="upper right")
    ax = axes[1]
    ax.plot(factors, eroded, "o-", color="#dc2626", label="entrained surface parcels")
    ax.plot(factors, surface, "o--", color="#64748b", label="surface parcels")
    for x, y, off in zip(factors, eroded, offsets): ax.annotate(f"offset/a={off:.2f}", (x, y), xytext=(3, 6), textcoords="offset points", fontsize=8)
    ax.axvline(1, color="#7c3aed", ls="--", label="onset")
    ax.set(xlabel="wall-jet strength U/u_gc", ylabel="parcel count", title="Live CFD→SPH exploratory response")
    ax.legend(fontsize=8)
    fig.suptitle(f"Jet–crater exploratory controls: {verdict} — not external PSI validation", fontweight="bold")
    OUT.parent.mkdir(exist_ok=True)
    fig.savefig(OUT, dpi=160)
    print(f"Wrote {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
