"""Shared Python helpers for dev_couple_sph_cfd validation sweep drivers."""

from __future__ import annotations

import csv
import os
import platform
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]

PARTIAL_EROSION_WITHDRAWAL = (
    "Run with --partial-porosity-erosion before the intact-volume fix: the gas saw "
    "the full bed and gained mass and pressure at exchanges. Pending a re-run; see "
    "the withdrawal entry in examples/VALIDATION.md."
)

PLUME_WITHDRAWAL = (
    "The bed was released before the jet had settled, and the gas force on it had "
    "not converged. Pending a re-run; see the plume withdrawal entry of 2026-12-26 "
    "in examples/VALIDATION.md, which also lists the faults of each case."
)


def host_label() -> str:
    """The label a record gives the machine it was made on.

    `MAC_RUN_HOST` if it is set and not empty, else `<os>-<arch>`, for example
    `linux-x86_64` or `macos-arm64`. The machine's own network name is never
    read, so it cannot end up in a committed record.
    """
    label = os.environ.get("MAC_RUN_HOST", "").strip()
    if label:
        return label
    system = platform.system().lower()
    return f"{'macos' if system == 'darwin' else system}-{platform.machine()}"


def ensure_results(
    csv_path: Path,
    example_name: str,
    prefixes: tuple[str, ...],
    force_run: bool | None = None,
) -> list[str]:
    """Run a release Cargo example when `csv_path` is missing or `--run` is passed,
    filter stdout lines by `prefixes`, persist to `csv_path`, and return all lines."""
    should_run = (not csv_path.exists()) or (
        ("--run" in sys.argv) if force_run is None else force_run
    )
    if should_run:
        out = subprocess.check_output(
            ["cargo", "run", "--release", "--example", example_name],
            cwd=REPO_ROOT,
            text=True,
        )
        lines = [line for line in out.splitlines() if line.startswith(prefixes)]
        csv_path.write_text("\n".join(lines) + "\n")
    return csv_path.read_text().splitlines()


def load_csv(path: Path):
    """Load a numeric CSV with a header row into a dict of float numpy arrays."""
    import numpy as np

    if not path.exists():
        return None
    rows = []
    with open(path, "r", newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            rows.append({k: float(v) for k, v in row.items()})
    if not rows:
        return None
    return {k: np.array([r[k] for r in rows], dtype=float) for k in rows[0]}


def mark_withdrawn(result: dict, reason: str = PARTIAL_EROSION_WITHDRAWAL) -> dict:
    """Return `result` flagged as withdrawn, with every verdict in it set to None."""

    def blank(value):
        if not isinstance(value, dict):
            return value
        return {
            k: None if k == "pass" or k.endswith("_pass") else blank(v)
            for k, v in value.items()
        }

    return {"status": "withdrawn", "reason": reason, **blank(result)}


def withdraw_parts(gate: dict, parts: str, reason: str = PLUME_WITHDRAWAL) -> dict:
    """Return `gate`, a gate that already fails, with its passing `parts` withdrawn."""
    assert gate["pass"] is False
    return {**gate, "withdrawn_parts": parts, "withdrawn_reason": reason}


def verdict(gate: dict) -> str:
    """The word to print for `gate`."""
    if gate.get("status"):
        return gate["status"].upper()
    return "PASS" if gate.get("pass") else "FAIL"


def stamp_withdrawn(fig, what: str, above: bool = False) -> None:
    """Write a withdrawal notice across the top of a figure, or `above` it: then save the
    figure with `bbox_inches="tight"`."""
    fig.text(
        0.5, 1.01 if above else 0.995, f"WITHDRAWN pending re-run: {what}",
        ha="center", va="bottom" if above else "top", fontsize=9, fontweight="bold", color="white",
        bbox={"facecolor": "#b00020", "edgecolor": "none", "pad": 3},
    )
