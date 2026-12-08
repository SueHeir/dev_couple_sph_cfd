"""Shared Python helpers for dev_couple_sph_cfd validation sweep drivers."""

from __future__ import annotations

import csv
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]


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
