#!/usr/bin/env python3
"""1/2/4/8-rank MPI decomposition invariance sweep & plot generator for
`bench_vf_mpi_coupled_drag` (Gate A: Ergun packed bed, Gate B: 3-D periodic
two-way momentum conservation, Gate C: active-SPH-stepping 3-D fluidization
with live `dev_soil_sph` `comm::exchange` particle migration).

Usage:
    python3 examples/bench_vf_mpi_coupled_drag/sweep.py
    python3 examples/bench_vf_mpi_coupled_drag/sweep.py --from-csv examples/bench_vf_mpi_coupled_drag/results.csv
"""

from __future__ import annotations

import argparse
import csv
import math
import platform
import subprocess
import sys
from pathlib import Path

sys.path.insert(1, str(Path(__file__).resolve().parents[1]))
from _common import host_label  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
CSV_PATH = HERE / "results.csv"
PLOT_PATH = HERE / "plots" / "mpi_coupled_drag_invariance.png"

INVARIANCE_TOL = 1e-11
PAIR_TOL = 1e-13
MOM_POS_TOL = 1e-12
MOM_NEG_MIN = 1e-3
ERGUN_DP_TOL = 0.05


def run_cmd(cmd: list[str], cwd: Path = ROOT) -> str:
    print(f"+ {' '.join(cmd)}", flush=True)
    proc = subprocess.run(cmd, cwd=cwd, text=True, capture_output=True)
    if proc.stdout:
        sys.stdout.write(proc.stdout)
    if proc.stderr:
        sys.stderr.write(proc.stderr)
    if proc.returncode != 0:
        raise RuntimeError(f"command failed (rc={proc.returncode}): {' '.join(cmd)}")
    return proc.stdout


def norm3(a: list[float], b: list[float] | None = None) -> float:
    if b is None:
        return math.sqrt(sum(x * x for x in a))
    return math.sqrt(sum((x - y) * (x - y) for x, y in zip(a, b)))


RUN_ORDER = ("serial", "mpi_np1", "mpi_np2", "mpi_np4", "mpi_np8")


def parse_output(text: str, run_label: str) -> dict:
    ergun = {}
    profile = []
    mom = {}
    fluidize = {}
    bed = None
    for raw in text.splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split(",")
        tag = parts[0]
        if tag == "ERGUN_BED":
            bed = {
                "run": run_label,
                "ranks": int(parts[1]),
                "n_pts": int(parts[2]),
                "eps_bed": float(parts[3]),
                "l_bed": float(parts[4]),
            }
        elif tag == "ERGUN_MPI":
            case = parts[1]
            ergun[case] = {
                "run": run_label,
                "case": case,
                "ranks": int(parts[2]),
                "dp_sim": float(parts[3]),
                "dp_ergun": float(parts[4]),
                "rel_err": float(parts[5]),
                "max_pair_err": float(parts[6]),
                "f_drag_z": float(parts[7]),
                "f_pgrad_z": float(parts[8]),
                "status": parts[9],
            }
        elif tag == "ERGUN_PROFILE":
            profile.append(
                {
                    "run": run_label,
                    "ranks": int(parts[1]),
                    "k": int(parts[2]),
                    "z": float(parts[3]),
                    "p": float(parts[4]),
                }
            )
        elif tag == "MOM_MPI":
            case = parts[1]
            mom[case] = {
                "run": run_label,
                "case": case,
                "ranks": int(parts[2]),
                "is_pos": parts[3] == "true",
                "max_mom_err": float(parts[4]),
                "max_pair_err": float(parts[5]),
                "gas_delta": float(parts[6]),
                "p_gas": [float(parts[7]), float(parts[8]), float(parts[9])],
                "p_sph": [float(parts[10]), float(parts[11]), float(parts[12])],
                "f_drag": [float(parts[13]), float(parts[14]), float(parts[15])],
                "f_pgrad": [float(parts[16]), float(parts[17]), float(parts[18])],
                "status": parts[19],
            }
        elif tag == "FLUIDIZE_MPI":
            case = parts[1]
            fluidize[case] = {
                "run": run_label,
                "case": case,
                "ranks": int(parts[2]),
                "n_init": int(parts[3]),
                "n_final": int(parts[4]),
                "n_migrated": int(parts[5]),
                "z_lift": float(parts[6]),
                "max_pair_err": float(parts[7]),
                "p_gas": [float(parts[8]), float(parts[9]), float(parts[10])],
                "p_sph": [float(parts[11]), float(parts[12]), float(parts[13])],
                "f_drag": [float(parts[14]), float(parts[15]), float(parts[16])],
                "f_pgrad": [float(parts[17]), float(parts[18]), float(parts[19])],
                "cm_pos": [float(parts[20]), float(parts[21]), float(parts[22])],
                "status": parts[23],
            }
    return {"bed": bed, "ergun": ergun, "profile": profile, "mom": mom, "fluidize": fluidize}


def execute_sweep() -> tuple[dict[str, dict], str, str]:
    host = host_label()
    arch = f"{platform.machine()}-{platform.system().lower()}"

    run_cmd(["cargo", "build", "--release", "--example", "bench_vf_mpi_coupled_drag"])
    serial_out = run_cmd([str(ROOT / "target/release/examples/bench_vf_mpi_coupled_drag")])

    run_cmd(
        [
            "cargo",
            "build",
            "--release",
            "--features",
            "mpi-routing",
            "--example",
            "bench_vf_mpi_coupled_drag",
        ]
    )
    runs = {"serial": parse_output(serial_out, "serial")}
    for np in (1, 2, 4, 8):
        out = run_cmd(
            [
                "mpirun",
                "--oversubscribe",
                "-np",
                str(np),
                str(ROOT / "target/release/examples/bench_vf_mpi_coupled_drag"),
            ]
        )
        runs[f"mpi_np{np}"] = parse_output(out, f"mpi_np{np}")
    return runs, host, arch


def compute_invariance(
    runs: dict[str, dict],
) -> tuple[list[dict], list[dict], list[dict], bool]:
    ser = runs["serial"]
    ser_prof = {row["k"]: row["p"] for row in ser["profile"]}
    ser_dp_prof = max(abs(ser["ergun"]["ergun_trilinear_re53"]["dp_sim"]), 1e-30)

    ergun_rows = []
    mom_rows = []
    fluidize_rows = []
    all_ok = True

    for run_label in RUN_ORDER:
        if run_label not in runs:
            continue
        r = runs[run_label]
        prof_map = {row["k"]: row["p"] for row in r["profile"]}
        max_prof_diff = max(
            abs(prof_map[k] - ser_prof[k]) / ser_dp_prof for k in ser_prof
        )

        for case, cur in r["ergun"].items():
            ref = ser["ergun"][case]
            dp_diff = abs(cur["dp_sim"] - ref["dp_sim"]) / max(abs(ref["dp_sim"]), 1e-30)
            fd_diff = abs(cur["f_drag_z"] - ref["f_drag_z"]) / max(abs(ref["f_drag_z"]), 1e-30)
            fp_diff = abs(cur["f_pgrad_z"] - ref["f_pgrad_z"]) / max(abs(ref["f_pgrad_z"]), 1e-30)
            p_diff = max_prof_diff if case == "ergun_trilinear_re53" else 0.0
            inv_ok = (
                dp_diff <= INVARIANCE_TOL
                and fd_diff <= INVARIANCE_TOL
                and fp_diff <= INVARIANCE_TOL
                and p_diff <= INVARIANCE_TOL
            )
            ok = cur["status"] == "PASS" and cur["max_pair_err"] <= PAIR_TOL and inv_ok
            all_ok &= ok
            ergun_rows.append(
                {
                    **cur,
                    "dp_inv_diff": dp_diff,
                    "fdrag_inv_diff": fd_diff,
                    "fpgrad_inv_diff": fp_diff,
                    "prof_inv_diff": p_diff,
                    "inv_status": "PASS" if ok else "FAIL",
                }
            )

        for case, cur in r["mom"].items():
            ref = ser["mom"][case]
            pg_diff = norm3(cur["p_gas"], ref["p_gas"]) / max(norm3(ref["p_gas"]), 1e-30)
            ps_diff = norm3(cur["p_sph"], ref["p_sph"]) / max(norm3(ref["p_sph"]), 1e-30)
            fd_diff = norm3(cur["f_drag"], ref["f_drag"]) / max(norm3(ref["f_drag"]), 1e-30)
            fp_ref_norm = norm3(ref["f_pgrad"])
            fp_diff = (
                norm3(cur["f_pgrad"], ref["f_pgrad"]) / fp_ref_norm
                if fp_ref_norm > 1e-20
                else norm3(cur["f_pgrad"], ref["f_pgrad"])
            )
            max_traj_diff = max(pg_diff, ps_diff, fd_diff, fp_diff)
            ok = cur["status"] == "PASS" and max_traj_diff <= INVARIANCE_TOL
            all_ok &= ok
            mom_rows.append(
                {
                    **cur,
                    "pgas_inv_diff": pg_diff,
                    "psph_inv_diff": ps_diff,
                    "fdrag_inv_diff": fd_diff,
                    "fpgrad_inv_diff": fp_diff,
                    "max_inv_diff": max_traj_diff,
                    "inv_status": "PASS" if ok else "FAIL",
                }
            )

        for case, cur in r["fluidize"].items():
            ref = ser["fluidize"][case]
            pg_diff = norm3(cur["p_gas"], ref["p_gas"]) / max(norm3(ref["p_gas"]), 1e-30)
            ps_diff = norm3(cur["p_sph"], ref["p_sph"]) / max(norm3(ref["p_sph"]), 1e-30)
            fd_diff = norm3(cur["f_drag"], ref["f_drag"]) / max(norm3(ref["f_drag"]), 1e-30)
            fp_ref_norm = norm3(ref["f_pgrad"])
            fp_diff = (
                norm3(cur["f_pgrad"], ref["f_pgrad"]) / fp_ref_norm
                if fp_ref_norm > 1e-20
                else norm3(cur["f_pgrad"], ref["f_pgrad"])
            )
            cm_diff = norm3(cur["cm_pos"], ref["cm_pos"]) / max(norm3(ref["cm_pos"]), 1e-30)
            max_fl_diff = max(pg_diff, ps_diff, fd_diff, fp_diff, cm_diff)
            ok = (
                cur["status"] == "PASS"
                and cur["max_pair_err"] <= PAIR_TOL
                and max_fl_diff <= INVARIANCE_TOL
            )
            all_ok &= ok
            fluidize_rows.append(
                {
                    **cur,
                    "pgas_inv_diff": pg_diff,
                    "psph_inv_diff": ps_diff,
                    "fdrag_inv_diff": fd_diff,
                    "fpgrad_inv_diff": fp_diff,
                    "cm_inv_diff": cm_diff,
                    "max_inv_diff": max_fl_diff,
                    "inv_status": "PASS" if ok else "FAIL",
                }
            )
    return ergun_rows, mom_rows, fluidize_rows, all_ok


def write_csv(
    path: Path,
    host: str,
    arch: str,
    runs: dict[str, dict],
    ergun_rows: list[dict],
    mom_rows: list[dict],
    fluidize_rows: list[dict],
) -> None:
    with path.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["META", host, arch])
        for run_label in RUN_ORDER:
            if run_label not in runs:
                continue
            b = runs[run_label]["bed"]
            w.writerow(["ERGUN_BED", b["run"], b["ranks"], b["n_pts"], f"{b['eps_bed']:.12f}", f"{b['l_bed']:.12f}"])
        for row in ergun_rows:
            w.writerow(
                [
                    "ERGUN_MPI",
                    row["run"],
                    row["case"],
                    row["ranks"],
                    f"{row['dp_sim']:.12e}",
                    f"{row['dp_ergun']:.12e}",
                    f"{row['rel_err']:.6e}",
                    f"{row['max_pair_err']:.6e}",
                    f"{row['dp_inv_diff']:.6e}",
                    f"{row['fdrag_inv_diff']:.6e}",
                    f"{row['fpgrad_inv_diff']:.6e}",
                    f"{row['prof_inv_diff']:.6e}",
                    row["inv_status"],
                ]
            )
        for run_label in RUN_ORDER:
            if run_label not in runs:
                continue
            for p in runs[run_label]["profile"]:
                w.writerow(["ERGUN_PROFILE", p["run"], p["ranks"], p["k"], f"{p['z']:.6e}", f"{p['p']:.12e}"])
        for row in mom_rows:
            w.writerow(
                [
                    "MOM_MPI",
                    row["run"],
                    row["case"],
                    row["ranks"],
                    "true" if row["is_pos"] else "false",
                    f"{row['max_mom_err']:.6e}",
                    f"{row['max_pair_err']:.6e}",
                    f"{row['gas_delta']:.6e}",
                    f"{row['pgas_inv_diff']:.6e}",
                    f"{row['psph_inv_diff']:.6e}",
                    f"{row['fdrag_inv_diff']:.6e}",
                    f"{row['fpgrad_inv_diff']:.6e}",
                    f"{row['max_inv_diff']:.6e}",
                    row["inv_status"],
                ]
            )
        for row in fluidize_rows:
            w.writerow(
                [
                    "FLUIDIZE_MPI",
                    row["run"],
                    row["case"],
                    row["ranks"],
                    row["n_init"],
                    row["n_final"],
                    row["n_migrated"],
                    f"{row['z_lift']:.12e}",
                    f"{row['max_pair_err']:.6e}",
                    f"{row['pgas_inv_diff']:.6e}",
                    f"{row['psph_inv_diff']:.6e}",
                    f"{row['fdrag_inv_diff']:.6e}",
                    f"{row['fpgrad_inv_diff']:.6e}",
                    f"{row['cm_inv_diff']:.6e}",
                    f"{row['max_inv_diff']:.6e}",
                    row["inv_status"],
                ]
            )


def load_csv(
    path: Path,
) -> tuple[str, str, list[dict], list[dict], list[dict], dict[str, list[dict]]]:
    host, arch = "unknown", "unknown"
    ergun_rows, mom_rows, fluidize_rows = [], [], []
    profiles: dict[str, list[dict]] = {}
    with path.open() as f:
        for row in csv.reader(f):
            if not row:
                continue
            tag = row[0]
            if tag == "META":
                host, arch = row[1], row[2]
            elif tag == "ERGUN_MPI":
                ergun_rows.append(
                    {
                        "run": row[1],
                        "case": row[2],
                        "ranks": int(row[3]),
                        "dp_sim": float(row[4]),
                        "dp_ergun": float(row[5]),
                        "rel_err": float(row[6]),
                        "max_pair_err": float(row[7]),
                        "dp_inv_diff": float(row[8]),
                        "fdrag_inv_diff": float(row[9]),
                        "fpgrad_inv_diff": float(row[10]),
                        "prof_inv_diff": float(row[11]),
                        "inv_status": row[12],
                    }
                )
            elif tag == "ERGUN_PROFILE":
                profiles.setdefault(row[1], []).append(
                    {"run": row[1], "ranks": int(row[2]), "k": int(row[3]), "z": float(row[4]), "p": float(row[5])}
                )
            elif tag == "MOM_MPI":
                mom_rows.append(
                    {
                        "run": row[1],
                        "case": row[2],
                        "ranks": int(row[3]),
                        "is_pos": row[4] == "true",
                        "max_mom_err": float(row[5]),
                        "max_pair_err": float(row[6]),
                        "gas_delta": float(row[7]),
                        "pgas_inv_diff": float(row[8]),
                        "psph_inv_diff": float(row[9]),
                        "fdrag_inv_diff": float(row[10]),
                        "fpgrad_inv_diff": float(row[11]),
                        "max_inv_diff": float(row[12]),
                        "inv_status": row[13],
                    }
                )
            elif tag == "FLUIDIZE_MPI":
                fluidize_rows.append(
                    {
                        "run": row[1],
                        "case": row[2],
                        "ranks": int(row[3]),
                        "n_init": int(row[4]),
                        "n_final": int(row[5]),
                        "n_migrated": int(row[6]),
                        "z_lift": float(row[7]),
                        "max_pair_err": float(row[8]),
                        "pgas_inv_diff": float(row[9]),
                        "psph_inv_diff": float(row[10]),
                        "fdrag_inv_diff": float(row[11]),
                        "fpgrad_inv_diff": float(row[12]),
                        "cm_inv_diff": float(row[13]),
                        "max_inv_diff": float(row[14]),
                        "inv_status": row[15],
                    }
                )
    return host, arch, ergun_rows, mom_rows, fluidize_rows, profiles


def make_plot(
    host: str,
    arch: str,
    ergun_rows: list[dict],
    mom_rows: list[dict],
    fluidize_rows: list[dict],
    profiles: dict[str, list[dict]],
) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    PLOT_PATH.parent.mkdir(parents=True, exist_ok=True)
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(18.5, 5.4), dpi=150)

    # Panel 1: Gate A axial pressure profile across serial / 1 / 2 / 4 / 8 ranks
    styles = {
        "serial": ("k-", 2.2, None, 1.0, "Serial (no MPI)"),
        "mpi_np1": ("C0--", 1.8, None, 0.9, "MPI 1 rank (1×1×1)"),
        "mpi_np2": ("C1:", 2.0, "o", 0.85, "MPI 2 ranks (1×1×2)"),
        "mpi_np4": ("C2-.", 1.5, "x", 0.9, "MPI 4 ranks (1×1×4)"),
        "mpi_np8": ("C3-", 1.2, "^", 0.85, "MPI 8 ranks (1×1×8)"),
    }
    ax1.axvspan(0.02, 0.06, color="#e8dfd1", alpha=0.55, label="Settled SPH bed [0.02, 0.06] m")
    for zcut in (0.025, 0.050, 0.075):
        ax1.axvline(zcut, color="#b03a2e", ls=":", lw=1.0, alpha=0.65)
    ax1.text(0.051, 3.0, "4/8-rank cuts\n(z=0.025, 0.050, ...)", fontsize=7.5, color="#b03a2e")

    for run_label, (fmt, lw, mk, alpha, label) in styles.items():
        pts = sorted(profiles.get(run_label, []), key=lambda d: d["k"])
        if not pts:
            continue
        zs = [d["z"] for d in pts]
        dps = [d["p"] - 1.0e5 for d in pts]
        if mk:
            ax1.plot(zs, dps, fmt, lw=lw, marker=mk, markevery=6, ms=4.2, alpha=alpha, label=label)
        else:
            ax1.plot(zs, dps, fmt, lw=lw, alpha=alpha, label=label)

    max_erg_inv = max(
        (max(r["dp_inv_diff"], r["fdrag_inv_diff"], r["fpgrad_inv_diff"], r["prof_inv_diff"]) for r in ergun_rows if r["run"] != "serial"),
        default=0.0,
    )
    max_erg_pair = max((r["max_pair_err"] for r in ergun_rows), default=0.0)
    ax1.set_title("Gate A: Ergun Packed Bed (1/2/4/8 Ranks)", fontsize=10.2)
    ax1.set_xlabel("Axial coordinate z [m]")
    ax1.set_ylabel("Gauge pressure p(z) − p_out [Pa]")
    ax1.grid(True, alpha=0.3)
    ax1.legend(loc="upper right", fontsize=7.2)
    ax1.text(
        0.03,
        0.16,
        f"Max 1/2/4/8-rank diff vs serial: {max_erg_inv:.2e}\nMax drag-pair err: {max_erg_pair:.2e}",
        transform=ax1.transAxes,
        fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#888888", alpha=0.9),
    )

    # Panel 2: Gate B momentum conservation & 8-rank (2x2x2) invariance across all 6 cases
    case_order = [
        "ergun_rk3_implicit_trilinear",
        "gidaspow_rk3_implicit_trilinear",
        "difelice_rk3_implicit_trilinear",
        "difelice_euler_explicit_trilinear",
        "gidaspow_rk3_implicit_bspline",
        "neg_ctrl_omit_pgrad",
    ]
    short_labels = [
        "Ergun\nRK3/Imp/B1",
        "Gidaspow\nRK3/Imp/B1",
        "DiFelice\nRK3/Imp/B1",
        "DiFelice\nEul/Exp/B1",
        "Gidaspow\nRK3/Imp/B2",
        "NegCtrl\n(no -V∇p)",
    ]
    hi_run = "mpi_np8" if any(r["run"] == "mpi_np8" for r in mom_rows) else "mpi_np4"
    hi_label = "8-rank (2×2×2)" if hi_run == "mpi_np8" else "4-rank"
    hi_map = {r["case"]: r for r in mom_rows if r["run"] == hi_run}
    xs = list(range(len(case_order)))
    floor = 1e-17
    mom_vals = [max(hi_map[c]["max_mom_err"], floor) for c in case_order]
    pair_vals = [max(hi_map[c]["max_pair_err"], floor) for c in case_order]
    inv_vals = [max(hi_map[c]["max_inv_diff"], floor) for c in case_order]

    w = 0.25
    ax2.bar([x - w for x in xs], mom_vals, width=w, color="#1f77b4", label=f"{hi_label} |ΔP_tot|/|P_0|")
    ax2.bar(xs, pair_vals, width=w, color="#2ca02c", label=f"{hi_label} drag-pair symmetry")
    ax2.bar([x + w for x in xs], inv_vals, width=w, color="#ff7f0e", label=f"{hi_label} diff vs serial")
    ax2.axhline(INVARIANCE_TOL, color="#ff7f0e", ls="--", lw=1.0, label="Invariance band (1e-11)")
    ax2.axhline(MOM_POS_TOL, color="#1f77b4", ls=":", lw=1.0, label="Mom. band (1e-12)")
    ax2.axhline(MOM_NEG_MIN, color="#d62728", ls="-.", lw=1.0, label="Neg. ctrl floor (1e-3)")
    ax2.set_yscale("log")
    ax2.set_ylim(5e-18, 1e-1)
    ax2.set_xticks(xs)
    ax2.set_xticklabels(short_labels, fontsize=7.4)
    ax2.set_ylabel("Relative error (floor 1e-17 for exact 0)")
    ax2.set_title(f"Gate B: 3-D Periodic Momentum ({hi_label} vs Serial)", fontsize=10.2)
    ax2.grid(True, which="both", axis="y", alpha=0.3)
    ax2.legend(loc="upper left", fontsize=6.8, ncol=2)

    # Panel 3: Gate C active-SPH fluidization (sph_substeps=2) 1/2/4/8-rank invariance & migration
    fl_runs = ["mpi_np1", "mpi_np2", "mpi_np4", "mpi_np8"]
    fl_xlabels = ["1 rank\n(1×1×1)", "2 ranks\n(2×1×1)", "4 ranks\n(2×2×1)", "8 ranks\n(2×2×2)"]
    fl_cases = [
        ("fluidize_gidaspow_trilinear", "Gidaspow / B1", "#1f77b4"),
        ("fluidize_difelice_bspline", "DiFelice / B2", "#9467bd"),
    ]
    x3 = list(range(len(fl_runs)))
    w3 = 0.28
    for idx_c, (cname, clabel, color) in enumerate(fl_cases):
        cmap = {r["run"]: r for r in fluidize_rows if r["case"] == cname}
        vals = [max(cmap[rl]["max_inv_diff"], floor) if rl in cmap else floor for rl in fl_runs]
        offset = (idx_c - 0.5) * w3
        bars = ax3.bar([x + offset for x in x3], vals, width=w3, color=color, label=f"{clabel} diff vs serial")
        for bar, rl in zip(bars, fl_runs):
            if rl in cmap and cmap[rl]["n_migrated"] > 0:
                mig = cmap[rl]["n_migrated"]
                ax3.text(
                    bar.get_x() + bar.get_width() / 2.0,
                    bar.get_height() * 1.6,
                    f"mig={mig}",
                    ha="center",
                    va="bottom",
                    fontsize=6.8,
                    rotation=0,
                    color=color,
                )
    ax3.axhline(INVARIANCE_TOL, color="#ff7f0e", ls="--", lw=1.0, label="Invariance band (1e-11)")
    ax3.axhline(PAIR_TOL, color="#2ca02c", ls=":", lw=1.0, label="Drag-pair band (1e-13)")
    ax3.set_yscale("log")
    ax3.set_ylim(5e-18, 1e-8)
    ax3.set_xticks(x3)
    ax3.set_xticklabels(fl_xlabels, fontsize=7.8)
    ax3.set_ylabel("Max rel. diff vs serial (P_gas, P_sph, F, r_cm)")
    ax3.set_title("Gate C: Active-SPH Fluidization (sph_substeps=2, comm::exchange)", fontsize=10.0)
    ax3.grid(True, which="both", axis="y", alpha=0.3)
    ax3.legend(loc="upper left", fontsize=7.0)

    fig.suptitle(
        f"dev_couple_sph_cfd 1/2/4/8-Rank MPI Coupled Drag & Active-SPH Invariance ({host}, {arch})",
        fontsize=11.5,
        y=0.99,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(PLOT_PATH, dpi=150)
    plt.close(fig)
    print(f"Wrote plot: {PLOT_PATH}")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--from-csv", type=Path, default=None)
    parser.add_argument("--no-plot", action="store_true")
    args = parser.parse_args()

    if args.from_csv is not None:
        host, arch, ergun_rows, mom_rows, fluidize_rows, profiles = load_csv(args.from_csv)
        if not args.no_plot:
            make_plot(host, arch, ergun_rows, mom_rows, fluidize_rows, profiles)
        ok = all(r["inv_status"] == "PASS" for r in ergun_rows + mom_rows + fluidize_rows)
        print(f"VERDICT (from CSV): {'PASS' if ok else 'FAIL'}")
        return 0 if ok else 1

    runs, host, arch = execute_sweep()
    ergun_rows, mom_rows, fluidize_rows, all_ok = compute_invariance(runs)
    write_csv(CSV_PATH, host, arch, runs, ergun_rows, mom_rows, fluidize_rows)
    print(f"Wrote CSV: {CSV_PATH}")

    profiles = {k: v["profile"] for k, v in runs.items()}
    if not args.no_plot:
        make_plot(host, arch, ergun_rows, mom_rows, fluidize_rows, profiles)

    print("\n=== Gate A (Ergun Packed Bed) 1/2/4/8-Rank Invariance Summary ===")
    for r in ergun_rows:
        print(
            f"  {r['run']:8s} {r['case']:25s} dp_err={r['rel_err']:.3e} "
            f"pair={r['max_pair_err']:.2e} dp_inv={r['dp_inv_diff']:.2e} "
            f"prof_inv={r['prof_inv_diff']:.2e} [{r['inv_status']}]"
        )
    print("\n=== Gate B (3-D Periodic Momentum) 1/2/4/8-Rank Invariance Summary ===")
    for r in mom_rows:
        print(
            f"  {r['run']:8s} {r['case']:34s} mom={r['max_mom_err']:.2e} "
            f"pair={r['max_pair_err']:.2e} inv={r['max_inv_diff']:.2e} [{r['inv_status']}]"
        )
    print("\n=== Gate C (Active-SPH Fluidization, sph_substeps=2) 1/2/4/8-Rank Invariance Summary ===")
    for r in fluidize_rows:
        print(
            f"  {r['run']:8s} {r['case']:28s} n={r['n_init']}->{r['n_final']} "
            f"mig={r['n_migrated']:3d} lift={r['z_lift']:.3e} "
            f"pair={r['max_pair_err']:.2e} inv={r['max_inv_diff']:.2e} [{r['inv_status']}]"
        )
    print(f"\nOVERALL VERDICT: {'PASS' if all_ok else 'FAIL'}")
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
