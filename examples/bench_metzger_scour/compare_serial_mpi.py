#!/usr/bin/env python3
"""Long-horizon serial vs 4-rank MPI comparison for bench_metzger_scour, sp = 2.0 mm.

Compares, on the 5 ms rows both runs share:
  * serial (np = 1) reference runs (committed on main, wall-capped at
    t = 0.515 s Earth / 0.410 s Hyper-g),
  * the 4-rank `mpi-routing` runs with the SST rank-face ghost fix (the
    production CSVs in out/), and
  * the earlier 4-rank runs made before that fix (`*_np4_prefix.csv`).

Writes out/mpi_invariance/long_horizon/summary.json and
plots/mpi_serial_vs_np4_sp2_0mm.png.

    uv run --with matplotlib python3 examples/bench_metzger_scour/compare_serial_mpi.py
"""
import csv
import json
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "out"
LH = OUT / "mpi_invariance" / "long_horizon"
PLOTS = HERE / "plots"

CASES = {
    "earth_1g": {
        "serial": LH / "earth_1g_sp2_0mm_serial_np1.csv",
        "np4_fixed": OUT / "earth_1g_half_win_pope_partial_sp2_0mm.csv",
        "np4_prefix": LH / "earth_1g_sp2_0mm_np4_prefix.csv",
    },
    "hyper_18g": {
        "serial": LH / "hyper_18g_sp2_0mm_serial_np1.csv",
        "np4_fixed": OUT / "hyper_18g_half_win_pope_partial_sp2_0mm.csv",
        "np4_prefix": LH / "hyper_18g_sp2_0mm_np4_prefix.csv",
    },
}
COLS = ("depth_m", "width_m", "volume_m3", "n_eroded")


def load(path):
    with open(path) as f:
        return {round(float(r["t_s"]), 6): r for r in csv.DictReader(f)}


def compare(ref, run):
    ts = sorted(set(ref) & set(run))
    out = {"t_common_end_s": ts[-1], "n_rows": len(ts)}
    for c in COLS:
        diffs = [abs(float(run[t][c]) - float(ref[t][c])) for t in ts]
        out[f"max_abs_{c}"] = max(diffs)
    t_end = ts[-1]
    for c in ("depth_m", "volume_m3"):
        r, x = float(ref[t_end][c]), float(run[t_end][c])
        out[f"rel_{c}_at_t_common_end"] = (x - r) / r if r else None
    # time-averaged relative volume difference over t >= 0.1 s (volume is a
    # cumulative, smoother crater metric than the one-parcel depth jumps)
    rel = [
        abs(float(run[t]["volume_m3"]) - float(ref[t]["volume_m3"])) / float(ref[t]["volume_m3"])
        for t in ts
        if t >= 0.1 and float(ref[t]["volume_m3"]) > 0
    ]
    out["mean_rel_volume_diff_t_ge_0p1"] = sum(rel) / len(rel) if rel else None
    return out


def main():
    summary = {}
    data = {}
    for case, paths in CASES.items():
        d = {k: load(p) for k, p in paths.items()}
        data[case] = d
        summary[case] = {
            "np4_fixed_vs_serial": compare(d["serial"], d["np4_fixed"]),
            "np4_prefix_vs_serial": compare(d["serial"], d["np4_prefix"]),
        }
    LH.mkdir(parents=True, exist_ok=True)
    (LH / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))

    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not available; skipping plot")
        return
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5))
    style = {
        "serial": dict(color="k", lw=2.2, label="serial np=1 (main, wall-capped)"),
        "np4_fixed": dict(color="tab:blue", lw=1.4, label="np=4, SST rank-face fix"),
        "np4_prefix": dict(color="tab:red", lw=1.2, ls="--", label="np=4, before fix"),
    }
    for row, case in enumerate(CASES):
        for col, (c, scale, ylabel) in enumerate(
            (("depth_m", 100.0, "crater depth d [cm]"), ("volume_m3", 1e6, "crater volume V [cm^3]"))
        ):
            ax = axes[row][col]
            for k, rows in data[case].items():
                ts = sorted(rows)
                ax.plot(ts, [float(rows[t][c]) * scale for t in ts], **style[k])
            ax.set_xlabel("t [s]")
            ax.set_ylabel(ylabel)
            ax.set_title(f"{case}, sp = 2.0 mm, half window")
            ax.grid(True, alpha=0.3)
            if row == 0 and col == 0:
                ax.legend(fontsize=8, loc="upper left")
    fig.suptitle("bench_metzger_scour: serial vs 4-rank mpi-routing (Pope SST + partial erosion)")
    fig.tight_layout()
    PLOTS.mkdir(parents=True, exist_ok=True)
    fig.savefig(PLOTS / "mpi_serial_vs_np4_sp2_0mm.png", dpi=110)
    print(f"wrote {PLOTS / 'mpi_serial_vs_np4_sp2_0mm.png'}")


if __name__ == "__main__":
    main()
