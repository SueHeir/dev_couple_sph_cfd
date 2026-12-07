#!/usr/bin/env python3
"""Parse Zenodo 10611667 sand scour .txt files and emit frozen reference summary JSON."""
import json
import pathlib
import numpy as np
from scipy.optimize import curve_fit

DATA_DIR = pathlib.Path(__file__).resolve().parent / "zenodo_10611667"
OUT_JSON = pathlib.Path(__file__).resolve().parent / "zenodo_summary.json"

FPS = 30.0
IN_TO_M = 0.0254
IN3_TO_M3 = 0.0254 ** 3

GRAVITIES = [
    ("Lunar", 1.67),
    ("Mars", 3.73),
    ("Earth", 9.81),
    ("Hyper", 17.66),
]


def load_run(path: pathlib.Path):
    rows = []
    for line in path.read_text().splitlines()[1:]:
        parts = line.strip().split()
        if len(parts) >= 9:
            rows.append([float(x) for x in parts[:9]])
    arr = np.asarray(rows, dtype=float)
    t_raw = arr[:, 0] / FPS
    depth_m = arr[:, 1] * IN_TO_M
    width_m = arr[:, 5] * IN_TO_M
    vol_raw = arr[:, 7] * IN3_TO_M3
    # Normal runs have negative Volume_Crater (excavated below initial surface);
    # two runs (Mars 11.01.26, Hyper 10.24.22) have inverted sign in tracker.
    if np.median(vol_raw[-20:]) > np.median(vol_raw[:20]):
        vol_m3 = vol_raw
    else:
        vol_m3 = -vol_raw

    # Filter obvious single-frame tracker glitches (depth > 6 cm or vol > 150 cm^3)
    valid = (depth_m >= 0.0) & (depth_m < 0.06) & (vol_m3 > -5e-6) & (vol_m3 < 1.5e-4)
    t_v = t_raw[valid]
    d_v = depth_m[valid]
    w_v = width_m[valid]
    v_v = vol_m3[valid]

    # Detect jet-impingement onset t0 where rolling 5-frame median depth exceeds baseline by 1.5 mm
    n_b = min(30, max(5, len(d_v) // 5))
    d_base = float(np.percentile(d_v[:n_b], 20))
    v_base = float(np.percentile(v_v[:n_b], 20))
    onset = 0
    for k in range(len(d_v) - 4):
        if float(np.median(d_v[k:k + 5])) > d_base + 0.0015:
            onset = max(0, k - 1)
            break

    t = t_v[onset:] - t_v[onset]
    d = np.maximum(0.0, d_v[onset:] - d_base)
    w = w_v[onset:]
    v = np.maximum(0.0, v_v[onset:] - v_base)
    return t, d, w, v


def main():
    summary = {"fps": FPS, "gravities": {}}
    eval_times = [0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0]

    for label, g in GRAVITIES:
        files = sorted(DATA_DIR.glob(f"Sand {label} grav *.txt"))
        runs = []
        a_vals, b_vals, dvdt_vals = [], [], []
        d_grid = {str(tt): [] for tt in eval_times}
        w_grid = {str(tt): [] for tt in eval_times}

        for f in files:
            t, d, w, v = load_run(f)
            if len(t) < 10 or t[-1] < 1.0:
                continue
            try:
                popt, _ = curve_fit(
                    lambda x, a, b: a * np.log(b * x + 1.0),
                    t,
                    d,
                    p0=[0.005, 5.0],
                    bounds=([1e-4, 0.05], [0.05, 500.0]),
                    maxfev=10000,
                )
                a_fit, b_fit = float(popt[0]), float(popt[1])
                pred = a_fit * np.log(b_fit * t + 1.0)
                r2_d = float(1.0 - np.sum((d - pred) ** 2) / max(1e-18, np.sum((d - np.mean(d)) ** 2)))
            except Exception:
                a_fit, b_fit, r2_d = float("nan"), float("nan"), float("nan")

            # Linear fit to V(t) for mean volumetric erosion rate (Stubbs & Mehta 2025 Sec. III.D)
            slope, intercept = np.polyfit(t, v, 1)
            v_pred = slope * t + intercept
            r2_v = float(1.0 - np.sum((v - v_pred) ** 2) / max(1e-24, np.sum((v - np.mean(v)) ** 2)))

            d_samples = {}
            for tt in eval_times:
                if t[-1] >= tt:
                    val_d = float(np.interp(tt, t, d))
                    val_w = float(np.interp(tt, t, w))
                    d_samples[str(tt)] = val_d
                    d_grid[str(tt)].append(val_d)
                    w_grid[str(tt)].append(val_w)

            runs.append({
                "file": f.name,
                "duration_s": float(t[-1]),
                "a_m": a_fit,
                "b_inv_s": b_fit,
                "r2_depth_log": r2_d,
                "dvdt_m3_per_s": float(slope),
                "r2_vol_linear": r2_v,
                "d_max_m": float(np.max(d)),
                "v_max_m3": float(np.max(v)),
                "d_samples_m": d_samples,
            })
            if np.isfinite(r2_d) and r2_d >= 0.80:
                a_vals.append(a_fit)
                b_vals.append(b_fit)
            if np.isfinite(r2_v) and r2_v >= 0.60 and slope > 0.0:
                dvdt_vals.append(float(slope))

        envelope = {}
        for tt in eval_times:
            vals = d_grid[str(tt)]
            wvals = w_grid[str(tt)]
            if vals:
                envelope[str(tt)] = {
                    "d_min_m": float(np.min(vals)),
                    "d_max_m": float(np.max(vals)),
                    "d_mean_m": float(np.mean(vals)),
                    "d_std_m": float(np.std(vals)),
                    "w_mean_m": float(np.mean(wvals)),
                    "n": len(vals),
                }

        summary["gravities"][label] = {
            "g_m_s2": g,
            "n_runs_total": len(files),
            "n_runs_used_depth": len(a_vals),
            "n_runs_used_vol": len(dvdt_vals),
            "a_mean_m": float(np.mean(a_vals)) if a_vals else None,
            "a_std_m": float(np.std(a_vals)) if a_vals else None,
            "b_mean_inv_s": float(np.mean(b_vals)) if b_vals else None,
            "b_std_inv_s": float(np.std(b_vals)) if b_vals else None,
            "dvdt_mean_m3_s": float(np.mean(dvdt_vals)) if dvdt_vals else None,
            "dvdt_std_m3_s": float(np.std(dvdt_vals)) if dvdt_vals else None,
            "depth_envelope": envelope,
            "runs": runs,
        }

    # Fit power-law dV/dt = C * g^(-p) across the 4 gravities
    gs = np.array([summary["gravities"][lbl]["g_m_s2"] for lbl, _ in GRAVITIES])
    rates = np.array([summary["gravities"][lbl]["dvdt_mean_m3_s"] for lbl, _ in GRAVITIES])
    p_fit, log_c = np.polyfit(np.log(gs), np.log(rates), 1)
    summary["gravity_scaling_dvdt_exponent"] = float(p_fit)  # expected ~ -1.0

    OUT_JSON.write_text(json.dumps(summary, indent=2) + "\n")
    print(f"Wrote {OUT_JSON}")
    for lbl, g in GRAVITIES:
        s = summary["gravities"][lbl]
        print(
            f"  {lbl:5s} (g={g:5.2f}): a={s['a_mean_m']*100:.3f}+-{s['a_std_m']*100:.3f} cm, "
            f"b={s['b_mean_inv_s']:.2f}+-{s['b_std_inv_s']:.2f} /s, "
            f"dV/dt={s['dvdt_mean_m3_s']*1e6:.2f}+-{s['dvdt_std_m3_s']*1e6:.2f} cm^3/s (n={s['n_runs_used_vol']})"
        )
    print(f"  Experimental dV/dt ~ g^({p_fit:.3f})")


if __name__ == "__main__":
    main()
