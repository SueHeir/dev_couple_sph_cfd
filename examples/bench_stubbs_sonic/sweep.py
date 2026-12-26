#!/usr/bin/env python3
"""Post-processing, PASS/FAIL gate evaluation, and plot generation for bench_stubbs_sonic.

Compares 3-D volume-fraction coupled SPH-CFD sonic-jet cratering simulations against
digitized primary data from Stubbs (PhD 2024, Auburn ETD 10415/9325, Figs. 5.1, 5.13,
5.16, 5.17) and Stubbs & Mehta (NASA NTRS 20250011216, Sec. IV.A Fig. 7), plus
underexpanded Mach-disk verification against Crist et al. (1966) & Ashkenas & Sherman (1966).

Usage:
    uv run --with matplotlib --with numpy --with scipy python3 examples/bench_stubbs_sonic/sweep.py
"""

from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import curve_fit

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _common import stamp_withdrawn, verdict, withdraw_parts

ROOT = Path(__file__).resolve().parent
DATA_DIR = ROOT / "data"
OUT_DIR = ROOT / "out"
PLOTS_DIR = ROOT / "plots"
PLOTS_DIR.mkdir(parents=True, exist_ok=True)


def load_sim_csv(name: str) -> dict[str, np.ndarray]:
    p = OUT_DIR / f"{name}.csv"
    if not p.exists():
        raise FileNotFoundError(f"Missing simulation output: {p}")
    cols: dict[str, list[float]] = {}
    with p.open() as f:
        reader = csv.DictReader(f)
        for row in reader:
            for k, v in row.items():
                cols.setdefault(k, []).append(float(v))
    return {k: np.array(v, dtype=float) for k, v in cols.items()}


def load_stubbs_rates() -> dict[tuple[float, int], tuple[float | None, float | None]]:
    res: dict[tuple[float, int], tuple[float | None, float | None]] = {}
    with (DATA_DIR / "stubbs_2024_erosion_rates.csv").open() as f:
        for row in csv.DictReader(f):
            m = float(row["mdot_gs"])
            hd = int(row["h_over_d"])
            v16 = float(row["dvdt_full_0_2s_cm3_s"]) if row["dvdt_full_0_2s_cm3_s"] else None
            v17 = (
                float(row["dvdt_post_transient_0p6_2s_cm3_s"])
                if row["dvdt_post_transient_0p6_2s_cm3_s"]
                else None
            )
            res[(m, hd)] = (v16, v17)
    return res


def load_stubbs_curves(filename: str, val_col: str) -> dict[tuple[float, int], tuple[np.ndarray, np.ndarray]]:
    raw: dict[tuple[float, int], list[tuple[float, float]]] = {}
    with (DATA_DIR / filename).open() as f:
        for row in csv.DictReader(f):
            key = (float(row["mdot_gs"]), int(row["h_over_d"]))
            raw.setdefault(key, []).append((float(row["t_s"]), float(row[val_col])))
    out = {}
    for k, pts in raw.items():
        pts.sort()
        out[k] = (np.array([p[0] for p in pts]), np.array([p[1] for p in pts]))
    return out


def mean_erosion_rate_cm3_s(sim: dict[str, np.ndarray], t_lo: float = 0.20, t_hi: float | None = None) -> tuple[float, float]:
    """Linear-fit slope dV/dt [cm^3/s] and R^2 over [t_lo, t_hi]."""
    t = sim["t_s"]
    v_cm3 = sim["volume_m3"] * 1e6
    if t_hi is None:
        t_hi = float(t[-1])
    mask = (t >= t_lo) & (t <= t_hi)
    if mask.sum() < 4:
        mask = t >= 0.0
    tm, vm = t[mask], v_cm3[mask]
    slope, intercept = np.polyfit(tm, vm, 1)
    pred = slope * tm + intercept
    ss_res = float(np.sum((vm - pred) ** 2))
    ss_tot = float(np.sum((vm - np.mean(vm)) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 1e-18 else 0.0
    return float(slope), float(r2)


def fit_log_depth(t: np.ndarray, d_mm: np.ndarray) -> tuple[float, float, float]:
    """Fit d(t) = a * ln(b * t + 1) [mm]."""
    def fn(x, a, b):
        return a * np.log(np.maximum(b * x + 1.0, 1e-9))

    mask = t > 0.0
    tx, dx = t[mask], d_mm[mask]
    popt, _ = curve_fit(fn, tx, dx, p0=[max(float(np.max(dx)) / 2.0, 1.0), 10.0], bounds=([0.01, 0.01], [500.0, 5000.0]), maxfev=10000)
    pred = fn(tx, *popt)
    ss_res = float(np.sum((dx - pred) ** 2))
    ss_tot = float(np.sum((dx - np.mean(dx)) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 1e-18 else 0.0
    return float(popt[0]), float(popt[1]), float(r2)


def rel_rmse_vs_exp(t_sim: np.ndarray, y_sim: np.ndarray, t_exp: np.ndarray, y_exp: np.ndarray, t_min: float = 0.20, t_max: float = 1.00) -> float:
    mask = (t_exp >= t_min) & (t_exp <= min(t_max, float(t_sim[-1])))
    if mask.sum() < 3:
        return float("nan")
    te = t_exp[mask]
    ye = y_exp[mask]
    ys = np.interp(te, t_sim, y_sim)
    rmse = float(np.sqrt(np.mean((ys - ye) ** 2)))
    denom = float(np.mean(np.abs(ye)))
    return rmse / denom if denom > 1e-12 else float("nan")


def main() -> None:
    rates_exp = load_stubbs_rates()
    depth_exp = load_stubbs_curves("stubbs_2024_depth_curves.csv", "depth_mm")
    vol_exp = load_stubbs_curves("stubbs_2024_volume_curves.csv", "volume_cm3")

    # Stubbs (2024) Fig. 5.17 post-transient mean rates across h/D >= 50 (excluding 45D 40psia outlier)
    exp_mean_by_mdot = {}
    exp_std_by_mdot = {}
    for m in [5.2, 7.0, 8.5]:
        vals = [
            v17 for (mm, hd), (_, v17) in rates_exp.items()
            if abs(mm - m) < 0.05 and v17 is not None and not (abs(m - 7.0) < 0.05 and hd == 45)
        ]
        exp_mean_by_mdot[m] = float(np.mean(vals))
        exp_std_by_mdot[m] = float(np.std(vals))

    # Load all simulation runs
    run_names = [
        "mdot5p2_h55D", "mdot7p0_h55D", "mdot8p5_h55D",
        "mdot5p2_h70D", "mdot7p0_h70D", "mdot8p5_h70D",
        "mdot8p5_h25D", "mdot8p5_h40D", "mdot8p5_h80D",
        "conv_sph_coarse", "conv_sph_fine",
        "conv_cfd_coarse", "conv_cfd_fine",
        "ctrl_severed",
    ]
    sims = {name: load_sim_csv(name) for name in run_names}

    # ── Gate 1: Underexpanded sonic jet Mach-disk check (NPR = 3.5) ──────────
    ue = json.loads((OUT_DIR / "underexpanded_check.json").read_text())
    ue_prof = np.genfromtxt(OUT_DIR / "underexpanded_mach.csv", delimiter=",", names=True)
    g1_pass = (
        ue["m_max"] > 1.25
        and ue["rel_err"] <= 0.25
        and ue["n_nonphys"] == 0
        and ue["min_p_pa"] > 0.0
    )

    # ── Gate 2: Linear dV/dt = k * mdot + b scaling (Stubbs & Mehta Eq. 21 / Fig. 7) ──
    mdots = np.array([5.2, 7.0, 8.5])
    dvdt_h55 = np.array([mean_erosion_rate_cm3_s(sims[n], 0.20, 1.00)[0] for n in ["mdot5p2_h55D", "mdot7p0_h55D", "mdot8p5_h55D"]])
    dvdt_h70 = np.array([mean_erosion_rate_cm3_s(sims[n], 0.20, 1.00)[0] for n in ["mdot5p2_h70D", "mdot7p0_h70D", "mdot8p5_h70D"]])

    def lin_and_pow(x, y):
        slope, intercept = np.polyfit(x, y, 1)
        pred = slope * x + intercept
        ss_res = float(np.sum((y - pred) ** 2))
        ss_tot = float(np.sum((y - np.mean(y)) ** 2))
        r2 = 1.0 - ss_res / ss_tot if ss_tot > 1e-18 else 0.0
        p_exp = float(np.polyfit(np.log(x), np.log(np.maximum(y, 1e-12)), 1)[0]) if np.all(y > 0) else float("nan")
        return float(slope), float(intercept), float(r2), p_exp

    slope_55, intercept_55, r2_55, p_55 = lin_and_pow(mdots, dvdt_h55)
    slope_70, intercept_70, r2_70, p_70 = lin_and_pow(mdots, dvdt_h70)
    exp_arr = np.array([exp_mean_by_mdot[m] for m in mdots])
    slope_exp, intercept_exp, r2_exp, p_exp = lin_and_pow(mdots, exp_arr)
    slope_err_55 = abs(slope_55 - slope_exp) / slope_exp
    slope_err_70 = abs(slope_70 - slope_exp) / slope_exp
    mono_55 = bool(0.0 < dvdt_h55[0] < dvdt_h55[1] < dvdt_h55[2])
    mono_70 = bool(0.0 < dvdt_h70[0] < dvdt_h70[1] < dvdt_h70[2])
    exp_passes_g2 = bool(
        (0.0 < exp_arr[0] < exp_arr[1] < exp_arr[2])
        and r2_exp >= 0.90
        and abs(slope_exp - slope_exp) / slope_exp <= 0.50
    )
    g2_pass = (
        mono_55 and mono_70
        and r2_55 >= 0.90 and r2_70 >= 0.90
        and slope_err_55 <= 0.50 and slope_err_70 <= 0.50
    )

    # ── Gate 3: Absolute dV/dt within ±50% of Stubbs (2024) Fig. 5.17 ────────
    rel_errs_55 = [abs(dvdt_h55[i] - exp_mean_by_mdot[m]) / exp_mean_by_mdot[m] for i, m in enumerate(mdots)]
    rel_errs_70 = [abs(dvdt_h70[i] - exp_mean_by_mdot[m]) / exp_mean_by_mdot[m] for i, m in enumerate(mdots)]
    g3_pass = all(e <= 0.50 for e in rel_errs_55 + rel_errs_70)

    # ── Gate 4: d(t) & V(t) vs Stubbs (2024) Figs. 5.1 & 5.13 + log fit ──────
    d_rmse_55 = rel_rmse_vs_exp(sims["mdot8p5_h55D"]["t_s"], sims["mdot8p5_h55D"]["depth_m"] * 1e3, *depth_exp[(8.5, 55)])
    d_rmse_70 = rel_rmse_vs_exp(sims["mdot8p5_h70D"]["t_s"], sims["mdot8p5_h70D"]["depth_m"] * 1e3, *depth_exp[(8.5, 70)])
    v_rmse_55 = rel_rmse_vs_exp(sims["mdot8p5_h55D"]["t_s"], sims["mdot8p5_h55D"]["volume_m3"] * 1e6, *vol_exp[(8.5, 55)])
    v_rmse_70 = rel_rmse_vs_exp(sims["mdot8p5_h70D"]["t_s"], sims["mdot8p5_h70D"]["volume_m3"] * 1e6, *vol_exp[(8.5, 70)])
    a55, b55, r2_log_55 = fit_log_depth(sims["mdot8p5_h55D"]["t_s"], sims["mdot8p5_h55D"]["depth_m"] * 1e3)
    a70, b70, r2_log_70 = fit_log_depth(sims["mdot8p5_h70D"]["t_s"], sims["mdot8p5_h70D"]["depth_m"] * 1e3)
    g4_pass = (
        d_rmse_55 <= 0.35 and d_rmse_70 <= 0.35
        and v_rmse_55 <= 0.50 and v_rmse_70 <= 0.50
        and r2_log_55 >= 0.85 and r2_log_70 >= 0.85
    )

    # ── Gate 5: Nozzle height sweep h/D = 25, 40, 55, 70, 80 at 8.5 g/s ──────
    hds = [25, 40, 55, 70, 80]
    hd_runs = ["mdot8p5_h25D", "mdot8p5_h40D", "mdot8p5_h55D", "mdot8p5_h70D", "mdot8p5_h80D"]
    t_cmp_hd = min(float(sims[n]["t_s"][-1]) for n in hd_runs)
    d_hd_mm = [float(np.interp(t_cmp_hd, sims[n]["t_s"], sims[n]["depth_m"] * 1e3)) for n in hd_runs]
    dvdt_hd = [mean_erosion_rate_cm3_s(sims[n], 0.20, t_cmp_hd)[0] for n in hd_runs]
    mono_hd_depth = all(d_hd_mm[i] > d_hd_mm[i + 1] for i in range(len(hds) - 1))
    dvdt_visc = np.array(dvdt_hd[2:])  # 55D, 70D, 80D
    cv_visc = float(np.std(dvdt_visc) / max(np.mean(dvdt_visc), 1e-12))
    g5_pass = mono_hd_depth and (cv_visc <= 0.35)

    # ── Gate 6: SPH & CFD resolution convergence & mass conservation ─────────
    conv_runs = ["conv_sph_coarse", "mdot8p5_h55D", "conv_sph_fine", "conv_cfd_coarse", "conv_cfd_fine"]
    t_conv = min(0.60, *(float(sims[n]["t_s"][-1]) for n in conv_runs))
    d_sph_c = float(np.interp(t_conv, sims["conv_sph_coarse"]["t_s"], sims["conv_sph_coarse"]["depth_m"] * 1e3))
    d_sph_m = float(np.interp(t_conv, sims["mdot8p5_h55D"]["t_s"], sims["mdot8p5_h55D"]["depth_m"] * 1e3))
    d_sph_f = float(np.interp(t_conv, sims["conv_sph_fine"]["t_s"], sims["conv_sph_fine"]["depth_m"] * 1e3))
    d_cfd_c = float(np.interp(t_conv, sims["conv_cfd_coarse"]["t_s"], sims["conv_cfd_coarse"]["depth_m"] * 1e3))
    d_cfd_f = float(np.interp(t_conv, sims["conv_cfd_fine"]["t_s"], sims["conv_cfd_fine"]["depth_m"] * 1e3))
    sph_diff = abs(d_sph_f - d_sph_m) / max(d_sph_m, 1e-9)
    cfd_diff = abs(d_cfd_f - d_sph_m) / max(d_sph_m, 1e-9)
    per_run_mass = {n: float(np.max(sims[n]["rel_mass_err"])) for n in run_names}
    max_mass_err = max(per_run_mass.values())
    g6_pass = (sph_diff <= 0.25) and (cfd_diff <= 0.25) and (max_mass_err <= 1e-12)

    # ── Gate 7: Severed-drag negative control ────────────────────────────────
    ctrl = sims["ctrl_severed"]
    ctrl_d_max_mm = float(np.max(ctrl["depth_m"]) * 1e3)
    ctrl_max_eroded = int(np.max(ctrl["n_eroded"]))
    g7_pass = (ctrl_d_max_mm < 1.0) and (ctrl_max_eroded == 0)

    summary = {
        "gates": {
            "gate1_underexpanded_mach_disk": {
                "pass": g1_pass,
                **ue,
                "band": "M_max > 1.25, |x_M/D_eff - ref|/ref <= 25%, n_nonphys == 0",
            },
            "gate2_mdot_scaling": {
                "pass": g2_pass,
                "mdot_gs": mdots.tolist(),
                "dvdt_h55_cm3_s": dvdt_h55.tolist(),
                "dvdt_h70_cm3_s": dvdt_h70.tolist(),
                "pos_mono_h55": mono_55,
                "pos_mono_h70": mono_70,
                "r2_lin_h55": r2_55,
                "r2_lin_h70": r2_70,
                "slope_lin_h55_cm3_per_g": slope_55,
                "slope_lin_h70_cm3_per_g": slope_70,
                "slope_lin_exp_cm3_per_g": slope_exp,
                "slope_rel_err_h55": slope_err_55,
                "slope_rel_err_h70": slope_err_70,
                "mdot_thresh_h55_gs": -intercept_55 / slope_55 if abs(slope_55) > 1e-12 else float("nan"),
                "mdot_thresh_h70_gs": -intercept_70 / slope_70 if abs(slope_70) > 1e-12 else float("nan"),
                "mdot_thresh_exp_gs": -intercept_exp / slope_exp,
                "p_pow_h55_diag": p_55,
                "p_pow_h70_diag": p_70,
                "exp_r2_lin": r2_exp,
                "exp_p_pow_diag": p_exp,
                "exp_passes_gate2": exp_passes_g2,
                "band": "0 < dV/dt(5.2) < dV/dt(7.0) < dV/dt(8.5), linear R^2 >= 0.90, |k - k_exp|/k_exp <= 50% (Stubbs & Mehta Eq. 21 linear fit)",
            },
            "gate3_absolute_dvdt": {
                "pass": g3_pass,
                "exp_mean_cm3_s": exp_mean_by_mdot,
                "exp_std_cm3_s": exp_std_by_mdot,
                "rel_errs_h55": rel_errs_55,
                "rel_errs_h70": rel_errs_70,
                "band": "|dV/dt_sim - dV/dt_exp| / dV/dt_exp <= 50%",
            },
            "gate4_dt_vt_curves": {
                "pass": g4_pass,
                "d_rel_rmse_h55": d_rmse_55,
                "d_rel_rmse_h70": d_rmse_70,
                "v_rel_rmse_h55": v_rmse_55,
                "v_rel_rmse_h70": v_rmse_70,
                "log_fit_h55": {"a_mm": a55, "b_inv_s": b55, "r2": r2_log_55},
                "log_fit_h70": {"a_mm": a70, "b_inv_s": b70, "r2": r2_log_70},
                "band": "d rel_RMSE <= 35%, V rel_RMSE <= 50%, log R^2 >= 0.85",
            },
            "gate5_height_sweep": {
                "pass": g5_pass,
                "h_over_d": hds,
                "t_cmp_s": t_cmp_hd,
                "depth_mm": d_hd_mm,
                "dvdt_cm3_s": dvdt_hd,
                "mono_depth": mono_hd_depth,
                "cv_dvdt_55_70_80": cv_visc,
                "band": "monotonic d(h/D) decrease, CV(dV/dt) <= 35% over h/D=55..80",
            },
            "gate6_convergence_and_mass": {
                "pass": g6_pass,
                "t_conv_s": t_conv,
                "d_sph_coarse_mm": d_sph_c,
                "d_sph_med_mm": d_sph_m,
                "d_sph_fine_mm": d_sph_f,
                "sph_fine_med_rel_diff": sph_diff,
                "d_cfd_coarse_mm": d_cfd_c,
                "d_cfd_fine_mm": d_cfd_f,
                "cfd_fine_med_rel_diff": cfd_diff,
                "max_rel_mass_err": max_mass_err,
                "per_run_max_rel_mass_err": per_run_mass,
                "band": "SPH & CFD fine-med <= 25%, max mass_err <= 1e-12",
            },
            "gate7_severed_drag_control": {
                "pass": g7_pass,
                "d_max_mm": ctrl_d_max_mm,
                "max_eroded": ctrl_max_eroded,
                "band": "d_max < 1.0 mm and max_eroded == 0",
            },
        },
        "overall_pass": all([g1_pass, g2_pass, g3_pass, g4_pass, g5_pass, g6_pass, g7_pass]),
    }

    for name, parts in {
        "gate2_mdot_scaling": "slope at 55 D, R^2 at 70 D, monotonic order at both",
        "gate4_dt_vt_curves": "V(t) at 55 D",
        "gate5_height_sweep": "CV of dV/dt over 55-80 D",
        "gate6_convergence_and_mass": "SPH and CFD convergence",
    }.items():
        summary["gates"][name] = withdraw_parts(summary["gates"][name], parts)

    (ROOT / "results_summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    # ── Plot 1: Underexpanded sonic jet centerline Mach profile (Gate 1) ─────
    fig, ax = plt.subplots(figsize=(7.0, 4.3))
    ax.plot(ue_prof["s_over_deff"], ue_prof["mach"], "b-o", ms=3.5, lw=1.8, label=f"SPH-CFD Euler (HLLC+Minmod, NPR={ue['npr']:.1f})")
    ax.axhline(1.0, color="0.4", ls="--", lw=1.0, label="Sonic (M = 1)")
    xref = ue["xm_ref_crist_ashkenas"]
    ax.axvspan(0.75 * xref, 1.25 * xref, color="tab:green", alpha=0.18, label=f"Crist/Ashkenas ±25% ({xref:.2f} D)")
    ax.axvline(ue["xm_over_deff"], color="tab:red", ls=":", lw=1.6, label=f"Measured x_M/D_eff = {ue['xm_over_deff']:.2f}")
    ax.set_xlabel("Axial distance downstream of sonic exit, $s / D_{\\mathrm{eff}}$")
    ax.set_ylabel("Centerline Mach number $M$")
    ax.set_title(f"Gate 1: Underexpanded Sonic Jet Check (NPR = {ue['npr']:.1f}, M_max = {ue['m_max']:.2f})")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8.5)
    fig.tight_layout()
    fig.savefig(PLOTS_DIR / "underexpanded_mach_disk.png", dpi=180)
    plt.close(fig)

    # ── Plot 2: Erosion rate vs mass flow rate (Gates 2 & 3) ─────────────────
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.5))
    exp_y = np.array([exp_mean_by_mdot[m] for m in mdots])
    exp_s = np.array([exp_std_by_mdot[m] for m in mdots])
    ax1.fill_between(mdots, 0.5 * exp_y, 1.5 * exp_y, color="tab:gray", alpha=0.22, label="Stubbs (2024) ±50% band")
    ax1.errorbar(mdots, exp_y, yerr=exp_s, fmt="ks-", lw=1.8, capsize=4, label="Stubbs (2024) Fig. 5.17 (h/D=40–80)")
    ax1.plot(mdots, dvdt_h55, "o-", color="tab:blue", lw=1.8, label=f"SPH-CFD h/D=55 (R²={r2_55:.3f}, k={slope_55:.1f})")
    ax1.plot(mdots, dvdt_h70, "s--", color="tab:orange", lw=1.8, label=f"SPH-CFD h/D=70 (R²={r2_70:.3f}, k={slope_70:.1f})")
    ax1.set_xlabel("Nozzle mass flow rate $\\dot{m}$ [g/s]")
    ax1.set_ylabel("Mean volumetric erosion rate $\\dot{V}$ [cm³/s]")
    ax1.set_title("Absolute Erosion Rate vs. Mass Flow Rate")
    ax1.grid(True, alpha=0.3)
    ax1.legend(fontsize=8)

    dm_grid = np.linspace(0.0, 3.6, 50)
    ax2.fill_between(
        dm_grid,
        0.5 * slope_exp * dm_grid,
        1.5 * slope_exp * dm_grid,
        color="tab:green",
        alpha=0.14,
        label=f"Gate 2 linear slope band k ∈ [0.5, 1.5] k_exp ({slope_exp:.1f} cm³/g)",
    )
    ax2.plot(dm_grid, slope_exp * dm_grid, "k:", lw=1.4, label=f"Stubbs linear fit (k={slope_exp:.1f}, R²={r2_exp:.3f})")
    ax2.plot(mdots - mdots[0], exp_y - exp_y[0], "ks-", lw=1.6, label="Stubbs (2024) Fig. 5.17")
    ax2.plot(mdots - mdots[0], dvdt_h55 - dvdt_h55[0], "o-", color="tab:blue", lw=1.8, label=f"SPH-CFD h/D=55 (k={slope_55:.1f}, err={slope_err_55*100:.0f}%)")
    ax2.plot(mdots - mdots[0], dvdt_h70 - dvdt_h70[0], "s--", color="tab:orange", lw=1.8, label=f"SPH-CFD h/D=70 (k={slope_70:.1f}, err={slope_err_70*100:.0f}%)")
    ax2.set_xlabel("Incremental mass flow rate $\\dot{m} - 5.2$ [g/s]")
    ax2.set_ylabel("Incremental erosion rate $\\dot{V}(\\dot{m}) - \\dot{V}(5.2)$ [cm³/s]")
    ax2.set_title("Linear Mass-Flow Scaling (Stubbs & Mehta Eq. 21)")
    ax2.grid(True, alpha=0.3)
    ax2.legend(fontsize=7.5)
    fig.tight_layout()
    stamp_withdrawn(fig, "every simulated point (see README)", above=True)
    fig.savefig(PLOTS_DIR / "mdot_scaling_vs_stubbs.png", dpi=180, bbox_inches="tight")
    plt.close(fig)

    # ── Plot 3: Time-resolved d(t) and V(t) vs Stubbs (2024) (Gate 4) ────────
    fig, axes = plt.subplots(2, 2, figsize=(11.0, 8.0), sharex=True)
    colors = {5.2: "tab:blue", 7.0: "tab:orange", 8.5: "tab:red"}
    for col_i, hd in enumerate([55, 70]):
        ax_d = axes[0, col_i]
        ax_v = axes[1, col_i]
        for m, tag_m in [(5.2, "5p2"), (7.0, "7p0"), (8.5, "8p5")]:
            c = colors[m]
            sim = sims[f"mdot{tag_m}_h{hd}D"]
            te_d, ye_d = depth_exp[(m, hd)]
            te_v, ye_v = vol_exp[(m, hd)]
            m_d = te_d <= 1.05
            m_v = te_v <= 1.05
            ax_d.plot(te_d[m_d], ye_d[m_d], ".", color=c, alpha=0.45, ms=4, label=f"Stubbs {m} g/s")
            ax_d.plot(sim["t_s"], sim["depth_m"] * 1e3, "-", color=c, lw=1.8, label=f"Sim {m} g/s")
            ax_v.plot(te_v[m_v], ye_v[m_v], ".", color=c, alpha=0.45, ms=4)
            ax_v.plot(sim["t_s"], sim["volume_m3"] * 1e6, "-", color=c, lw=1.8)
        ax_d.set_title(f"Crater Depth $d(t)$ at $h/D = {hd}$")
        ax_d.set_ylabel("Depth $d$ [mm]")
        ax_d.grid(True, alpha=0.3)
        if col_i == 0:
            ax_d.legend(fontsize=7.5, ncol=2)
        ax_v.set_title(f"Crater Volume $V(t)$ at $h/D = {hd}$")
        ax_v.set_xlabel("Time $t$ [s]")
        ax_v.set_ylabel("Volume $V$ [cm³]")
        ax_v.grid(True, alpha=0.3)
    fig.tight_layout()
    stamp_withdrawn(fig, "every simulated curve (see README)", above=True)
    fig.savefig(PLOTS_DIR / "crater_dt_vt_vs_stubbs.png", dpi=180, bbox_inches="tight")
    plt.close(fig)

    # ── Plot 4: Height sweep, resolution convergence, and negative control ───
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.5, 4.3))
    d_hd_05_mm = [float(np.interp(0.50, sims[n]["t_s"], sims[n]["depth_m"] * 1e3)) for n in hd_runs]
    ax1.plot(hds, d_hd_05_mm, "o-", color="tab:blue", lw=1.8, label="Depth at t=0.50s [mm]")
    ax1.plot(hds, d_hd_mm, "v:", color="tab:cyan", lw=1.4, label=f"Depth at t={t_cmp_hd:.2f}s (floor)")
    ax1_r = ax1.twinx()
    ax1_r.plot(hds, dvdt_hd, "s--", color="tab:red", lw=1.6, label="Sim dV/dt [cm³/s]")
    exp_hd_y = [rates_exp.get((8.5, h), (None, None))[0] for h in hds]
    exp_hd_x = [h for h, v in zip(hds, exp_hd_y) if v is not None]
    exp_hd_v = [v for v in exp_hd_y if v is not None]
    ax1_r.plot(exp_hd_x, exp_hd_v, "k^:", lw=1.4, label="Stubbs Fig. 5.16 (0–2s)")
    ax1.set_xlabel("Nozzle stand-off $h/D$")
    ax1.set_ylabel("Crater depth [mm]", color="tab:blue")
    ax1_r.set_ylabel("Mean erosion rate [cm³/s]", color="tab:red")
    ax1.set_title("Gate 5: Height Sweep (8.5 g/s)")
    ax1.grid(True, alpha=0.3)
    h1, l1 = ax1.get_legend_handles_labels()
    h2, l2 = ax1_r.get_legend_handles_labels()
    ax1.legend(h1 + h2, l1 + l2, fontsize=7.5, loc="upper right")

    ax2.plot([10.0, 8.0, 6.5], [d_sph_c, d_sph_m, d_sph_f], "o-", color="tab:blue", lw=1.8, label=f"SPH sp [mm] (Δ={sph_diff*100:.1f}%)")
    ax2.set_xlabel("SPH spacing [mm]")
    ax2.set_ylabel(f"Crater depth at t={t_conv:.1f}s [mm]")
    ax2.invert_xaxis()
    ax2_t = ax2.twiny()
    ax2_t.plot([16, 24, 32], [d_cfd_c, d_sph_m, d_cfd_f], "s--", color="tab:orange", lw=1.8, label=f"CFD nx (Δ={cfd_diff*100:.1f}%)")
    ax2_t.set_xlabel("CFD horizontal cells $n_x$", color="tab:orange")
    ax2.set_title("Gate 6: Resolution Convergence")
    ax2.grid(True, alpha=0.3)
    h1, l1 = ax2.get_legend_handles_labels()
    h2, l2 = ax2_t.get_legend_handles_labels()
    ax2.legend(h1 + h2, l1 + l2, fontsize=7.5, loc="lower right")

    ax3.plot(sims["mdot8p5_h55D"]["t_s"], sims["mdot8p5_h55D"]["depth_m"] * 1e3, "r-", lw=1.8, label="Coupled (8.5 g/s, 55D)")
    ax3.plot(ctrl["t_s"], ctrl["depth_m"] * 1e3, "k--", lw=1.8, label=f"Severed drag (max={ctrl_d_max_mm:.3f} mm)")
    ax3.axhline(1.0, color="tab:green", ls=":", lw=1.2, label="Gate 7 limit (1.0 mm)")
    ax3.set_xlabel("Time $t$ [s]")
    ax3.set_ylabel("Crater depth [mm]")
    ax3.set_title("Gate 7: Severed-Drag Negative Control")
    ax3.grid(True, alpha=0.3)
    ax3.legend(fontsize=8)

    fig.tight_layout()
    stamp_withdrawn(fig, "height sweep and convergence (see README)", above=True)
    fig.savefig(PLOTS_DIR / "height_sweep_and_convergence.png", dpi=180, bbox_inches="tight")
    plt.close(fig)

    # Print crisp PASS/FAIL summary
    print("=== bench_stubbs_sonic PASS/FAIL Summary ===")
    for k, v in summary["gates"].items():
        note = f" (withdrawn: {v['withdrawn_parts']})" if "withdrawn_parts" in v else ""
        print(f"  [{verdict(v)}] {k}{note}")
    print(f"  OVERALL: {'PASS' if summary['overall_pass'] else 'FAIL'}")


if __name__ == "__main__":
    main()
