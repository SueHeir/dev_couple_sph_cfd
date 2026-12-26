#!/usr/bin/env python3
"""Post-processing, validation gate evaluation, plots, and 1080p MP4 renderer
for `bench_rocket_landing` (dev_couple_sph_cfd PSI headline demo).

Produces:
  - plots/rocket_landing_1080p.mp4   (1920x1080, 24 fps full descent + plume + crater + touchdown)
  - plots/crater_closeup_1080p.mp4   (1920x1080, 24 fps close-up of crater, ejecta & footpad penetration)
  - plots/rocket_landing_keyframes.png
  - plots/stage_a_crater_and_scaling.png
  - plots/resolution_convergence_and_gates.png
  - plots/stage_b_twoway_offset.png
  - results_summary.json
"""

import argparse
import csv
import glob
import json
import math
import os
import subprocess
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
import numpy as np
from scipy.optimize import curve_fit

ROOT = Path(__file__).resolve().parent
OUT_DIR = ROOT / "out"
PLOTS_DIR = ROOT / "plots"
PLOTS_DIR.mkdir(parents=True, exist_ok=True)
H_BED = 0.50


sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from _common import PLUME_WITHDRAWAL, load_csv, mark_withdrawn, stamp_withdrawn, verdict


def load_json(path: Path):
    if not path.exists():
        return None
    with open(path, "r") as f:
        return json.load(f)


def metzger_log(t, a, b):
    return a * np.log(np.maximum(b * t + 1.0, 1e-12))


def fit_metzger_depth(t, d, t_td=0.60):
    """Fit Metzger d(t) = a * ln(b * (t - t0) + 1) over the active crater-growth window (d >= 1 cm)."""
    mask = (t <= t_td + 1e-9) & (d >= 0.01)
    if np.sum(mask) < 6:
        return None
    t_fit = t[mask]
    d_fit = d[mask]
    t0 = t_fit[0]
    dt = t_fit - t0
    try:
        popt, _ = curve_fit(
            metzger_log,
            dt,
            d_fit,
            p0=[max(float(np.max(d_fit)) * 0.4, 0.01), 10.0],
            bounds=([1e-5, 0.05], [2.0, 500.0]),
            maxfev=10000,
        )
        a, b = float(popt[0]), float(popt[1])
        pred = metzger_log(dt, a, b)
        ss_res = float(np.sum((d_fit - pred) ** 2))
        ss_tot = float(np.sum((d_fit - np.mean(d_fit)) ** 2))
        r2 = 1.0 - ss_res / max(ss_tot, 1e-30)
        return {"a_m": a, "b_inv_s": b, "t_onset_s": float(t0), "r2": r2}
    except Exception:
        return None


def mean_vol_rate(t, v, t_td=0.60):
    mask = t <= t_td + 1e-9
    if np.sum(mask) < 2:
        return 0.0
    t_sub = t[mask]
    v_sub = v[mask]
    dt = t_sub[-1] - t_sub[0]
    if dt <= 0:
        return 0.0
    return float((v_sub[-1] - v_sub[0]) / dt)


def evaluate_gates():
    sa = load_csv(OUT_DIR / "stage_a_med.csv")
    sa_pe = load_csv(OUT_DIR / "stage_a_partial_erosion.csv")
    sa_1g = load_csv(OUT_DIR / "stage_a_earth1g.csv")
    cfd_c = load_csv(OUT_DIR / "stage_a_cfd_coarse.csv")
    cfd_f = load_csv(OUT_DIR / "stage_a_cfd_fine.csv")
    sph_c = load_csv(OUT_DIR / "stage_a_sph_coarse.csv")
    sph_f = load_csv(OUT_DIR / "stage_a_sph_fine.csv")
    sb = load_csv(OUT_DIR / "stage_b_offset.csv")
    sev = load_csv(OUT_DIR / "severed.csv")
    bud = load_json(OUT_DIR / "budget.json")
    mpi1 = load_json(OUT_DIR / "mpi_np1.json")
    mpi2 = load_json(OUT_DIR / "mpi_np2.json")
    mpi4 = load_json(OUT_DIR / "mpi_np4.json")

    summary = {"gates": {}, "context": {}}

    # Gate 1: Global mass/momentum/energy budgets including eroded grains & moving-IBM cover/uncover
    # Gates 1 and 4 leave out the withdrawn partial-erosion run.
    all_csv_runs = [
        ("stage_a_med", sa),
        ("stage_a_earth1g", sa_1g),
        ("stage_a_cfd_coarse", cfd_c),
        ("stage_a_cfd_fine", cfd_f),
        ("stage_a_sph_coarse", sph_c),
        ("stage_a_sph_fine", sph_f),
        ("stage_b_offset", sb),
        ("severed", sev),
    ]
    g1 = {"pass": False}
    if bud is not None and sa is not None:
        max_csv_merr = max(
            (float(np.max(d["rel_mass_err"])) for _, d in all_csv_runs if d is not None),
            default=0.0,
        )
        sa_merr = float(np.max(sa["rel_mass_err"]))
        sph_merr = max(float(bud["sph_mass_err"]), max_csv_merr)
        drag_sym = float(bud["drag_sym_err"])
        gas_merr = float(bud["gas_mass_closure"])
        gas_mom_err = float(bud["gas_mom_closure"])
        gas_e_err = float(bud["gas_energy_closure"])
        n_cov = int(bud["n_covered"])
        n_fresh = int(bud["n_fresh"])
        g1 = {
            "sph_mass_err_budget": float(bud["sph_mass_err"]),
            "sph_mass_err_stage_a": sa_merr,
            "sph_mass_err_all_runs": max_csv_merr,
            "drag_sym_err": drag_sym,
            "gas_mass_closure": gas_merr,
            "gas_mom_closure": gas_mom_err,
            "gas_energy_closure": gas_e_err,
            "n_covered": n_cov,
            "n_fresh": n_fresh,
            "mdot_sim": float(bud["mdot_sim"]),
            "mdot_ref": float(bud["mdot_ref"]),
            "thrust_sim": float(bud["thrust_sim"]),
            "thrust_ref": float(bud["thrust_ref"]),
            "energy_sim": float(bud["energy_sim"]),
            "energy_ref": float(bud["energy_ref"]),
            "pass": (
                sph_merr <= 1e-12
                and drag_sym <= 1e-12
                and gas_merr <= 1e-12
                and gas_mom_err <= 1e-12
                and gas_e_err <= 1e-12
                and n_cov > 0
                and n_fresh > 0
            ),
        }
    summary["gates"]["gate1_budgets"] = g1

    # Gate 2: Crater growth vs Metzger d = a ln(bt+1) and gravity scaling dV/dt ~ g^p
    g2 = {"pass": False}
    if sa is not None:
        fit = fit_metzger_depth(sa["t_s"], sa["depth_m"])
        d_td = float(np.interp(0.60, sa["t_s"], sa["depth_m"]))
        r_td = float(np.interp(0.60, sa["t_s"], sa["radius_m"]))
        v_td = float(np.interp(0.60, sa["t_s"], sa["volume_m3"]))
        dvdt_mars = mean_vol_rate(sa["t_s"], sa["volume_m3"])
        mask_post_sa = sa["t_s"] >= 0.60 - 1e-9
        f_post_max = float(np.max(sa["f_pad_z_n"][mask_post_sa])) if np.any(mask_post_sa) else 0.0
        g2 = {
            "d_at_td_m": d_td,
            "r_at_td_m": r_td,
            "v_at_td_m3": v_td,
            "d_final_m": float(sa["depth_m"][-1]),
            "r_final_m": float(sa["radius_m"][-1]),
            "v_final_m3": float(sa["volume_m3"][-1]),
            "floor_clearance_m": float(H_BED - np.max(sa["depth_m"])),
            "dvdt_mars_m3s": dvdt_mars,
            "metzger_fit": fit,
            "f_pad_max_n": float(np.max(sa["f_pad_z_n"])),
            "f_pad_post_td_max_n": f_post_max,
        }
        r2_ok = fit is not None and fit["r2"] >= 0.85
        grav_ok = True
        if sa_1g is not None:
            dvdt_earth = mean_vol_rate(sa_1g["t_s"], sa_1g["volume_m3"])
            d_td_1g = float(np.interp(0.60, sa_1g["t_s"], sa_1g["depth_m"]))
            if dvdt_mars > 0 and dvdt_earth > 0:
                p_exp = math.log(dvdt_earth / dvdt_mars) / math.log(9.81 / 3.73)
            else:
                p_exp = float("nan")
            g2["dvdt_earth_m3s"] = dvdt_earth
            g2["d_at_td_earth_m"] = d_td_1g
            g2["gravity_exponent_p"] = p_exp
            grav_ok = (d_td > d_td_1g) and (-1.50 <= p_exp <= -0.50)
        g2["pass"] = bool(r2_ok and grav_ok and (d_td > 0.01) and (g2["f_pad_max_n"] > 0.0))
    summary["gates"]["gate2_crater_scaling"] = g2

    # Gate 3: CFD & SPH resolution convergence of crater depth and radius (evaluated at common time)
    g3 = {"pass": False}
    if sa is not None and cfd_c is not None and cfd_f is not None and sph_c is not None and sph_f is not None:
        t_cfd = float(min(cfd_c["t_s"][-1], sa["t_s"][-1], cfd_f["t_s"][-1]))
        t_sph = float(min(sph_c["t_s"][-1], sa["t_s"][-1], sph_f["t_s"][-1]))
        d_m_c, r_m_c = float(np.interp(t_cfd, sa["t_s"], sa["depth_m"])), float(np.interp(t_cfd, sa["t_s"], sa["radius_m"]))
        d_cc, r_cc = float(np.interp(t_cfd, cfd_c["t_s"], cfd_c["depth_m"])), float(np.interp(t_cfd, cfd_c["t_s"], cfd_c["radius_m"]))
        d_cf, r_cf = float(np.interp(t_cfd, cfd_f["t_s"], cfd_f["depth_m"])), float(np.interp(t_cfd, cfd_f["t_s"], cfd_f["radius_m"]))
        d_m_s, r_m_s = float(np.interp(t_sph, sa["t_s"], sa["depth_m"])), float(np.interp(t_sph, sa["t_s"], sa["radius_m"]))
        d_sc, r_sc = float(np.interp(t_sph, sph_c["t_s"], sph_c["depth_m"])), float(np.interp(t_sph, sph_c["t_s"], sph_c["radius_m"]))
        d_sf, r_sf = float(np.interp(t_sph, sph_f["t_s"], sph_f["depth_m"])), float(np.interp(t_sph, sph_f["t_s"], sph_f["radius_m"]))
        cfd_dd = abs(d_cf - d_m_c) / max(d_m_c, 1e-9)
        cfd_dr = abs(r_cf - r_m_c) / max(r_m_c, 1e-9)
        sph_dd = abs(d_sf - d_m_s) / max(d_m_s, 1e-9)
        sph_dr = abs(r_sf - r_m_s) / max(r_m_s, 1e-9)
        n_eroded_t0_max = int(
            max(
                cfd_c["n_eroded"][0],
                sa["n_eroded"][0],
                cfd_f["n_eroded"][0],
                sph_c["n_eroded"][0],
                sph_f["n_eroded"][0],
            )
        )
        g3 = {
            "t_cmp_cfd_s": t_cfd,
            "t_cmp_sph_s": t_sph,
            "n_eroded_t0_max": n_eroded_t0_max,
            "cfd_d_cm": [d_cc * 100, d_m_c * 100, d_cf * 100],
            "cfd_r_cm": [r_cc * 100, r_m_c * 100, r_cf * 100],
            "sph_d_cm": [d_sc * 100, d_m_s * 100, d_sf * 100],
            "sph_r_cm": [r_sc * 100, r_m_s * 100, r_sf * 100],
            "cfd_rel_diff_d": cfd_dd,
            "cfd_rel_diff_r": cfd_dr,
            "sph_rel_diff_d": sph_dd,
            "sph_rel_diff_r": sph_dr,
            "pass": (
                t_cfd >= 0.60 - 1e-9
                and t_sph >= 0.60 - 1e-9
                and n_eroded_t0_max == 0
                and cfd_dd <= 0.25
                and cfd_dr <= 0.25
                and sph_dd <= 0.25
                and sph_dr <= 0.25
            ),
        }
    summary["gates"]["gate3_convergence"] = g3

    # Gate 4: Strict positivity across all runs
    min_rho = float("inf")
    min_p = float("inf")
    min_t = float("inf")
    n_checked = 0
    for _, d in all_csv_runs:
        if d is not None:
            min_rho = min(min_rho, float(np.min(d["min_rho"])))
            min_p = min(min_p, float(np.min(d["min_p"])))
            min_t = min(min_t, float(np.min(d["min_t"])))
            n_checked += 1
    if bud is not None:
        min_rho = min(min_rho, float(bud["min_rho"]))
        min_p = min(min_p, float(bud["min_p"]))
        min_t = min(min_t, float(bud["min_t"]))
        n_checked += 1
    summary["gates"]["gate4_positivity"] = {
        "n_runs_checked": n_checked,
        "min_rho": min_rho,
        "min_p": min_p,
        "min_t": min_t,
        "pass": (n_checked > 0 and min_rho > 0.0 and min_p > 0.0 and min_t > 0.0),
    }

    # Gate 5: MPI rank-count invariance
    g5 = {"pass": False}
    if mpi1 is not None and mpi2 is not None and mpi4 is not None:
        keys = ["m_gas", "pz_gas", "e_gas", "noz_m", "noz_pz", "f_drag_z", "f_pgrad_z"]
        max_rel = 0.0
        per_key = {}
        for k in keys:
            v1 = float(mpi1[k])
            denom = max(abs(v1), 1e-15)
            d2 = abs(float(mpi2[k]) - v1) / denom
            d4 = abs(float(mpi4[k]) - v1) / denom
            per_key[k] = {"np2_rel": d2, "np4_rel": d4}
            max_rel = max(max_rel, d2, d4)
        g5 = {
            "max_rel_diff": max_rel,
            "per_metric": per_key,
            "pass": max_rel <= 1e-11,
        }
    summary["gates"]["gate5_mpi_invariance"] = g5

    # Negative control: severed drag
    if sev is not None:
        mask_pre = sev["t_s"] <= 0.60 + 1e-9
        d_pre = float(np.max(sev["depth_m"][mask_pre]))
        summary["gates"]["negative_control_severed"] = {
            "d_pre_td_m": d_pre,
            "pass": d_pre < 0.01,
        }

    # Stage B stretch: two-way vehicle dynamics + lateral offset
    if sb is not None:
        mask_post = sb["t_s"] >= 0.60 - 1e-9
        v_post = sb["v_lander_ms"][mask_post]
        v_td = float(v_post[0])
        v_peak_down = float(np.min(v_post))
        v_peak_up = float(np.max(v_post))
        v_end = float(v_post[-1])
        f_max = float(np.max(sb["f_pad_z_n"]))
        f_end = float(sb["f_pad_z_n"][-1])
        z_min = float(np.min(sb["z_pad_m"]))
        z_end = float(sb["z_pad_m"][-1])
        lander_weight = 35.0 * 3.73
        summary["gates"]["stage_b_twoway_offset"] = {
            "v_at_td_ms": v_td,
            "v_peak_down_ms": v_peak_down,
            "v_peak_up_ms": v_peak_up,
            "v_final_ms": v_end,
            "f_pad_max_n": f_max,
            "f_pad_final_n": f_end,
            "lander_weight_n": lander_weight,
            "z_pad_min_m": z_min,
            "z_pad_final_m": z_end,
            "d_final_m": float(sb["depth_m"][-1]),
            "pass": (
                f_max > lander_weight
                and v_end > v_peak_down
                and abs(v_end) < 0.05
                and f_end > 0.5 * lander_weight
            ),
        }

    # Opt-in continuous partial-parcel Shields erosion (Stage A)
    if sa_pe is not None:
        fit_pe = fit_metzger_depth(sa_pe["t_s"], sa_pe["depth_m"])
        d_td_pe = float(np.interp(0.60, sa_pe["t_s"], sa_pe["depth_m"]))
        r_td_pe = float(np.interp(0.60, sa_pe["t_s"], sa_pe["radius_m"]))
        v_td_pe = float(np.interp(0.60, sa_pe["t_s"], sa_pe["volume_m3"]))
        mask_post_pe = sa_pe["t_s"] >= 0.60 - 1e-9
        f_post_pe = float(np.max(sa_pe["f_pad_z_n"][mask_post_pe])) if np.any(mask_post_pe) else 0.0
        merr_pe = float(np.max(sa_pe["rel_mass_err"]))
        min_rho_pe = float(np.min(sa_pe["min_rho"]))
        min_p_pe = float(np.min(sa_pe["min_p"]))
        min_t_pe = float(np.min(sa_pe["min_t"]))
        r2_pe_ok = fit_pe is not None and fit_pe["r2"] >= 0.85
        summary["gates"]["partial_erosion_opt_in"] = mark_withdrawn({
            "d_at_td_m": d_td_pe,
            "r_at_td_m": r_td_pe,
            "v_at_td_m3": v_td_pe,
            "d_final_m": float(sa_pe["depth_m"][-1]),
            "r_final_m": float(sa_pe["radius_m"][-1]),
            "v_final_m3": float(sa_pe["volume_m3"][-1]),
            "floor_clearance_m": float(H_BED - np.max(sa_pe["depth_m"])),
            "metzger_fit": fit_pe,
            "f_pad_post_td_max_n": f_post_pe,
            "rel_mass_err": merr_pe,
            "min_rho": min_rho_pe,
            "min_p": min_p_pe,
            "min_t": min_t_pe,
            "pass": bool(
                merr_pe <= 1e-12
                and min_rho_pe > 0.0
                and min_p_pe > 0.0
                and min_t_pe > 0.0
                and r2_pe_ok
                and d_td_pe > 0.01
                and f_post_pe > 0.0
            ),
        })

    for name in ("gate2_crater_scaling", "gate3_convergence", "stage_b_twoway_offset"):
        if name in summary["gates"]:
            summary["gates"][name] = mark_withdrawn(summary["gates"][name], PLUME_WITHDRAWAL)

    # Mission-scale context (never pass/fail)
    summary["context"] = {
        "msl_goulburn_m3": 1.09e-2,
        "msl_burnside_m3": 5.38e-2,
        "insight_diam_m": 0.533,
        "insight_depth_m": 0.178,
        "msl_erosion_onset_alt_m": 70.0,
        "m2020_erosion_onset_alt_m": 64.0,
    }

    with open(ROOT / "results_summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    return summary


# ─── Plot Generators ─────────────────────────────────────────────────────────

def plot_stage_a_and_scaling(summary):
    sa = load_csv(OUT_DIR / "stage_a_med.csv")
    sa_pe = load_csv(OUT_DIR / "stage_a_partial_erosion.csv")
    sa_1g = load_csv(OUT_DIR / "stage_a_earth1g.csv")
    if sa is None:
        return

    fig, axes = plt.subplots(2, 2, figsize=(12, 8.5), dpi=160)
    t = sa["t_s"]

    # (0,0) Crater depth + Metzger logarithmic fit
    ax = axes[0, 0]
    ax.plot(t, sa["depth_m"] * 100, color="#1f77b4", lw=2.2, label="Stage A (Mars 3.73 m/s²)")
    if sa_pe is not None:
        ax.plot(
            sa_pe["t_s"], sa_pe["depth_m"] * 100, color="#9467bd", lw=2.0, ls="-.",
            label="Stage A + Partial-Parcel Shields",
        )
    fit = summary["gates"]["gate2_crater_scaling"].get("metzger_fit")
    if fit is not None:
        tf = np.linspace(fit["t_onset_s"], 0.60, 120)
        df = metzger_log(tf - fit["t_onset_s"], fit["a_m"], fit["b_inv_s"])
        ax.plot(
            tf, df * 100, "--", color="#d62728", lw=2.0,
            label=f"Metzger fit: a={fit['a_m']*100:.2f} cm, b={fit['b_inv_s']:.1f}/s (R²={fit['r2']:.3f})",
        )
    if sa_1g is not None:
        ax.plot(sa_1g["t_s"], sa_1g["depth_m"] * 100, color="#2ca02c", lw=1.8, label="Earth 9.81 m/s²")
    ax.axvline(0.60, color="#555", ls=":", lw=1.3, label="Touchdown / MECO (0.60 s)")
    ax.set_xlabel("Time t [s]")
    ax.set_ylabel("Crater depth d [cm]")
    ax.set_title("Crater Depth Growth vs Metzger d = a ln(bt + 1)")
    ax.legend(fontsize=8.5)
    ax.grid(alpha=0.3)

    # (0,1) Crater radius & volume
    ax = axes[0, 1]
    ax.plot(t, sa["radius_m"] * 100, color="#ff7f0e", lw=2.2, label="Crater radius R [cm]")
    if sa_pe is not None:
        ax.plot(sa_pe["t_s"], sa_pe["radius_m"] * 100, color="#ff7f0e", lw=1.6, ls=":", label="R (Partial Shields)")
    ax2 = ax.twinx()
    ax2.plot(t, sa["volume_m3"] * 1e6, color="#9467bd", lw=2.0, ls="--", label="Crater volume V [cm³]")
    if sa_pe is not None:
        ax2.plot(sa_pe["t_s"], sa_pe["volume_m3"] * 1e6, color="#8c564b", lw=1.6, ls=":", label="V (Partial Shields)")
    ax.axvline(0.60, color="#555", ls=":", lw=1.3)
    ax.set_xlabel("Time t [s]")
    ax.set_ylabel("Crater radius R [cm]", color="#ff7f0e")
    ax2.set_ylabel("Crater volume V [cm³]", color="#9467bd")
    ax.set_title("Crater Radius & Excavated Volume")
    ax.grid(alpha=0.3)

    # (1,0) Lander altitude & velocity profile
    ax = axes[1, 0]
    ax.plot(t, sa["z_pad_m"], color="#1f77b4", lw=2.2, label="Footpad bottom z_pad [m]")
    ax.plot(t, sa["z_nozzle_m"], color="#d62728", lw=1.8, ls="--", label="Nozzle exit z_nozzle [m]")
    ax.axhline(0.0, color="#8c564b", lw=1.2, ls="-.", label="Initial regolith surface")
    ax.axvline(0.60, color="#555", ls=":", lw=1.3)
    ax.set_xlabel("Time t [s]")
    ax.set_ylabel("Altitude z [m]")
    ax.set_title("Prescribed Terminal Descent Trajectory (Stage A)")
    ax.legend(fontsize=8.5)
    ax.grid(alpha=0.3)

    # (1,1) Footpad vertical bed reaction force & eroded grain count
    ax = axes[1, 1]
    ax.plot(t, sa["f_pad_z_n"], color="#e377c2", lw=2.2, label="Footpad reaction F_z [N]")
    ax2 = ax.twinx()
    ax2.plot(t, sa["n_eroded"], color="#17becf", lw=1.8, ls="--", label="Eroded / airborne parcels")
    ax.axvline(0.60, color="#555", ls=":", lw=1.3)
    ax.set_xlabel("Time t [s]")
    ax.set_ylabel("Footpad bed reaction F_z [N]", color="#e377c2")
    ax2.set_ylabel("Eroded SPH parcels", color="#17becf")
    ax.set_title("Footpad Touchdown Reaction & Ejecta Mobilization")
    ax.grid(alpha=0.3)

    fig.suptitle("Stage A: Descending Rocket Plume–Regolith Cratering & Footpad Touchdown", fontsize=13, fontweight="bold")
    fig.tight_layout()
    stamp_withdrawn(fig, "every crater and footpad curve (see README)", above=True)
    fig.savefig(PLOTS_DIR / "stage_a_crater_and_scaling.png", dpi=160, bbox_inches="tight")
    plt.close(fig)


def plot_convergence_and_gates(summary):
    sa = load_csv(OUT_DIR / "stage_a_med.csv")
    cfd_c = load_csv(OUT_DIR / "stage_a_cfd_coarse.csv")
    cfd_f = load_csv(OUT_DIR / "stage_a_cfd_fine.csv")
    sph_c = load_csv(OUT_DIR / "stage_a_sph_coarse.csv")
    sph_f = load_csv(OUT_DIR / "stage_a_sph_fine.csv")
    sev = load_csv(OUT_DIR / "severed.csv")
    if sa is None:
        return

    fig, axes = plt.subplots(1, 3, figsize=(14, 4.6), dpi=160)

    # CFD convergence
    ax = axes[0]
    if cfd_c is not None:
        ax.plot(cfd_c["t_s"], cfd_c["depth_m"] * 100, "--", lw=1.8, label="CFD Coarse (18×18×27)")
    ax.plot(sa["t_s"], sa["depth_m"] * 100, lw=2.2, label="CFD Medium (24×24×36)")
    if cfd_f is not None:
        ax.plot(cfd_f["t_s"], cfd_f["depth_m"] * 100, "-.", lw=2.0, label="CFD Fine (30×30×45)")
    ax.axvline(0.60, color="#555", ls=":", lw=1.2)
    ax.set_xlabel("Time t [s]")
    ax.set_ylabel("Crater depth d [cm]")
    ax.set_title("Gate 3a: CFD Grid Convergence")
    ax.legend(fontsize=8.5)
    ax.grid(alpha=0.3)

    # SPH convergence + severed negative control
    ax = axes[1]
    if sph_c is not None:
        ax.plot(sph_c["t_s"], sph_c["depth_m"] * 100, "--", lw=1.8, label="SPH Coarse (sp=4.5 cm)")
    ax.plot(sa["t_s"], sa["depth_m"] * 100, lw=2.2, label="SPH Medium (sp=3.6 cm)")
    if sph_f is not None:
        ax.plot(sph_f["t_s"], sph_f["depth_m"] * 100, "-.", lw=2.0, label="SPH Fine (sp=3.0 cm)")
    if sev is not None:
        ax.plot(sev["t_s"], sev["depth_m"] * 100, color="#d62728", lw=1.8, ls=":", label="Severed Drag (Zero)")
    ax.axvline(0.60, color="#555", ls=":", lw=1.2)
    ax.set_xlabel("Time t [s]")
    ax.set_ylabel("Crater depth d [cm]")
    ax.set_title("Gate 3b: SPH Resolution & Negative Control")
    ax.legend(fontsize=8.5)
    ax.grid(alpha=0.3)

    # Gate 5 MPI & Gate 1 Budget bar summary (log scale)
    ax = axes[2]
    g1 = summary["gates"].get("gate1_budgets", {})
    g5 = summary["gates"].get("gate5_mpi_invariance", {})
    labels = ["SPH\nMass", "Gas\nMass", "Gas\nMom", "Gas\nEnergy", "Drag\nSym", "MPI\n1/2/4"]
    vals = [
        max(g1.get("sph_mass_err_all_runs", 1e-16), 1e-16),
        max(g1.get("gas_mass_closure", 1e-16), 1e-16),
        max(g1.get("gas_mom_closure", 1e-16), 1e-16),
        max(g1.get("gas_energy_closure", 1e-16), 1e-16),
        max(g1.get("drag_sym_err", 1e-16), 1e-16),
        max(g5.get("max_rel_diff", 1e-16), 1e-16),
    ]
    colors = ["#2ca02c" if v <= 1e-11 else "#d62728" for v in vals]
    ax.bar(labels, vals, color=colors, width=0.58)
    ax.axhline(1e-12, color="#d62728", ls="--", lw=1.3, label="Gate 1 threshold (1e-12)")
    ax.set_yscale("log")
    ax.set_ylim(1e-17, 1e-8)
    ax.set_ylabel("Relative error")
    ax.set_title("Gates 1 & 5: Conservation & MPI Invariance")
    ax.legend(fontsize=8.5)
    ax.grid(alpha=0.3, axis="y")

    fig.suptitle("Resolution Convergence, Conservation, Negative Control & MPI Invariance", fontsize=12.5, fontweight="bold")
    fig.tight_layout()
    stamp_withdrawn(fig, "Gate 3; Gates 1 and 5 and the control stand", above=True)
    fig.savefig(PLOTS_DIR / "resolution_convergence_and_gates.png", dpi=160, bbox_inches="tight")
    plt.close(fig)


def plot_stage_b(summary):
    sb = load_csv(OUT_DIR / "stage_b_offset.csv")
    sa = load_csv(OUT_DIR / "stage_a_med.csv")
    if sb is None:
        return

    fig, axes = plt.subplots(1, 3, figsize=(14.4, 4.5), dpi=160)
    t = sb["t_s"]

    ax = axes[0]
    ax.plot(t, sb["z_pad_m"] * 100, color="#1f77b4", lw=2.2, label="Stage B (two-way dynamics)")
    if sa is not None:
        ax.plot(sa["t_s"], sa["z_pad_m"] * 100, "--", color="#888", lw=1.6, label="Stage A (prescribed)")
    ax.axhline(0.0, color="#8c564b", ls="-.", lw=1.1)
    ax.axvline(0.60, color="#555", ls=":", lw=1.2)
    ax.set_xlabel("Time t [s]")
    ax.set_ylabel("Footpad height z_pad [cm]")
    ax.set_title("Stage B: Two-Way Footpad Sinkage")
    ax.legend(fontsize=8.5)
    ax.grid(alpha=0.3)

    ax = axes[1]
    ax.plot(t, sb["v_lander_ms"], color="#d62728", lw=2.2, label="Lander v_z(t) [m/s]")
    ax.axhline(0.0, color="#333", lw=1.0)
    ax.axvline(0.60, color="#555", ls=":", lw=1.2, label="MECO / Two-way engaged")
    ax.set_xlabel("Time t [s]")
    ax.set_ylabel("Vertical velocity v_z [m/s]")
    ax.set_title("SPH Bed Reaction Decelerates Lander")
    ax.legend(fontsize=8.5)
    ax.grid(alpha=0.3)

    ax = axes[2]
    ax.plot(t, sb["f_pad_z_n"], color="#e377c2", lw=2.2, label="Total 4-pad SPH reaction F_z [N]")
    ax.axhline(35.0 * 3.73, color="#2ca02c", ls="--", lw=1.4, label="Lander weight mg (131 N)")
    ax.axvline(0.60, color="#555", ls=":", lw=1.2)
    ax.set_xlabel("Time t [s]")
    ax.set_ylabel("Vertical force [N]")
    ax.set_title("4-Legged Footpad Reaction (x_off = +12 cm)")
    ax.legend(fontsize=8.5)
    ax.grid(alpha=0.3)

    fig.suptitle("Stage B (Stretch): Two-Way Vehicle Dynamics & Lateral-Offset 3-D Legged Lander", fontsize=12.5, fontweight="bold")
    fig.tight_layout()
    stamp_withdrawn(fig, "every curve (see README)", above=True)
    fig.savefig(PLOTS_DIR / "stage_b_twoway_offset.png", dpi=160, bbox_inches="tight")
    plt.close(fig)


# ─── Video Frame Helpers & 1080p MP4 Renderer ────────────────────────────────

def load_frame_data(vdir: Path, idx: int):
    cfd_p = vdir / f"cfd_{idx:04d}.csv"
    sph_p = vdir / f"sph_{idx:04d}.csv"
    prof_p = vdir / f"prof_{idx:04d}.csv"
    land_p = vdir / f"lander_{idx:04d}.json"
    if not (cfd_p.exists() and sph_p.exists() and land_p.exists()):
        return None

    with open(land_p, "r") as f:
        lander = json.load(f)

    cfd = np.genfromtxt(cfd_p, delimiter=",", names=True, skip_header=1)
    sph = np.genfromtxt(sph_p, delimiter=",", names=True, skip_header=1)
    prof = np.genfromtxt(prof_p, delimiter=",", names=True) if prof_p.exists() else None
    return lander, cfd, sph, prof


def reshape_cfd_grid(cfd):
    xs = np.unique(cfd["x"])
    zs = np.unique(cfd["z"])
    nx, nz = len(xs), len(zs)
    X = cfd["x"].reshape(nz, nx)
    Z = cfd["z"].reshape(nz, nx)
    mach = cfd["mach"].reshape(nz, nx)
    temp = cfd["T"].reshape(nz, nx)
    u = cfd["u"].reshape(nz, nx)
    w = cfd["w"].reshape(nz, nx)
    eps = cfd["eps"].reshape(nz, nx)
    solid = cfd["solid"].reshape(nz, nx)
    return X, Z, mach, temp, u, w, eps, solid


def draw_lander_overlay(ax, lander, closeup=False):
    xc = lander["x"]
    zh = lander["z_hull"]
    zn = lander["z_nozzle"]
    zp = lander["z_pad"]
    rh = lander["r_hull"]
    rn = lander["r_nozzle"]
    po = lander["pad_offset"]
    pw = lander["pad_half_w"]
    active = lander["nozzle_active"]

    # Landing legs (left and right struts from hull shoulder to footpad top)
    for sgn in (-1.0, 1.0):
        px = xc + sgn * po
        # Main strut
        ax.plot([xc + sgn * 0.72 * rh, px], [zh - 0.15 * rh, zp + 0.04], color="#cfd8dc", lw=3.0 if closeup else 2.2, zorder=8)
        # Secondary brace
        ax.plot([xc + sgn * 0.45 * rh, px - sgn * 0.02], [zh - 0.65 * rh, zp + 0.04], color="#90a4ae", lw=2.0 if closeup else 1.4, zorder=8)
        # Rigid footpad plate
        rect = patches.Rectangle(
            (px - pw, zp), 2.0 * pw, 0.045,
            facecolor="#b0bec5", edgecolor="#eceff1", lw=1.2, zorder=9
        )
        ax.add_patch(rect)

    if not closeup:
        # Spherical / blunt lander hull
        hull = patches.Circle((xc, zh), rh, facecolor="#455a64", edgecolor="#eceff1", lw=1.8, zorder=9)
        ax.add_patch(hull)
        # Gold thermal foil band
        band = patches.Rectangle((xc - 0.88 * rh, zh - 0.25 * rh), 1.76 * rh, 0.42 * rh,
                                 facecolor="#d4af37", edgecolor="none", alpha=0.85, zorder=10)
        ax.add_patch(band)
        # Nozzle bell
        noz_poly = patches.Polygon(
            [[xc - 0.7 * rn, zn + 0.05], [xc + 0.7 * rn, zn + 0.05],
             [xc + rn, zn], [xc - rn, zn]],
            closed=True, facecolor="#263238", edgecolor="#ffab40" if active else "#90a4ae",
            lw=1.6, zorder=10
        )
        ax.add_patch(noz_poly)


def render_videos_and_keyframes(vdir: Path, summary):
    frames = sorted(glob.glob(str(vdir / "lander_*.json")))
    if not frames:
        print("No video frames found; skipping MP4 render.")
        return
    n_frames = len(frames)
    sa = load_csv(OUT_DIR / "stage_a_med.csv")
    fit = summary["gates"].get("gate2_crater_scaling", {}).get("metzger_fit")

    import imageio_ffmpeg
    ffmpeg_exe = imageio_ffmpeg.get_ffmpeg_exe()

    # 1. Full 1080p MP4 (1920x1080, 30 fps)
    mp4_full = PLOTS_DIR / "rocket_landing_1080p.mp4"
    cmd_full = [
        ffmpeg_exe, "-y",
        "-f", "rawvideo", "-vcodec", "rawvideo",
        "-s", "1920x1080", "-pix_fmt", "rgba", "-r", "24",
        "-i", "-",
        "-an", "-vcodec", "libx264", "-pix_fmt", "yuv420p", "-crf", "20", "-preset", "medium",
        str(mp4_full),
    ]
    proc_full = subprocess.Popen(cmd_full, stdin=subprocess.PIPE, stderr=subprocess.DEVNULL)

    # 2. Crater Close-Up 1080p MP4 (1920x1080, 30 fps)
    mp4_close = PLOTS_DIR / "crater_closeup_1080p.mp4"
    cmd_close = [
        ffmpeg_exe, "-y",
        "-f", "rawvideo", "-vcodec", "rawvideo",
        "-s", "1920x1080", "-pix_fmt", "rgba", "-r", "24",
        "-i", "-",
        "-an", "-vcodec", "libx264", "-pix_fmt", "yuv420p", "-crf", "20", "-preset", "medium",
        str(mp4_close),
    ]
    proc_close = subprocess.Popen(cmd_close, stdin=subprocess.PIPE, stderr=subprocess.DEVNULL)

    # Keyframe indices for 6-panel README storyboard
    kf_targets = [0.05, 0.22, 0.42, 0.60, 0.72, 0.85]
    kf_data = {}

    fig_f = plt.figure(figsize=(19.2, 10.8), dpi=100, facecolor="#0b0f17")
    gs_f = fig_f.add_gridspec(2, 2, width_ratios=[1.25, 1.0], height_ratios=[1.15, 0.85],
                              left=0.055, right=0.92, top=0.91, bottom=0.07, wspace=0.25, hspace=0.28)
    ax_mach = fig_f.add_subplot(gs_f[:, 0])
    ax_temp = fig_f.add_subplot(gs_f[0, 1])
    ax_tel = fig_f.add_subplot(gs_f[1, 1])

    # Static colorbars for full 1080p video
    sm_mach = ScalarMappable(norm=Normalize(0.0, 3.2), cmap="inferno")
    sm_temp = ScalarMappable(norm=Normalize(250.0, 1600.0), cmap="hot")
    sm_spd = ScalarMappable(norm=Normalize(0.0, 2.5), cmap="cool")
    cax_m = fig_f.add_axes([0.505, 0.52, 0.012, 0.37])
    cb_m = fig_f.colorbar(sm_mach, cax=cax_m)
    cb_m.set_label("Gas Mach", color="#e2e8f0", fontsize=9.5)
    cb_m.ax.tick_params(colors="#cbd5e1", labelsize=8.5)
    cax_s = fig_f.add_axes([0.505, 0.08, 0.012, 0.37])
    cb_s = fig_f.colorbar(sm_spd, cax=cax_s)
    cb_s.set_label("SPH Speed [m/s]", color="#e2e8f0", fontsize=9.5)
    cb_s.ax.tick_params(colors="#cbd5e1", labelsize=8.5)
    cax_t = fig_f.add_axes([0.935, 0.49, 0.012, 0.40])
    cb_t = fig_f.colorbar(sm_temp, cax=cax_t)
    cb_t.set_label("Gas Temp [K]", color="#e2e8f0", fontsize=9.5)
    cb_t.ax.tick_params(colors="#cbd5e1", labelsize=8.5)

    fig_c = plt.figure(figsize=(19.2, 10.8), dpi=100, facecolor="#0b0f17")
    ax_c = fig_c.add_axes([0.07, 0.09, 0.79, 0.82])
    cax_cm = fig_c.add_axes([0.885, 0.53, 0.015, 0.36])
    cb_cm = fig_c.colorbar(ScalarMappable(norm=Normalize(0.0, 3.0), cmap="inferno"), cax=cax_cm)
    cb_cm.set_label("Plume Mach", color="#e2e8f0", fontsize=11)
    cb_cm.ax.tick_params(colors="#cbd5e1", labelsize=10)
    cax_cs = fig_c.add_axes([0.885, 0.10, 0.015, 0.36])
    cb_cs = fig_c.colorbar(sm_spd, cax=cax_cs)
    cb_cs.set_label("SPH Grain Speed [m/s]", color="#e2e8f0", fontsize=11)
    cb_cs.ax.tick_params(colors="#cbd5e1", labelsize=10)

    for idx in range(n_frames):
        fd = load_frame_data(vdir, idx)
        if fd is None:
            continue
        lander, cfd, sph, prof = fd
        t_now = lander["t"]
        X, Z, mach, temp, u, w, eps, solid = reshape_cfd_grid(cfd)
        mach_masked = np.ma.masked_where(solid > 0.5, mach)
        temp_masked = np.ma.masked_where(solid > 0.5, temp)

        # Save nearest frames for storyboard
        for kt in kf_targets:
            if kt not in kf_data or abs(t_now - kt) < abs(kf_data[kt][0]["t"] - kt):
                kf_data[kt] = (lander, cfd, sph, prof)

        # Separate SPH free grains vs floor vs footpad
        is_b = sph["is_boundary"]
        free = is_b < 0.5
        floor = (is_b > 0.5) & (is_b < 1.5)

        # ── FULL 1080p FRAME ──
        ax_mach.clear()
        ax_temp.clear()
        ax_tel.clear()
        for ax in (ax_mach, ax_temp, ax_tel):
            ax.set_facecolor("#0f1624")
            for spn in ax.spines.values():
                spn.set_color("#334155")
            ax.tick_params(colors="#cbd5e1", labelsize=10)

        # Left panel: Plume Mach + SPH regolith coloured by speed
        im_m = ax_mach.pcolormesh(X, Z, mach_masked, cmap="inferno", vmin=0.0, vmax=3.2, shading="gouraud")
        try:
            ax_mach.contour(X, Z, mach_masked, levels=[1.0], colors=["#38bdf8"], linewidths=1.2, linestyles="--")
        except Exception:
            pass
        ax_mach.scatter(sph["x"][floor], sph["z"][floor], s=14, c="#334155", alpha=0.7, zorder=4)
        ax_mach.scatter(
            sph["x"][free], sph["z"][free], s=26,
            c=np.clip(sph["speed"][free], 0.0, 2.5), cmap="cool", vmin=0.0, vmax=2.5,
            edgecolors="none", alpha=0.92, zorder=5
        )
        if prof is not None and len(prof) > 1:
            ax_mach.plot(prof["x"], prof["z_bed"], color="#fde047", lw=1.8, alpha=0.85, zorder=6)
        draw_lander_overlay(ax_mach, lander, closeup=False)
        ax_mach.set_xlim(-0.60, 0.60)
        ax_mach.set_ylim(-H_BED, 1.32)
        ax_mach.set_aspect("equal", adjustable="box")
        ax_mach.set_xlabel("x [m]", color="#e2e8f0", fontsize=11)
        ax_mach.set_ylabel("z [m]", color="#e2e8f0", fontsize=11)
        status_txt = "ENGINE ON (M_e=2.0, T0=1800 K)" if lander["nozzle_active"] else "MECO — TOUCHDOWN & PENETRATION"
        status_col = "#fb923c" if lander["nozzle_active"] else "#4ade80"
        ax_mach.set_title(f"Plume Mach Number & Granular SPH Bed   |   {status_txt}", color=status_col, fontsize=12.5, fontweight="bold")

        # Right top: Plume Temperature + streamlines/quivers
        ax_temp.pcolormesh(X, Z, temp_masked, cmap="hot", vmin=250.0, vmax=1600.0, shading="gouraud")
        step_q = max(1, X.shape[1] // 14)
        ax_temp.quiver(
            X[::step_q, ::step_q], Z[::step_q, ::step_q],
            u[::step_q, ::step_q], w[::step_q, ::step_q],
            color="#e2e8f0", alpha=0.55, scale=12000.0, width=0.0025
        )
        ax_temp.scatter(sph["x"][free], sph["z"][free], s=10, c="#94a3b8", alpha=0.55, zorder=4)
        draw_lander_overlay(ax_temp, lander, closeup=False)
        ax_temp.set_xlim(-0.60, 0.60)
        ax_temp.set_ylim(-H_BED, 1.15)
        ax_temp.set_xlabel("x [m]", color="#e2e8f0", fontsize=10)
        ax_temp.set_ylabel("z [m]", color="#e2e8f0", fontsize=10)
        ax_temp.set_title("Plume Temperature [K] & Gas Velocity Vectors", color="#f8fafc", fontsize=11.5, fontweight="bold")

        # Right bottom: Live Telemetry Strip
        if sa is not None:
            ax_tel.plot(sa["t_s"], sa["depth_m"] * 100, color="#38bdf8", lw=2.2, label="Crater depth d [cm]")
            ax_tel.plot(sa["t_s"], sa["z_pad_m"] * 100, color="#fbbf24", lw=1.8, ls="--", label="Footpad alt z_pad [cm]")
            if fit is not None:
                tf = np.linspace(fit["t_onset_s"], 0.60, 80)
                df = metzger_log(tf - fit["t_onset_s"], fit["a_m"], fit["b_inv_s"])
                ax_tel.plot(tf, df * 100, color="#f87171", lw=1.5, ls=":", label=f"Metzger fit (R²={fit['r2']:.2f})")
            ax_tel.axvline(t_now, color="#4ade80", lw=2.0)
            ax_tel.axvline(0.60, color="#94a3b8", lw=1.0, ls=":")
            ax_tel.set_xlim(0.0, float(sa["t_s"][-1]))
            ax_tel.set_ylim(-8.0, 62.0)
            ax_tel.set_xlabel("Time t [s]", color="#e2e8f0", fontsize=10)
            ax_tel.set_ylabel("Depth / Altitude [cm]", color="#e2e8f0", fontsize=10)
            ax_tel.legend(loc="upper right", fontsize=9, facecolor="#1e293b", edgecolor="#334155", labelcolor="#f8fafc")
            ax_tel.grid(alpha=0.2, color="#64748b")
            f_now = float(np.interp(t_now, sa["t_s"], sa["f_pad_z_n"]))
            d_now = float(np.interp(t_now, sa["t_s"], sa["depth_m"])) * 100.0
            ax_tel.set_title(
                f"Telemetry  |  t = {t_now:.3f} s  |  d = {d_now:.1f} cm  |  z_pad = {lander['z_pad']*100:.1f} cm  |  F_pad = {f_now:.0f} N",
                color="#f8fafc", fontsize=11
            )

        fig_f.suptitle(
            "dev_couple_sph_cfd  —  3-D Rocket Plume–Surface Interaction & Footpad Landing on Granular SPH Regolith",
            color="#f8fafc", fontsize=16, fontweight="bold", y=0.965
        )
        fig_f.canvas.draw()
        buf = np.asarray(fig_f.canvas.buffer_rgba())
        proc_full.stdin.write(buf.tobytes())

        # ── CLOSE-UP 1080p FRAME ──
        ax_c.clear()
        ax_c.set_facecolor("#0f1624")
        for spn in ax_c.spines.values():
            spn.set_color("#334155")
        ax_c.tick_params(colors="#cbd5e1", labelsize=12)

        ax_c.pcolormesh(X, Z, mach_masked, cmap="inferno", vmin=0.0, vmax=3.0, alpha=0.85, shading="gouraud")
        ax_c.scatter(sph["x"][floor], sph["z"][floor], s=42, c="#334155", alpha=0.8, zorder=4)
        ax_c.scatter(
            sph["x"][free], sph["z"][free], s=78,
            c=np.clip(sph["speed"][free], 0.0, 2.5), cmap="cool", vmin=0.0, vmax=2.5,
            edgecolors="#0f172a", linewidths=0.35, alpha=0.95, zorder=5
        )
        # Ejecta velocity arrows on fast grains
        fast = free & (sph["speed"] > 0.35)
        if np.any(fast):
            ax_c.quiver(
                sph["x"][fast], sph["z"][fast], sph["vx"][fast], sph["vz"][fast],
                color="#fde047", alpha=0.75, scale=22.0, width=0.0022, zorder=6
            )
        if prof is not None and len(prof) > 1:
            ax_c.plot(prof["x"], prof["z_bed"], color="#fde047", lw=2.5, label="Extracted crater surface", zorder=7)
        draw_lander_overlay(ax_c, lander, closeup=True)
        ax_c.set_xlim(-0.56, 0.56)
        ax_c.set_ylim(-H_BED, 0.42)
        ax_c.set_aspect("equal", adjustable="box")
        ax_c.set_xlabel("x [m]", color="#e2e8f0", fontsize=13)
        ax_c.set_ylabel("z [m]", color="#e2e8f0", fontsize=13)
        ax_c.set_title(
            f"Crater & Footpad Touchdown Close-Up  |  t = {t_now:.3f} s  |  z_pad = {lander['z_pad']*100:.1f} cm  |  {status_txt}",
            color=status_col, fontsize=15, fontweight="bold", pad=12
        )
        fig_c.canvas.draw()
        buf_c = np.asarray(fig_c.canvas.buffer_rgba())
        proc_close.stdin.write(buf_c.tobytes())

    proc_full.stdin.close()
    proc_full.wait()
    proc_close.stdin.close()
    proc_close.wait()
    plt.close(fig_f)
    plt.close(fig_c)
    print(f"Wrote {mp4_full} ({mp4_full.stat().st_size / 1e6:.2f} MB) and {mp4_close} ({mp4_close.stat().st_size / 1e6:.2f} MB)")

    # 3. 6-panel Keyframe Storyboard
    if len(kf_data) == 6:
        fig_k, axes_k = plt.subplots(2, 3, figsize=(15, 9.2), dpi=150, facecolor="#0b0f17")
        for ax, kt in zip(axes_k.flat, kf_targets):
            lander, cfd, sph, prof = kf_data[kt]
            X, Z, mach, _, _, _, _, solid = reshape_cfd_grid(cfd)
            mach_m = np.ma.masked_where(solid > 0.5, mach)
            is_b = sph["is_boundary"]
            free = is_b < 0.5
            ax.set_facecolor("#0f1624")
            ax.pcolormesh(X, Z, mach_m, cmap="inferno", vmin=0.0, vmax=3.2, shading="gouraud")
            ax.scatter(sph["x"][free], sph["z"][free], s=12, c=np.clip(sph["speed"][free], 0.0, 2.5),
                       cmap="cool", vmin=0.0, vmax=2.5, alpha=0.9, zorder=5)
            if prof is not None and len(prof) > 1:
                ax.plot(prof["x"], prof["z_bed"], color="#fde047", lw=1.3, zorder=6)
            draw_lander_overlay(ax, lander, closeup=False)
            ax.set_xlim(-0.60, 0.60)
            ax.set_ylim(-H_BED, 1.32)
            ax.set_aspect("equal", adjustable="box")
            ax.tick_params(colors="#cbd5e1", labelsize=8)
            tag = "MECO" if not lander["nozzle_active"] else "Plume ON"
            ax.set_title(f"t = {lander['t']:.2f} s  |  z_pad = {lander['z_pad']*100:.1f} cm ({tag})",
                         color="#f8fafc", fontsize=10.5, fontweight="bold")
        fig_k.suptitle("Rocket Landing on Granular SPH Regolith — Keyframes (Mach Plume + SPH Velocity)",
                       color="#f8fafc", fontsize=14, fontweight="bold")
        fig_k.tight_layout()
        fig_k.savefig(PLOTS_DIR / "rocket_landing_keyframes.png", dpi=150, facecolor="#0b0f17")
        plt.close(fig_k)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--plot-only", action="store_true")
    parser.add_argument("--skip-video", action="store_true")
    args = parser.parse_args()

    summary = evaluate_gates()
    print(json.dumps(summary, indent=2))
    plot_stage_a_and_scaling(summary)
    plot_convergence_and_gates(summary)
    plot_stage_b(summary)
    if not args.skip_video:
        render_videos_and_keyframes(OUT_DIR / "frames_stage_a", summary)

    all_pass = True
    print("\n=== bench_rocket_landing VALIDATION SUMMARY ===")
    for name, gate in summary["gates"].items():
        print(f"  {name:28s}: {verdict(gate)}")
        all_pass = all_pass and verdict(gate) != "FAIL"
    withdrawn = sum(verdict(g) == "WITHDRAWN" for g in summary["gates"].values())
    print(f"STANDING GATES: {'PASS' if all_pass else 'FAIL'}, {withdrawn} withdrawn")
    if not all_pass:
        sys.exit(1)


if __name__ == "__main__":
    main()
