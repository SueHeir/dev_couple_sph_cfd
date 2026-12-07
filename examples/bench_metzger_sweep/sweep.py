#!/usr/bin/env python3
"""Post-processing, PASS/FAIL gate evaluation, and plot generation for
`bench_metzger_sweep` (Metzger et al. 2009 J. Aerosp. Eng. & 2010 scaling).

Reads simulation CSVs and radial profiles from `out/` and vector-digitised
experimental data from `data/metzger2009_fig14.json`, evaluates all five
pre-registered PASS/FAIL gates (never relaxing any band), writes
`results_summary.json`, and regenerates all four committed plots in `plots/`.
"""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import curve_fit

HERE = Path(__file__).resolve().parent
OUT_DIR = HERE / "out"
DATA_DIR = HERE / "data"
PLOT_DIR = HERE / "plots"

# Material angle of repose phi = atan(mu_s) with mu_s = 0.65
PHI_REPOSE_DEG = math.degrees(math.atan(0.65))  # 33.02 deg
SPH_SPACING_CM = 0.45  # 4.5 mm SPH particle spacing
H_BED_CM = 9.0  # 9.0 cm initial bed depth (20 SPH layers)
MIN_CLEARANCE_LAYERS = 2.0  # require >= 2 SPH layers (0.90 cm) above frozen floor

# Case registry: (tag, gas, rho_kg_m3, H_cm, D_cm, U_m_s, groups)
CASES = [
    ("gas_he",       "He",  0.16645,  7.62, 0.775,   56.0, ["gas"]),
    ("gas_n2",       "N2",  1.16455,  7.62, 0.775,   40.0, ["gas", "H", "D", "vel"]),
    ("gas_ar",       "Ar",  1.66097,  7.62, 0.775,   40.0, ["gas"]),
    ("gas_co2",      "CO2", 1.82986,  7.62, 0.775,   40.0, ["gas"]),
    ("h_635",        "N2",  1.16455,  6.35, 0.775,   40.0, ["H"]),
    ("h_1016",       "N2",  1.16455, 10.16, 0.775,   40.0, ["H"]),
    ("h_1270",       "N2",  1.16455, 12.70, 0.775,   40.0, ["H"]),
    ("d_0457",       "N2",  1.16455,  7.62, 0.4572,  40.0, ["D"]),
    ("d_0657",       "N2",  1.16455,  7.62, 0.657,   40.0, ["D"]),
    ("d_1021",       "N2",  1.16455,  7.62, 1.02108, 40.0, ["D"]),
    ("v_n2_50",      "N2",  1.16455,  7.62, 0.775,   50.0, ["vel"]),
    ("fig12_ar37",   "Ar",  1.66097,  7.62, 1.02108, 37.0, ["fig12"]),
    ("ctrl_severed", "N2",  1.16455,  7.62, 0.775,   40.0, ["ctrl"]),
]


def load_ts(tag: str) -> dict[str, np.ndarray]:
    path = OUT_DIR / f"{tag}.csv"
    cols: dict[str, list[float]] = {
        "t_s": [], "depth_m": [], "width_m": [], "volume_m3": [],
        "mass_free_kg": [], "rel_mass_err": [], "n_eroded": [],
        "u_max_gas": [], "floor_clearance_m": [], "wall_s": [],
    }
    with path.open() as f:
        reader = csv.DictReader(f)
        for row in reader:
            for k in cols:
                cols[k].append(float(row[k]))
    return {k: np.asarray(v, dtype=float) for k, v in cols.items()}


def load_profile(tag: str) -> tuple[np.ndarray, np.ndarray]:
    path = OUT_DIR / f"{tag}_profile.csv"
    rs, zs = [], []
    with path.open() as f:
        for line in f:
            if line.startswith("#") or line.startswith("r_m"):
                continue
            parts = line.strip().split(",")
            if len(parts) >= 2:
                rs.append(float(parts[0]))
                zs.append(float(parts[1]))
    return np.asarray(rs, dtype=float), np.asarray(zs, dtype=float)


def fit_log_depth(t: np.ndarray, d_cm: np.ndarray) -> tuple[float, float, float]:
    """Fit d(t) = a * ln(b * t + 1) on t >= 0. Return (a_cm, b_inv_s, r2)."""
    mask = t >= 0.0
    tt = t[mask]
    dd = d_cm[mask]
    if np.max(dd) < 1e-4:
        return 0.0, 0.0, 0.0

    def model(x, a, b):
        return a * np.log(b * x + 1.0)

    try:
        popt, _ = curve_fit(
            model,
            tt,
            dd,
            p0=[max(float(np.max(dd)) / 2.5, 0.05), 10.0],
            bounds=([1e-5, 1e-3], [50.0, 1e4]),
            maxfev=20000,
        )
        a_fit, b_fit = float(popt[0]), float(popt[1])
        pred = model(tt, a_fit, b_fit)
        ss_res = float(np.sum((dd - pred) ** 2))
        ss_tot = float(np.sum((dd - np.mean(dd)) ** 2))
        r2 = 1.0 - ss_res / max(ss_tot, 1e-30)
        return a_fit, b_fit, r2
    except Exception:
        return 0.0, 0.0, 0.0


def fit_power_law(x: np.ndarray, y: np.ndarray) -> tuple[float, float, float]:
    """Fit y = C * x^p in log-log space. Return (p, C, r2_log)."""
    mask = (x > 0) & (y > 0)
    lx = np.log(x[mask])
    ly = np.log(y[mask])
    if len(lx) < 2:
        return float("nan"), float("nan"), 0.0
    p, intercept = np.polyfit(lx, ly, 1)
    pred = p * lx + intercept
    ss_res = float(np.sum((ly - pred) ** 2))
    ss_tot = float(np.sum((ly - np.mean(ly)) ** 2))
    r2 = 1.0 - ss_res / max(ss_tot, 1e-30)
    return float(p), float(math.exp(intercept)), r2


def fit_paraboloid_cone(r_cm: np.ndarray, z_cm: np.ndarray) -> dict:
    """Fit Metzger (2009) piecewise crater profile:
      z(r) = z0 + k * r^2                              for r <= r_lip  (inner paraboloid)
      z(r) = z0 + k * r_lip^2 + s * (r - r_lip)        for r_lip < r <= r_outer (outer cone)
    Restrict to the crater depression region (z <= -0.05 * depth) up to the rim.
    """
    z_min = float(np.min(z_cm))
    depth = -z_min
    if depth < 0.2:
        return {"valid": False, "depth_cm": depth}

    # Find outer rim: first radius beyond the deepest point where z >= -0.08 * depth
    i_min = int(np.argmin(z_cm))
    i_rim = len(r_cm) - 1
    for i in range(i_min + 1, len(r_cm)):
        if z_cm[i] >= -0.08 * depth:
            i_rim = i
            break
    r_fit = r_cm[: i_rim + 1]
    z_fit = z_cm[: i_rim + 1]
    if len(r_fit) < 5:
        return {"valid": False, "depth_cm": depth}

    # Grid-search optimal transition radius r_lip between inner paraboloid and outer cone
    best = None
    r_candidates = np.linspace(float(r_fit[1]), float(r_fit[-2]), 60)
    for r_lip in r_candidates:
        # Linear least squares in [z0, k, s] with k >= 0, s >= 0:
        #   basis: 1, min(r, r_lip)^2, max(r - r_lip, 0)
        b0 = np.ones_like(r_fit)
        b1 = np.where(r_fit <= r_lip, r_fit**2, r_lip**2)
        b2 = np.maximum(r_fit - r_lip, 0.0)
        A = np.column_stack([b0, b1, b2])
        coef, *_ = np.linalg.lstsq(A, z_fit, rcond=None)
        z0, k, s = float(coef[0]), float(coef[1]), float(coef[2])
        if k <= 0.0 or s <= 0.0:
            continue
        pred = A @ coef
        sse = float(np.sum((z_fit - pred) ** 2))
        if best is None or sse < best["sse"]:
            best = {
                "sse": sse,
                "z0": z0,
                "k": k,
                "s": s,
                "r_lip": float(r_lip),
                "pred": pred,
            }

    if best is None:
        return {"valid": False, "depth_cm": depth}

    ss_tot = float(np.sum((z_fit - np.mean(z_fit)) ** 2))
    r2 = 1.0 - best["sse"] / max(ss_tot, 1e-30)
    theta_deg = math.degrees(math.atan(best["s"]))

    # Compare against pure single-cone fit z = c0 + c1 * r
    A_cone = np.column_stack([np.ones_like(r_fit), r_fit])
    c_cone, *_ = np.linalg.lstsq(A_cone, z_fit, rcond=None)
    sse_cone = float(np.sum((z_fit - A_cone @ c_cone) ** 2))

    return {
        "valid": True,
        "depth_cm": depth,
        "r_outer_cm": float(r_fit[-1]),
        "r_lip_cm": best["r_lip"],
        "z0_cm": best["z0"],
        "k_inv_cm": best["k"],
        "slope_tan": best["s"],
        "theta_outer_deg": theta_deg,
        "r2": r2,
        "rmse_cm": math.sqrt(best["sse"] / len(r_fit)),
        "pure_cone_rmse_cm": math.sqrt(sse_cone / len(r_fit)),
        "beats_pure_cone": best["sse"] < sse_cone,
        "r_fit_cm": r_fit,
        "z_fit_cm": z_fit,
        "z_pred_cm": best["pred"],
    }


def main() -> None:
    PLOT_DIR.mkdir(parents=True, exist_ok=True)
    fig14 = json.loads((DATA_DIR / "metzger2009_fig14.json").read_text())

    runs: dict[str, dict] = {}
    for tag, gas, rho, h_cm, d_cm, u_ms, groups in CASES:
        csv_path = OUT_DIR / f"{tag}.csv"
        if not csv_path.exists():
            print(f"MISSING: {csv_path}")
            continue
        ts = load_ts(tag)
        t = ts["t_s"]
        d_cm_ts = ts["depth_m"] * 100.0
        w_cm_ts = ts["width_m"] * 100.0
        v_ml_ts = ts["volume_m3"] * 1e6
        a_cm, b_inv_s, r2_log = fit_log_depth(t, d_cm_ts)
        # Mean volumetric rate dV/dt by linear fit through origin on t > 0
        dvdt_ml_s = float(np.dot(t, v_ml_ts) / max(float(np.dot(t, t)), 1e-30))
        q_pa = rho * u_ms * u_ms
        r_m, z_m = load_profile(tag)
        shape = fit_paraboloid_cone(r_m * 100.0, z_m * 100.0)
        runs[tag] = {
            "tag": tag,
            "gas": gas,
            "rho": rho,
            "H_cm": h_cm,
            "D_cm": d_cm,
            "U_m_s": u_ms,
            "rho_v2_Pa": q_pa,
            "rho_v2_D2_N": q_pa * (d_cm * 0.01) ** 2,
            "groups": groups,
            "t_end_s": float(t[-1]),
            "d_final_cm": float(d_cm_ts[-1]),
            "d_max_cm": float(np.max(d_cm_ts)),
            "min_floor_clearance_cm": float(np.min(ts["floor_clearance_m"]) * 100.0),
            "min_floor_clearance_layers": float(np.min(ts["floor_clearance_m"]) * 100.0 / SPH_SPACING_CM),
            "floor_contact": bool(float(np.min(ts["floor_clearance_m"]) * 100.0) <= 0.01),
            "w_final_cm": float(w_cm_ts[-1]),
            "v_final_ml": float(v_ml_ts[-1]),
            "a_cm": a_cm,
            "b_inv_s": b_inv_s,
            "r2_log": r2_log,
            "a3b_cm3_s": (a_cm ** 3) * b_inv_s,
            "dvdt_ml_s": dvdt_ml_s,
            "max_rel_mass_err": float(np.max(ts["rel_mass_err"])),
            "max_eroded": int(np.max(ts["n_eroded"])),
            "wall_s": float(ts["wall_s"][-1]),
            "shape": {k: v for k, v in shape.items() if not isinstance(v, np.ndarray)},
            "_ts": ts,
            "_prof": (r_m * 100.0, z_m * 100.0),
            "_shape_full": shape,
        }

    # ── Gate 1: Inner paraboloid + outer cone at angle of repose (baseline gas_n2) ──
    s_n2 = runs["gas_n2"]["shape"]
    g1_r2_ok = bool(s_n2.get("valid", False) and s_n2["r2"] >= 0.90)
    g1_theta_ok = bool(
        s_n2.get("valid", False)
        and abs(s_n2["theta_outer_deg"] - PHI_REPOSE_DEG) <= 8.0
    )
    g1_curv_ok = bool(s_n2.get("valid", False) and s_n2["k_inv_cm"] > 0.0 and s_n2["beats_pure_cone"])
    g1_pass = g1_r2_ok and g1_theta_ok and g1_curv_ok

    # ── Gate 2: a proportional to H (H sweep: 6.35, 7.62, 10.16, 12.70 cm) ──
    h_tags = ["h_635", "gas_n2", "h_1016", "h_1270"]
    h_vals = np.array([runs[t]["H_cm"] for t in h_tags])
    a_h_vals = np.array([runs[t]["a_cm"] for t in h_tags])
    b_h_vals = np.array([runs[t]["b_inv_s"] for t in h_tags])
    a3b_h_vals = np.array([runs[t]["a3b_cm3_s"] for t in h_tags])
    dvdt_h_vals = np.array([runs[t]["dvdt_ml_s"] for t in h_tags])
    p_a_H, _, r2_a_H = fit_power_law(h_vals, a_h_vals)
    g2_mono = bool(a_h_vals[-1] > a_h_vals[0])
    g2_pass = bool(0.65 <= p_a_H <= 1.35 and g2_mono)

    # ── Gate 3: a^3 b proportional to rho v^2 D^2, independent of H ──
    q_tags = ["gas_he", "gas_n2", "gas_ar", "gas_co2", "v_n2_50"]
    q_vals = np.array([runs[t]["rho_v2_Pa"] for t in q_tags])
    a3b_q_vals = np.array([runs[t]["a3b_cm3_s"] for t in q_tags])
    dvdt_q_vals = np.array([runs[t]["dvdt_ml_s"] for t in q_tags])
    p_vol_q, _, r2_vol_q = fit_power_law(q_vals, a3b_q_vals)
    p_dvdt_q, _, r2_dvdt_q = fit_power_law(q_vals, dvdt_q_vals)

    d_tags = ["d_0457", "d_0657", "gas_n2", "d_1021"]
    d_vals = np.array([runs[t]["D_cm"] for t in d_tags])
    a3b_d_vals = np.array([runs[t]["a3b_cm3_s"] for t in d_tags])
    dvdt_d_vals = np.array([runs[t]["dvdt_ml_s"] for t in d_tags])
    p_vol_D, _, r2_vol_D = fit_power_law(d_vals, a3b_d_vals)
    p_dvdt_D, _, r2_dvdt_D = fit_power_law(d_vals, dvdt_d_vals)

    p_vol_H, _, r2_vol_H = fit_power_law(h_vals, a3b_h_vals)
    p_dvdt_H, _, r2_dvdt_H = fit_power_law(h_vals, dvdt_h_vals)

    g3_q_ok = bool(0.65 <= p_vol_q <= 1.35)
    g3_D_ok = bool(1.40 <= p_vol_D <= 2.60)
    g3_H_ok = bool(abs(p_vol_H) <= 0.50)
    g3_pass = g3_q_ok and g3_D_ok and g3_H_ok

    # ── Gate 4: Digitised Metzger 2009 Fig. 14 & Fig. 12 quantitative check ──
    fig14_a_H = fig14["panels"]["mid_left_a_vs_H"]["points"]
    # Point at H = 7.62 cm (3.0 in) in Fig. 14 mid-left
    a_exp_762 = [p["y_conv"] for p in fig14_a_H if abs(p["x_conv"] - 7.62) < 0.2][0]
    a_sim_762 = runs["gas_n2"]["a_cm"]
    a_rel_err = abs(a_sim_762 - a_exp_762) / a_exp_762

    ar37 = runs["fig12_ar37"]
    v_fig12_exp = 9.67 * (ar37["t_end_s"] ** 0.85)
    v_fig12_sim = ar37["v_final_ml"]
    v_fig12_rel_err = abs(v_fig12_sim - v_fig12_exp) / v_fig12_exp

    g4_a_ok = bool(a_rel_err <= 0.35)
    g4_v_ok = bool(v_fig12_rel_err <= 0.50)
    g4_pass = g4_a_ok and g4_v_ok

    # ── Gate 5: Conservation & severed-drag negative control ──
    max_mass_err = max(r["max_rel_mass_err"] for r in runs.values())
    ctrl = runs["ctrl_severed"]
    g5_mass_ok = bool(max_mass_err <= 1e-12)
    g5_ctrl_ok = bool(ctrl["d_max_cm"] < 0.1 and ctrl["max_eroded"] == 0)
    g5_pass = g5_mass_ok and g5_ctrl_ok

    # ── Diagnostic check: Frozen-floor clearance across all 13 runs ──
    min_clr_tag = min(runs, key=lambda t: runs[t]["min_floor_clearance_cm"])
    min_clr_cm = runs[min_clr_tag]["min_floor_clearance_cm"]
    min_clr_layers = runs[min_clr_tag]["min_floor_clearance_layers"]
    n_floor_contact = sum(1 for r in runs.values() if r["floor_contact"])
    floor_clr_ok = bool(
        n_floor_contact == 0 and min_clr_cm >= MIN_CLEARANCE_LAYERS * SPH_SPACING_CM
    )

    summary = {
        "gates": {
            "gate1_crater_shape": {
                "pass": g1_pass,
                "band": "R^2 >= 0.90, theta_outer in [25.0, 41.0] deg (phi=33.0 +- 8 deg), k > 0 & beats pure cone",
                "r2": s_n2.get("r2"),
                "theta_outer_deg": s_n2.get("theta_outer_deg"),
                "phi_repose_deg": round(PHI_REPOSE_DEG, 2),
                "r_lip_cm": s_n2.get("r_lip_cm"),
                "k_inv_cm": s_n2.get("k_inv_cm"),
                "rmse_cm": s_n2.get("rmse_cm"),
                "pure_cone_rmse_cm": s_n2.get("pure_cone_rmse_cm"),
                "beats_pure_cone": s_n2.get("beats_pure_cone"),
            },
            "gate2_a_prop_H": {
                "pass": g2_pass,
                "band": "p_H in [0.65, 1.35] in a ~ H^p_H and a(H_max) > a(H_min)",
                "p_H": p_a_H,
                "r2_log": r2_a_H,
                "monotonic_endpoints": g2_mono,
                "H_cm": h_vals.tolist(),
                "a_cm": a_h_vals.tolist(),
            },
            "gate3_volumetric_scaling": {
                "pass": g3_pass,
                "band": "p_q in [0.65, 1.35], p_D in [1.40, 2.60], |p_H| <= 0.50 for a^3 b ~ (rho v^2)^p_q D^p_D H^p_H",
                "a3b_p_q": p_vol_q,
                "a3b_p_q_pass": g3_q_ok,
                "a3b_p_D": p_vol_D,
                "a3b_p_D_pass": g3_D_ok,
                "a3b_p_H": p_vol_H,
                "a3b_p_H_pass": g3_H_ok,
                "dvdt_p_q": p_dvdt_q,
                "dvdt_p_D": p_dvdt_D,
                "dvdt_p_H": p_dvdt_H,
            },
            "gate4_digitised_metzger": {
                "pass": g4_pass,
                "band": "a(7.62 cm) within +-35% of Fig. 14 (1.151 cm); Ar 37 m/s V(t_end) within +-50% of Fig. 12 (9.67 t^0.85 mL)",
                "a_sim_762_cm": a_sim_762,
                "a_exp_762_cm": a_exp_762,
                "a_rel_err": a_rel_err,
                "a_pass": g4_a_ok,
                "v_fig12_sim_ml": v_fig12_sim,
                "v_fig12_exp_ml": v_fig12_exp,
                "v_fig12_rel_err": v_fig12_rel_err,
                "v_fig12_pass": g4_v_ok,
            },
            "gate5_conservation_and_control": {
                "pass": g5_pass,
                "band": "max_rel_mass_err <= 1e-12; ctrl_severed d_max < 0.1 cm & max_eroded == 0",
                "max_rel_mass_err": max_mass_err,
                "mass_pass": g5_mass_ok,
                "ctrl_d_max_cm": ctrl["d_max_cm"],
                "ctrl_max_eroded": ctrl["max_eroded"],
                "ctrl_pass": g5_ctrl_ok,
            },
            "floor_clearance_check": {
                "pass": floor_clr_ok,
                "band": f"0 floor contacts and min_floor_clearance >= {MIN_CLEARANCE_LAYERS:.1f} SPH layers ({MIN_CLEARANCE_LAYERS * SPH_SPACING_CM:.2f} cm) across all runs (H_bed = {H_BED_CM:.1f} cm)",
                "h_bed_cm": H_BED_CM,
                "n_floor_contact": n_floor_contact,
                "worst_tag": min_clr_tag,
                "min_floor_clearance_cm": min_clr_cm,
                "min_floor_clearance_layers": min_clr_layers,
            },
        },
        "runs": {
            tag: {k: v for k, v in r.items() if not k.startswith("_")}
            for tag, r in runs.items()
        },
        "overall_pass": g1_pass and g2_pass and g3_pass and g4_pass and g5_pass and floor_clr_ok,
    }

    (HERE / "results_summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    # ── Print concise table ──
    print("\n=== bench_metzger_sweep Run Summary ===")
    print(f"{'tag':13s} {'gas':4s} {'H':5s} {'D':6s} {'U':4s} {'rhoU2':6s} {'d_end':6s} {'clr':5s} {'V_end':6s} {'a_cm':6s} {'b_1/s':6s} {'R2':5s} {'a3b':7s} {'theta':5s} {'m_err':8s}")
    for tag, *_ in CASES:
        if tag not in runs:
            continue
        r = runs[tag]
        th = r["shape"].get("theta_outer_deg", float("nan"))
        print(
            f"{tag:13s} {r['gas']:4s} {r['H_cm']:5.2f} {r['D_cm']:6.3f} {r['U_m_s']:4.0f} "
            f"{r['rho_v2_Pa']:6.0f} {r['d_final_cm']:6.2f} {r['min_floor_clearance_cm']:5.2f} {r['v_final_ml']:6.2f} "
            f"{r['a_cm']:6.3f} {r['b_inv_s']:6.2f} {r['r2_log']:5.3f} {r['a3b_cm3_s']:7.2f} "
            f"{th:5.1f} {r['max_rel_mass_err']:8.1e}"
        )

    print("\n=== Pre-Registered PASS/FAIL Gates ===")
    for k, g in summary["gates"].items():
        status = "PASS" if g["pass"] else "FAIL"
        print(f"  [{status}] {k}")
    print(f"  OVERALL: {'PASS' if summary['overall_pass'] else 'FAIL (honest)'}")

    # ── Plot 1: Crater shape (inner paraboloid + outer cone at angle of repose) ──
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.8))
    ax = axes[0]
    sf = runs["gas_n2"]["_shape_full"]
    r_cm, z_cm = runs["gas_n2"]["_prof"]
    ax.plot(r_cm, z_cm, "ko-", ms=4, lw=1.2, label="SPH–CFD azimuthally-averaged bed z(r)")
    if sf.get("valid"):
        rf = sf["r_fit_cm"]
        zp = sf["z_pred_cm"]
        r_lip = sf["r_lip_cm"]
        ax.plot(rf[rf <= r_lip], zp[rf <= r_lip], "r-", lw=2.5, label=f"Inner paraboloid (k={sf['k_inv_cm']:.2f} cm⁻¹)")
        ax.plot(rf[rf >= r_lip], zp[rf >= r_lip], "b--", lw=2.5,
                label=f"Outer cone (θ={sf['theta_outer_deg']:.1f}°, φ={PHI_REPOSE_DEG:.1f}°)")
        ax.axvline(r_lip, color="gray", ls=":", lw=1.2, label=f"Lip radius r_lip={r_lip:.2f} cm")
        # Reference angle of repose line from lip
        r_ref = np.linspace(r_lip, float(rf[-1]), 20)
        z_lip = sf["z0_cm"] + sf["k_inv_cm"] * r_lip**2
        ax.plot(r_ref, z_lip + math.tan(math.radians(PHI_REPOSE_DEG)) * (r_ref - r_lip),
                "g:", lw=1.8, label=f"Angle of repose φ={PHI_REPOSE_DEG:.1f}°")
    ax.axhline(0.0, color="k", lw=0.6, alpha=0.4)
    ax.set_xlabel("Radius r [cm]")
    ax.set_ylabel("Bed elevation z − z₀ [cm]")
    ax.set_title(f"Baseline N₂ Crater Shape (R²={sf.get('r2', 0):.3f}, {'PASS' if g1_pass else 'FAIL'})")
    ax.legend(fontsize=8, loc="lower right")
    ax.grid(True, alpha=0.25)

    ax = axes[1]
    for tag, lbl, col in [
        ("gas_he", "He (56 m/s, 522 Pa)", "#1f77b4"),
        ("gas_n2", "N₂ (1863 Pa)", "#2ca02c"),
        ("gas_ar", "Ar (2658 Pa)", "#ff7f0e"),
        ("gas_co2", "CO₂ (2928 Pa)", "#d62728"),
    ]:
        rc, zc = runs[tag]["_prof"]
        ax.plot(rc, zc, "-o", ms=3, lw=1.6, color=col, label=lbl)
    ax.axhline(0.0, color="k", lw=0.6, alpha=0.4)
    ax.set_xlabel("Radius r [cm]")
    ax.set_ylabel("Bed elevation z − z₀ [cm]")
    ax.set_title("Crater Radial Profiles Across Gas Species (U=40 m/s, H=7.62 cm)")
    ax.legend(fontsize=8.5)
    ax.grid(True, alpha=0.25)
    fig.tight_layout()
    fig.savefig(PLOT_DIR / "crater_shape_paraboloid_cone.png", dpi=160)
    plt.close(fig)

    # ── Plot 2: 3x2 direct comparison vs vector-digitised Metzger 2009 Fig. 14 ──
    fig, axes = plt.subplots(3, 2, figsize=(11.5, 11.5))

    def _f14(key: str):
        pts = fig14["panels"][key]["points"]
        return np.array([p["x_conv"] for p in pts]), np.array([p["y_conv"] for p in pts])

    # Row 0: a and b vs rho*v^2
    ex_x, ex_y = _f14("top_left_a_vs_rhov2")
    axes[0, 0].scatter(ex_x, ex_y, c="k", s=24, label="Metzger 2009 Fig. 14 (digitised)")
    axes[0, 0].scatter(q_vals, [runs[t]["a_cm"] for t in q_tags], c="tab:red", marker="s", s=45, label="SPH–CFD (100–180 µm)")
    axes[0, 0].set_xlabel("ρ v² [Pa]")
    axes[0, 0].set_ylabel("Length scale a [cm]")
    axes[0, 0].set_title("a vs ρ v² (Gas & Velocity Sweep)")
    axes[0, 0].legend(fontsize=8)
    axes[0, 0].grid(True, alpha=0.25)

    ex_x, ex_y = _f14("top_right_b_vs_rhov2")
    axes[0, 1].scatter(ex_x, ex_y, c="k", s=24, label="Metzger 2009 Fig. 14")
    axes[0, 1].scatter(q_vals, [runs[t]["b_inv_s"] for t in q_tags], c="tab:red", marker="s", s=45, label="SPH–CFD")
    axes[0, 1].set_xlabel("ρ v² [Pa]")
    axes[0, 1].set_ylabel("Inverse timescale b [s⁻¹]")
    axes[0, 1].set_title("b vs ρ v² (Gas & Velocity Sweep)")
    axes[0, 1].legend(fontsize=8)
    axes[0, 1].grid(True, alpha=0.25)

    # Row 1: a vs H and b vs 1/H^3
    ex_x, ex_y = _f14("mid_left_a_vs_H")
    axes[1, 0].scatter(ex_x, ex_y, c="k", s=28, label="Metzger 2009 Fig. 14 (in→cm)")
    axes[1, 0].plot(h_vals, a_h_vals, "rs-", ms=6, label=f"SPH–CFD (a ∝ H^{p_a_H:.2f})")
    axes[1, 0].set_xlabel("Nozzle height H [cm]")
    axes[1, 0].set_ylabel("Length scale a [cm]")
    axes[1, 0].set_title(f"a vs H (Gate 2: {'PASS' if g2_pass else 'FAIL'})")
    axes[1, 0].legend(fontsize=8)
    axes[1, 0].grid(True, alpha=0.25)

    ex_x, ex_y = _f14("mid_right_b_vs_invH3")
    axes[1, 1].scatter(ex_x, ex_y, c="k", s=28, label="Metzger 2009 Fig. 14 (in⁻³→cm⁻³)")
    axes[1, 1].plot(1.0 / (h_vals**3), b_h_vals, "rs-", ms=6, label="SPH–CFD")
    axes[1, 1].set_xlabel("1 / H³ [cm⁻³]")
    axes[1, 1].set_ylabel("Inverse timescale b [s⁻¹]")
    axes[1, 1].set_title("b vs 1/H³")
    axes[1, 1].legend(fontsize=8)
    axes[1, 1].grid(True, alpha=0.25)

    # Row 2: a vs D and b vs D
    ex_x, ex_y = _f14("bot_left_a_vs_ID")
    axes[2, 0].scatter(ex_x, ex_y, c="k", s=28, label="Metzger 2009 Fig. 14 (in→cm)")
    axes[2, 0].plot(d_vals, [runs[t]["a_cm"] for t in d_tags], "rs-", ms=6, label="SPH–CFD")
    axes[2, 0].set_xlabel("Nozzle diameter D [cm]")
    axes[2, 0].set_ylabel("Length scale a [cm]")
    axes[2, 0].set_title("a vs D")
    axes[2, 0].legend(fontsize=8)
    axes[2, 0].grid(True, alpha=0.25)

    ex_x, ex_y = _f14("bot_right_b_vs_ID")
    axes[2, 1].scatter(ex_x, ex_y, c="k", s=28, label="Metzger 2009 Fig. 14")
    axes[2, 1].plot(d_vals, [runs[t]["b_inv_s"] for t in d_tags], "rs-", ms=6, label="SPH–CFD")
    axes[2, 1].set_xlabel("Nozzle diameter D [cm]")
    axes[2, 1].set_ylabel("Inverse timescale b [s⁻¹]")
    axes[2, 1].set_title("b vs D")
    axes[2, 1].legend(fontsize=8)
    axes[2, 1].grid(True, alpha=0.25)

    fig.suptitle("SPH–CFD Parameter Sweeps vs Vector-Digitised Metzger et al. (2009) Fig. 14", fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    fig.savefig(PLOT_DIR / "scaling_vs_metzger_fig14.png", dpi=160)
    plt.close(fig)

    # ── Plot 3: Volumetric rate scaling a^3 b ~ rho v^2 D^2 independent of H ──
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4))

    ax = axes[0]
    ax.loglog(q_vals, a3b_q_vals, "rs", ms=7, label=f"a³b (slope={p_vol_q:.2f})")
    ax.loglog(q_vals, dvdt_q_vals, "bo", ms=6, label=f"dV/dt (slope={p_dvdt_q:.2f})")
    q_line = np.geomspace(q_vals.min(), q_vals.max(), 40)
    ax.loglog(q_line, a3b_q_vals[1] * (q_line / q_vals[1]) ** 1.0, "k--", lw=1.2, label="Theory ∝ (ρv²)¹")
    ax.set_xlabel("ρ v² [Pa]")
    ax.set_ylabel("Volumetric rate [cm³/s]")
    ax.set_title(f"Gas/Velocity Scaling ({'PASS' if g3_q_ok else 'FAIL'})")
    ax.legend(fontsize=8)
    ax.grid(True, which="both", alpha=0.25)

    ax = axes[1]
    ax.loglog(d_vals, a3b_d_vals, "rs", ms=7, label=f"a³b (slope={p_vol_D:.2f})")
    ax.loglog(d_vals, dvdt_d_vals, "bo", ms=6, label=f"dV/dt (slope={p_dvdt_D:.2f})")
    d_line = np.geomspace(d_vals.min(), d_vals.max(), 40)
    ax.loglog(d_line, a3b_d_vals[2] * (d_line / d_vals[2]) ** 2.0, "k--", lw=1.2, label="Metzger 2010 ∝ D²")
    ax.set_xlabel("Nozzle diameter D [cm]")
    ax.set_ylabel("Volumetric rate [cm³/s]")
    ax.set_title(f"Diameter Scaling ({'PASS' if g3_D_ok else 'FAIL'})")
    ax.legend(fontsize=8)
    ax.grid(True, which="both", alpha=0.25)

    ax = axes[2]
    ax.loglog(h_vals, a3b_h_vals, "rs", ms=7, label=f"a³b (slope={p_vol_H:.2f})")
    ax.loglog(h_vals, dvdt_h_vals, "bo", ms=6, label=f"dV/dt (slope={p_dvdt_H:.2f})")
    ax.axhline(float(np.median(a3b_h_vals)), color="k", ls="--", lw=1.2, label="Theory ∝ H⁰ (independent)")
    ax.set_xlabel("Nozzle height H [cm]")
    ax.set_ylabel("Volumetric rate [cm³/s]")
    ax.set_title(f"Height Independence ({'PASS' if g3_H_ok else 'FAIL'})")
    ax.legend(fontsize=8)
    ax.grid(True, which="both", alpha=0.25)

    fig.suptitle(f"Gate 3 — Volumetric Rate Scaling a³b ∝ ρv²D² Independent of H ({'PASS' if g3_pass else 'FAIL'})", fontsize=11.5)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(PLOT_DIR / "volumetric_rate_collapse.png", dpi=160)
    plt.close(fig)

    # ── Plot 4: Metzger 2009 Fig. 12 (Ar 37 m/s) + gas d(t) & severed-drag control ──
    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.6))
    ax = axes[0]
    ts_ar = ar37["_ts"]
    t_ar = ts_ar["t_s"]
    v_ar = ts_ar["volume_m3"] * 1e6
    v_ref = 9.67 * np.power(np.maximum(t_ar, 1e-6), 0.85)
    ax.fill_between(t_ar, 0.5 * v_ref, 1.5 * v_ref, color="gray", alpha=0.25, label="±50% pass band")
    ax.plot(t_ar, v_ref, "k--", lw=2.0, label="Metzger 2009 Fig. 12: V = 9.67 t⁰·⁸⁵ mL")
    ax.plot(t_ar, v_ar, "r-", lw=2.0, label="SPH–CFD (Ar 37 m/s, H=7.62 cm, D=1.021 cm)")
    ax.set_xlabel("Time t [s]")
    ax.set_ylabel("Crater volume V [mL = cm³]")
    ax.set_title(f"Metzger 2009 Fig. 12 Comparison ({'PASS' if g4_v_ok else 'FAIL'})")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.25)

    ax = axes[1]
    for tag, lbl, col in [
        ("gas_he", "He (56 m/s)", "#1f77b4"),
        ("gas_n2", "N₂ (40 m/s)", "#2ca02c"),
        ("gas_ar", "Ar (40 m/s)", "#ff7f0e"),
        ("gas_co2", "CO₂ (40 m/s)", "#d62728"),
        ("ctrl_severed", "Severed-drag control", "#555555"),
    ]:
        ts = runs[tag]["_ts"]
        ax.plot(ts["t_s"], ts["depth_m"] * 100.0, lw=1.8, color=col, label=lbl)
    ax.set_xlabel("Time t [s]")
    ax.set_ylabel("Crater depth d [cm]")
    ax.set_title(f"Depth Evolution Across Gases & Negative Control (Gate 5: {'PASS' if g5_pass else 'FAIL'})")
    ax.legend(fontsize=8.5)
    ax.grid(True, alpha=0.25)

    fig.tight_layout()
    fig.savefig(PLOT_DIR / "fig12_ar37_and_controls.png", dpi=160)
    plt.close(fig)
    print(f"Saved plots to {PLOT_DIR}")


if __name__ == "__main__":
    main()
