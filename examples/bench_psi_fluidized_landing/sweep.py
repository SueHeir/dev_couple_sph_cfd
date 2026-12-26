#!/usr/bin/env python3
"""Post-processing, DIRT validation gate evaluation, plots, and 1080p H.264 MP4 renderer
for `bench_psi_fluidized_landing` (dev_couple_sph_cfd PSI fluidized-landing bearing benchmark).

Produces:
  - plots/psi_fluidized_landing_1080p.mp4   (1920x1080, 24 fps H.264 < 15 MB:
      Part 1 side-by-side Dry vs Plume-Fluidized y=0 slice + synchronized telemetry;
      Part 2 Case C Asymmetric Fluidized-Rim Tilt clip)
  - plots/psi_fluidized_keyframes.png
  - plots/four_case_bearing_comparison.png
  - plots/case_c_asymmetric_tilt.png
  - plots/resolution_conservation_mpi.png
  - results_summary.json
"""

import argparse
import glob
import json
import math
import subprocess
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.colors import Normalize
import numpy as np

ROOT = Path(__file__).resolve().parent
OUT_DIR = ROOT / "out"
PLOTS_DIR = ROOT / "plots"
PLOTS_DIR.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from _common import PLUME_WITHDRAWAL, load_csv, mark_withdrawn, stamp_withdrawn, verdict

# Physical constants matching main.rs
M_LANDER = 35.0
G_MARS = 3.73
WEIGHT_N = M_LANDER * G_MARS  # 130.55 N
R_PAD = 0.22
H_CM = 0.46
THETA_TIP_DEG = math.degrees(math.atan2(R_PAD, H_CM))  # 25.56 deg
T_TD = 0.40
T_MECO = 0.48
RHO_B = 1590.0
PAD_B = 0.12
A_4PADS = 4.0 * PAD_B * PAD_B  # 0.0576 m^2


def load_json(path: Path):
    if not path.exists():
        return None
    with open(path, "r") as f:
        return json.load(f)


def bekker_terzaghi_force_band(sink_m: np.ndarray):
    """Analytical dry cohesionless shallow-foundation bearing reference band (Terzaghi/Vesic
    and Bekker 1960 scaling for 4 square 0.12x0.12 m footpads on Mars regolith, phi=33 deg).
    Returns (f_low_N, f_high_N) across sinkage sink_m >= 0."""
    gamma = RHO_B * G_MARS  # 5930.7 N/m^3
    # Vesic/Meyerhof bearing factors for phi = 33 deg: N_q ~ 26.1, N_gamma ~ 26-35
    # Square footing shape factors: s_gamma = 0.6, s_q = 1 + tan(33 deg) = 1.65
    # Mobilization ramp over ~1.5 cm elastic-plastic embedment + overburden growth
    mob = 1.0 - np.exp(-np.maximum(sink_m, 0.0) / 0.012)
    q_surf_lo = 0.5 * gamma * PAD_B * 24.0 * 0.6
    q_surf_hi = 0.5 * gamma * PAD_B * 38.0 * 0.6
    q_ov_lo = gamma * np.maximum(sink_m, 0.0) * 20.0 * 1.4
    q_ov_hi = gamma * np.maximum(sink_m, 0.0) * 30.0 * 1.7
    return (q_surf_lo * mob + q_ov_lo) * A_4PADS, (q_surf_hi * mob + q_ov_hi) * A_4PADS


def evaluate_gates():
    ca = load_csv(OUT_DIR / "case_a_dry.csv")
    cb = load_csv(OUT_DIR / "case_b_plume.csv")
    cc = load_csv(OUT_DIR / "case_c_asym.csv")
    cd = load_csv(OUT_DIR / "case_d_prefluid.csv")
    cfd_c = load_csv(OUT_DIR / "case_b_cfd_coarse.csv")
    cfd_f = load_csv(OUT_DIR / "case_b_cfd_fine.csv")
    sph_c = load_csv(OUT_DIR / "case_b_sph_coarse.csv")
    sph_m = load_csv(OUT_DIR / "case_b_sph_medium.csv")
    bud = load_json(OUT_DIR / "budget.json")
    mpi1 = load_json(OUT_DIR / "mpi_np1.json")
    mpi2 = load_json(OUT_DIR / "mpi_np2.json")
    mpi4 = load_json(OUT_DIR / "mpi_np4.json")

    summary = {"gates": {}, "cases": {}}

    def case_metrics(d):
        if d is None:
            return None
        t = d["t_s"]
        post = t >= T_TD - 1e-9
        imp = (t >= T_TD - 0.05) & (t <= T_MECO + 0.02)
        rec = t >= T_MECO + 0.10
        rho_mean = 0.5 * (d["rho_ratio_left"] + d["rho_ratio_right"])
        cfr_mean = 0.5 * (d["contact_frac_left"] + d["contact_frac_right"])
        p_mean = 0.5 * (d["p_gran_left"] + d["p_gran_right"])
        return {
            "t_end_s": float(t[-1]),
            "sink_max_cm": float(np.max(d["sink_mean_m"][post]) * 100.0) if np.any(post) else 0.0,
            "sink_final_cm": float(d["sink_mean_m"][-1] * 100.0),
            "sink_left_final_cm": float(d["sink_left_m"][-1] * 100.0),
            "sink_right_final_cm": float(d["sink_right_m"][-1] * 100.0),
            "diff_sink_max_cm": float(np.max(d["diff_sink_m"][post]) * 100.0) if np.any(post) else 0.0,
            "diff_sink_final_cm": float(d["diff_sink_m"][-1] * 100.0),
            "theta_max_deg": float(np.max(np.abs(d["theta_deg"][post]))) if np.any(post) else 0.0,
            "theta_final_deg": float(d["theta_deg"][-1]),
            "tip_margin": float(max(0.0, 1.0 - (np.max(np.abs(d["theta_deg"][post])) if np.any(post) else 0.0) / THETA_TIP_DEG)),
            "f_pad_total_max_n": float(np.max(d["f_pad_total_n"][post])) if np.any(post) else 0.0,
            "f_pad_y0_max_n": float(np.max(d["f_pad_y0_sum_n"][post])) if np.any(post) else 0.0,
            "f_pad_final_n": float(d["f_pad_total_n"][-1]),
            "vz_final_ms": float(d["vz_ms"][-1]),
            "max_disp_y0_cm": float(np.max(d["max_disp_y0_m"][post]) * 100.0) if np.any(post) else 0.0,
            "min_rho_ratio_imp": float(np.min(rho_mean[imp])) if np.any(imp) else float(np.min(rho_mean)),
            "mean_rho_ratio_rec": float(np.mean(rho_mean[rec])) if np.any(rec) else float(rho_mean[-1]),
            "min_contact_frac_imp": float(np.min(cfr_mean[imp])) if np.any(imp) else float(np.min(cfr_mean)),
            "final_contact_frac": float(cfr_mean[-1]),
            "mean_p_gran_imp_pa": float(np.mean(p_mean[imp])) if np.any(imp) else float(np.mean(p_mean)),
            "max_temp_under_pad": float(np.max(np.maximum(d["temp_left"], d["temp_right"]))),
            "rel_mass_err": float(np.max(d["rel_mass_err"])),
        }

    for name, d in [("case_a_dry", ca), ("case_b_plume", cb), ("case_c_asym", cc), ("case_d_prefluid", cd)]:
        m = case_metrics(d)
        if m is not None:
            summary["cases"][name] = m

    # Gate 1: Direct footpad-SPH contact verified in both force and local y=0 particle displacement
    g1 = {"pass": False}
    if ca is not None and cb is not None:
        ma = summary["cases"]["case_a_dry"]
        mb = summary["cases"]["case_b_plume"]
        g1 = {
            "dry_f_pad_total_max_n": ma["f_pad_total_max_n"],
            "dry_f_pad_y0_max_n": ma["f_pad_y0_max_n"],
            "dry_max_disp_y0_cm": ma["max_disp_y0_cm"],
            "plume_f_pad_y0_max_n": mb["f_pad_y0_max_n"],
            "plume_max_disp_y0_cm": mb["max_disp_y0_cm"],
            "lander_weight_n": WEIGHT_N,
            "pass": (
                ma["f_pad_total_max_n"] > WEIGHT_N
                and ma["f_pad_y0_max_n"] > 0.35 * WEIGHT_N
                and ma["max_disp_y0_cm"] >= 0.8
                and mb["f_pad_y0_max_n"] > 0.0
                and mb["max_disp_y0_cm"] >= 1.5
            ),
        }
    summary["gates"]["gate1_y0_direct_contact"] = g1

    # Gate 2: Case B plume fluidization vs Case A dry control + Case D artificial pre-fluidization bridge
    g2 = {"pass": False}
    if ca is not None and cb is not None:
        ma = summary["cases"]["case_a_dry"]
        mb = summary["cases"]["case_b_plume"]
        md = summary["cases"].get("case_d_prefluid")
        sink_ratio = mb["sink_max_cm"] / max(ma["sink_max_cm"], 1e-6)
        sink_inc_cm = mb["sink_max_cm"] - ma["sink_max_cm"]
        rho_drop = ma["min_rho_ratio_imp"] - mb["min_rho_ratio_imp"]
        cfr_drop = ma["min_contact_frac_imp"] - mb["min_contact_frac_imp"]
        prefluid_ok = True
        if md is not None:
            prefluid_ok = (md["sink_max_cm"] > ma["sink_max_cm"]) and (md["final_contact_frac"] > md["min_contact_frac_imp"] + 0.05)
        g2 = {
            "sink_dry_max_cm": ma["sink_max_cm"],
            "sink_plume_max_cm": mb["sink_max_cm"],
            "sink_increase_cm": sink_inc_cm,
            "sink_ratio_plume_over_dry": sink_ratio,
            "rho_ratio_dry_imp": ma["min_rho_ratio_imp"],
            "rho_ratio_plume_imp": mb["min_rho_ratio_imp"],
            "rho_ratio_drop": rho_drop,
            "contact_frac_dry_imp": ma["min_contact_frac_imp"],
            "contact_frac_plume_imp": mb["min_contact_frac_imp"],
            "contact_frac_drop": cfr_drop,
            "plume_vz_final_ms": mb["vz_final_ms"],
            "plume_f_pad_final_n": mb["f_pad_final_n"],
            "case_d_sink_max_cm": md["sink_max_cm"] if md else None,
            "case_d_contact_handoff": [md["min_contact_frac_imp"], md["final_contact_frac"]] if md else None,
            "pass": (
                sink_inc_cm >= 1.5
                and sink_ratio >= 1.30
                and (rho_drop > 0.01 or cfr_drop > 0.10)
                and abs(mb["vz_final_ms"]) < 0.20
                and prefluid_ok
            ),
        }
    summary["gates"]["gate2_fluidization_bearing_drop"] = g2

    # Gate 3: Case C asymmetric fluidized-rim tilt vs symmetric Case B
    g3 = {"pass": False}
    if cb is not None and cc is not None:
        mb = summary["cases"]["case_b_plume"]
        mc = summary["cases"]["case_c_asym"]
        g3 = {
            "diff_sink_sym_cm": mb["diff_sink_max_cm"],
            "diff_sink_asym_cm": mc["diff_sink_max_cm"],
            "theta_sym_max_deg": mb["theta_max_deg"],
            "theta_asym_max_deg": mc["theta_max_deg"],
            "theta_asym_final_deg": mc["theta_final_deg"],
            "theta_tip_deg": THETA_TIP_DEG,
            "tip_margin_asym": mc["tip_margin"],
            "pass": (
                mc["diff_sink_max_cm"] >= 1.5
                and mc["diff_sink_max_cm"] > 3.0 * max(mb["diff_sink_max_cm"], 0.05)
                and mc["theta_max_deg"] >= 3.0
                and mc["theta_max_deg"] > 5.0 * max(mb["theta_max_deg"], 0.05)
            ),
        }
    summary["gates"]["gate3_asymmetric_tilt"] = g3

    # Gate 4: Conservation, resolution convergence, positivity, MPI invariance
    g4 = {"pass": False}
    all_runs = [ca, cb, cc, cd, cfd_c, cfd_f, sph_c, sph_m]
    max_merr = max((float(np.max(d["rel_mass_err"])) for d in all_runs if d is not None), default=1.0)
    min_rho_pos = min((float(np.min(d["min_rho"])) for d in all_runs if d is not None), default=0.0)
    min_p_pos = min((float(np.min(d["min_p"])) for d in all_runs if d is not None), default=0.0)
    min_t_pos = min((float(np.min(d["min_t"])) for d in all_runs if d is not None), default=0.0)

    bud_ok = False
    bud_info = {}
    if bud is not None:
        max_merr = max(max_merr, float(bud["sph_mass_err"]))
        bud_ok = bool(bud.get("pass", False))
        bud_info = {
            "host": bud.get("host"),
            "sph_mass_err": float(bud["sph_mass_err"]),
            "drag_sym_err": float(bud["drag_sym_err"]),
            "gas_mass_closure": float(bud["gas_mass_closure"]),
            "gas_mom_closure": float(bud["gas_mom_closure"]),
            "gas_energy_closure": float(bud["gas_energy_closure"]),
            "n_covered": int(bud["n_covered"]),
            "n_fresh": int(bud["n_fresh"]),
        }

    mpi_ok = False
    mpi_max_rel = None
    if mpi1 is not None and mpi2 is not None and mpi4 is not None:
        keys = ["m_gas", "pz_gas", "e_gas", "noz_m", "noz_pz", "f_drag_z", "f_pgrad_z"]
        worst = 0.0
        for other in (mpi2, mpi4):
            for k in keys:
                ref = float(mpi1[k])
                val = float(other[k])
                rel = abs(val - ref) / max(abs(ref), 1e-30)
                worst = max(worst, rel)
        mpi_max_rel = worst
        mpi_ok = worst <= 1e-11

    res_ok = True
    res_info = {}
    if cb is not None and cfd_c is not None and cfd_f is not None and sph_c is not None and sph_m is not None:
        s_m = float(np.max(cb["sink_mean_m"]))
        s_cc = float(np.max(cfd_c["sink_mean_m"]))
        s_cf = float(np.max(cfd_f["sink_mean_m"]))
        s_sc = float(np.max(sph_c["sink_mean_m"]))
        s_sm = float(np.max(sph_m["sink_mean_m"]))
        s_sf = s_m
        cfd_rel = abs(s_cf - s_m) / max(s_m, 1e-6)
        sph_rel = abs(s_sf - s_sm) / max(s_sm, 1e-6)
        res_info = {
            "cfd_sink_max_cm": [s_cc * 100, s_m * 100, s_cf * 100],
            "sph_sink_max_cm": [s_sc * 100, s_sm * 100, s_sf * 100],
            "cfd_rel_diff": cfd_rel,
            "sph_rel_diff": sph_rel,
        }
        res_ok = (cfd_rel <= 0.25) and (sph_rel <= 0.25)
    else:
        res_ok = False

    g4 = {
        "max_sph_mass_err": max_merr,
        "min_rho": min_rho_pos,
        "min_p": min_p_pos,
        "min_t": min_t_pos,
        "budget": bud_info,
        "budget_pass": bud_ok,
        "mpi_max_rel_diff": mpi_max_rel,
        "mpi_pass": mpi_ok,
        "resolution": res_info,
        "resolution_pass": res_ok,
        "pass": (
            max_merr <= 1e-12
            and min_rho_pos > 0.0
            and min_p_pos > 0.0
            and min_t_pos > 0.0
            and bud_ok
            and mpi_ok
            and res_ok
        ),
    }
    summary["gates"]["gate4_conservation_resolution_mpi"] = g4

    # Gate 1 needs the plume case; its dry half stands. Gate 4 loses only its resolution part.
    g1["dry_part_ok"] = bool(
        ca is not None
        and cb is not None
        and g1["dry_f_pad_total_max_n"] > WEIGHT_N
        and g1["dry_f_pad_y0_max_n"] > 0.35 * WEIGHT_N
        and g1["dry_max_disp_y0_cm"] >= 0.8
    )
    g4["standing_parts_ok"] = bool(
        max_merr <= 1e-12
        and min(min_rho_pos, min_p_pos, min_t_pos) > 0.0
        and bud_ok
        and mpi_ok
    )
    for name, gate in summary["gates"].items():
        summary["gates"][name] = mark_withdrawn(gate, PLUME_WITHDRAWAL)
    # `mark_withdrawn` blanks every verdict; these two stand.
    summary["gates"]["gate4_conservation_resolution_mpi"].update(
        status="resolution withdrawn", budget_pass=bud_ok, mpi_pass=mpi_ok
    )
    summary["standing_parts_ok"] = g1["dry_part_ok"] and g4["standing_parts_ok"]
    summary["overall_pass"] = None
    return summary


# ─── Validation Plots ────────────────────────────────────────────────────────

def plot_four_case_comparison(summary):
    ca = load_csv(OUT_DIR / "case_a_dry.csv")
    cb = load_csv(OUT_DIR / "case_b_plume.csv")
    cc = load_csv(OUT_DIR / "case_c_asym.csv")
    cd = load_csv(OUT_DIR / "case_d_prefluid.csv")
    if ca is None or cb is None:
        return

    fig, axes = plt.subplots(2, 2, figsize=(13.5, 9.0), dpi=160)

    # (0,0) Mean footpad sinkage across all 4 cases
    ax = axes[0, 0]
    for d, lbl, col, ls in [
        (ca, "Case A: Dry control (plume off)", "#2ca02c", "-"),
        (cb, "Case B: Live CFD plume-fluidized", "#d62728", "-"),
        (cc, "Case C: Asymmetric fluidized-rim", "#9467bd", "--"),
        (cd, "Case D: Artificially pre-fluidized (defluidization)", "#ff7f0e", "-."),
    ]:
        if d is not None:
            ax.plot(d["t_s"], d["sink_mean_m"] * 100, color=col, ls=ls, lw=2.2, label=lbl)
    ax.axvline(T_TD, color="#444", ls=":", lw=1.2, label="Touchdown (0.40 s)")
    ax.axvline(T_MECO, color="#d62728", ls=":", lw=1.2, label="MECO (0.48 s)")
    ax.set_xlim(0.35, 0.90)
    ax.set_xlabel("Time t [s]")
    ax.set_ylabel("Mean footpad sinkage [cm]")
    ax.set_title("Footpad Sinkage: Dry vs Live Plume vs Pre-Fluidized")
    ax.legend(fontsize=8.2, loc="upper left")
    ax.grid(alpha=0.3)

    # (0,1) Force-sinkage curve vs Bekker/Terzaghi dry reference band
    ax = axes[0, 1]
    s_grid = np.linspace(0.0, 0.10, 200)
    f_lo, f_hi = bekker_terzaghi_force_band(s_grid)
    ax.fill_between(s_grid * 100, f_lo, f_hi, color="#2ca02c", alpha=0.14, label="Terzaghi/Bekker dry band")
    for d, lbl, col in [
        (ca, "Case A: Dry", "#2ca02c"),
        (cb, "Case B: Live Plume", "#d62728"),
        (cd, "Case D: Pre-Fluidized", "#ff7f0e"),
    ]:
        if d is not None:
            m = d["t_s"] >= T_TD
            ax.plot(d["sink_mean_m"][m] * 100, d["f_pad_total_n"][m], color=col, lw=2.0, label=lbl)
    ax.axhline(WEIGHT_N, color="#333", ls="--", lw=1.2, label=f"Lander weight mg ({WEIGHT_N:.0f} N)")
    ax.set_xlabel("Mean footpad sinkage [cm]")
    ax.set_ylabel("Total 4-pad SPH reaction F_z [N]")
    ax.set_title("Bearing-Sinkage Response vs Dry Analytical Band")
    ax.legend(fontsize=8.2)
    ax.grid(alpha=0.3)

    # (1,0) Under-pad density ratio rho / rho_c (dilation indicator)
    ax = axes[1, 0]
    for d, lbl, col, ls in [
        (ca, "Case A: Dry", "#2ca02c", "-"),
        (cb, "Case B: Live Plume", "#d62728", "-"),
        (cd, "Case D: Pre-Fluidized", "#ff7f0e", "-."),
    ]:
        if d is not None:
            rho_m = 0.5 * (d["rho_ratio_left"] + d["rho_ratio_right"])
            ax.plot(d["t_s"], rho_m, color=col, ls=ls, lw=2.2, label=lbl)
    ax.axhline(1.0, color="#111", ls="--", lw=1.3, label=r"Critical $\rho/\rho_c = 1$ (contact onset)")
    ax.axvline(T_TD, color="#444", ls=":", lw=1.2)
    ax.axvline(T_MECO, color="#d62728", ls=":", lw=1.2)
    ax.set_xlabel("Time t [s]")
    ax.set_ylabel(r"Under-pad mean $\rho / \rho_c$")
    ax.set_title(r"Under-Pad Dilation ($\rho < \rho_c$) & Post-MECO Consolidation")
    ax.legend(fontsize=8.2)
    ax.grid(alpha=0.3)

    # (1,1) Enduring-contact vs collisional branch fraction under y=0 footpads
    ax = axes[1, 1]
    for d, lbl, col, ls in [
        (ca, "Case A: Dry contact frac", "#2ca02c", "-"),
        (cb, "Case B: Plume contact frac", "#d62728", "-"),
        (cd, "Case D: Pre-Fluid contact frac", "#ff7f0e", "-."),
    ]:
        if d is not None:
            cfr = 0.5 * (d["contact_frac_left"] + d["contact_frac_right"]) * 100.0
            ax.plot(d["t_s"], cfr, color=col, ls=ls, lw=2.2, label=lbl)
    ax.axvline(T_TD, color="#444", ls=":", lw=1.2)
    ax.axvline(T_MECO, color="#d62728", ls=":", lw=1.2)
    ax.set_xlabel("Time t [s]")
    ax.set_ylabel("Enduring-contact branch fraction [%]")
    ax.set_title("Two-Branch Stress Handoff Under y = 0 Footpads")
    ax.set_ylim(-5, 105)
    ax.legend(fontsize=8.2)
    ax.grid(alpha=0.3)

    fig.suptitle("PSI Fluidized-Regolith Landing: 4-Case Two-Way Bearing Comparison", fontsize=13, fontweight="bold")
    fig.tight_layout()
    stamp_withdrawn(fig, "Cases B and C (plume); Cases A and D use no plume", above=True)
    fig.savefig(PLOTS_DIR / "four_case_bearing_comparison.png", dpi=160, bbox_inches="tight")
    plt.close(fig)


def plot_case_c_asymmetric(summary):
    cb = load_csv(OUT_DIR / "case_b_plume.csv")
    cc = load_csv(OUT_DIR / "case_c_asym.csv")
    if cb is None or cc is None:
        return

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.6), dpi=160)

    ax = axes[0]
    ax.plot(cc["t_s"], cc["sink_left_m"] * 100, color="#d62728", lw=2.3, label="Case C: -x pad (fluidized crater)")
    ax.plot(cc["t_s"], cc["sink_right_m"] * 100, color="#1f77b4", lw=2.3, label="Case C: +x pad (firm outer rim)")
    ax.plot(cb["t_s"], cb["sink_mean_m"] * 100, color="#666", ls="--", lw=1.6, label="Case B: Symmetric plume")
    ax.axvline(T_TD, color="#444", ls=":", lw=1.2)
    ax.axvline(T_MECO, color="#d62728", ls=":", lw=1.2)
    ax.set_xlim(0.35, 0.90)
    ax.set_xlabel("Time t [s]")
    ax.set_ylabel("Footpad sinkage [cm]")
    ax.set_title("Differential Footpad Sinkage (y = 0 Pads)")
    ax.legend(fontsize=8.2)
    ax.grid(alpha=0.3)

    ax = axes[1]
    ax.plot(cc["t_s"], np.abs(cc["theta_deg"]), color="#9467bd", lw=2.4, label=r"Case C: $|\theta(t)|$ (asym rim)")
    ax.plot(cb["t_s"], np.abs(cb["theta_deg"]), color="#2ca02c", ls="--", lw=1.8, label=r"Case B: $|\theta(t)|$ (symmetric)")
    ax.axhline(THETA_TIP_DEG, color="#d62728", ls="-.", lw=1.4, label=f"Static tip-over limit ({THETA_TIP_DEG:.1f}°)")
    ax.axvline(T_TD, color="#444", ls=":", lw=1.2)
    ax.set_xlim(0.35, 0.90)
    ax.set_xlabel("Time t [s]")
    ax.set_ylabel("Lander pitch tilt |θ| [deg]")
    ax.set_title("Pitch Tilt Angle & Tip-Over Margin")
    ax.legend(fontsize=8.2)
    ax.grid(alpha=0.3)

    ax = axes[2]
    ax.plot(cc["t_s"], cc["f_pad_left_n"], color="#d62728", lw=2.2, label="-x pad F_z (fluidized crater)")
    ax.plot(cc["t_s"], cc["f_pad_right_n"], color="#1f77b4", lw=2.2, label="+x pad F_z (firm outer rim)")
    ax.axvline(T_TD, color="#444", ls=":", lw=1.2)
    ax.set_xlim(0.35, 0.90)
    ax.set_xlabel("Time t [s]")
    ax.set_ylabel("Per-footpad vertical reaction [N]")
    ax.set_title("Asymmetric Footpad Reaction Forces")
    ax.legend(fontsize=8.2)
    ax.grid(alpha=0.3)

    fig.suptitle("Gate 3: Case C Asymmetric Fluidized-Rim Tilt vs Symmetric Case B", fontsize=12.5, fontweight="bold")
    fig.tight_layout()
    stamp_withdrawn(fig, "every curve (see README)", above=True)
    fig.savefig(PLOTS_DIR / "case_c_asymmetric_tilt.png", dpi=160, bbox_inches="tight")
    plt.close(fig)


def plot_resolution_and_gates(summary):
    cb = load_csv(OUT_DIR / "case_b_plume.csv")
    cfd_c = load_csv(OUT_DIR / "case_b_cfd_coarse.csv")
    cfd_f = load_csv(OUT_DIR / "case_b_cfd_fine.csv")
    sph_c = load_csv(OUT_DIR / "case_b_sph_coarse.csv")
    sph_m = load_csv(OUT_DIR / "case_b_sph_medium.csv")
    if cb is None:
        return

    fig, axes = plt.subplots(1, 3, figsize=(14.4, 4.5), dpi=160)

    ax = axes[0]
    if cfd_c is not None:
        ax.plot(cfd_c["t_s"], cfd_c["sink_mean_m"] * 100, "--", lw=1.8, label="CFD Coarse (18×18×24)")
    ax.plot(cb["t_s"], cb["sink_mean_m"] * 100, lw=2.2, label="CFD Medium (24×24×32)")
    if cfd_f is not None:
        ax.plot(cfd_f["t_s"], cfd_f["sink_mean_m"] * 100, "-.", lw=2.0, label="CFD Fine (30×30×40)")
    ax.set_xlim(0.35, 0.90)
    ax.set_xlabel("Time t [s]")
    ax.set_ylabel("Mean footpad sinkage [cm]")
    ax.set_title("Gate 4a: CFD Grid Convergence (Case B)")
    ax.legend(fontsize=8.2)
    ax.grid(alpha=0.3)

    ax = axes[1]
    if sph_c is not None:
        ax.plot(sph_c["t_s"], sph_c["sink_mean_m"] * 100, "--", lw=1.8, label="SPH Coarse (sp=4.5 cm)")
    if sph_m is not None:
        ax.plot(sph_m["t_s"], sph_m["sink_mean_m"] * 100, "-.", lw=2.0, label="SPH Medium (sp=3.6 cm)")
    ax.plot(cb["t_s"], cb["sink_mean_m"] * 100, lw=2.2, label="SPH Fine (sp=3.0 cm)")
    ax.set_xlim(0.35, 0.90)
    ax.set_xlabel("Time t [s]")
    ax.set_ylabel("Mean footpad sinkage [cm]")
    ax.set_title("Gate 4b: SPH Resolution Convergence (Case B)")
    ax.legend(fontsize=8.2)
    ax.grid(alpha=0.3)

    ax = axes[2]
    g4 = summary["gates"].get("gate4_conservation_resolution_mpi", {})
    bud = g4.get("budget", {})
    labels = ["SPH\nMass", "Gas\nMass", "Gas\nMom", "Gas\nEnergy", "Drag\nSym", "MPI\n1/2/4"]
    vals = [
        max(g4.get("max_sph_mass_err", 1e-16), 1e-16),
        max(bud.get("gas_mass_closure", 1e-16), 1e-16),
        max(bud.get("gas_mom_closure", 1e-16), 1e-16),
        max(bud.get("gas_energy_closure", 1e-16), 1e-16),
        max(bud.get("drag_sym_err", 1e-16), 1e-16),
        max(g4.get("mpi_max_rel_diff") or 1e-16, 1e-16),
    ]
    colors = ["#2ca02c" if v <= 1e-11 else "#d62728" for v in vals]
    ax.bar(labels, vals, color=colors, width=0.58)
    ax.axhline(1e-12, color="#d62728", ls="--", lw=1.3, label="Budget threshold (1e-12)")
    ax.set_yscale("log")
    ax.set_ylim(1e-17, 1e-8)
    ax.set_ylabel("Relative error")
    ax.set_title("Gate 4c: Conservation & MPI Invariance")
    ax.legend(fontsize=8.2)
    ax.grid(alpha=0.3, axis="y")

    fig.suptitle("Gate 4: Resolution Convergence, Conservation & MPI Invariance", fontsize=12.5, fontweight="bold")
    fig.tight_layout()
    stamp_withdrawn(fig, "Gates 4a and 4b; Gate 4c stands", above=True)
    fig.savefig(PLOTS_DIR / "resolution_conservation_mpi.png", dpi=160, bbox_inches="tight")
    plt.close(fig)


# ─── Video Frame Helpers & 1080p H.264 MP4 Renderer ──────────────────────────

def load_frame(vdir: Path, idx: int):
    sph_p = vdir / f"sph_{idx:04d}.csv"
    cfd_p = vdir / f"cfd_{idx:04d}.csv"
    land_p = vdir / f"lander_{idx:04d}.json"
    if not (sph_p.exists() and land_p.exists()):
        return None
    with open(land_p, "r") as f:
        lander = json.load(f)
    sph = np.genfromtxt(sph_p, delimiter=",", names=True, skip_header=1)
    cfd = np.genfromtxt(cfd_p, delimiter=",", names=True, skip_header=1) if cfd_p.exists() else None
    return lander, cfd, sph


def draw_y0_slice(ax, lander, cfd, sph, title, show_plume=True, xlim=(-0.58, 0.58), ylim=(-0.42, 0.72)):
    ax.set_facecolor("#0d1117")
    if show_plume and cfd is not None and len(cfd) > 0:
        xs = np.unique(cfd["x"])
        zs = np.unique(cfd["z"])
        nx, nz = len(xs), len(zs)
        X = cfd["x"].reshape(nz, nx)
        Z = cfd["z"].reshape(nz, nx)
        mach = cfd["mach"].reshape(nz, nx)
        solid = cfd["solid"].reshape(nz, nx)
        m_plot = np.ma.masked_where(solid > 0.5, mach)
        ax.pcolormesh(X, Z, m_plot, cmap="inferno", vmin=0.0, vmax=2.2, shading="auto", alpha=0.62, zorder=1)
        if np.nanmax(mach) > 1.05:
            ax.contour(X, Z, mach, levels=[1.0], colors=["#00f5d4"], linewidths=1.2, linestyles="--", zorder=2)

    # Free SPH particles in y = 0 slice, coloured by rho/rho_c (fluidization state)
    free = sph["is_boundary"] == 0
    floor = sph["is_boundary"] == 1
    pads = sph["is_boundary"] == 2

    if np.any(floor):
        ax.scatter(sph["x"][floor], sph["z"][floor], s=20, c="#4a4e57", marker="s", edgecolors="none", zorder=3)
    if np.any(free):
        rho_r = np.clip(sph["rho_ratio"][free], 0.85, 1.08)
        sc = ax.scatter(
            sph["x"][free],
            sph["z"][free],
            s=36,
            c=rho_r,
            cmap="coolwarm_r",
            vmin=0.88,
            vmax=1.06,
            edgecolors="#111111",
            linewidths=0.25,
            zorder=4,
        )
    else:
        sc = None

    # Actual y = 0 footpad SPH boundary particles (NEVER projected from off-plane!)
    if np.any(pads):
        ax.scatter(
            sph["x"][pads],
            sph["z"][pads],
            s=48,
            c="#ffd166",
            marker="s",
            edgecolors="#111111",
            linewidths=0.6,
            zorder=7,
            label="y=0 Footpad SPH particles",
        )

    # Draw lander hull, nozzle, and leg struts connecting to the real y=0 footpads
    xc = lander["x_cm"]
    zc = lander["z_cm"]
    rh = lander["r_hull"]
    rn = lander["r_nozzle"]
    r_pad = lander["r_pad"]
    th = math.radians(lander["theta_deg"])
    ct, st = math.cos(th), math.sin(th)
    active = lander["nozzle_active"]

    # Rigidly rotated leg struts from hull shoulder to (-R_PAD, 0) and (+R_PAD, 0) footpad tops
    # Right-hand rotation by +theta about +y: x' = x*cos(th) + z*sin(th), z' = -x*sin(th) + z*cos(th)
    for sgn in (-1.0, 1.0):
        px = xc + sgn * r_pad * ct + (-H_CM + 0.04) * st
        pz = zc - sgn * r_pad * st + (-H_CM + 0.04) * ct
        sx = xc + sgn * 0.72 * rh * ct
        sz = zc - sgn * 0.72 * rh * st
        ax.plot([sx, px], [sz, pz], color="#e5e9f0", lw=3.0, solid_capstyle="round", zorder=6)

    hull = patches.Circle((xc, zc), rh, facecolor="#6c757d", edgecolor="#f8f9fa", lw=1.6, zorder=6)
    ax.add_patch(hull)
    noz_col = "#ff4d4d" if active else "#343a40"
    noz_x = xc + (-rh) * st
    noz_z = zc + (-rh) * ct
    noz_box = patches.Rectangle((noz_x - rn, noz_z - 0.03), 2 * rn, 0.05, facecolor=noz_col, edgecolor="#f8f9fa", lw=1.0, zorder=6)
    ax.add_patch(noz_box)

    ax.axhline(lander["z0_bed"], color="#aaaaaa", ls=":", lw=0.9, alpha=0.6, zorder=2)
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_aspect("equal", adjustable="box")
    ax.set_title(title, color="white", fontsize=11.5, fontweight="bold", pad=6)
    ax.set_xlabel("x [m]  (strict y = 0 slice, |y| ≤ 1.5 sp)", color="#cccccc", fontsize=9)
    ax.set_ylabel("z [m]", color="#cccccc", fontsize=9)
    ax.tick_params(colors="#cccccc", labelsize=8.5)
    for spn in ax.spines.values():
        spn.set_color("#444c56")

    status = "ENGINE ON" if active else "MECO / OFF"
    badge_col = "#ff6b6b" if active else "#69db7c"
    ax.text(
        0.02, 0.96,
        f"t = {lander['t']:.3f} s  |  {status}\n"
        f"F_y0 = {lander['f_pad_left'] + lander['f_pad_right']:.0f} N  |  θ = {lander['theta_deg']:+.1f}°\n"
        f"ρ/ρ_c(L,R) = ({lander['rho_ratio_left']:.3f}, {lander['rho_ratio_right']:.3f})",
        transform=ax.transAxes,
        va="top", ha="left",
        fontsize=8.5, color="white", family="monospace",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#161b22", edgecolor=badge_col, alpha=0.88),
        zorder=10,
    )
    return sc


def render_keyframes_and_video():
    v_dry = OUT_DIR / "frames_dry"
    v_plume = OUT_DIR / "frames_plume"
    v_asym = OUT_DIR / "frames_asym"
    ca = load_csv(OUT_DIR / "case_a_dry.csv")
    cb = load_csv(OUT_DIR / "case_b_plume.csv")
    cc = load_csv(OUT_DIR / "case_c_asym.csv")

    n_dry = len(glob.glob(str(v_dry / "lander_*.json")))
    n_plume = len(glob.glob(str(v_plume / "lander_*.json")))
    n_asym = len(glob.glob(str(v_asym / "lander_*.json")))
    if n_dry == 0 or n_plume == 0 or ca is None or cb is None:
        print("Video frames missing; skipping video rendering.")
        return

    # 1. Keyframes PNG (Dry vs Plume at touchdown + settled, plus Case C Asymmetric Tilt)
    fig, axes = plt.subplots(1, 3, figsize=(16.0, 5.4), dpi=150, facecolor="#0d1117")
    idx_end = min(n_dry, n_plume) - 1
    ld, cd_f, sd = load_frame(v_dry, idx_end)
    lp, cp_f, sp_f = load_frame(v_plume, idx_end)
    draw_y0_slice(axes[0], ld, cd_f, sd, "Case A: Dry Bed Touchdown (y = 0 slice)", show_plume=False)
    sc = draw_y0_slice(axes[1], lp, cp_f, sp_f, "Case B: Live Plume-Fluidized Touchdown", show_plume=True)
    if n_asym > 0:
        la, ca_f, sa = load_frame(v_asym, n_asym - 1)
        draw_y0_slice(axes[2], la, ca_f, sa, "Case C: Asymmetric Fluidized-Rim Tilt", show_plume=True)
    if sc is not None:
        cbar = fig.colorbar(sc, ax=axes.ravel().tolist(), shrink=0.78, pad=0.02)
        cbar.set_label(r"Granular density ratio $\rho / \rho_c$ (< 1: dilated/fluidized, ≥ 1: contact)", color="white", fontsize=9.5)
        cbar.ax.yaxis.set_tick_params(color="white")
        plt.setp(plt.getp(cbar.ax.axes, "yticklabels"), color="white")
    fig.suptitle("Strict y = 0 Centerline Footpad Slice (|y| ≤ 1.5 sp — Direct Contact, Zero Off-Plane Projection)", color="white", fontsize=13, fontweight="bold")
    fig.savefig(PLOTS_DIR / "psi_fluidized_keyframes.png", dpi=150, facecolor="#0d1117")
    plt.close(fig)

    # 2. 1080p H.264 MP4 (< 15 MB) via imageio-ffmpeg / ffmpeg
    mp4_path = PLOTS_DIR / "psi_fluidized_landing_1080p.mp4"
    try:
        import imageio_ffmpeg
        ffmpeg_exe = imageio_ffmpeg.get_ffmpeg_exe()
    except Exception:
        ffmpeg_exe = "ffmpeg"

    cmd = [
        ffmpeg_exe, "-y",
        "-f", "rawvideo", "-vcodec", "rawvideo",
        "-s", "1920x1080", "-pix_fmt", "rgb24", "-r", "24",
        "-i", "-",
        "-an", "-vcodec", "libx264", "-pix_fmt", "yuv420p",
        "-crf", "22", "-preset", "medium", "-movflags", "+faststart",
        str(mp4_path),
    ]
    proc = subprocess.Popen(cmd, stdin=subprocess.PIPE)

    # Part 1: Side-by-side Dry (Left) vs Live Plume-Fluidized (Right) + synchronized traces
    n_pair = min(n_dry, n_plume)
    fig = plt.figure(figsize=(19.2, 10.8), dpi=100, facecolor="#0d1117")
    gs = fig.add_gridspec(2, 3, height_ratios=[2.25, 1.0], hspace=0.26, wspace=0.20, left=0.045, right=0.96, top=0.92, bottom=0.06)

    for idx in range(n_pair):
        fig.clf()
        ax_l = fig.add_subplot(gs[0, 0:1])
        # Use 2 equal top columns via separate gridspec for clean 50/50 split
        gs_top = fig.add_gridspec(1, 2, left=0.045, right=0.94, top=0.92, bottom=0.35, wspace=0.14)
        gs_bot = fig.add_gridspec(1, 3, left=0.055, right=0.955, top=0.27, bottom=0.06, wspace=0.22)
        ax_l.remove()
        ax_l = fig.add_subplot(gs_top[0, 0])
        ax_r = fig.add_subplot(gs_top[0, 1])

        ld, cd_f, sd = load_frame(v_dry, idx)
        lp, cp_f, sp_f = load_frame(v_plume, idx)
        draw_y0_slice(ax_l, ld, cd_f, sd, "LEFT: Case A — Dry Bed Touchdown (Plume OFF)", show_plume=False)
        sc = draw_y0_slice(ax_r, lp, cp_f, sp_f, "RIGHT: Case B — Live CFD Plume-Fluidized Touchdown", show_plume=True)
        if sc is not None:
            cax = fig.add_axes([0.95, 0.37, 0.012, 0.53])
            cb_bar = fig.colorbar(sc, cax=cax)
            cb_bar.set_label(r"$\rho / \rho_c$", color="white", fontsize=10)
            cb_bar.ax.yaxis.set_tick_params(color="white")
            plt.setp(plt.getp(cb_bar.ax.axes, "yticklabels"), color="white")

        t_now = lp["t"]
        # Bottom synchronized traces
        ax1 = fig.add_subplot(gs_bot[0, 0])
        ax2 = fig.add_subplot(gs_bot[0, 1])
        ax3 = fig.add_subplot(gs_bot[0, 2])
        for a in (ax1, ax2, ax3):
            a.set_facecolor("#161b22")
            a.tick_params(colors="#cccccc", labelsize=8.5)
            for spn in a.spines.values():
                spn.set_color("#444c56")
            a.grid(alpha=0.25, color="#888")

        ma = ca["t_s"] <= t_now + 1e-6
        mb = cb["t_s"] <= t_now + 1e-6
        ax1.plot(ca["t_s"][ma], ca["sink_mean_m"][ma] * 100, color="#69db7c", lw=2.2, label="Dry (Case A)")
        ax1.plot(cb["t_s"][mb], cb["sink_mean_m"][mb] * 100, color="#ff6b6b", lw=2.2, label="Plume-Fluidized (Case B)")
        ax1.axvline(T_TD, color="#aaa", ls=":", lw=1.0)
        ax1.axvline(T_MECO, color="#ff6b6b", ls=":", lw=1.0)
        ax1.set_xlim(0.0, 0.90)
        ax1.set_ylim(0.0, max(float(np.max(cb["sink_mean_m"])) * 115.0, 6.0))
        ax1.set_xlabel("Time t [s]", color="#ccc", fontsize=9)
        ax1.set_ylabel("Mean Sinkage [cm]", color="#ccc", fontsize=9)
        ax1.set_title("Footpad Sinkage z_sink(t)", color="white", fontsize=10)
        ax1.legend(fontsize=8, facecolor="#0d1117", labelcolor="white")

        ax2.plot(ca["t_s"][ma], ca["f_pad_total_n"][ma], color="#69db7c", lw=2.2, label="Dry F_pad")
        ax2.plot(cb["t_s"][mb], cb["f_pad_total_n"][mb], color="#ff6b6b", lw=2.2, label="Plume F_pad")
        ax2.axhline(WEIGHT_N, color="#ffd166", ls="--", lw=1.1, label="Weight mg")
        ax2.set_xlim(0.0, 0.90)
        ax2.set_ylim(0.0, max(float(np.max(ca["f_pad_total_n"])) * 1.15, 250.0))
        ax2.set_xlabel("Time t [s]", color="#ccc", fontsize=9)
        ax2.set_ylabel("Footpad Reaction [N]", color="#ccc", fontsize=9)
        ax2.set_title("4-Pad SPH Bed Reaction F_z(t)", color="white", fontsize=10)
        ax2.legend(fontsize=8, facecolor="#0d1117", labelcolor="white")

        rho_a = 0.5 * (ca["rho_ratio_left"] + ca["rho_ratio_right"])
        rho_b = 0.5 * (cb["rho_ratio_left"] + cb["rho_ratio_right"])
        ax3.plot(ca["t_s"][ma], rho_a[ma], color="#69db7c", lw=2.2, label="Dry ρ/ρ_c")
        ax3.plot(cb["t_s"][mb], rho_b[mb], color="#ff6b6b", lw=2.2, label="Plume ρ/ρ_c")
        ax3.axhline(1.0, color="#ffd166", ls="--", lw=1.1, label="ρ/ρ_c = 1 (contact onset)")
        ax3.set_xlim(0.0, 0.90)
        ax3.set_ylim(0.85, 1.08)
        ax3.set_xlabel("Time t [s]", color="#ccc", fontsize=9)
        ax3.set_ylabel("Under-pad ρ / ρ_c", color="#ccc", fontsize=9)
        ax3.set_title("Under-Pad Fluidization State ρ/ρ_c(t)", color="white", fontsize=10)
        ax3.legend(fontsize=8, facecolor="#0d1117", labelcolor="white")

        fig.suptitle(
            "PSI Fluidized-Regolith Touchdown (y = 0 Footpad Slice, |y| ≤ 1.5 sp) — Dry Control vs Live CFD Plume",
            color="white", fontsize=14, fontweight="bold", y=0.975,
        )
        fig.canvas.draw()
        buf = np.asarray(fig.canvas.buffer_rgba())[:, :, :3]
        proc.stdin.write(buf.tobytes())

    # Part 2: Short clip of Case C Asymmetric Fluidized-Rim Tilt (every 2nd frame for crisp pacing)
    if n_asym > 0 and cc is not None:
        for idx in range(0, n_asym, 2):
            fig.clf()
            gs_main = fig.add_gridspec(1, 2, width_ratios=[1.45, 1.0], left=0.05, right=0.96, top=0.90, bottom=0.08, wspace=0.18)
            ax_s = fig.add_subplot(gs_main[0, 0])
            gs_r = gs_main[0, 1].subgridspec(2, 1, hspace=0.30)
            ax_t1 = fig.add_subplot(gs_r[0, 0])
            ax_t2 = fig.add_subplot(gs_r[1, 0])

            la, ca_f, sa = load_frame(v_asym, idx)
            draw_y0_slice(ax_s, la, ca_f, sa, "PART 2: Case C — Asymmetric Fluidized-Rim Landing (y = 0 Slice)", show_plume=True)
            t_now = la["t"]
            mc = cc["t_s"] <= t_now + 1e-6

            for a in (ax_t1, ax_t2):
                a.set_facecolor("#161b22")
                a.tick_params(colors="#cccccc", labelsize=9)
                for spn in a.spines.values():
                    spn.set_color("#444c56")
                a.grid(alpha=0.25, color="#888")

            ax_t1.plot(cc["t_s"][mc], cc["sink_left_m"][mc] * 100, color="#ff6b6b", lw=2.3, label="-x pad (fluidized crater)")
            ax_t1.plot(cc["t_s"][mc], cc["sink_right_m"][mc] * 100, color="#74c0fc", lw=2.3, label="+x pad (firm outer rim)")
            ax_t1.axvline(T_TD, color="#aaa", ls=":", lw=1.0)
            ax_t1.set_xlim(0.0, 0.90)
            ax_t1.set_ylim(0.0, max(float(np.max(cc["sink_left_m"])) * 115.0, 8.0))
            ax_t1.set_xlabel("Time t [s]", color="#ccc")
            ax_t1.set_ylabel("Footpad Sinkage [cm]", color="#ccc")
            ax_t1.set_title("Differential Footpad Sinkage (Left vs Right)", color="white", fontsize=11)
            ax_t1.legend(fontsize=9, facecolor="#0d1117", labelcolor="white")

            ax_t2.plot(cc["t_s"][mc], cc["theta_deg"][mc], color="#da77f2", lw=2.5, label="Lander pitch tilt θ(t)")
            ax_t2.axhline(0.0, color="#888", lw=0.9)
            ax_t2.axhline(-THETA_TIP_DEG, color="#ff6b6b", ls="--", lw=1.1, label=f"Tip-over limit (±{THETA_TIP_DEG:.1f}°)")
            ax_t2.axhline(THETA_TIP_DEG, color="#ff6b6b", ls="--", lw=1.1)
            ax_t2.set_xlim(0.0, 0.90)
            ax_t2.set_ylim(-THETA_TIP_DEG * 1.15, THETA_TIP_DEG * 1.15)
            ax_t2.set_xlabel("Time t [s]", color="#ccc")
            ax_t2.set_ylabel("Pitch Tilt θ [deg]", color="#ccc")
            ax_t2.set_title("Lander Pitch Tilt & Tip-Over Margin", color="white", fontsize=11)
            ax_t2.legend(fontsize=9, facecolor="#0d1117", labelcolor="white")

            fig.suptitle(
                "Case C: Asymmetric Fluidized-Rim Touchdown — Differential Sinkage & Pitch Tilt",
                color="white", fontsize=14, fontweight="bold", y=0.97,
            )
            fig.canvas.draw()
            buf = np.asarray(fig.canvas.buffer_rgba())[:, :, :3]
            proc.stdin.write(buf.tobytes())

    proc.stdin.close()
    rc = proc.wait()
    plt.close(fig)
    if rc == 0 and mp4_path.exists():
        mb = mp4_path.stat().st_size / (1024 * 1024)
        print(f"Rendered {mp4_path} ({mb:.2f} MB)")
    else:
        print(f"ffmpeg exited with code {rc}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--no-video", action="store_true", help="Skip 1080p MP4 rendering")
    args = parser.parse_args()

    summary = evaluate_gates()
    with open(ROOT / "results_summary.json", "w") as f:
        json.dump(summary, f, indent=2)

    plot_four_case_comparison(summary)
    plot_case_c_asymmetric(summary)
    plot_resolution_and_gates(summary)
    if not args.no_video:
        render_keyframes_and_video()

    print("\n=== bench_psi_fluidized_landing Gate Summary ===")
    for k, v in summary["gates"].items():
        print(f"  {k}: {verdict(v)}")
    print(f"STANDING PARTS: {'PASS' if summary['standing_parts_ok'] else 'FAIL'}")
    if not summary["standing_parts_ok"]:
        sys.exit(1)


if __name__ == "__main__":
    main()
