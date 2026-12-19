#!/usr/bin/env python3
"""Apply the pre-registered band in PROTOCOL.md. Usage: evaluate.py <outdir>"""
import csv, json, math, os, sys

out = sys.argv[1]
GATED = ("depth_m", "volume_m3")
REPORTED = ("width_m", "n_eroded", "u_max_gas")


def load(name):
    p = os.path.join(out, name + ".csv")
    if not os.path.exists(p):
        return None
    with open(p) as f:
        return [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]


def rms(a, b, col):
    n = min(len(a), len(b))
    if n == 0:
        return float("nan"), 0
    return math.sqrt(sum((a[i][col] - b[i][col]) ** 2 for i in range(n)) / n), n


def mass_exact(a, b):
    n = min(len(a), len(b))
    return all(a[i]["mass_free_kg"] == b[i]["mass_free_kg"] for i in range(n))


res = {}
# Case 1: sp = 4.0 mm short
ref = load("s4_np1")
if ref:
    pert = [load(n) for n in ("s4_np1_p1", "s4_np1_m1", "s4_np1_p2")]
    pert = [p for p in pert if p]
    E = {m: max(rms(ref, p, m)[0] for p in pert) for m in GATED} if len(pert) == 3 else None
    c1 = {"n_rows_ref": len(ref), "ensemble_members": len(pert), "E": E, "runs": {}}
    for name in ("s4_np2", "s4_np4", "s4_np4_p1", "s4_np1_p1", "s4_np1_m1", "s4_np1_p2"):
        r = load(name)
        if not r:
            continue
        d = {m: rms(ref, r, m)[0] for m in GATED + REPORTED}
        entry = {"D": d, "n_rows": len(r), "mass_exact": mass_exact(ref, r)}
        if name in ("s4_np2", "s4_np4") and E is not None:
            ok = all(d[m] <= 2 * E[m] for m in GATED) and entry["mass_exact"] and len(r) == len(ref)
            entry["ratio_D_over_E"] = {m: (d[m] / E[m] if E[m] > 0 else float("inf")) for m in GATED}
            entry["verdict"] = "PASS" if ok else "FAIL"
        c1["runs"][name] = entry
    res["case1_sp4mm"] = c1

# Case 2: sp = 2.0 mm Hyper-g long
s = load("s2h_np1"); p4 = load("s2h_np4"); p4p = load("s2h_np4_p1")
if s and p4 and p4p:
    n = min(len(s), len(p4), len(p4p))
    s, p4, p4p = s[:n], p4[:n], p4p[:n]
    D = {m: rms(s, p4, m)[0] for m in GATED + REPORTED}
    S = {m: rms(p4, p4p, m)[0] for m in GATED + REPORTED}
    ok = all(D[m] <= 2 * S[m] for m in GATED) and mass_exact(s, p4)
    res["case2_sp2mm_hyper"] = {
        "t_common_end_s": s[-1]["t_s"], "n_rows": n,
        "D_np4_vs_np1": D, "spread_np4pert_vs_np4": S,
        "ratio": {m: (D[m] / S[m] if S[m] > 0 else float("inf")) for m in GATED},
        "mass_exact": mass_exact(s, p4),
        "end_rel": {m: ((p4[-1][m] - s[-1][m]) / s[-1][m] if s[-1][m] else None) for m in GATED},
        "verdict": "PASS" if ok else "FAIL",
    }
json.dump(res, open(os.path.join(out, "verdict.json"), "w"), indent=2)
print(json.dumps(res, indent=2))
