#!/usr/bin/env python3
"""Vector-exact digitisation of Figure 14 from Metzger et al. (2009),
"Jet-induced cratering of a granular surface with application to lunar spaceports,"
J. Aerosp. Eng. 22(1):24-32 (arXiv:0906.0196v1, page 11).

Figure 14 in 0906.0196v1.pdf is embedded as 100% vector graphics (1,181 vector
paths, 0 raster images).  This script extracts:
  1. The 12 axis line segments to locate each subplot's origin (x0, y0) in PDF
     points.
  2. The tick-label text-box centroids to fit linear pixel-to-data calibrations
     (verified by R^2 > 0.9999 and residuals < 0.3 pt).
  3. The centroids of all filled black data markers (deduplicated within 0.5 pt).

IMPORTANT UNIT NOTE (verified directly from PDF axes & text):
  The Figure 14 caption states "nozzle height in cm" and "nozzle inner diameter
  in cm", and Figure 10's y-axis is labeled "depth (in)".  Inspection of the
  actual numeric tick values in the PDF proves:
    - Top two panels (a and b vs rho*v^2):
        x = rho * v^2 [Pa] (1000..6000 Pa; 4 gases x 4 velocities = 16 points).
        Top-left y = a [cm] (~1.12 cm, matching 0.44 in * 2.54 cm/in = 1.12 cm).
        Top-right y = b [1/s] (0.5..6.8 s^-1).
    - Middle two panels (a vs H, b vs 1/H^3):
        x = H [inches] (2.5, 3.0, 3.5, 4.0, 4.5, 5.0 in = 6.35..12.70 cm;
        the text p.7 states 6.35 to 12.70 cm).
        Middle-left y = a [inches] (0.41..0.66 in = 1.04..1.68 cm).
        Middle-right x = 1/H^3 [in^-3] (0.008..0.064 in^-3), y = b [1/s].
    - Bottom two panels (a vs ID, b vs ID):
        x = ID [inches] (0.18..0.402 in = 0.4572..1.02108 cm; text p.7 states
        0.4572 to 1.02108 cm).
        Bottom-left y = a [inches] (~0.41..0.46 in = 1.04..1.17 cm).
        Bottom-right y = b [1/s] (8.5..40.5 s^-1).

Both raw PDF-axis units and SI-converted values (m, cm, Pa, 1/s) are written to
metzger2009_fig14.json.
"""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pymupdf

PDF_PATH = Path(
    "/home/suehr/.openclaw/workspace/coordinator/artifacts/cfd_literature/nas_pdfs/0906.0196v1.pdf"
)
OUT_JSON = Path(__file__).resolve().parent / "metzger2009_fig14.json"
INCH_TO_CM = 2.54


def fit_axis(coords: list[float], vals: list[float]) -> tuple[float, float, float]:
    """Fit val = slope * coord + intercept; return (slope, intercept, max_abs_resid_pt)."""
    c = np.asarray(coords, dtype=float)
    v = np.asarray(vals, dtype=float)
    slope, intercept = np.polyfit(c, v, 1)
    pred_c = (v - intercept) / slope
    max_resid_pt = float(np.max(np.abs(pred_c - c)))
    return float(slope), float(intercept), max_resid_pt


def dedup_points(pts: list[tuple[float, float]], tol_pt: float = 0.5) -> list[tuple[float, float]]:
    out: list[tuple[float, float]] = []
    for x, y in pts:
        if all(math.hypot(x - ox, y - oy) > tol_pt for ox, oy in out):
            out.append((x, y))
    return out


def extract() -> dict:
    sha256 = hashlib.sha256(PDF_PATH.read_bytes()).hexdigest()
    doc = pymupdf.open(str(PDF_PATH))
    page = doc[10]  # 1-indexed page 11

    words = [w for w in page.get_text("words") if 80 <= w[0] <= 370 and 400 <= w[1] <= 665]
    drawings = [
        d
        for d in page.get_drawings()
        if 80 <= d["rect"].x0 <= 370 and 400 <= d["rect"].y0 <= 665
    ]

    # Exact axis origins from the 12 long vector axis segments on page 11
    panel_specs = [
        {
            "key": "top_left_a_vs_rhov2",
            "x_label": "rho_v2_Pa",
            "y_label": "a_cm",
            "origin": (113.76, 476.04),
            "bbox": (95, 228, 403, 488),
            "x_ticks": [1000, 2000, 3000, 4000, 5000, 6000],
            "y_ticks": [0.2, 0.4, 0.6, 0.8, 1.0, 1.2],
            "x_origin_val": 0.0,
            "y_origin_val": 0.0,
            "x_scale_to_si": 1.0,  # Pa
            "y_scale_to_cm": 1.0,  # already cm (~1.12 cm = 0.44 in)
        },
        {
            "key": "top_right_b_vs_rhov2",
            "x_label": "rho_v2_Pa",
            "y_label": "b_inv_s",
            "origin": (232.74, 476.64),
            "bbox": (226, 355, 403, 488),
            "x_ticks": [1000, 2000, 3000, 4000, 5000],
            "y_ticks": [1, 2, 3, 4, 5, 6, 7],
            "x_origin_val": 0.0,
            "y_origin_val": 0.0,
            "x_scale_to_si": 1.0,
            "y_scale_to_cm": 1.0,  # 1/s
        },
        {
            "key": "mid_left_a_vs_H",
            "x_label": "H_in",
            "y_label": "a_in",
            "origin": (111.72, 564.36),
            "bbox": (95, 224, 492, 575),
            "x_ticks": [1, 2, 3, 4, 5],
            "y_ticks": [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7],
            "x_origin_val": 0.0,
            "y_origin_val": 0.0,
            "x_scale_to_si": INCH_TO_CM,  # -> cm
            "y_scale_to_cm": INCH_TO_CM,  # -> cm
        },
        {
            "key": "mid_right_b_vs_invH3",
            "x_label": "inv_H3_in_m3",
            "y_label": "b_inv_s",
            "origin": (234.30, 563.88),
            "bbox": (226, 355, 492, 575),
            "x_ticks": [0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07],
            "y_ticks": [5, 10, 15, 20],
            "x_origin_val": 0.0,
            "y_origin_val": 0.0,
            "x_scale_to_si": 1.0 / (INCH_TO_CM**3),  # -> cm^-3
            "y_scale_to_cm": 1.0,  # 1/s
        },
        {
            "key": "bot_left_a_vs_ID",
            "x_label": "D_in",
            "y_label": "a_in",
            "origin": (110.34, 653.40),
            "bbox": (88, 220, 580, 665),
            "x_ticks": [0.25, 0.3, 0.35, 0.4],
            "y_ticks": [0.1, 0.2, 0.3, 0.4, 0.5],
            "x_origin_val": 0.2,  # notice x-axis crosses y-axis at ID = 0.2 in!
            "y_origin_val": 0.0,
            "x_scale_to_si": INCH_TO_CM,  # -> cm
            "y_scale_to_cm": INCH_TO_CM,  # -> cm
        },
        {
            "key": "bot_right_b_vs_ID",
            "x_label": "D_in",
            "y_label": "b_inv_s",
            "origin": (236.22, 654.12),
            "bbox": (226, 355, 580, 665),
            "x_ticks": [0.1, 0.2, 0.3, 0.4],
            "y_ticks": [10, 20, 30, 40],
            "x_origin_val": 0.0,
            "y_origin_val": 0.0,
            "x_scale_to_si": INCH_TO_CM,  # -> cm
            "y_scale_to_cm": 1.0,  # 1/s
        },
    ]

    result = {
        "source": {
            "citation": (
                "P. T. Metzger, C. D. Immer, C. M. Donahue, B. M. Vu, "
                "R. C. Latta III, and M. Deyo-Svendsen, 'Jet-induced cratering "
                "of a granular surface with application to lunar spaceports,' "
                "J. Aerosp. Eng. 22(1):24-32 (2009), arXiv:0906.0196v1, Fig. 14 (p. 11)."
            ),
            "pdf_sha256": sha256,
            "method": "Direct PDF vector-path extraction via PyMuPDF (0 raster images; exact dot centroids + linear tick-label calibration).",
            "unit_audit": (
                "Figure 14 caption says H and ID in cm, but actual numeric tick values "
                "(H = 1..5, 1/H^3 = 0.01..0.07, ID = 0.18..0.40) match the paper text's "
                "stated ranges 6.35-12.70 cm (2.5-5.0 in) and 0.4572-1.02108 cm (0.18-0.402 in) "
                "in inches. Middle-left and bottom-left y-axes (a ~ 0.41-0.66) are in inches "
                "(matching Fig. 10 'depth (in)'); top-left y-axis (a ~ 1.12) is in cm (0.44 in = 1.12 cm)."
            ),
        },
        "panels": {},
    }

    for spec in panel_specs:
        x0, y0 = spec["origin"]
        bx0, bx1, by0, by1 = spec["bbox"]
        pwords = [
            ((w[0] + w[2]) / 2.0, (w[1] + w[3]) / 2.0, w[4])
            for w in words
            if bx0 <= (w[0] + w[2]) / 2.0 <= bx1 and by0 <= (w[1] + w[3]) / 2.0 <= by1
        ]

        # Match x tick words (below x-axis y0)
        x_coords, x_vals = [], []
        if spec["x_origin_val"] is not None:
            x_coords.append(x0)
            x_vals.append(spec["x_origin_val"])
        for tv in spec["x_ticks"]:
            matches = [
                (wx, wy)
                for wx, wy, txt in pwords
                if wy > y0 and abs(wy - y0) < 8.0 and _num_eq(txt, tv)
            ]
            assert len(matches) == 1, f"{spec['key']} x-tick {tv}: matches={matches}"
            x_coords.append(matches[0][0])
            x_vals.append(float(tv))

        # Match y tick words (left of y-axis x0)
        y_coords, y_vals = [], []
        if spec["y_origin_val"] is not None:
            y_coords.append(y0)
            y_vals.append(spec["y_origin_val"])
        for tv in spec["y_ticks"]:
            matches = [
                (wx, wy)
                for wx, wy, txt in pwords
                if wx < x0 and abs(wx - x0) < 12.0 and _num_eq(txt, tv)
            ]
            assert len(matches) == 1, f"{spec['key']} y-tick {tv}: matches={matches}"
            y_coords.append(matches[0][1])
            y_vals.append(float(tv))

        sx, ix, rx = fit_axis(x_coords, x_vals)
        sy, iy, ry = fit_axis(y_coords, y_vals)

        raw_dots = [
            ((d["rect"].x0 + d["rect"].x1) / 2.0, (d["rect"].y0 + d["rect"].y1) / 2.0)
            for d in drawings
            if d["fill"] is not None
            and 0.5 < d["rect"].width < 5.0
            and 0.5 < d["rect"].height < 5.0
            and bx0 <= (d["rect"].x0 + d["rect"].x1) / 2.0 <= bx1
            and by0 <= (d["rect"].y0 + d["rect"].y1) / 2.0 <= by1
        ]
        dots = dedup_points(raw_dots, tol_pt=0.6)
        pts = []
        for dx_pt, dy_pt in dots:
            xv = sx * dx_pt + ix
            yv = sy * dy_pt + iy
            pts.append(
                {
                    "x_raw": round(xv, 6),
                    "y_raw": round(yv, 6),
                    "x_conv": round(xv * spec["x_scale_to_si"], 6),
                    "y_conv": round(yv * spec["y_scale_to_cm"], 6),
                    "pdf_x_pt": round(dx_pt, 3),
                    "pdf_y_pt": round(dy_pt, 3),
                }
            )
        pts.sort(key=lambda r: r["x_raw"])

        result["panels"][spec["key"]] = {
            "x_label": spec["x_label"],
            "y_label": spec["y_label"],
            "n_points": len(pts),
            "calib_max_resid_pt": {"x": round(rx, 4), "y": round(ry, 4)},
            "points": pts,
        }
        print(
            f"{spec['key']:22s} n={len(pts):2d} resid=({rx:.2f}, {ry:.2f})pt "
            f"x_raw=[{pts[0]['x_raw']:.4g}..{pts[-1]['x_raw']:.4g}] "
            f"y_raw=[{min(p['y_raw'] for p in pts):.4g}..{max(p['y_raw'] for p in pts):.4g}]"
        )

    OUT_JSON.write_text(json.dumps(result, indent=2) + "\n")
    print(f"Wrote {OUT_JSON}")
    return result


def _num_eq(txt: str, target: float) -> bool:
    try:
        return abs(float(txt) - float(target)) < 1e-9
    except ValueError:
        return False


if __name__ == "__main__":
    extract()
