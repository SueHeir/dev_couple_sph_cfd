#!/usr/bin/env python3
"""Requirements 1 to 4 of PILOT.md from the runs of stage 1. Usage: pilot_check.py out/pilot

Exits with 1 if one of them does not hold."""
import csv
import re
import sys
from pathlib import Path

ONSET_CM3 = 10.0
LATEST_ONSET_S = 0.3
NUMBER = r"(-?[\d.]+(?:e-?\d+)?)"


def start_up(log: str) -> list[list[float]]:
    """Momentum flux, half-width, centre speed and force on the bed, by eighth."""
    pattern = (rf"^START .* flux={NUMBER}N half_width={NUMBER}mm centre={NUMBER}m/s; "
               rf"mean force on the bed={NUMBER}N$")
    return [[float(x) for x in m] for m in re.findall(pattern, log, re.M)]


def at(t: list[float], y: list[float], when: float) -> float | None:
    for i in range(1, len(t)):
        if t[i - 1] <= when <= t[i]:
            return y[i - 1] + (y[i] - y[i - 1]) * (when - t[i - 1]) / (t[i] - t[i - 1])
    return None


def onset(t: list[float], volume: list[float]) -> float | None:
    for i in range(1, len(t)):
        if volume[i - 1] < ONSET_CM3 <= volume[i]:
            return t[i - 1] + (t[i] - t[i - 1]) * (ONSET_CM3 - volume[i - 1]) / (volume[i] - volume[i - 1])
    return None


def main() -> int:
    out = Path(sys.argv[1])
    names = ["01_base", "02_refined", "03_parcels"]
    logs = {n: (out / f"{n}.log").read_text() for n in names}
    jets = {n: start_up(logs[n]) for n in names}
    for n in names:
        if len(jets[n]) != 8:
            sys.exit(f"{n}: {len(jets[n])} readable START lines instead of 8")
    ok = True

    def check(number: int, what: str, value: float | None, limit: float) -> None:
        nonlocal ok
        good = value is not None and value <= limit
        ok &= good
        shown = "not reached" if value is None else f"{100 * value:.1f} %"
        print(f"  {number}  {'holds' if good else 'FAILS':5}  {what}: {shown} (limit {100 * limit:.0f} %)")

    print("Requirements 1 to 4 of PILOT.md")
    base, fine = jets["01_base"][-1], jets["02_refined"][-1]
    thrust = float(re.search(rf"^IMPOSED JET thrust={NUMBER}N", logs["01_base"], re.M)[1])
    for n in names:
        check(1, f"{n}, momentum flux against thrust", abs(jets[n][-1][0] / thrust - 1), 0.05)
    check(1, "half-width, run 1 against 2", abs(fine[1] / base[1] - 1), 0.05)
    check(1, "centre speed, run 1 against 2", abs(fine[2] / base[2] - 1), 0.05)
    for n in names:
        a, b = jets[n][-2][3], jets[n][-1][3]
        check(2, f"{n}, change of the force on the bed", abs(b / a - 1), 0.10)

    readings = {}
    for n in names:
        with open(out / f"{n}.csv", newline="") as f:
            rows = list(csv.DictReader(f))
        t = [float(r["t_s"]) for r in rows]
        volume = [float(r["volume_m3"]) * 1e6 for r in rows]
        depth = [float(r["depth_centre_m"]) * 1e3 for r in rows]
        start = onset(t, volume)
        print(f"     {n}: onset", "not reached" if start is None else f"at {start:.4f} s")
        late = start is not None and start > LATEST_ONSET_S
        if late or (start is None and t[-1] >= LATEST_ONSET_S):
            print(f"       no onset by {LATEST_ONSET_S} s: fails every requirement that reads it")
            start = None
        elif start is None:
            print(f"       ended at {t[-1]:.3f} s, before {LATEST_ONSET_S} s: repeat it with a later end time")
        for later in (0.04, 0.08):
            when = None if start is None else start + later
            readings[n, later] = [None if when is None else at(t, y, when) for y in (depth, volume)]
            shown = ["-" if v is None else f"{v:.2f}" for v in readings[n, later]]
            print(f"       {later} s later: centre depth {shown[0]} mm, volume {shown[1]} cm3")
        if start is not None and None in readings[n, 0.08]:
            print("       ends too early for this reading: repeat it with a later end time")
    for number, other in ((3, "02_refined"), (4, "03_parcels")):
        for later in (0.04, 0.08):
            for name, a, b in zip(("centre depth", "volume"), readings["01_base", later], readings[other, later]):
                diff = None if a is None or b is None else abs(b - a) / abs(a) if a else float("inf")
                check(number, f"{name} {later} s after onset, {other} against 01_base", diff, 0.25)
    print("All four hold." if ok else "Not all hold: see 'Decision' in PILOT.md before going on.")
    print("Stage 2 starts only on request: run_pilot.sh stage2")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
