"""Baseline polarity of the common deformable crawler (Figure 2 version 3).

Same metric definitions as deformable_baselines.py (version 2), applied to the 256^2 onset checkpoints
written by ../deformable-baseline/baseline.mjs (tension 0.36, K = 400, 1/Pe = 0.32, rho* = 0.38). Each size
has three onset checkpoints with the pole at 0, 22.5 and 45 degrees to the lattice. The table keeps every
checkpoint, and the figure uses the mean across headings.
"""

import csv
import gzip
import json
from pathlib import Path

import numpy as np

from deformable_baselines import interpolator, SIDE

HERE = Path(__file__).resolve().parent
ONSETS = HERE.parent / "deformable-baseline" / "data"


def load_onset(total, theta):
    return json.loads(gzip.open(ONSETS / f"onset-C{total:g}-th{theta:g}.json.gz").read())


def measure(onset):
    state, before = onset["state"], onset["before"]
    n = int(round(np.sqrt(len(state["phi"]))))
    dx = SIDE / n
    profile, radii = np.asarray(before["profile"]), np.asarray(before["radii"])
    bins = len(profile)
    low, high = profile.min(), profile.max()
    contrast, cutoff = high - low, (low + high) / 2
    da = 2 * np.pi / bins
    edges = np.hypot(radii - np.roll(radii, 1), 2 * np.sqrt(radii * np.roll(radii, 1)) * np.sin(da / 2))
    width = np.sum((profile - low) / contrast * edges)
    phi = np.asarray(state["phi"]).reshape(n, n)
    rho = np.asarray(state["rho"]).reshape(n, n)
    patch_area = np.sum((phi >= 0.5) & (rho >= cutoff)) * dx * dx
    cx, cy, heading = before["x"], before["y"], before["heading"]
    sample_rho = interpolator(rho, n)
    angles = (np.arange(bins) + 0.5) * da
    front = np.interp(heading % (2 * np.pi), angles, radii, period=2 * np.pi)
    depth = 0.0
    for r in np.arange(front, 0, -dx / 4):
        if sample_rho(cx + r * np.cos(heading), cy + r * np.sin(heading)) < cutoff:
            break
        depth = front - r
    settle = [r for r in onset["settleRows"] if r["t"] >= state["time"] - 12 - 1e-9]
    xs, ys, ts = (np.array([r[k] for r in settle]) for k in ("x", "y", "t"))
    step_x = np.diff(xs) - SIDE * np.round(np.diff(xs) / SIDE)
    step_y = np.diff(ys) - SIDE * np.round(np.diff(ys) / SIDE)
    area = float(np.mean([r["area"] for r in settle]))
    total = onset["job"]["C"]
    return {
        "C": total, "theta": onset["job"]["thetaDeg"], "grid": n, "area": area,
        "meanConcentration": total / area, "perimeter": before["perimeter"],
        "speed": float(np.mean(np.hypot(step_x, step_y) / np.diff(ts))),
        "contrast": contrast, "coherence": before["coherence"], "cutoff": cutoff, "width": width,
        "widthFraction": width / before["perimeter"], "depth": depth, "patchArea": patch_area,
        "frontRadius": front,
    }


def main():
    rows = []
    for path in sorted(ONSETS.glob("onset-*.json.gz")):
        rows.append(measure(json.loads(gzip.open(path).read())))
    rows.sort(key=lambda r: (r["C"], r["theta"]))
    with (HERE / "rebuilt.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    for row in rows:
        print({k: round(v, 4) if isinstance(v, float) else v for k, v in row.items()})


if __name__ == "__main__":
    main()
