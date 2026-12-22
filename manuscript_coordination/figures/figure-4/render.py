"""Noise series and persistence metrics for Figure 4."""
import gzip
import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
import numpy as np

HERE = Path(__file__).resolve().parent
INK, MUTED, GRID, AXIS = "#21313C", "#53636D", "#E5EAEC", "#A5B1B7"
CONCENTRATION = "#A64B30"
NOISE = {"weak": "#C9A227", "moderate": "#B4532A", "strong": "#4A2C5E"}
NOISE_LABEL = {"weak": "Weak noise", "moderate": "Moderate noise", "strong": "Strong noise"}
DEFORM_NOISE = {0.09: "weak", 0.3: "moderate", 0.6: "strong"}
RING_NOISE = {0.035: "weak", 0.057: "moderate", 0.12: "strong"}
DISK_NOISE = {0.09: "weak", 0.3: "moderate", 0.6: "strong"}
KYMO = "GnBu"
SAMPLE = 0.1
MEASURABLE = 0.35


def style():
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 7, "text.color": INK, "axes.labelcolor": INK,
        "axes.edgecolor": AXIS, "axes.linewidth": 0.55, "axes.spines.top": False,
        "axes.spines.right": False, "xtick.color": MUTED, "ytick.color": MUTED,
        "xtick.labelsize": 6.3, "ytick.labelsize": 6.3, "xtick.major.size": 2.3,
        "ytick.major.size": 2.3, "axes.labelsize": 6.9, "savefig.facecolor": "white"})


def grid_y(ax):
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=GRID, lw=0.5)


def size_shade(rank, count):
    """Light (small) to full (large) fixed-concentration colour."""
    mix = 0.35 + 0.65 * rank / max(1, count - 1)
    base = np.array(matplotlib.colors.to_rgb(CONCENTRATION))
    return tuple(1 - mix * (1 - base))


# ---------------------------------------------------------------- loading

def ensemble(name):
    with gzip.open(HERE.parents[2] / "data" / (name + ".json.gz")) as stream:
        return json.load(stream).values()


def load_runs():
    runs = []
    for d in ensemble("ring"):
        runs.append(dict(model="Ring", size=d["area"], noise=RING_NOISE[d["strength"]],
                         replicate=d["replicate"], samples=d["samples"]))
    for d in ensemble("disk"):
        runs.append(dict(model="Disk", size=d["A"], noise=DISK_NOISE[d["strength"]],
                         replicate=d["replicate"], samples=d["samples"], frames=d["frames"]))
    return runs


def series(run, key):
    return np.array([s[key] for s in run["samples"]], dtype=float)


def heading_correlation(run, lags):
    h = series(run, "heading")
    ok = series(run, "contrast") >= MEASURABLE
    out = []
    for lag in lags:
        k = int(round(lag / SAMPLE))
        if k == 0:
            out.append(1.0)
            continue
        both = ok[k:] & ok[:-k]
        out.append(np.mean(np.cos(h[k:] - h[:-k])[both]) if both.any() else np.nan)
    return np.array(out)


def mean_ci(values, rng=np.random.default_rng(3)):
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    if not len(values):
        return np.nan, np.nan, np.nan
    boot = [rng.choice(values, len(values)).mean() for _ in range(800)]
    return values.mean(), *np.percentile(boot, [2.5, 97.5])


def migration(run, window=1.0):
    """Centroid displacement direction over `window`, aligned to the polarity sample at its midpoint."""
    x, y = series(run, "x"), series(run, "y")
    k = int(round(window / SAMPLE))
    dx, dy = x[k:] - x[:-k], y[k:] - y[:-k]
    direction = np.arctan2(dy, dx)
    speed = np.hypot(dx, dy) / window
    mid = np.arange(len(direction)) + k // 2
    return direction, speed, mid


def wrap(a):
    return (a + np.pi) % (2 * np.pi) - np.pi


def mechanisms(run):
    h = series(run, "heading")
    contrast = series(run, "contrast")
    patches = series(run, "majorPatches")
    measurable = contrast >= MEASURABLE
    single = measurable & (patches == 1)
    competing = measurable & (patches >= 2)
    # Pole wandering: heading speed between consecutive single-pole samples (degrees per time unit).
    step = np.abs(np.degrees(wrap(np.diff(h)))) / SAMPLE
    both = single[1:] & single[:-1]
    wander = np.median(step[both]) if both.any() else np.nan
    # Replacement: heading turns at least 90 degrees within 2 time units while two poles coexist.
    k = int(round(2 / SAMPLE))
    events, i = 0, 0
    while i + k < len(h):
        if measurable[i] and measurable[i + k] and abs(wrap(h[i + k] - h[i])) >= np.pi / 2 \
                and competing[i:i + k + 1].any():
            events += 1
            i += k
        else:
            i += 1
    duration = len(h) * SAMPLE
    return dict(wander=wander, competing=competing.mean(), lost=(~measurable).mean(),
                replacement=100 * events / duration)


# ---------------------------------------------------------------- panels

def panel_letter(fig, ax, letter, dx=-0.045, dy=0.012):
    pos = ax.get_position()
    fig.text(pos.x0 + dx, pos.y1 + dy, letter, fontsize=10.5, fontweight="bold", color=INK, va="bottom")
