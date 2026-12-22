"""Render the baseline polarity figure from the archived line and fixed-disk runs."""

import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle
import numpy as np
from scipy.ndimage import map_coordinates


HERE = Path(__file__).resolve().parent
DISK = HERE.parents[2] / "cell_motility" / "frozen_disk_analysis"
RULES = ("total", "width", "concentration")
SIZES = (20, 24, 35)
RULE_NAMES = dict(zip(RULES, ("Fixed total protein", "Fixed pole width", "Fixed concentration")))
RULE_COLORS = dict(zip(RULES, ("#666A73", "#19727A", "#A64B30")))
DISK_RULES = dict(zip(RULES, ("fixed total", "fixed rim width", "fixed concentration")))
ACTIVE, INACTIVE = "#007970", "#694F88"
INK, MUTED, GRID = "#21313C", "#53636D", "#E5EAEC"
LINE, RING = "#A34668", "#254A6C"
REFERENCE_SIZE = 24
MEAN_PROTEIN = 2.2683
QUANTITATIVE_SIZES = (*SIZES, 2 * REFERENCE_SIZE)


def ring_profile(length, mean_protein, initial_width):
    # Same wave-pinning kinetics and periodic semi-implicit diffusion as the
    # archived ring demonstration, with no cue or noise during this size sweep.
    n = round(256 * length / REFERENCE_SIZE)
    dx, dt = length / n, 0.05
    x = (np.arange(n) + 0.5) * dx
    laplacian = -4 * np.sin(np.pi * np.arange(n // 2 + 1) / n)**2 / dx**2
    diffusion = 1 / (1 - dt * np.array([0.1, 10])[:, None] * laplacian)
    active = 0.175 + 0.94 / (1 + np.exp((abs(x - length / 2) - initial_width / 2) / 0.40))
    values = np.stack([active, np.full(n, mean_protein - active.mean())])
    for _ in range(40_000):
        u, v = values
        transfer = dt * ((0.067 + u**2 / (1 + u**2)) * v - u)
        reaction = values + np.stack([transfer, -transfer])
        updated = np.fft.irfft(np.fft.rfft(reaction, axis=1) * diffusion, n=n, axis=1)
        if np.max(abs(updated - values)) / dt < 2e-8:
            assert abs(updated.sum(axis=0).mean() - mean_protein) < 1e-8
            return np.vstack([x, updated])
        values = updated
    raise RuntimeError(f"Ring did not settle at C={length}, concentration={mean_protein}")


def ring_width(profile, length):
    u = profile[1]
    contrast = np.ptp(u)
    return length * np.mean((u - u.min()) / contrast) if contrast > 0.1 else 0.0


def longitudinal_width(profile):
    x, u, _ = profile
    return np.interp((u.min() + u.max()) / 2, u[::-1], x[::-1]) if np.ptp(u) > 0.1 else 0.0


def ring_baselines(sizes=SIZES):
    reference = ring_profile(REFERENCE_SIZE, MEAN_PROTEIN, 7.4)
    target = ring_width(reference, REFERENCE_SIZE)
    assert target > 0
    profiles = {}
    for length in sizes:
        for rule in RULES:
            if length == REFERENCE_SIZE:
                result = reference
            elif rule == "width":
                low, high = 2.08, 2.60
                for _ in range(18):
                    density = (low + high) / 2
                    result = ring_profile(length, density, target)
                    measured = ring_width(result, length)
                    if measured < target:
                        low = density
                    else:
                        high = density
                assert abs(measured - target) < 0.01
            else:
                density = MEAN_PROTEIN * (REFERENCE_SIZE / length if rule == "total" else 1)
                cap = np.clip((density - 1.98) * length / 0.94, 1, length - 1)
                result = ring_profile(length, density, cap)
            profiles[rule, length] = result
    return profiles


def line_profile(length, mean_protein, initial_width):
    # Reflect the grid to impose the no-flux boundaries of the archived line runs.
    dx, dt = 0.125, 0.2
    n = round(length / dx)
    x = (np.arange(n) + 0.5) * dx
    laplacian = -4 * np.sin(np.pi * np.arange(n + 1) / (2 * n))**2 / dx**2
    diffusion = 1 / (1 - dt * np.array([0.1, 10])[:, None] * laplacian)
    active = 0.175 + 0.94 / (1 + np.exp((x - initial_width) / 0.55))
    values = np.stack([active, np.full(n, mean_protein - active.mean())])
    for _ in range(100_000):
        u, v = values
        transfer = dt * ((0.067 + u**2 / (1 + u**2)) * v - u)
        reaction = values + np.stack([transfer, -transfer])
        reflected = np.concatenate([reaction, reaction[:, ::-1]], axis=1)
        updated = np.fft.irfft(np.fft.rfft(reflected, axis=1) * diffusion, axis=1)[:, :n]
        if np.max(abs(updated - values)) / dt < 2e-8:
            assert abs(updated.sum(axis=0).mean() - mean_protein) < 1e-8
            return np.vstack([x, updated])
        values = updated
    raise RuntimeError(f"Line did not settle at L={length}, concentration={mean_protein}")


def line_extension(line):
    length = QUANTITATIVE_SIZES[-1]
    target = longitudinal_width(line["width24"])
    reference = line_profile(REFERENCE_SIZE, MEAN_PROTEIN, 7.6)
    assert np.max(abs(reference - line["width24"])) < 1e-6
    result = {
        "total": line_profile(length, MEAN_PROTEIN * REFERENCE_SIZE / length, 1),
        "concentration": line_profile(length, MEAN_PROTEIN, 0.30 * length),
    }
    density = MEAN_PROTEIN + (1.98 - MEAN_PROTEIN) * (1 - REFERENCE_SIZE / length)
    for _ in range(12):
        result["width"] = line_profile(length, density, target)
        error = target - longitudinal_width(result["width"])
        if abs(error) < 0.002:
            return result
        density += error * 0.94 / length
    raise RuntimeError("The doubled line failed its fixed-width calibration")


def style():
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 8, "text.color": INK,
        "axes.labelcolor": INK, "axes.edgecolor": "#A5B1B7", "axes.linewidth": 0.55,
        "axes.spines.top": False, "axes.spines.right": False, "xtick.color": MUTED,
        "ytick.color": MUTED, "xtick.labelsize": 7, "ytick.labelsize": 7,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5, "savefig.facecolor": "white",
    })


def section(fig, letter, y):
    fig.text(0.064, y, letter, weight="bold", fontsize=12)


def make_disk_sampler(solution):
    n, side = solution["grid"], solution["side"]
    concentration = np.asarray(solution["concentration"]).reshape(n, n)
    cos, sin = np.cos(solution["heading"]), np.sin(solution["heading"])

    def sample(x, y):
        column = (cos * x - sin * y) * n / side + n / 2
        row = (sin * x + cos * y) * n / side + n / 2
        return map_coordinates(concentration, [row, column], order=1, mode="grid-wrap")

    return sample


def disk_profiles(solution, n=361):
    radius = solution["radius"]
    sample = make_disk_sampler(solution)
    diameter = np.linspace(-radius, radius, n)
    angle = np.linspace(-np.pi, np.pi, n)
    return (diameter + radius, sample(diameter, np.zeros(n))), (
        (angle + np.pi) * radius, sample(radius * np.cos(angle), radius * np.sin(angle)))


def draw_disk_slices(fig, axes, solution):
    disk_ax, line_ax, ring_ax = axes
    radius = solution["radius"]
    sample = make_disk_sampler(solution)
    coords = np.linspace(-radius, radius, 361)
    x, y = np.meshgrid(coords, coords)
    field = np.ma.masked_where(np.hypot(x, y) > radius, sample(x, y))
    raster = disk_ax.imshow(field, extent=(-radius, radius, -radius, radius), origin="lower",
                           cmap="GnBu", interpolation="bilinear", vmin=0, vmax=1.2)
    raster.set_clip_path(Circle((0, 0), radius, transform=disk_ax.transData))
    disk_ax.add_patch(Circle((0, 0), radius, fill=False, edgecolor=RING, lw=1.2))
    disk_ax.plot([-radius, radius], [0, 0], color="white", lw=2)
    disk_ax.plot([-radius, radius], [0, 0], color=LINE, lw=1.05)
    disk_ax.scatter([-radius], [0], color=INK, s=9, zorder=5)
    disk_ax.set(xlim=(-radius*1.08, radius*1.08), ylim=(-radius*1.08, radius*1.08))
    disk_ax.axis("off")
    bar = disk_ax.inset_axes([0.10, -0.10, 0.80, 0.055])
    colorbar = fig.colorbar(raster, cax=bar, orientation="horizontal", ticks=[0, 0.4, 0.8, 1.2])
    colorbar.ax.tick_params(labelsize=6.5)
    colorbar.set_label("Active protein concentration", fontsize=6.7, labelpad=1)
    line, ring = disk_profiles(solution)
    for ax, (distance, values), label, color in [
        (line_ax, line, "Along diameter (model length)", LINE),
        (ring_ax, ring, "Along circumference (model length)", RING),
    ]:
        ax.plot(distance, values, color=color, lw=1.45)
        ax.scatter([0], [values[0]], color=INK, s=9, zorder=5)
        ax.set(xlabel=label, xlim=(0, distance[-1]), ylim=(0, 1.24), yticks=[0, 0.4, 0.8, 1.2])
        ax.grid(axis="y", color=GRID, linewidth=0.45)
    line_ax.set_ylabel("Active concentration")


def profile_matrix(fig, axes, line):
    for i, length in enumerate(SIZES):
        axes[i, 0].set_ylabel(f"L = {length}", labelpad=6, fontsize=7.8)
        for j, rule in enumerate(RULES):
            ax = axes[i, j]
            x, u, v = line[rule + str(length)]
            for values, color in ((u, ACTIVE), (v, INACTIVE)):
                ax.plot(np.r_[0, x, length], np.r_[values[0], values, values[-1]],
                        color=color, lw=1.25)
            ax.axvspan(length, 35, color="#F0F2F3", zorder=-2)
            ax.set(xlim=(0, 35), ylim=(0, 2.55), yticks=[0, 1, 2], xticks=[0, 10, 20, 30])
            ax.tick_params(labelleft=j == 0, labelbottom=i == 2)
            ax.grid(axis="y", color=GRID, linewidth=0.45)
            if i == 0:
                ax.set_title(RULE_NAMES[rule], color=RULE_COLORS[rule], fontsize=8.1, weight="bold")
    fig.text(0.532, 0.379, "Position along line (model length)", ha="center", fontsize=8)


def series(ax, x, y, rule, marker, linestyle):
    x, y = np.asarray(x), np.asarray(y)
    good = y > 0
    color = RULE_COLORS[rule]
    disk = marker == "^"
    plot_options = dict(color=color, ls=linestyle, lw=1.25 if disk else 0.85,
                        marker=marker, ms=5.0 if disk else 3.0, markeredgewidth=0.8)
    ax.plot(x, np.where(good, y, np.nan), **plot_options, alpha=1 if disk else 0.72,
            markerfacecolor="none" if disk else color, zorder=4 if disk else 3)
    # Open glyphs on a separate baseline denote failure, with geometry retained.
    fail_level = -0.19 if disk else -0.06
    ax.plot(x[~good], np.full(np.sum(~good), fail_level), color=color, ls="none",
            marker=marker, ms=4.5, markerfacecolor="none", zorder=5)


def quantitative(ax, xlabel, ylabel):
    ax.set(xlabel=xlabel, ylabel=ylabel)
    ax.grid(axis="y", color=GRID, linewidth=0.55)
    ax.set_axisbelow(True)
