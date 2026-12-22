"""Crawler drawing helpers for Figure 2."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
import numpy as np

import render as base
from deformable_baselines import interpolator, SIDE

HERE = base.HERE
CRAWLER = "#B07A12"
CRAWLER_RAMP = LinearSegmentedColormap.from_list("crawler", ["#E7C46E", "#7A4E00"])
VIEW_X, VIEW_Y = (-1.0, 1.1), 2.1


def draw_crawler(ax, screen, show_arrow):
    n = screen["job"]["grid"]
    before, state = screen["before"], screen["state"]
    cx, cy, heading = before["x"], before["y"], before["heading"]
    cos, sin = np.cos(heading), np.sin(heading)
    across, along = np.linspace(*VIEW_X, 221), np.linspace(-VIEW_Y, VIEW_Y, 441)
    u, v = np.meshgrid(across, along)
    world_x, world_y = cx + cos * u - sin * v, cy + sin * u + cos * v
    phi = interpolator(state["phi"], n)(world_x, world_y)
    rho = interpolator(state["rho"], n)(world_x, world_y)
    ax.imshow(np.ma.masked_where(phi < 0.5, rho), extent=(*VIEW_X, -VIEW_Y, VIEW_Y),
              origin="lower", cmap="GnBu", interpolation="bilinear", vmin=0, vmax=1.2)
    ax.contour(across, along, phi, levels=[0.5], colors=[base.RING], linewidths=1.0)
    # Rear dot at the boundary opposite the pole heading, the origin of the rim profiles.
    rear = np.interp((heading + np.pi) % (2 * np.pi),
                     (np.arange(len(before["radii"])) + 0.5) * 2 * np.pi / len(before["radii"]),
                     before["radii"], period=2 * np.pi)
    ax.scatter([-rear], [0], color=base.INK, s=7, zorder=5)
    if show_arrow:
        ax.annotate("", xy=(0.75, 1.75), xytext=(-0.25, 1.75),
                    arrowprops=dict(arrowstyle="-|>", color=base.MUTED, lw=0.9, mutation_scale=7))
        ax.text(0.25, 1.85, "crawl", ha="center", va="bottom", fontsize=6.2, color=base.MUTED)
        ax.plot([-0.5, 0.5], [-1.8, -1.8], color=base.INK, lw=1.2)
        ax.text(0, -1.9, "1 length unit", ha="center", va="top", fontsize=5.8, color=base.INK)
    ax.set(xlim=VIEW_X, ylim=(-VIEW_Y, VIEW_Y), aspect="equal")
    ax.axis("off")


def rim_profile(before):
    profile, radii = np.asarray(before["profile"]), np.asarray(before["radii"])
    bins = len(profile)
    da = 2 * np.pi / bins
    angles = (np.arange(bins) + 0.5) * da
    start = int(np.argmin(abs(np.angle(np.exp(1j * (angles - before["heading"] - np.pi))))))
    order = (start + np.arange(bins + 1)) % bins
    r = radii[order]
    edges = np.hypot(np.diff(r), 2 * np.sqrt(r[1:] * r[:-1]) * np.sin(da / 2))
    return np.r_[0, np.cumsum(edges)], profile[order]
