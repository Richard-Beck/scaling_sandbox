"""Drawing and analysis routines for the common crawler ensemble."""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
import numpy as np

import render as v1
from render import (INK, MUTED, KYMO, MEASURABLE, SAMPLE, grid_y, heading_correlation, mean_ci,
                    mechanisms, migration, series, size_shade)

HERE = Path(__file__).resolve().parent
SIDE = 5.0
SIZES = (7.25, 9, 12, 13)
DEFORM_NOISE = {0.09: "weak", 0.3: "moderate", 0.6: "strong"}
LEVELS = ("weak", "moderate", "strong")
NOISE_LABEL = v1.NOISE_LABEL
# Validated categorical set (dataviz validator, light surface): all six checks pass. Moderate and
# strong are close to version 1; weak noise moves from gold to blue so it cannot be read as a size.
NOISE = {"weak": "#1F8CB8", "moderate": "#B4532A", "strong": "#6B3E8C"}
# Figure 2 version 2 crawler colours: light (small) to dark (large).
CRAWLER = "#B07A12"
CRAWLER_RAMP = LinearSegmentedColormap.from_list("crawler", ["#E7C46E", "#7A4E00"])
DIRECTION_LAG = 2
MSD_LAG = 60
PATH_WINDOW = 60
WEAK_LAGS = np.arange(0, 60.01, 0.5)


def crawler_shade(rank, count=len(SIZES)):
    return CRAWLER_RAMP(rank / max(1, count - 1))


# ---------------------------------------------------------------- loading

def direction_correlation(run, lag=DIRECTION_LAG):
    """Version 1 panel E readout: mean cosine of the change in 1-unit migration direction."""
    direction, _, _ = migration(run)
    k = int(round(lag / SAMPLE))
    return np.mean(np.cos(direction[k:] - direction[:-k]))


def msd(run, lag):
    x, y = series(run, "x"), series(run, "y")
    k = int(round(lag / SAMPLE))
    return np.mean((x[k:] - x[:-k]) ** 2 + (y[k:] - y[:-k]) ** 2)


def mean_speed(run):
    _, speed, _ = migration(run)
    return np.mean(speed)


def alignment(run):
    """Version 1 panel D readout."""
    direction, _, mid = migration(run)
    h = series(run, "heading")[mid]
    ok = series(run, "contrast")[mid] >= MEASURABLE
    return np.mean(np.cos(h - direction)[ok]) if ok.any() else np.nan


def rotation_rate(run, start=60):
    """Signed pole rotation rate (°/time) fitted to the unwrapped heading after `start`."""
    h, t = series(run, "heading"), series(run, "t")
    ok = np.isfinite(h) & (series(run, "contrast") >= MEASURABLE)
    late = t[ok] >= start
    return np.degrees(np.polyfit(t[ok][late], np.unwrap(h[ok])[late], 1)[0])


def fragmented(run):
    return np.mean(series(run, "components") >= 2)


def by_condition(runs, size, noise):
    return [r for r in runs if r["size"] == size and r["noise"] == noise]


# ---------------------------------------------------------------- panels

def interpolator(field, n):
    dx = SIDE / n
    field = np.asarray(field, dtype=float).reshape(n, n)

    def sample(x, y):
        gx, gy = np.mod(x, SIDE) / dx, np.mod(y, SIDE) / dx
        ix, iy = np.floor(gx).astype(int) % n, np.floor(gy).astype(int) % n
        fx, fy = gx % 1, gy % 1
        jx, jy = (ix + 1) % n, (iy + 1) % n
        upper = field[iy, ix] * (1 - fx) + field[iy, jx] * fx
        lower = field[jy, ix] * (1 - fx) + field[jy, jx] * fx
        return (1 - fy) * upper + fy * lower

    return sample


def draw_crawler(ax, screen):
    """Screened cell at onset, centred on its centroid with the pole heading pointing right."""
    n = screen["job"]["grid"]
    before, state = screen["before"], screen["state"]
    cx, cy, heading = before["x"], before["y"], before["heading"]
    view_x, view_y = (-1.05, 1.15), 1.75
    across, along = np.linspace(*view_x, 221), np.linspace(-view_y, view_y, 261)
    u, v = np.meshgrid(across, along)
    wx = cx + np.cos(heading) * u - np.sin(heading) * v
    wy = cy + np.sin(heading) * u + np.cos(heading) * v
    phi = interpolator(state["phi"], n)(wx, wy)
    rho = interpolator(state["rho"], n)(wx, wy)
    ax.imshow(np.ma.masked_where(phi < 0.5, rho), extent=(*view_x, -view_y, view_y), origin="lower",
              cmap=KYMO, interpolation="bilinear", vmin=0, vmax=1.2)
    ax.contour(across, along, phi, levels=[0.5], colors=["#1F3B57"], linewidths=0.9)
    ax.annotate("", xy=(1.15, 1.62), xytext=(0.35, 1.62),
                arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=0.8, mutation_scale=6))
    ax.text(0.75, 1.69, "crawl", ha="center", va="bottom", fontsize=5.8, color=MUTED)
    ax.plot([-0.95, 0.05], [-1.68, -1.68], color=INK, lw=1)
    ax.text(-0.45, -1.74, "1 length unit", ha="center", va="top", fontsize=5.5, color=INK)
    ax.text(1.35, 0.0, f"C = {screen['job']['C']:g}\narea {screen['baseline']['area']:.2f}",
            ha="left", va="center", fontsize=6.0, color=INK)
    ax.set(xlim=view_x, ylim=(-view_y, view_y), aspect="equal")
    ax.axis("off")


def screen_axes(axes, screens):
    totals = np.array([r["C"] for r in screens])
    area = np.array([r["area"] for r in screens])
    speed = np.array([r["speed"] for r in screens])
    crawling = np.array([r["crawling"] for r in screens])
    passed = np.array([r["passed"] for r in screens])
    window = totals[crawling]
    measures = [(area, "Cell area"), (speed, "Centroid speed"), (totals / area, "Mean concentration C/A")]
    for ax, (values, label) in zip(axes, measures):
        ax.axvspan(window.min() - 0.2, window.max() + 0.2, color="#F3EFE6", lw=0, zorder=0)
        ax.plot(totals[crawling], values[crawling], color=CRAWLER, lw=0.8, zorder=2)
        drift = crawling & ~passed
        ax.plot(totals[drift], values[drift], "D", ms=3, mfc="white", mec=CRAWLER, mew=0.8, zorder=3)
        others = passed & ~np.isin(totals, SIZES)
        ax.plot(totals[others], values[others], "D", ms=1.8, color=CRAWLER, mec="none", zorder=3)
        for rank, size in enumerate(SIZES):
            i = int(np.flatnonzero(totals == size)[0])
            ax.plot(totals[i], values[i], "D", ms=3.4, color=crawler_shade(rank), mec="none", zorder=4)
        ax.plot(totals[~crawling], values[~crawling], "x", color=MUTED, ms=3.2, mew=0.8)
        ax.set_ylabel(label)
        ax.set_xlabel("Total protein C")
        ax.set_xticks([6, 8, 10, 12])
        ax.set_xlim(5.5, 13.5)
        grid_y(ax)
    axes[1].set_ylim(-0.02, 0.45)
    axes[2].set_ylim(1.9, 2.5)
    axes[0].text(0.03, 0.97, "Single-pole crawl", transform=axes[0].transAxes, fontsize=5.9,
                 color="#9A7B3C", va="top")


def kymographs(cells, reference, crawler, area_of):
    picks = {"Ring": (2, 4), "Disk": (2, 4), "Deformable": (SIZES[0], SIZES[-1])}
    for row, model in enumerate(("Ring", "Disk", "Deformable")):
        pool = crawler if model == "Deformable" else reference
        for col, (noise, which) in enumerate([("moderate", 0), ("moderate", 1), ("strong", 0), ("strong", 1)]):
            ax = cells[row][col]
            size = picks[model][which]
            run = next(r for r in pool if r["model"] == model and r["size"] == size
                       and r["noise"] == noise and r["replicate"] == 0)
            if model == "Disk":
                frames = run["frames"]
                times = np.array([f["t"] for f in frames])
                image = np.array([f["profile"] for f in frames])
            else:
                samples = run["samples"][::2]
                times = np.array([s["t"] for s in samples])
                image = np.array([s["profile"] for s in samples], dtype=float)
            keep = times <= 40
            times, image = times[keep], image[keep]
            start = np.angle(np.exp(1j * np.linspace(0, 2 * np.pi, image.shape[1], endpoint=False))
                             @ np.maximum(image[0] - image[0].mean(), 0))
            shift = int(round(start / (2 * np.pi) * image.shape[1]))
            image = np.roll(image, image.shape[1] // 2 - shift, axis=1)
            ax.imshow(image, aspect="auto", cmap=KYMO, vmin=0, vmax=1.2 if model != "Ring" else 1.25,
                      extent=(-180, 180, times[-1], times[0]), interpolation="nearest")
            ax.set_xticks([-90, 0, 90])
            ax.set_yticks([0, 20, 40])
            ax.tick_params(labelsize=5.8)
            if col:
                ax.set_yticklabels([])
            else:
                ax.set_ylabel("Crawler" if model == "Deformable" else model, fontsize=7, fontweight="bold")
            if row < 2:
                ax.set_xticklabels([])
            if row == 0:
                ax.set_title(f"{NOISE_LABEL[noise]}\n{'smaller' if which == 0 else 'larger'}",
                             fontsize=6.3, color=MUTED, pad=3)
            label = f"area {area_of[size]:.2f}" if model == "Deformable" else f"area {size:g}"
            ax.text(0.97, 0.04, label, transform=ax.transAxes, ha="right", fontsize=5.6, color=INK,
                    bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=.8))
            for spine in ax.spines.values():
                spine.set_visible(False)


def correlation_curves(ax, runs, sizes, noise, lags, colour_of, label_of):
    for rank, size in enumerate(sizes):
        curves = np.array([heading_correlation(r, lags) for r in runs
                           if r["size"] == size and r["noise"] == noise])
        mean = np.nanmean(curves, axis=0)
        se = np.nanstd(curves, axis=0) / np.sqrt(np.sum(np.isfinite(curves), axis=0))
        ax.fill_between(lags, mean - 1.96 * se, mean + 1.96 * se, color=colour_of(rank), alpha=.22, lw=0)
        ax.plot(lags, mean, color=colour_of(rank), lw=1.1, label=label_of(size))


def correlation_panel(axes, reference, crawler, area_of):
    lags = np.arange(0, 20.01, 0.5)
    for ax, model in zip(axes, ("Ring", "Disk", "Deformable")):
        if model == "Deformable":
            correlation_curves(ax, crawler, SIZES, "moderate", lags, crawler_shade,
                               lambda s: f"area {area_of[s]:.2f}")
        else:
            pool = [r for r in reference if r["model"] == model]
            sizes = sorted({r["size"] for r in pool})
            correlation_curves(ax, pool, sizes, "moderate", lags, lambda k: size_shade(k, len(sizes)),
                               lambda s: f"area {s:g}")
        ax.set_ylim(-0.1, 1.02)
        ax.set_xlim(0, 20)
        ax.set_xticks([0, 10, 20])
        ax.set_title("Crawler" if model == "Deformable" else model, fontsize=6.8, color=MUTED, pad=2)
        grid_y(ax)
        ax.legend(frameon=False, fontsize=5.6, handlelength=1.4, borderaxespad=0.2,
                  loc="upper right" if model == "Deformable" else "lower left")
        ax.set_xlabel("Lag")
    axes[0].set_ylabel("Heading autocorrelation")
    for ax in axes[1:]:
        ax.set_yticklabels([])


def polarity_motion(ax_trace, ax_summary, crawler, area_of):
    example = next(r for r in crawler if r["size"] == SIZES[0] and r["noise"] == "moderate"
                   and r["replicate"] == 0)
    direction, _, mid = migration(example)
    h = series(example, "heading")[mid]
    t = series(example, "t")[mid]
    keep = t <= PATH_WINDOW
    # Unwrap the migration direction and place the pole on the same branch, so that a pole
    # replacement shows as an excursion rather than a permanent 360° offset.
    base = np.unwrap(direction)
    pole = base + np.angle(np.exp(1j * (h - direction)))
    ax_trace.plot(t[keep], np.degrees(pole)[keep], color=CRAWLER, lw=1, label="Polarity heading")
    ax_trace.plot(t[keep], np.degrees(base)[keep], color=INK, lw=.8, ls=(0, (2, 1.2)),
                  label="Migration direction")
    ax_trace.set_xlabel("Time")
    ax_trace.set_ylabel("Angle (°)")
    ax_trace.set_title(f"Area {area_of[SIZES[0]]:.2f}, moderate noise", fontsize=6.2, color=MUTED, pad=2)
    ax_trace.legend(frameon=False, fontsize=5.6, loc="best", handlelength=1.8)
    grid_y(ax_trace)
    for k, noise in enumerate(LEVELS):
        for j, size in enumerate(SIZES):
            m, lo, hi = mean_ci([alignment(r) for r in by_condition(crawler, size, noise)])
            x = k + (j - 1.5) * 0.17
            ax_summary.errorbar(x, m, yerr=[[m - lo], [hi - m]], fmt="D", ms=2.8, color=crawler_shade(j),
                                elinewidth=.8, capsize=0)
    ax_summary.set_xticks(range(3))
    ax_summary.set_xticklabels(["Weak", "Moderate", "Strong"])
    ax_summary.set_xlabel("Noise")
    ax_summary.set_ylabel("Mean cos(polarity − migration)")
    ax_summary.set_ylim(0, 1.03)
    grid_y(ax_summary)


def paths_panel(fig, box, crawler, area_of, span=16.0):
    """Replicate 0 at weak (top row) and moderate (bottom row) noise, first PATH_WINDOW units,
    rotated so the onset heading points right. All tiles share one length scale."""
    x0, y0, width, height = box
    gap_x, gap_y = 0.008, 0.012
    tile_w, tile_h = (width - 3 * gap_x) / 4, (height - gap_y) / 2
    fig_w, fig_h = fig.get_size_inches()
    ratio = (tile_h * fig_h) / (tile_w * fig_w)
    for row, noise in enumerate(("weak", "moderate")):
        for j, size in enumerate(SIZES):
            ax = fig.add_axes([x0 + j * (tile_w + gap_x), y0 + (1 - row) * (tile_h + gap_y), tile_w, tile_h])
            r = next(r for r in by_condition(crawler, size, noise) if r["replicate"] == 0)
            keep = series(r, "t") <= PATH_WINDOW
            x, y = series(r, "x")[keep], series(r, "y")[keep]
            ox, oy, start = r["onset"]["x"], r["onset"]["y"], r["onset"]["heading"]
            c, s = np.cos(-start), np.sin(-start)
            px, py = c * (x - ox) - s * (y - oy), s * (x - ox) + c * (y - oy)
            ax.plot(px, py, color=crawler_shade(j), lw=0.9)
            ax.plot(0, 0, "o", color=INK, ms=1.6, zorder=5)
            mx, my = (px.min() + px.max()) / 2, (py.min() + py.max()) / 2
            ax.set_xlim(mx - span / 2, mx + span / 2)
            ax.set_ylim(my - span * ratio / 2, my + span * ratio / 2)
            ax.set_aspect("equal")
            ax.set_xticks([]); ax.set_yticks([])
            for spine in ax.spines.values():
                spine.set_color("#E5EAEC")
            if row == 0:
                ax.set_title(f"area {area_of[size]:.2f}", fontsize=5.8, color=MUTED, pad=2)
            if j == 0:
                ax.set_ylabel(NOISE_LABEL[noise].replace(" noise", ""), fontsize=6.0, color=INK, labelpad=2)
            if row == 1 and j == len(SIZES) - 1:
                lo = mx + span / 2 - 6
                ax.plot([lo, lo + 5], [my - span * ratio / 2 + 1.2] * 2, color=INK, lw=1)
                ax.text(lo + 2.5, my - span * ratio / 2 + 1.6, "5", ha="center", va="bottom",
                        fontsize=5.4, color=INK)
    return fig.axes[-8]


def weak_correlation(ax, crawler, area_of):
    ax.axhline(0, color="#C5CED2", lw=0.6)
    correlation_curves(ax, crawler, SIZES, "weak", WEAK_LAGS, crawler_shade,
                       lambda s: f"area {area_of[s]:.2f}")
    ax.set(xlim=(0, 60), ylim=(-1.3, 1.02), xticks=[0, 20, 40, 60], yticks=[-1, -0.5, 0, 0.5, 1], xlabel="Lag",
           ylabel="Heading autocorrelation")
    ax.set_title("Weak noise, lags to 60", fontsize=6.2, color=MUTED, pad=2)
    ax.legend(frameon=False, fontsize=5.2, loc="lower right", ncol=2, handlelength=1.2,
              columnspacing=0.8, borderaxespad=0.1)
    grid_y(ax)


def noise_series(ax, crawler, metric, area_of):
    areas = [area_of[s] for s in SIZES]
    table = {}
    for noise in LEVELS:
        stats = [mean_ci([metric(r) for r in by_condition(crawler, s, noise)]) for s in SIZES]
        m, lo, hi = map(np.array, zip(*stats))
        table[noise] = stats
        ax.fill_between(areas, lo, hi, color=NOISE[noise], alpha=.18, lw=0)
        ax.plot(areas, m, "-o", color=NOISE[noise], ms=2.6, lw=1)
    ax.set_xlabel("Cell area")
    grid_y(ax)
    return table


def persistence_metrics(ax_direction, ax_msd, crawler, clean, area_of):
    noise_series(ax_direction, crawler, direction_correlation, area_of)
    ax_direction.set_ylabel(f"Direction correlation at lag {DIRECTION_LAG}")
    ax_direction.set_ylim(-0.1, 1.05)
    noise_series(ax_msd, crawler, lambda r: msd(r, MSD_LAG), area_of)
    areas = [area_of[s] for s in SIZES]
    ax_msd.plot(areas, [msd(clean[s], MSD_LAG) for s in SIZES], color=INK, lw=0.8, ls=(0, (2, 1.2)),
                marker="o", ms=2, label="No noise")
    ax_msd.set_yscale("log")
    ax_msd.set_ylim(3, 1500)
    ax_msd.set_ylabel(f"MSD at lag {MSD_LAG} (length²)")


def mechanism_panel(axes, crawler, area_of):
    table = {}
    for r in crawler:
        table.setdefault((r["size"], r["noise"]), []).append(mechanisms(r))
    measures = [("wander", "Pole wandering (°/time)"), ("competing", "Time with competing poles"),
                ("replacement", "Replacements per 100 time")]
    areas = [area_of[s] for s in SIZES]
    for ax, (key, label) in zip(axes, measures):
        for noise in LEVELS:
            stats = [mean_ci([m[key] for m in table[(s, noise)]]) for s in SIZES]
            m, lo, hi = map(np.array, zip(*stats))
            ax.fill_between(areas, lo, hi, color=NOISE[noise], alpha=.18, lw=0)
            ax.plot(areas, m, "-o", color=NOISE[noise], ms=2.6, lw=1)
        ax.set_ylabel(label)
        ax.set_xlabel("Cell area")
        grid_y(ax)


# ---------------------------------------------------------------- numbers

def condition_summary(runs, clean):
    """Per-condition means with 95% bootstrap intervals, for the legend and the grid check."""
    out = {}
    for size in SIZES:
        out[f"{size:g}-none"] = dict(speed=round(mean_speed(clean[size]), 4),
                                     msd60=round(msd(clean[size], 60), 2),
                                     area=round(float(np.mean(series(clean[size], "area"))), 3))
        for noise in LEVELS:
            group = by_condition(runs, size, noise)
            entry = {"n": len(group)}
            metrics = {
                "area": lambda r: np.mean(series(r, "area")),
                "speed": mean_speed,
                "heading2": lambda r: heading_correlation(r, [2])[0],
                "heading10": lambda r: heading_correlation(r, [10])[0],
                "heading20": lambda r: heading_correlation(r, [20])[0],
                "headingMin60": lambda r: np.nanmin(heading_correlation(r, WEAK_LAGS)),
                "direction2": direction_correlation,
                "msd10": lambda r: msd(r, 10),
                "msd30": lambda r: msd(r, 30),
                "msd60": lambda r: msd(r, 60),
                "alignment": alignment,
                "absRotation": lambda r: abs(rotation_rate(r)),
                "fragmented": fragmented,
            }
            for key, f in metrics.items():
                m, lo, hi = mean_ci([f(r) for r in group])
                entry[key] = [round(float(v), 4) for v in (m, lo, hi)]
            # The ensemble-mean curve's minimum (the circling signature in panel E).
            curve = np.nanmean([heading_correlation(r, WEAK_LAGS) for r in group], axis=0)
            entry["meanCurveMin"] = [round(float(np.nanmin(curve)), 4),
                                     float(WEAK_LAGS[int(np.nanargmin(curve))])]
            for key in ("wander", "competing", "lost", "replacement"):
                m, lo, hi = mean_ci([mechanisms(r)[key] for r in group])
                entry[key] = [round(float(v), 4) for v in (m, lo, hi)]
            out[f"{size:g}-{noise}"] = entry
    return out


# ---------------------------------------------------------------- figure
