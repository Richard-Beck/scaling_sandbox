"""Replot the existing October 3 OU fit and its analytical observables."""

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, NullFormatter, StrMethodFormatter


HERE = Path(__file__).resolve().parent
SOURCE = HERE / "data"
REFERENCE = "#19727A"
POLYPLOID = "#A64B30"
INK = "#202833"
MUTED = "#495664"
GRID = "#D8DEE4"
WHITE = "#FFFFFF"
STUDIES = {
    "Xuan2018": "Xuan · MDA-MB-231",
    "Mallin2023": "Mallin · PC3",
    "Jemaa2017": "Jemaà · MFH152",
    "Jemaa2023": "Jemaà · RKO",
    "Hosny_baseline": "Hosny · PC3 hypoxia",
}
MEASURES = {
    "speed": "speed",
    "msd": "MSD, 10.95 h",
    "path_length": "path length",
    "directness": "directness",
    "parallel": "oxygen-axis FMI",
}
GROUPS = (
    ("reference", "Reference", REFERENCE, "o"),
    ("polyploid", "Tetraploid / giant-cell group", POLYPLOID, "s"),
)


def read_csv(filename):
    with (SOURCE / filename).open() as stream:
        return list(csv.DictReader(stream))


def figure_style():
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.5,
        "axes.labelsize": 8.5,
        "axes.titlesize": 9.4,
        "axes.titleweight": "bold",
        "axes.edgecolor": GRID,
        "axes.linewidth": 0.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.labelcolor": INK,
        "text.color": INK,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "xtick.major.size": 3,
        "ytick.major.size": 3,
        "legend.fontsize": 8,
        "legend.frameon": False,
        "pdf.fonttype": 42,
    })


def panel(ax, letter, name):
    ax.set_title(name, loc="left", pad=10)
    ax.annotate(letter, (0, 1), xycoords="axes fraction", xytext=(-6, 10),
                textcoords="offset points", fontsize=10.5, weight="bold",
                va="baseline", ha="right")
    ax.set_axisbelow(True)


def explicit_log_ticks(ax, axis, ticks):
    axis_object = ax.xaxis if axis == "x" else ax.yaxis
    axis_object.set_major_locator(FixedLocator(ticks))
    axis_object.set_major_formatter(StrMethodFormatter("{x:g}"))
    axis_object.set_minor_formatter(NullFormatter())


def msd(lag_h, tau_h, sigma):
    # Two independent velocity components with stationary variance sigma² tau/2.
    scaled = np.asarray(lag_h) / tau_h
    return 2 * sigma**2 * tau_h**3 * (scaled + np.expm1(-scaled))


def sampled_speed(frame_interval_h, tau_h, sigma):
    return np.sqrt(np.pi * msd(frame_interval_h, tau_h, sigma) / 4) / frame_interval_h


def sampled_velocity_correlation(lag_frames, frame_interval_h, tau_h):
    # Correlation of nonoverlapping frame-averaged velocity vectors.
    q = frame_interval_h / tau_h
    rho_1 = np.expm1(-q)**2 / (2 * (q + np.expm1(-q)))
    return np.where(lag_frames == 0, 1, rho_1 * np.exp(-(lag_frames - 1) * q))


def observed_folds(ax, rows):
    panel(ax, "A", "Migration summaries")
    position = np.arange(len(rows))[::-1]
    labels = [f"{STUDIES[row['study']]} · {MEASURES[row['metric']]}" for row in rows]
    observed = [float(row["observed_fold_WGDplus_over_WGDminus"]) for row in rows]
    fitted = [float(row["predicted_fold_WGDplus_over_WGDminus"]) for row in rows]
    ax.axvline(1, color=MUTED, lw=0.8, alpha=0.7)
    ax.hlines(position, np.minimum(observed, fitted), np.maximum(observed, fitted), color=GRID, lw=1)
    ax.scatter(observed, position + 0.11, color=INK, s=24, label="Digitized", zorder=3)
    ax.scatter(fitted, position - 0.11, facecolor=WHITE, edgecolor=INK, s=27,
               marker="D", label="OU fit", zorder=3)
    ax.set(yticks=position, yticklabels=labels, xscale="log", xlim=(0.425, 3.7),
           ylim=(-0.55, len(rows) - 0.45), xlabel="Tetraploid or giant-cell group / reference")
    ax.tick_params(axis="y", length=0, pad=5, labelsize=7.7)
    explicit_log_ticks(ax, "x", [0.5, 1, 2, 3])
    ax.spines["left"].set_visible(False)
    ax.legend(loc="upper left", bbox_to_anchor=(-1.13, 1.34), frameon=False,
              ncol=2, handletextpad=0.3, columnspacing=0.9, borderaxespad=0)


def population_msd(ax, digitized, parameters):
    panel(ax, "B", "Xuan population MSD")
    for group, _, color, _ in GROUPS:
        series = sorted(
            (float(row["lag_h"]), float(row["value"]))
            for row in digitized if row["group"] == group
        )
        lag, value = np.asarray(series).T
        grid = np.geomspace(lag.min(), lag.max(), 250)
        ax.plot(lag, value, color=color, lw=1.6)
        ax.plot(grid, msd(grid, *parameters[group]), color=color, lw=1.7, ls=(0, (4, 2)))
    ax.set(xscale="log", yscale="log", xlabel="Lag (h)", ylabel="MSD (µm²)", xlim=(0.145, 12.4))
    explicit_log_ticks(ax, "x", [0.2, 0.5, 1, 2, 5, 10])
    explicit_log_ticks(ax, "y", [10, 100, 1000])
    ax.grid(axis="y", color=GRID, lw=0.65)
    ax.legend(handles=[
        Line2D([0], [0], color=INK, lw=1.4, label="Digitized"),
        Line2D([0], [0], color=INK, lw=1.4, ls=(0, (4, 2)), label="OU fit"),
    ], loc="lower right", borderaxespad=0.3, labelspacing=0.3, handlelength=1.9)


def point_estimates(ax, letter, title, rows, keys, limits, ticks, label, show_studies):
    panel(ax, letter, title)
    positions = np.arange(len(rows))[::-1]
    left = np.asarray([float(row[keys[0]]) for row in rows])
    right = np.asarray([float(row[keys[1]]) for row in rows])
    ax.hlines(positions, np.minimum(left, right), np.maximum(left, right), color=GRID, lw=1.3)
    speed_only = np.asarray([row["study"].startswith("Jemaa") for row in rows])
    for values, (_, _, color, marker) in zip((left, right), GROUPS):
        ax.scatter(values[~speed_only], positions[~speed_only], color=color,
                   marker=marker, s=28, zorder=3)
        ax.scatter(values[speed_only], positions[speed_only], facecolor=WHITE,
                   edgecolor=color, marker=marker, s=28, linewidth=1.1, zorder=3)
    ax.set(xscale="log", xlim=limits, ylim=(-0.48, len(rows) - 0.52),
           xlabel=label, yticks=positions)
    ax.set_yticklabels([STUDIES[row["study"]] for row in rows] if show_studies else [])
    ax.tick_params(axis="y", length=0, pad=5, labelsize=7.7)
    explicit_log_ticks(ax, "x", ticks)
    ax.spines["left"].set_visible(False)


def predictions(axes, parameters, last_shared_lag_h):
    speed_ax, msd_ax, corr_ax = axes
    panel(speed_ax, "E", "Sampled speed")
    panel(msd_ax, "F", "MSD ratio")
    panel(corr_ax, "G", "Velocity correlation")
    intervals_min = np.geomspace(5, 65, 250)
    lags_h = np.geomspace(5 / 60, 12, 250)
    frame_lags = np.arange(25)
    for group, _, color, _ in GROUPS:
        speed_ax.plot(intervals_min, sampled_speed(intervals_min / 60, *parameters[group]),
                      color=color, lw=1.8)
        corr_ax.plot(frame_lags * 5, sampled_velocity_correlation(frame_lags, 5 / 60,
                     parameters[group][0]), color=color, lw=1.4, marker="o", markersize=1.8)
    ratio = msd(lags_h, *parameters["polyploid"]) / msd(lags_h, *parameters["reference"])
    msd_ax.plot(lags_h, ratio, color=INK, lw=1.8)
    msd_ax.axhline(1, color=MUTED, lw=0.8, ls="--")
    speed_ax.axvline(10, color=MUTED, lw=0.7, ls=":", zorder=0)
    msd_ax.axvline(last_shared_lag_h, color=MUTED, lw=0.7, ls=":", zorder=0)
    speed_ax.set(xscale="log", xlim=(5, 65), xlabel="Frame interval (min)", ylabel="Speed (µm/h)")
    explicit_log_ticks(speed_ax, "x", [5, 10, 30, 60])
    msd_ax.set(xscale="log", xlim=(5 / 60, 12), ylim=(0.2, 2.05), xlabel="Lag (h)",
               ylabel="Giant-cell / reference")
    explicit_log_ticks(msd_ax, "x", [0.1, 0.5, 1, 5, 10])
    corr_ax.set(xlim=(0, 120), ylim=(0, 1.04), xlabel="Lag (min)", ylabel="Autocorrelation",
                xticks=[0, 30, 60, 90, 120], yticks=[0, 0.5, 1])
    for ax in axes:
        ax.grid(axis="y", color=GRID, lw=0.65)


def main():
    figure_style()
    folds = read_csv("main_03_observation_folds.csv")
    digitized = read_csv("xuan_msd_curve.csv")
    persistence = [row for row in read_csv("figure3_persistence.csv") if row["study"] in STUDIES]
    noise = read_csv("figure3_primary_noise.csv")
    assert tuple(row["study"] for row in persistence) == tuple(row["study"] for row in noise)
    parameters = {
        group: (float(persistence[0][f"{group}_minutes"]) / 60,
                float(noise[0][f"{group}_sigma_um_h_1p5"]))
        for group, *_ in GROUPS
    }
    xuan_speed = folds[0]
    for group, label in (("reference", "WGDminus"), ("polyploid", "WGDplus")):
        assert np.isclose(sampled_speed(1 / 6, *parameters[group]),
                          float(xuan_speed[f"predicted_{label}"]), rtol=1e-8)
    figure = plt.figure(figsize=(7.1, 8.0), facecolor=WHITE)
    top = figure.add_gridspec(1, 2, left=0.32, right=0.97, bottom=0.692, top=0.91,
                              width_ratios=[1.13, 1], wspace=0.48)
    middle = figure.add_gridspec(1, 2, left=0.32, right=0.97, bottom=0.37, top=0.555,
                                 width_ratios=[1.13, 1], wspace=0.48)
    lower = figure.add_gridspec(1, 3, left=0.083, right=0.97, bottom=0.082, top=0.232,
                                wspace=0.56)
    observed_folds(figure.add_subplot(top[0]), folds)
    population_msd(figure.add_subplot(top[1]), digitized, parameters)
    point_estimates(
        figure.add_subplot(middle[0]), "C", "Fitted persistence", persistence,
        ("reference_minutes", "polyploid_minutes"), (1.65, 155), [2, 5, 15, 50, 120],
        "Persistence time τ (min)", True,
    )
    point_estimates(
        figure.add_subplot(middle[1]), "D", "Fitted velocity noise", noise,
        ("reference_sigma_um_h_1p5", "polyploid_sigma_um_h_1p5"), (4.2, 310), [5, 10, 30, 100, 250],
        r"Noise amplitude σ (µm h$^{-3/2}$)", False,
    )
    last_shared_lag_h = float(folds[1]["summary_lag_WGDminus_h"])
    predictions([figure.add_subplot(spec) for spec in lower], parameters, last_shared_lag_h)
    figure.text(
        0.32, 0.615,
        r"Ornstein–Uhlenbeck model   $d\mathbf{v}=-\mathbf{v}\,dt/\tau+\sigma\,d\mathbf{W}$",
        color=INK, fontsize=9.2, va="center",
    )
    figure.text(0.083, 0.302, "Predictions from the Xuan fit", fontsize=9.5,
                weight="bold", ha="left")
    figure.legend(
        handles=[Line2D([0], [0], color=color, marker=marker, lw=1.4,
                        markersize=4.5, label=label) for _, label, color, marker in GROUPS],
        loc="upper right", bbox_to_anchor=(0.978, 0.993), ncols=2,
        handletextpad=0.55, columnspacing=1.35, fontsize=8.3,
    )
    figure.savefig(HERE / "figure.png", dpi=420, facecolor=WHITE)
    figure.savefig(HERE / "figure.pdf", facecolor=WHITE)
    plt.close(figure)


if __name__ == "__main__":
    main()
