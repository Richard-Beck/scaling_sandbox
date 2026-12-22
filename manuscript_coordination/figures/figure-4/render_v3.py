"""Figure 4, version 3: the common Figure 2-4 baseline.

Readouts, layout and ring data are version 2's (render_v2.py, imported). Changes:
  * Crawler: tension 0.36, K 400, 1/Pe 0.32, rho* 0.38 on 256^2, sizes C = 7, 9, 11, 13 restarted from the onset
    checkpoints of ../deformable-baseline/baseline.mjs (pole at 22.5 degrees to the lattice). Runs: sims_v3/
    (crawler_noise_v3.mjs).
  * Fixed disk: the same ensemble at the shared reaction rate and diffusion (K 400, 1/Pe 0.32):
    ../fixed-disc-shared/noise/ (noise.mjs).
  * Panel A right: area, speed and C/A of the common baseline at C = 7-13 from the 300-unit zero-noise runs.
Run with `python render_v3.py` from this folder.
"""

import csv
import gzip
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

import render as v1
import render_v2 as v2
from render_v2 import (INK, MUTED, KYMO, LEVELS, NOISE, NOISE_LABEL, PATH_WINDOW, by_condition,
                       correlation_panel, kymographs, mechanism_panel, paths_panel, persistence_metrics,
                       polarity_motion, weak_correlation)

HERE = Path(__file__).resolve().parent
BASELINE = HERE.parent / "deformable-baseline"
v2.SIZES = SIZES = (7, 9, 11, 13)
THETA = 22.5


def load_crawler():
    runs, clean = [], {}
    for d in v1.ensemble("crawler"):
        record = dict(model="Deformable", size=d["C"], replicate=d["replicate"],
                      samples=[s for s in d["samples"] if s["t"] > 0], onset=d["samples"][0],
                      screen_area=d["onsetArea"])
        if d["strength"] == 0:
            clean[d["C"]] = record
        else:
            record["noise"] = v2.DEFORM_NOISE[d["strength"]]
            runs.append(record)
    return runs, clean


def load_baselines():
    """Common-baseline series: every size and heading from the 300-unit zero-noise runs."""
    with (BASELINE / "baseline-summary.csv").open() as stream:
        rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(stream)]
    out = []
    for C in sorted({r["C"] for r in rows}):
        group = [r for r in rows if r["C"] == C]
        straight = all(abs(r["late_rate"]) <= 0.15 and r["pole_fraction"] == 1 for r in group)
        onset = json.load(gzip.open(BASELINE / "data" / f"onset-C{C:g}-th{THETA:g}.json.gz"))
        n = int(round(np.sqrt(len(onset["state"]["phi"]))))
        screen = {"job": {"grid": n, "C": C}, "before": onset["before"], "state": onset["state"],
                  "baseline": {"area": float(np.mean([r["area"] for r in group]))}}
        out.append(dict(C=C, area=screen["baseline"]["area"], speed=float(np.mean([r["speed"] for r in group])),
                        passed=straight, crawling=True, screen=screen))
    return out


def main():
    v1.style()
    reference = v1.load_runs()
    crawler, clean = load_crawler()
    assert set(clean) == set(SIZES), sorted(clean)
    for size in SIZES:
        for noise in LEVELS:
            assert len(by_condition(crawler, size, noise)) == 10, (size, noise)
    area_of = {s: clean[s]["screen_area"] for s in SIZES}
    screens = load_baselines()

    fig = plt.figure(figsize=(7.1, 11.4))
    top = 0.962
    ax_cell = fig.add_axes([0.035, top - 0.118, 0.16, 0.118])
    v2.draw_crawler(ax_cell, next(r["screen"] for r in screens if r["C"] == 9))
    v1.panel_letter(fig, ax_cell, "A", dx=0.0, dy=0.004)
    ax_screen = [fig.add_axes([0.32 + i * 0.235, top - 0.1, 0.16, 0.088]) for i in range(3)]
    v2.screen_axes(ax_screen, screens)
    ax_screen[0].texts[-1].set_text("Straight, no noise")
    ax_screen[1].set_ylim(0, 0.45)
    ax_screen[2].set_ylim(2.25, 2.65)
    b_top = top - 0.168
    cells = [[fig.add_axes([0.1 + c * 0.112, b_top - 0.064 - r * 0.073, 0.104, 0.064]) for c in range(4)]
             for r in range(3)]
    kymographs(cells, reference, crawler, area_of)
    for ax in cells[2]:
        ax.set_xlabel("Angle (°)", fontsize=6.2)
    fig.text(0.012, b_top - 0.11, "Time", rotation=90, fontsize=6.9, va="center")
    v1.panel_letter(fig, cells[0][0], "B", dx=-0.065, dy=0.027)
    c_axes = [fig.add_axes([0.6 + i * 0.13, b_top - 0.18, 0.118, 0.168]) for i in range(3)]
    correlation_panel(c_axes, reference, crawler, area_of)
    for ax in c_axes[:2]:
        ax.set_xticklabels(["0", "10", ""])  # adjacent panels: avoid "20" running into the next "0"
    v1.panel_letter(fig, c_axes[0], "C", dx=-0.06, dy=0.022)
    fig.text(0.6, b_top - 0.226, "Moderate noise. Shading: 95% interval.", fontsize=5.7, color=MUTED)
    cbar_ax = fig.add_axes([0.845, b_top - 0.224, 0.125, 0.006])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=plt.Normalize(0, 1.2), cmap=KYMO), cax=cbar_ax,
                      orientation="horizontal")
    cb.outline.set_visible(False)
    cb.set_ticks([0, 0.6, 1.2])
    cb.ax.tick_params(labelsize=5.4, length=1.5, pad=1)
    cb.set_label("Active concentration (A, B)", fontsize=5.6, labelpad=1)
    d_top = b_top - 0.292
    ax_d1 = fig.add_axes([0.08, d_top - 0.11, 0.21, 0.11])
    ax_d2 = fig.add_axes([0.37, d_top - 0.11, 0.15, 0.11])
    polarity_motion(ax_d1, ax_d2, crawler, area_of)
    v1.panel_letter(fig, ax_d1, "D", dx=-0.06, dy=0.016)
    first_tile = paths_panel(fig, (0.625, d_top - 0.122, 0.355, 0.135), crawler, area_of)
    v1.panel_letter(fig, first_tile, "E", dx=-0.045, dy=0.012)
    fig.text(0.8, d_top + 0.034, f"Paths, first {PATH_WINDOW} time units", ha="center", fontsize=6.2, color=MUTED)
    e_top = d_top - 0.178
    ax_e2 = fig.add_axes([0.08, e_top - 0.105, 0.22, 0.105])
    ax_e3 = fig.add_axes([0.40, e_top - 0.105, 0.22, 0.105])
    ax_e4 = fig.add_axes([0.72, e_top - 0.105, 0.22, 0.105])
    weak_correlation(ax_e2, crawler, area_of)
    persistence_metrics(ax_e3, ax_e4, crawler, clean, area_of)
    f_top = e_top - 0.162
    f_axes = [fig.add_axes([0.08 + i * 0.32, f_top - 0.1, 0.22, 0.1]) for i in range(3)]
    mechanism_panel(f_axes, crawler, area_of)
    v1.panel_letter(fig, f_axes[0], "F", dx=-0.06, dy=0.014)
    handles = [Line2D([], [], color=NOISE[n], marker="o", ms=2.6, lw=1, label=NOISE_LABEL[n]) for n in LEVELS]
    handles.append(Line2D([], [], color=INK, lw=0.8, ls=(0, (2, 1.2)), marker="o", ms=2, label="No noise"))
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=6.3, bbox_to_anchor=(0.5, 0.004))
    fig.savefig(HERE / "figure_v3.png", dpi=400)

    summary = {"grid": 256, "theta": THETA, "areas": {f"{s:g}": round(area_of[s], 3) for s in SIZES},
               "runs": {"Ring": sum(r["model"] == "Ring" for r in reference),
                        "Disk": sum(r["model"] == "Disk" for r in reference),
                        "Crawler": len(crawler) + len(clean)},
               "crawler": v2.condition_summary(crawler, clean)}
    disk_summary = {}
    for area in (2, 4):
        for noise in LEVELS:
            group = [r for r in reference if r["model"] == "Disk" and r["size"] == area and r["noise"] == noise]
            disk_summary[f"{area}-{noise}"] = {
                "heading2": round(float(np.nanmean([v1.heading_correlation(r, [2])[0] for r in group])), 4),
                "heading10": round(float(np.nanmean([v1.heading_correlation(r, [10])[0] for r in group])), 4),
                "n": len(group)}
    summary["disk"] = disk_summary
    (HERE / "rebuilt.json").write_text(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
