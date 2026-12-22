"""Figure 2, version 3: common parameters across the fixed disk and the deformable crawler.

Changes from version 2:
  * Panel A and the fixed-disk series in D use reaction rate K = 400 and diffusion 1/Pe = 0.32, the values the
    disk shares with the crawler (version 2: 500 and 0.30). Panel A: disk-profile-shared.json. Panel D: areas
    2-8 in steps of 0.5 on 256^2, from ../fixed-disc-shared/data/baseline-256.jsonl.
  * The crawler is the common Figure 2-4 baseline: tension 0.36, 256^2, sizes C = 7-13 (version 2: tension 0.30
    on 192^2, which circles without noise on resolved grids). Metrics: deformable_baselines_v3.py.
Panel B (line model) is unchanged.
"""

import csv
import gzip
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

import render as base
import render_v2 as v2
from deformable_baselines_v3 import ONSETS

HERE = base.HERE
SNAPSHOTS = (7, 9, 11, 13)
SNAPSHOT_THETA = 22.5
DISK_TABLE = HERE.parent / "fixed-disc-shared" / "data" / "baseline-256.jsonl"
RULE_KEYS = {"total": "total", "width": "width", "concentration": "concentration"}


def crawler_means():
    with (HERE / "deformable-baselines-v3.csv").open() as stream:
        rows = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(stream)]
    sizes = sorted({r["C"] for r in rows})
    means = []
    for C in sizes:
        group = [r for r in rows if r["C"] == C]
        means.append({k: float(np.mean([r[k] for r in group])) for k in group[0]} | {"n": len(group),
                     "widthRange": np.ptp([r["width"] for r in group]), "depthRange": np.ptp([r["depth"] for r in group])})
    return means, rows


def disk_rows():
    rows = [json.loads(line) for line in DISK_TABLE.read_text().splitlines() if line.strip()]
    table = {}
    for rule in base.RULES:
        group = sorted((r for r in rows if r["rule"] == RULE_KEYS[rule]), key=lambda r: r["area"])
        table[rule] = group
    return table


def onset_as_screen(total):
    onset = json.loads(gzip.open(ONSETS / f"onset-C{total:g}-th{SNAPSHOT_THETA:g}.json.gz").read())
    n = int(round(np.sqrt(len(onset["state"]["phi"]))))
    return {"job": {"grid": n, "C": total}, "before": onset["before"], "state": onset["state"]}


def draw_crawlers(fig, gridspec, means):
    snapshot_axes = [fig.add_subplot(gridspec[0, i]) for i in range(4)]
    profile_ax = fig.add_subplot(gridspec[0, 5])
    by_total = {r["C"]: r for r in means}
    for i, (ax, total) in enumerate(zip(snapshot_axes, SNAPSHOTS)):
        screen = onset_as_screen(total)
        v2.draw_crawler(ax, screen, show_arrow=i == 0)
        row = by_total[total]
        color = v2.CRAWLER_RAMP(i / (len(SNAPSHOTS) - 1))
        ax.set_title(f"Area {row['area']:.2f}", fontsize=7.4, color=base.INK, pad=2)
        ax.text(0.5, -0.02, f"C = {total:g}\nC/A = {row['meanConcentration']:.2f}", ha="center",
                va="top", fontsize=6.4, color=base.MUTED, transform=ax.transAxes)
        distance, values = v2.rim_profile(screen["before"])
        profile_ax.plot(distance, values, color=color, lw=1.3, label=f"{row['area']:.2f}")
    profile_ax.scatter([0], [values[0]], color=base.INK, s=7, zorder=5)
    profile_ax.set(xlabel="Along boundary from rear\n(model length)", ylabel="Active at boundary",
                   ylim=(0, 1.24), yticks=[0, 0.4, 0.8, 1.2], xlim=(0, None))
    profile_ax.grid(axis="y", color=base.GRID, linewidth=0.45)
    profile_ax.legend(title="Area", frameon=False, fontsize=6.2, title_fontsize=6.4,
                      loc="lower center", ncol=2, handlelength=1.2, columnspacing=0.8)


def main():
    base.style()
    line = np.load(HERE / "line-baselines.npz")
    doubled_line = base.line_extension(line)
    ring = base.ring_baselines(base.QUANTITATIVE_SIZES)
    disk = disk_rows()
    solutions = json.loads((HERE / "disk-profile-shared.json").read_text())
    fine = solutions[-1]
    assert fine["grid"] == 256 and fine["nPeaks"] == 1 and fine["rate"] == 400 and fine["diffusion"] == 0.32
    means, _ = crawler_means()
    assert {r["C"] for r in means} >= set(SNAPSHOTS)

    height = 11.4
    y = lambda inches_from_top: 1 - inches_from_top / height
    fig = plt.figure(figsize=(7.1, height))

    base.section(fig, "A", y(0.40))
    top = fig.add_gridspec(1, 3, left=0.078, right=0.959, bottom=y(2.11), top=y(0.67),
                          width_ratios=[1.10, 1, 1], wspace=0.54)
    base.draw_disk_slices(fig, top.subplots(), fine)

    base.section(fig, "B", y(2.67))
    profile_key = [Line2D([], [], color=base.ACTIVE, label="Active"),
                   Line2D([], [], color=base.INACTIVE, label="Inactive")]
    fig.legend(handles=profile_key, frameon=False, ncol=2, loc="center right",
               bbox_to_anchor=(0.968, y(2.80)), fontsize=7.2)
    middle = fig.add_gridspec(3, 3, left=0.115, right=0.958, bottom=y(5.19), top=y(3.04),
                             wspace=0.20, hspace=0.26)
    base.profile_matrix(fig, middle.subplots(), line)
    fig.texts[-1].set_position((0.532, y(5.48)))
    fig.text(0.026, y(4.11), "Concentration (model units)", rotation=90, va="center", fontsize=8)

    base.section(fig, "C", y(5.86))
    crawl = fig.add_gridspec(1, 6, left=0.07, right=0.965, bottom=y(7.95), top=y(6.10),
                            width_ratios=[1, 1, 1, 1, 0.55, 2.3], wspace=0.05)
    draw_crawlers(fig, crawl, means)

    base.section(fig, "D", y(8.48))
    bottom = fig.add_gridspec(1, 3, left=0.119, right=0.959, bottom=y(10.22), top=y(8.88), wspace=0.52)
    long_ax, rim_ax, area_ax = bottom.subplots()
    base.quantitative(long_ax, "Relative axial length", "Relative longitudinal width")
    base.quantitative(rim_ax, "Relative circumference", "Relative circumferential width")
    base.quantitative(area_ax, "Cell area (model units²)", "Polarized area (model units²)")
    for ax in (long_ax, rim_ax):
        ax.set(xlim=(0.75, 2.10), ylim=(-0.30, 2.30), xticks=[0.8, 1, 1.5, 2], yticks=[0, 1, 2])
        ax.axhline(0, color=base.GRID, lw=0.6, zorder=1)
    area_ax.set(xticks=[2, 4, 6, 8], ylim=(-0.33, 3.9))
    area_ax.axhline(0, color=base.GRID, lw=0.6, zorder=1)
    line_ref = base.longitudinal_width(line["width24"])
    ring_ref = base.ring_width(ring["width", 24], 24)
    one_d_size = np.asarray(base.QUANTITATIVE_SIZES) / base.REFERENCE_SIZE
    for rule in base.RULES:
        rows = disk[rule]
        if rule == "total":
            # No pole above area 2.15: mark failure at whole-number areas only, to limit clutter.
            rows = [r for r in rows if r["area"] in (2, 4, 6, 8)]
        assert rows[0]["area"] == 2 and rows[0]["polar"]
        polar = np.array([r["polar"] for r in rows])
        size = np.asarray([r["radius"] for r in rows])
        depth = np.where(polar, [r["depth"] for r in rows], 0)
        width = np.where(polar, [r["width"] for r in rows], 0)
        area = np.where(polar, [r["patchArea"] for r in rows], 0)
        line_widths = [base.longitudinal_width(line[rule + str(l)]) for l in base.SIZES]
        line_widths.append(base.longitudinal_width(doubled_line[rule]))
        base.series(long_ax, one_d_size, np.asarray(line_widths) / line_ref, rule, "o", "-")
        base.series(rim_ax, one_d_size,
                    [base.ring_width(ring[rule, l], l) / ring_ref for l in base.QUANTITATIVE_SIZES], rule, "o", "-")
        base.series(long_ax, size / size[0], depth / depth[0], rule, "^", "--")
        base.series(rim_ax, size / size[0], width / width[0], rule, "^", "--")
        base.series(area_ax, [r["area"] for r in rows], area, rule, "^", "--")
    # Thin the fixed-disk glyphs: 13 areas per rule.
    for ax in (long_ax, rim_ax, area_ax):
        for artist in ax.lines:
            if artist.get_marker() == "^":
                artist.set_markersize(3.4)

    area = np.asarray([r["area"] for r in means])
    relative = np.sqrt(area / area[0])
    crawler_style = dict(color=v2.CRAWLER, lw=1.3, marker="D", ms=2.6, markeredgewidth=0, zorder=6)
    long_ax.plot(relative, [r["depth"] / means[0]["depth"] for r in means], **crawler_style)
    rim_ax.plot(relative, [r["width"] / means[0]["width"] for r in means], **crawler_style)
    area_ax.plot(area, [r["patchArea"] for r in means], **crawler_style)

    rule_key = [Line2D([], [], color=base.RULE_COLORS[r], lw=1.5, label=base.RULE_NAMES[r]) for r in base.RULES]
    geometry_key = [
        Line2D([], [], color=base.MUTED, marker="o", lw=1, markersize=4, label="Line or ring"),
        Line2D([], [], color=base.MUTED, marker="^", markerfacecolor="none", ls="--", lw=1, markersize=5,
               label="Fixed disk"),
        Line2D([], [], color=v2.CRAWLER, marker="D", lw=1.3, markersize=3.5, markeredgewidth=0,
               label="Deformable crawler"),
        Line2D([], [], color=base.MUTED, marker="o", markerfacecolor="none", ls="none", markersize=5,
               label="Below zero: no stable pole"),
    ]
    fig.legend(handles=rule_key, frameon=False, ncol=3, loc="center", bbox_to_anchor=(0.53, y(10.75)),
               fontsize=7.3, handlelength=2)
    fig.legend(handles=geometry_key, frameon=False, ncol=4, loc="center", bbox_to_anchor=(0.53, y(11.02)),
               fontsize=7.3, handlelength=2, columnspacing=1.2)
    fig.savefig(HERE / "figure_v3.png", dpi=340)

    for rule in base.RULES:
        rows = disk[rule]
        print(rule, [(r["area"], round(r["width"], 3), round(r["depth"], 3), round(r["patchArea"], 3), r["polar"])
                     for r in rows if r["area"] in (2, 4, 8)])
    for r in means:
        print({k: round(v, 4) for k, v in r.items()})


if __name__ == "__main__":
    main()
