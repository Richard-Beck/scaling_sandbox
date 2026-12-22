"""Figure 3. Ring CSVs, disk weak JSONL and compact cue series in data/*-cues.json.gz."""

import csv
import gzip
import json
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
import numpy as np

HERE = Path(__file__).resolve().parent
FIGS = HERE.parent
DISC = FIGS / "fixed-disc-shared" / "data"
from fnmatch import fnmatchcase

def cues(name):
    with gzip.open(HERE.parents[2] / "data" / (name + "-cues.json.gz")) as stream:
        return json.load(stream)

CRAWL = cues("crawler")
DISK_CUES = cues("disk")


def matches(records, pattern):
    return (Path(key) for key in records if fnmatchcase(key, pattern))


RULES = ("total", "width", "concentration")
RULE_NAMES = dict(zip(RULES, ("Fixed total protein", "Fixed pole width", "Fixed concentration")))
RULE_COLORS = dict(zip(RULES, ("#666A73", "#19727A", "#A64B30")))
CRAWLER = "#B07A12"
CRAWLER_RAMP = LinearSegmentedColormap.from_list("crawler", ["#E7C46E", "#7A4E00"])
INK, MUTED, GRID = "#21313C", "#53636D", "#E5EAEC"
POLE_LOST = "#7B3F8C"
PUSHPULL = "#5E7F2A"
LOST_Y = -1.3  # crawler panels: depolarized cells sit on their own row below zero
WIDTH_RULES = ("physical", "relative")
WIDTH_NAMES = {"physical": "Fixed physical cue width", "relative": "Fixed relative cue width"}
DISC_PROTOCOL = {"physical": "interior-physical", "relative": "interior"}
DISC_LIMIT = {"physical": 20, "relative": 12}
THETA = 22.5
SIDE = 5.0


def read_gz(path):
    return CRAWL[path.name] if path.name in CRAWL else DISK_CUES[path.name]


def style():
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 7, "text.color": INK, "axes.labelcolor": INK,
        "xtick.color": INK, "ytick.color": INK, "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": "#9AA6AE", "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "axes.labelsize": 7, "axes.titlesize": 7.4,
        "legend.frameon": False, "savefig.facecolor": "white",
    })


def grid_y(ax):
    ax.grid(axis="y", color=GRID, lw=0.5)
    ax.set_axisbelow(True)


# ---------------------------------------------------------------- weak cues

def ring_weak():
    groups = defaultdict(list)
    with (HERE / "data" / "weak_dose_response.csv").open() as stream:
        for row in csv.DictReader(stream):
            if row["geometry"] == "Ring":
                groups[(row["scaling"], float(row["size"]))].append((float(row["dose"]), float(row["arc"])))
    out = {}
    for (scaling, size), pairs in groups.items():
        dose, arc = np.array(pairs).T
        rule = {v: k for k, v in RULE_NAMES.items()}[scaling]
        out.setdefault(rule, []).append((size, float(dose @ arc / (dose @ dose))))
    return {rule: sorted(values) for rule, values in out.items()}


def disc_weak(t=3):
    path = DISC / "weak-256.jsonl"
    rows = [json.loads(line) for line in path.read_text().splitlines() if line.strip()] if path.exists() else []
    out = {}
    for rule in RULES:
        by_area = defaultdict(list)
        for r in rows:
            if r["rule"] == rule and r.get("polar") and r.get("t") == t:
                by_area[r["area"]].append(r["gain"])
        out[rule] = [(a, np.mean(g), np.min(g), np.max(g), len(g)) for a, g in sorted(by_area.items())]
    return out


def crawler_weak(peak=0.01):
    """Gain per crawler size: mean over lattice angles (each the mean of both flanks), with the angle range."""
    by_size = defaultdict(lambda: defaultdict(list))
    areas = defaultdict(list)
    for path in matches(CRAWL, "weak-C*-th22.5-lat*.json.gz"):
        d = read_gz(path)
        areas[d["job"]["C"]].append(d["area"])
        per_t = defaultdict(list)
        for trial in d["trials"]:
            if trial["peak"] == peak and trial["single"]:
                per_t[trial["t"]].append(trial["gain"])
        for t, g in per_t.items():
            by_size[d["job"]["C"]][t].append(float(np.mean(g)))
    out = []
    for C in sorted(by_size):
        out.append({"C": C, "area": float(np.mean(areas[C])),
                    **{t: (float(np.mean(g)), float(np.min(g)), float(np.max(g)), len(g))
                       for t, g in by_size[C].items()}})
    return out


# ---------------------------------------------------------------- strong cues

def ring_strong():
    out = defaultdict(list)
    with (FIGS / "strong-reversal" / "data" / "cue-width-comparison.csv").open() as stream:
        for row in csv.DictReader(stream):
            if row["geometry"] != "Ring":
                continue
            width = "physical" if row["cue_width_rule"].startswith("Fixed physical") else "relative"
            value = float(row["minimum_duration"]) if row["status"] == "Reversed" else None
            out[(width, row["baseline_rule"])].append((float(row["size"]), row["status"], value,
                                                       float(row["last_tested_duration"] or "nan")))
    return out


def disc_strong():
    out = defaultdict(list)
    for width in WIDTH_RULES:
        for path in matches(DISK_CUES, f"strong-{DISC_PROTOCOL[width]}-*-128.json.gz"):
            rest = path.name[len(f"strong-{DISC_PROTOCOL[width]}-"):]
            if not rest.split("-")[0] in RULES:
                continue  # e.g. "physical-..." when matching the relative protocol prefix
            d = read_gz(path)
            rule, area = d["job"]["rule"], d["job"]["area"]
            if not d["eligible"]:
                out[(width, rule)].append((area, "No baseline pole", None, None))
                continue
            sweep = d["sweeps"][0]
            success = next((t for t in sweep["trials"] if t["reversed"]), None)
            status = "Reversed" if success else "Not reversed"
            out[(width, rule)].append((area, status, success["duration"] if success else None,
                                       sweep["trials"][-1]["duration"] if sweep["trials"] else None,
                                       success["dose"] if success else None))
    return {k: sorted(v) for k, v in out.items()}


HEADINGS = (0, 22.5, 45)


def crawler_strong():
    """Per width rule: (area, status, threshold, last duration, dose, C, start heading) for every start heading.

    "Pole lost": the cue switched the crawler to the stationary unpolarized state (pole criterion false
    after the longest cue); "Not reversed": the pole survived but never reversed by the duration limit."""
    out = defaultdict(list)
    for width in WIDTH_RULES:
        for theta in HEADINGS:
            for path in sorted(matches(CRAWL, f"strong-{width}-C*-th{theta:g}.json.gz")):
                d = read_gz(path)
                last = d["trials"][-1]
                if d["threshold"] is not None:
                    status = "Reversed"
                elif not last["pole"]:
                    status = "Pole lost"
                else:
                    status = "Not reversed"
                out[width].append((d["area"], status, d["threshold"], last["duration"],
                                   next((t["dose"] for t in d["trials"] if t["reversed"]), None), d["job"]["C"],
                                   theta))
    return {k: sorted(v) for k, v in out.items()}


def crawler_pushpull():
    """Push-pull cue (rear activator plus front inhibitor), started at 22.5 deg: (area, status, threshold, C)."""
    out = defaultdict(list)
    for width in WIDTH_RULES:
        for path in sorted(matches(CRAWL, f"strong-push-pull-{width}-C*-th{THETA:g}.json.gz")):
            d = read_gz(path)
            last = d["trials"][-1]
            status = "Reversed" if d["threshold"] is not None else ("Pole lost" if not last["pole"] else "Not reversed")
            out[width].append((d["area"], status, d["threshold"], d["job"]["C"], last["duration"]))
    return {k: sorted(v) for k, v in out.items()}


# ---------------------------------------------------------------- drawing

def weak_panels(axes):
    ring_ax, disc_ax, time_ax = axes
    ring = ring_weak()
    for rule in RULES:
        if rule in ring:
            size, gain = np.array(ring[rule]).T
            ring_ax.plot(size, gain, "-o", color=RULE_COLORS[rule], ms=3, lw=1.1)
    ring_ax.set(xlabel="Ring circumference", ylabel="Arc per dose", xticks=[20, 24, 35], ylim=(0, None))
    ring_ax.set_title("Ring", loc="left", fontweight="bold")
    grid_y(ring_ax)

    disc = disc_weak()
    for rule in RULES:
        rows = disc.get(rule, [])
        if not rows:
            continue
        a, m, lo, hi, n = np.array(rows).T
        disc_ax.fill_between(a, lo, hi, color=RULE_COLORS[rule], alpha=0.12, lw=0)
        disc_ax.plot(a, m, "--^", color=RULE_COLORS[rule], ms=3, lw=1.1, mfc="white", mew=0.8)
    crawl = crawler_weak()
    if crawl:
        a = np.array([r["area"] for r in crawl])
        m = np.array([r[3][0] for r in crawl]); lo = np.array([r[3][1] for r in crawl])
        hi = np.array([r[3][2] for r in crawl])
        disc_ax.fill_between(a, lo, hi, color=CRAWLER, alpha=0.18, lw=0)
        disc_ax.plot(a, m, "-D", color=CRAWLER, ms=2.8, lw=1.3, mew=0)
    disc_ax.set(xlabel="Area", ylabel="Arc per dose", xticks=[2, 4, 6, 8], ylim=(0, None))
    disc_ax.set_title("Fixed disc and crawler", loc="left", fontweight="bold")
    disc_ax.text(0.98, 0.96, "read 3 units after the cue", transform=disc_ax.transAxes, ha="right", va="top",
                 fontsize=5.8, color=MUTED)
    grid_y(disc_ax)

    for t, style_ in zip((1, 3, 6), (":", "-", "--")):
        if crawl:
            a = np.array([r["area"] for r in crawl]); m = np.array([r[t][0] for r in crawl])
            time_ax.plot(a, m, ls=style_, marker="D", color=CRAWLER, ms=2.6, lw=1.1, mew=0, label=f"{t}")
    for t, style_ in zip((1, 3, 6), (":", "-", "--")):
        rows = disc_weak(t).get("concentration", [])
        if rows:
            a, m, *_ = np.array(rows).T
            time_ax.plot(a, m, ls=style_, marker="^", color=RULE_COLORS["concentration"], ms=2.6, lw=0.9,
                         mfc="white", mew=0.7)
    time_ax.text(7.9, 0.47, "disc", ha="right", va="bottom", fontsize=5.8, color=RULE_COLORS["concentration"])
    time_ax.text(5.65, 0.6, "crawler", ha="left", va="center", fontsize=5.8, color=CRAWLER)
    time_ax.set(xlabel="Area", ylabel="Arc per dose", ylim=(0, None), xticks=[2, 4, 6, 8])
    time_ax.set_title("Readout time", loc="left", fontweight="bold")
    time_ax.legend(title="Units after cue", fontsize=6, title_fontsize=6, ncol=3, loc="lower left",
                   handlelength=1.8, columnspacing=0.8)
    grid_y(time_ax)


def snapshot_image(frame):
    n = frame["n"]
    phi = np.frombuffer(__import__("base64").b64decode(frame["phi"]), dtype=np.uint8).reshape(n, n) / 255
    rho = np.frombuffer(__import__("base64").b64decode(frame["rho"]), dtype=np.uint8).reshape(n, n) / 255 * 2
    return phi, rho, n


def _window(phi, rho, n, heading0, centre, half, size=161):
    """Sample phi and rho on a square window rotated to heading0, keeping only the cell nearest the centre."""
    from scipy import ndimage
    dx = SIDE / n
    coords = np.linspace(-half, half, size)
    u, v = np.meshgrid(coords, coords)
    c, s = np.cos(heading0), np.sin(heading0)
    wx = centre[0] + c * u - s * v
    wy = centre[1] + s * u + c * v
    gx, gy = np.mod(wx, SIDE) / dx - 0.5, np.mod(wy, SIDE) / dx - 0.5
    ix, iy = np.floor(gx).astype(int) % n, np.floor(gy).astype(int) % n
    fx, fy = gx - np.floor(gx), gy - np.floor(gy)
    jx, jy = (ix + 1) % n, (iy + 1) % n

    def sample(f):
        return ((1 - fy) * ((1 - fx) * f[iy, ix] + fx * f[iy, jx]) + fy * ((1 - fx) * f[jy, ix] + fx * f[jy, jx]))

    p, r = sample(phi), sample(rho)
    # The window can exceed half the periodic box: keep the cell around the centre, not its periodic images.
    labels, _ = ndimage.label(p >= 0.5)
    mid = labels[size // 2, size // 2] or np.bincount(labels.ravel())[1:].argmax() + 1
    cell = labels == mid
    p = np.where(ndimage.binary_dilation(cell, iterations=3), p, 0.0)
    return coords, p, r, cell, u, v


def draw_snapshot(ax, frame, heading0, centre, half=3.0):
    phi, rho, n = snapshot_image(frame)
    # Centre the window on the middle of the cell's extent (not its centroid) so elongated cells are not cut.
    coords, p, r, cell, u, v = _window(phi, rho, n, heading0, centre, half=3.8, size=191)
    du = (u[cell].min() + u[cell].max()) / 2
    dv = (v[cell].min() + v[cell].max()) / 2
    c, s = np.cos(heading0), np.sin(heading0)
    centre = (centre[0] + c * du - s * dv, centre[1] + s * du + c * dv)
    coords, p, r, cell, u, v = _window(phi, rho, n, heading0, centre, half)
    ax.imshow(np.ma.masked_where(p < 0.5, r / np.maximum(p, 1e-6)), extent=(-half, half, -half, half),
              origin="lower", cmap="GnBu", vmin=0, vmax=1.2, interpolation="bilinear")
    ax.contour(coords, coords, p, levels=[0.5], colors=["#254A6C"], linewidths=0.7)
    ax.set(xlim=(-half, half), ylim=(-half, half), aspect="equal")
    ax.axis("off")


def example_panel(fig, box, strong):
    """Snapshots under the relative cue: the smallest and largest crawler that reverse (at threshold), and the
    largest crawler that the cue depolarizes (after the longest cue tested)."""
    rows = [r for r in strong.get("relative", []) if r[6] == THETA]
    reversed_rows = [r for r in rows if r[1] == "Reversed"]
    lost = [r for r in rows if r[1] == "Pole lost"]
    if not reversed_rows:
        return None
    picks = [reversed_rows[0], reversed_rows[-1]] + lost[-1:]
    x0, y0, w, h = box
    hh = h / len(picks)
    first = None
    for i, pick in enumerate(picks):
        d = read_gz(Path(f"strong-relative-C{pick[5]:g}-th{THETA:g}.json.gz"))
        frames = d["frames"]
        duration = d["followed"]
        wanted = [0, duration, duration + 2, duration + 4, duration + 6, duration + 12, duration + 24]
        chosen = [min(frames, key=lambda f: abs(f["t"] - t)) for t in wanted]
        heading0 = d["before"]["heading"]
        start = np.array([frames[0]["x"], frames[0]["y"]])
        tile = w / len(chosen)
        for j, frame in enumerate(chosen):
            ax = fig.add_axes([x0 + j * tile, y0 + (len(picks) - 1 - i) * hh, tile * 0.98, hh * 0.9])
            # Follow the moving cell but keep the original heading pointing right.
            draw_snapshot(ax, frame, heading0, (frame["x"], frame["y"]))
            if j == 0:
                ax.annotate("", xy=(-1.6, 0), xytext=(-2.7, 0),
                            arrowprops=dict(arrowstyle="<|-", color="#C0504D", lw=0.9, mutation_scale=6))
                status = "reversed" if pick[1] == "Reversed" else "depolarized"
                ax.text(-3.1, 0, f"area {pick[0]:.2f}\n{status}", fontsize=5.8, color=INK, ha="right",
                        va="center")
                first = first or ax
            label = "before" if j == 0 else ("end of cue" if j == 1 else f"+{frame['t'] - duration:.0f}")
            ax.set_title(label if i == 0 else "", fontsize=5.8, color=MUTED, pad=1)
            if j == 1:
                ax.text(0, -2.95, f"cue {duration:g} units" if pick[1] == "Reversed" else
                        f"longest cue, {duration:g} units", ha="center", fontsize=5.4, color=MUTED)
    return first


def threshold_panels(axes, ring, disc, crawl, pushpull):
    for row, width in enumerate(WIDTH_RULES):
        ring_ax, disc_ax, crawl_ax = axes[row]
        for rule in RULES:
            pts = ring.get((width, rule), [])
            xs = [p[0] for p in pts if p[1] == "Reversed"]
            ys = [p[2] for p in pts if p[1] == "Reversed"]
            ring_ax.plot(xs, ys, "-o", color=RULE_COLORS[rule], ms=3, lw=1.1)
            none = [p[0] for p in pts if p[1] == "No baseline pole"]
            ring_ax.plot(none, [0] * len(none), "x", color=RULE_COLORS[rule], ms=3.5, mew=0.8)
            pts = disc.get((width, rule), [])
            xs = np.array([p[0] for p in pts if p[1] == "Reversed"])
            ys = np.array([p[2] for p in pts if p[1] == "Reversed"])
            disc_ax.plot(xs, ys, "--^", color=RULE_COLORS[rule], ms=3, lw=1.0, mfc="white", mew=0.8)
            fail = [p for p in pts if p[1] == "Not reversed"]
            disc_ax.plot([p[0] for p in fail], [DISC_LIMIT[width]] * len(fail), "^", color=RULE_COLORS[rule],
                         ms=4, mfc="white", mew=0.8)
            for p in fail:
                disc_ax.annotate("", xy=(p[0], DISC_LIMIT[width] * 1.12), xytext=(p[0], DISC_LIMIT[width] * 1.01),
                                 arrowprops=dict(arrowstyle="-|>", color=RULE_COLORS[rule], lw=0.6, mutation_scale=4))
            none = [p[0] for p in pts if p[1] == "No baseline pole" and p[0] in (2.5, 3, 4, 5, 6, 7, 8)]
            disc_ax.plot(none, [0] * len(none), "x", color=RULE_COLORS[rule], ms=3, mew=0.7)
        pts = crawl.get(width, [])
        offset = {0: -0.06, 22.5: 0.0, 45: 0.06}
        # Line through the mean threshold over start headings, drawn only where every heading reversed.
        by_c = defaultdict(list)
        for p in pts:
            by_c[p[5]].append(p)
        line = [(np.mean([p[0] for p in g]), np.mean([p[2] for p in g])) for c, g in sorted(by_c.items())
                if all(p[1] == "Reversed" for p in g)]
        if line:
            crawl_ax.plot(*np.array(line).T, "-", color=CRAWLER, lw=1.2)
        pp = pushpull.get(width, [])
        rev = [(p[0], p[2]) for p in pp if p[1] == "Reversed"]
        if rev:
            crawl_ax.plot(*np.array(rev).T, ls=(0, (1.5, 1.2)), marker="s", color=PUSHPULL, ms=2.6, lw=1.0, mew=0)
        for p in pp:
            if p[1] == "Pole lost":
                crawl_ax.plot([p[0]], [LOST_Y], "s", color=POLE_LOST, ms=3.2, mfc="white", mew=0.8)
        for p in pts:
            x = p[0] + offset[p[6]]
            if p[1] == "Reversed":
                crawl_ax.plot([x], [p[2]], "D", color=CRAWLER, ms=2.8, mew=0)
            elif p[1] == "Pole lost":
                crawl_ax.plot([x], [LOST_Y], "o", color=POLE_LOST, ms=3.4, mfc="white", mew=0.8)
            else:
                crawl_ax.plot([x], [p[3]], "D", color=CRAWLER, ms=3.4, mfc="white", mew=0.8)
                crawl_ax.annotate("", xy=(x, p[3] * 1.12), xytext=(x, p[3] * 1.01),
                                  arrowprops=dict(arrowstyle="-|>", color=CRAWLER, lw=0.6, mutation_scale=4))
        ring_ax.set_xticks([20, 24, 35])
        disc_ax.set_xticks([2, 4, 6, 8])
        crawl_ax.set_xticks([3, 4, 5])
        crawl_ax.set_xlim(2.5, 5.75)
        for ax in (ring_ax, disc_ax, crawl_ax):
            grid_y(ax)
            ax.set_ylim(bottom=-0.6)
        ring_ax.set_ylabel(f"{WIDTH_NAMES[width]}\nshortest reversing cue")
        if row == 0:
            ring_ax.set_title("Ring", loc="left", fontweight="bold")
            disc_ax.set_title("Fixed disc", loc="left", fontweight="bold")
            crawl_ax.set_title("Deformable crawler", loc="left", fontweight="bold")
        else:
            ring_ax.set_xlabel("Circumference")
            disc_ax.set_xlabel("Area")
            crawl_ax.set_xlabel("Area")
    for col in range(3):
        top = max(axes[0][col].get_ylim()[1], axes[1][col].get_ylim()[1])
        for row in range(2):
            axes[row][col].set_ylim(-0.6 if col < 2 else LOST_Y - 0.7, top)
    for row in range(2):
        ax = axes[row][2]
        ax.axhline(LOST_Y / 2, color=GRID, lw=0.5, zorder=0)
        ticks = [0, 2.5, 5, 7.5, 10, 12.5]
        ax.set_yticks([LOST_Y] + ticks)
        ax.set_yticklabels(["depol."] + [f"{t:g}" for t in ticks])
        ax.get_yticklabels()[0].set_color(POLE_LOST)


def main():
    style()
    fig = plt.figure(figsize=(7.1, 9.6))
    fig.text(0.02, 0.978, "Weak cues translate the pole", fontsize=9.5, fontweight="bold")
    weak_axes = [fig.add_axes([0.08 + i * 0.32, 0.78, 0.24, 0.15]) for i in range(3)]
    weak_panels(weak_axes)
    for ax, letter in zip(weak_axes, "ABC"):
        fig.text(ax.get_position().x0 - 0.06, 0.945, letter, fontsize=11, fontweight="bold")

    fig.text(0.02, 0.705, "Strong opposing cues replace the pole", fontsize=9.5, fontweight="bold")
    ring, disc, crawl = ring_strong(), disc_strong(), crawler_strong()
    first = example_panel(fig, (0.15, 0.44, 0.84, 0.235), crawl)
    fig.text(0.02, 0.682, "D", fontsize=11, fontweight="bold")
    grid_axes = [[fig.add_axes([0.11 + c * 0.31, 0.25 - r * 0.15, 0.24, 0.115]) for c in range(3)]
                 for r in range(2)]
    threshold_panels(grid_axes, ring, disc, crawl, crawler_pushpull())
    fig.text(0.02, 0.4, "E", fontsize=11, fontweight="bold")

    handles = [Line2D([], [], color=RULE_COLORS[r], lw=1.5, label=RULE_NAMES[r]) for r in RULES]
    handles += [Line2D([], [], color=CRAWLER, marker="D", lw=1.3, ms=3, mew=0, label="Crawler, one-sided cue"),
                Line2D([], [], color=PUSHPULL, marker="s", lw=1.0, ls=(0, (1.5, 1.2)), ms=2.8, mew=0,
                       label="Crawler, push-pull cue"),
                Line2D([], [], color=MUTED, marker="x", ls="none", ms=3.5, label="No baseline pole"),
                Line2D([], [], color=MUTED, marker="^", mfc="white", ls="none", ms=4, label="Not reversed by limit"),
                Line2D([], [], color=POLE_LOST, marker="o", mfc="white", ls="none", ms=3.6,
                       label="Depolarized (circle one-sided, square push-pull)")]
    fig.legend(handles=handles, loc="lower center", ncol=4, fontsize=6.2, bbox_to_anchor=(0.5, 0.0),
               columnspacing=1.2, handlelength=2.2)
    fig.savefig(HERE / "figure_v2.png", dpi=340)
    return ring, disc, crawl


if __name__ == "__main__":
    ring, disc, crawl = main()
    for key, rows in sorted(disc.items()):
        print("disc", key, [(r[0], r[2]) for r in rows])
    for key, rows in sorted(crawl.items()):
        print("crawler", key, [(round(r[0], 2), r[2]) for r in rows])
    print("crawler weak", [(r["C"], round(r["area"], 3), {t: round(r[t][0], 3) for t in (1, 3, 6) if t in r})
                           for r in crawler_weak()])
