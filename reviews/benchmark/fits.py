"""Read frozen SUM-159 fits on the zero-based camera grid. Group queries by field and fit."""
from collections import defaultdict
from functools import lru_cache
import gzip
import json

import h5py
import numpy as np
import pandas as pd
from scipy import ndimage as ndi


# Keep the checkpoint names, including tree_ for the no-merger fits.
GRAPH = {}
for method in ("lns", "kl", "residual"):
    for tree in ("", "tree_"):
        for objective in ("", "clock_", "segment_", "mass_"):
            stage = (tree + objective).rstrip("_")
            prefix = "cycle/" if tree or stage == "clock" else ""
            GRAPH[tree + objective + method] = "graph/" + prefix + (stage + "/" if stage else "") + method
GRAPH.update(merge10_clock_lns="graph/merge/clock/lns", merge10_lns="graph/merge/seed/lns")

LINEAGE = {"r4": "continuity/dense/r4", "seeded": "seeded_full/result"}
for n in range(5):
    LINEAGE[f"r{n}"] = f"continuity/dense/r{n}"
    LINEAGE[f"mixed_r{n}"] = f"continuity/r{n}"

JOINT = ("joint", "permissive", "conservative", "fixed_masks", "without_flow",
         "p85", "p70", "p55", "p40")
HISTORY = {"latent": "latent/result"}
for stage in ("refinement", "conservation"):
    HISTORY[stage] = stage + "/result"
    HISTORY[stage + "_1703"] = stage + "/seed1703"


def variants(data):
    """Fixed panel. Fail on any missing inputs when loading, without reducing the panel."""
    return (*GRAPH, *LINEAGE, "preliminary", *JOINT, *HISTORY)


@lru_cache(2)
def _links(folder, field, graph):
    if graph:
        cols = ["source_frame", "source_id", "target_frame", "target_id"]
        df = pd.read_csv(folder / f"{field}.edges.csv.gz", usecols=cols)
        df = df[(df.source_id > 0) & (df.target_id > 0)]
        assert (df.target_frame == df.source_frame + 1).all()
        return df[cols].to_numpy()
    cols = ["frame", "track_id", "parent_id", "incoming"]
    df = pd.read_csv(folder / f"{field}.tracks.csv.gz", usecols=cols)
    df = df[df.incoming.isin(["step", "divide"])]
    src = np.where(df.incoming == "divide", df.parent_id, df.track_id)
    return np.column_stack((df.frame - 1, src, df.frame, df.track_id))


@lru_cache(1)
def _preliminary(data, field):
    cols = ["frame", "label", "track_id", "link_lag"]
    df = pd.read_csv(data / "tracks" / f"{field}.csv.gz", usecols=cols)
    return {t: d.set_index("label").sort_index() for t, d in df.groupby("frame")}


def load(data, variant, field, t):
    """Return full source and target labels plus all direct edges, excluding gap hypotheses.

    Labels are local to the frame. Compare identities only via the returned edge set.
    """
    if variant in GRAPH or variant in LINEAGE:
        graph = variant in GRAPH
        folder = data / (GRAPH if graph else LINEAGE)[variant]
        with h5py.File(folder / f"{field}.h5") as h:
            src, dst = h["labels"][t:t + 2]
        table = _links(folder, field, graph)
        rows = table[table[:, 0] == t]
        return src, dst, set(zip(rows[:, 1].tolist(), rows[:, 3].tolist()))
    if variant == "preliminary":
        df = _preliminary(data, field)
        labels = []
        for f in (t, t + 1):
            assert np.array_equal(df[f].index, np.arange(1, len(df[f]) + 1))
            labels.append(np.r_[0, df[f].track_id.to_numpy(dtype=np.int32)][_raw(data, field, f)])
        ids = df[t + 1].loc[df[t + 1].link_lag == 1, "track_id"]
        return *labels, {(k, k) for k in ids.tolist()}
    return _history(data, variant, field, t)


@lru_cache(64)
def _raw(data, field, t):
    with h5py.File(data / "masks" / f"{field}.h5") as h:
        return h["labels"][t]


# Older fits store event ledgers indexed by the original detections, sorted by
# (frame, label). The 9 joint fits share a candidate list. Decode their saved
# selection flags together, including the four endpoint-price sensitivity runs.
def _events(data, field, family):
    if family == "joint":
        with np.load(data / "joint/sensitivity" / f"{field}.npz") as h:
            prices = np.stack([h[v] for v in JOINT[5:]], axis=1)
        with gzip.open(data / "joint/result" / f"{field}.candidates.jsonl.gz", "rt") as f:
            assert tuple(json.loads(next(f))["variants"]) == JOINT[:5]
            for i, line in enumerate(f):
                n, kind, src, mid, dst, _, _, flags, info = json.loads(line)
                assert n == i + 1
                flags.extend(prices[i].tolist())
                if any(flags):
                    yield flags, kind, src, mid, dst, info
            assert i + 1 == len(prices)
    else:
        with gzip.open(data / HISTORY[family] / f"{field}.events.jsonl.gz", "rt") as f:
            for line in f:
                event = json.loads(line)
                if family == "latent":
                    event = event[1:-1]  # drop event ID and stability flag
                kind, src, mid, dst, _, info = event
                yield (True,), kind, src, mid, dst, info


@lru_cache(1)
def _ledger(data, field, family):
    with h5py.File(data / "masks" / f"{field}.h5") as h:
        counts = h["counts"][:]
    times = np.repeat(np.arange(len(counts)), counts).tolist()
    labels = [k for n in counts for k in range(1, n + 1)]
    edges, edits = defaultdict(list), defaultdict(list)

    def group(rows):
        return times[rows[0]], tuple(labels[i] for i in rows)

    for flags, kind, src, mid, dst, info in _events(data, field, family):
        f, left = start = group(src)
        end = group(dst)
        for i, rows in enumerate(mid):
            g, cells = group(rows)
            assert g == f + 1
            if kind == "partition":
                # Two cells in one detection retain separate identities in order.
                right = (cells[0], cells[0] + int(counts[g]))
                seam = (start, end, (i + 1) / (len(mid) + 1), info["support"][i])
            else:
                # One cell spread over multiple fragments.
                right, seam = cells[:1], None
            edits[g].append((flags, cells, right, seam))
            for a, b in zip(left, right, strict=True):
                edges[f].append((flags, a, b))
            f, left = g, right
        if end[0] != f + 1:
            assert end[0] > f + 1
            continue  # no direct edge across a missing observation
        if kind == "divide":
            left = left * len(dst)
        for a, b in zip(left, end[1], strict=True):
            edges[f].append((flags, a, b))
    return edges, edits


@lru_cache(64)
def _boxes(data, field, t):
    return ndi.find_objects(_raw(data, field, t))


def _cutout(data, field, group, pad):
    t, ids = group
    image = _raw(data, field, t)
    boxes = [_boxes(data, field, t)[k - 1] for k in ids]
    roi = tuple(slice(max(0, min(x.start for x in dim) - pad),
                      max(x.stop for x in dim) + pad) for dim in zip(*boxes))
    return roi, [image[roi] == k for k in ids]


def _second(data, field, t, label, seam):
    """Replay a stored seam using the original signed-distance interpolation."""
    start, end, w, detail = seam
    roi, (fg,) = _cutout(data, field, (t, (label,)), 2)
    center = np.array(ndi.center_of_mass(fg))
    grid = np.indices(fg.shape) - center[:, None, None]

    def transport(source):
        _, (a, b) = _cutout(data, field, source, 8)
        d = ndi.distance_transform_edt(~a) - ndi.distance_transform_edt(~b)
        ratio = np.sqrt((a | b).sum() / fg.sum())
        origin = np.array(ndi.center_of_mass(a | b))
        coords = grid * ratio + origin[:, None, None]
        return ndi.map_coordinates(d, coords, order=1, mode="nearest") / ratio

    dist = (1 - w) * transport(start) + w * transport(end)
    second = (dist + detail["offset"] > 0) & fg
    if "fallback" not in detail:  # Joint tracker reassigns disconnected islands.
        part = fg.astype("u1") + second
        for k in (1, 2):
            islands, n = ndi.label(part == k, np.ones((3, 3)))
            if n > 1:
                keep = 1 + np.argmax(np.bincount(islands.ravel())[1:])
                part[(islands > 0) & (islands != keep)] = 3 - k
        second = part == 2
    elif detail["fallback"]:  # Later trackers use a deterministic tie break.
        order = np.argsort(dist[fg], kind="stable")
        second[fg] = False
        second.flat[np.flatnonzero(fg)[order[len(order) // 2:]]] = True
    assert 0 < second.sum() < fg.sum()
    return roi, second


def _history(data, variant, field, t):
    family, slot = ("joint", JOINT.index(variant)) if variant in JOINT else (variant, 0)
    edges, edits = _ledger(data, field, family)

    def render(f):
        raw = _raw(data, field, f)
        lut = np.arange(int(raw.max()) + 1, dtype=np.int32)
        cuts = []
        for flags, cells, right, seam in edits[f]:
            if flags[slot]:
                lut[list(cells)] = right[0]
                if seam:
                    cuts.append((right, seam))
        out = lut[raw]
        for (a, b), seam in cuts:
            roi, second = _second(data, field, f, a, seam)
            out[roi][second] = b
        return out

    return render(t), render(t + 1), {(a, b) for flags, a, b in edges[t] if flags[slot]}
