"""Independent readback checks for the SUM-159 saved-fit loader."""
import base64
import csv
import json
from pathlib import Path
import sys
import zlib

import h5py
import numpy as np
import pandas as pd

import fits


def checkpoint(data):
    """Compare real successors and co-parents with the pre-review case records."""
    selection = data / "graph/checkpoint/selection"
    cases = {r["case_id"]: r for r in json.loads((selection / "cases.json").read_text())}
    votes = json.loads((selection / "votes.json").read_text())
    with (data / "graph/merge/review_cases.csv").open() as f:
        for r in csv.DictReader(f):
            if r["penalized"] != "unmatched":
                votes[r["case_id"]].append(dict(
                    stage="merge10_clock_lns", source={"track_id": int(r["penalized_source"])},
                    targets=[{"track_id": int(v)} for v in r["penalized_targets"].split("|") if v]))
    n = 0
    for field in sorted({x["field"] for x in cases.values()}):
        keys = [k for k, v in cases.items() if v["field"] == field]
        for fit, folder in {**fits.GRAPH, "r4": fits.LINEAGE["r4"]}.items():
            if fit == "merge10_lns":
                continue
            rows = fits._links(data / folder, field, fit in fits.GRAPH)
            for k in keys:
                for v in votes[k]:
                    if v["stage"] != fit or not v["source"]:
                        continue
                    t, a = cases[k]["frame"], v["source"]["track_id"]
                    pair = rows[rows[:, 0] == t]
                    targets = set(pair[pair[:, 1] == a, 3])
                    assert targets == {x["track_id"] for x in v["targets"]}, (k, fit)
                    if "co_parents" in v:
                        other = set(pair[np.isin(pair[:, 3], list(targets)), 1]) - {a}
                        assert other == {x["track_id"] for x in v["co_parents"]}, (k, fit)
                    n += 1
    print(n, "checkpoint and merger-penalty source assignments verified")


def exported_ids(data, variant, field):
    if variant == "joint":
        path, col = data / "joint/result" / f"{field}.csv.gz", "joint_id"
        columns = [col, "label"]
    else:
        path = data / fits.HISTORY[variant] / f"{field}.tracks.csv.gz"
        col = "latent_id" if variant == "latent" else "refined_id"
        columns = [col, "label", "original_labels"]
    rows = pd.read_csv(path, dtype={"original_labels": str},
                       usecols=columns + ["frame", "incoming", "parent_id"])
    return rows.rename(columns={col: "id"})


def decode_viewer(data, field, frames):
    """Read independent lossless run lengths and values in each viewer record."""
    with (data / "conservation/frames" / f"{field}.htmlpart").open("rb") as f:
        for t, line in enumerate(f):
            if t in frames:
                buf = zlib.decompress(base64.b64decode(line.split(b",")[1].split(b"<")[0]))
                n = len(buf) // 6
                starts = np.frombuffer(buf, "<u4", n).cumsum().astype(int)
                values = np.frombuffer(buf, "<u2", n, 4 * n)
                yield t, np.repeat(values, np.diff(np.r_[starts, 1040 * 1408])).reshape(1040, 1408)


def track_ids(rows, masks, saved, count):
    """Map local mask IDs to track IDs by pixels where available, else by original labels."""
    assert len(rows) == np.count_nonzero(np.bincount(masks.ravel())[1:])
    if saved is not None:
        lut = np.zeros(int(masks.max()) + 1, int)
        lut[masks] = saved
        assert np.array_equal(lut[masks], saved)
        assert lut[0] == 0 and len(np.unique(lut)) == len(rows) + 1
        tracks = dict(zip(rows.label, rows.id))
        return {i: tracks[k] for i, k in enumerate(lut) if k}
    ids = {}
    for row in rows.itertuples():
        k = int(row.original_labels.split("+")[0])
        ids[k if k not in ids else k + count] = row.id
    return ids


def histories(data):
    """Compare saved lineages and the two independent mask exports in three fields."""
    cases = json.loads((data / "graph/checkpoint/selection/cases.json").read_text())
    n = 0
    for field in ("A1_18", "B3_25", "A2_31"):
        times = {r["frame"] for r in cases if r["field"] == field}
        frames = times | {t + 1 for t in times}
        exports = {"conservation": dict(decode_viewer(data, field, frames))}
        with h5py.File(data / "joint/result" / f"{field}.h5") as h:
            exports["joint"] = {t: h["labels"][t] for t in frames}
        for v in (*fits.JOINT, *fits.HISTORY):
            have_ids = v == "joint" or v in fits.HISTORY
            if have_ids:
                table = exported_ids(data, v, field)
            for t in sorted(times):
                src, dst, edges = fits.load(data, v, field, t)
                for plane, side in ((src, 0), (dst, 1)):
                    labels = set(np.flatnonzero(np.bincount(plane.ravel()))) - {0}
                    assert {e[side] for e in edges} <= labels
                if have_ids:
                    maps = []
                    for f, m in ((t, src), (t + 1, dst)):
                        ref = exports.get(v, {}).get(f)
                        count = int(fits._raw(data, field, f).max())
                        maps.append(track_ids(table[table.frame == f], m, ref, count))
                    live = set(maps[0].values())
                    expected = {(r.parent_id if r.incoming == "divide" else r.id, r.id)
                                for r in table[table.frame == t + 1].itertuples()
                                if r.id in live or r.incoming == "divide"}
                    assert {(maps[0][x], maps[1][y]) for x, y in edges} == expected
                    n += 1
    print(n, "historical lineage edge sets verified")


if __name__ == "__main__":
    checkpoint(Path(sys.argv[1]))
    histories(Path(sys.argv[1]))
