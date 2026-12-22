"""Build small plot inputs from a full figures directory. No cluster access needed to read them."""
import gzip
import json
import sys
from pathlib import Path

target = Path(__file__).resolve().parents[1] / "data"


def keep(record, fields):
    return {key: record[key] for key in fields.split()}


def project(name, d):
    if name == "disk-cues":
        if not d["eligible"]:
            return keep(d, "job eligible")
        for sweep in d["sweeps"]:
            sweep.pop("frames", None)
        return keep(d, "job eligible sweeps")
    if name == "crawler-cues":
        if "weak-" in d["_file"]:
            return keep(d, "job area trials")
        result = keep(d, "job area trials threshold")
        if d["_file"].startswith("strong-relative-") and d["_file"].endswith("-th22.5.json.gz"):
            duration = d["followed"]
            times = [0, duration] + [duration + t for t in (2, 4, 6, 12, 24)]
            result.update(before=keep(d["before"], "heading"), followed=duration,
                          frames=[min(d["frames"], key=lambda f: abs(f["t"] - t)) for t in times])
        return result
    fields = "t heading contrast"
    if name == "crawler":
        fields += " x y area components majorPatches"
    samples = [keep(s, fields) for s in d["samples"]]
    if d["replicate"] == 0 and name != "disk":
        for s, raw in zip(samples, d["samples"]):
            if "profile" in raw:
                s["profile"] = raw["profile"]
    if name == "disk":
        d["frames"] = [keep(f, "t profile") for f in d["frames"]] if d["replicate"] == 0 else []
    d["samples"] = samples
    d.pop("_file")
    return d


groups = {
    "disk-cues": ["fixed-disc-shared/data/strong-interior-*-128.json.gz"],
    "crawler-cues": ["deformable-baseline/data/" + p + ".json.gz" for p in
                     ("weak-C*-th22.5-lat*", "strong-physical-C*", "strong-relative-C*", "strong-push-pull-*-th22.5")],
    "ring": ["figure-4/sims/ring-*.json"],
    "disk": ["fixed-disc-shared/noise/noise-concentration-*.json.gz"],
    "crawler": ["figure-4/sims_v3/crawler-v3-*-th22.5-*.json.gz"],
}


def build(root):
    target.mkdir(exist_ok=True)
    for name, patterns in groups.items():
        records = {}
        for pattern in patterns:
            for path in sorted(root.glob(pattern)):
                with (gzip.open if path.suffix == ".gz" else open)(path, "rt") as stream:
                    d = json.load(stream)
                if name == "ring" and d["area"] not in (2, 4):
                    continue
                d["_file"] = path.name
                records[path.name] = project(name, d)
        print(name, len(records))
        if not records:
            raise ValueError(patterns)
        payload = json.dumps(records, separators=(",", ":"), allow_nan=False).encode()
        (target / (name + ".json.gz")).write_bytes(gzip.compress(payload, compresslevel=6, mtime=0))


if __name__ == "__main__":
    build(Path(sys.argv[1]))
