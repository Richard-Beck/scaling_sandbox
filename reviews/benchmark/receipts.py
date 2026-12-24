"""Audit the managed input manifests. Optionally rehash each full binary and edge table."""
import hashlib
import json
from pathlib import Path
import sys

import fits


def receipts(data, rehash=False):
    snapshot = json.loads((data / "graph/checkpoint/snapshot.json").read_text())
    frozen = {k.split("/", 4)[-1]: v["sha256"] for k, v in snapshot["files"].items()}
    result = {}

    def read(folder):
        return json.loads((data / folder / f"{field}.json").read_text())

    def record(name, digest, checkpoint=False):
        path = data / name
        assert path.is_file(), name
        if checkpoint:
            assert frozen[name] == digest, name
        if rehash:
            with path.open("rb") as f:
                assert hashlib.file_digest(f, "sha256").hexdigest() == digest, name
        result[name] = digest

    assert len(snapshot["fields"]) == 18
    for field in snapshot["fields"]:
        for variant, folder in fits.GRAPH.items():
            meta = read(folder)
            if variant.startswith("merge10"):
                assert meta["merge_rate"] == 10
            for suffix in ("h5", "edges.csv.gz"):
                record(f"{folder}/{field}.{suffix}", meta["sha256"][suffix],
                       not variant.startswith("merge10"))
        for variant, folder in fits.LINEAGE.items():
            meta = read(folder)
            record(f"{folder}/{field}.h5", meta["labels_sha256"], variant == "r4")
            record(f"{folder}/{field}.tracks.csv.gz", meta["tracks_sha256"], variant == "r4")
        meta = read("verified")
        record(f"masks/{field}.h5", meta["masks_sha256"])
        record(f"tracks/{field}.csv.gz", meta["tracks_sha256"])
        for folder, suffix in [("joint/result", "candidates.jsonl.gz"),
                               ("joint/sensitivity", "npz"),
                               *((v, "events.jsonl.gz") for v in fits.HISTORY.values())]:
            meta = read(folder)
            key = f"{field}.{suffix}"
            record(f"{folder}/{key}", (meta.get("output") or meta["outputs"])[key])
    digest = hashlib.sha256("".join(f"{result[p]}  {p}\n" for p in sorted(result)).encode())
    return len(result), digest.hexdigest()


if __name__ == "__main__":
    print(*receipts(Path(sys.argv[1]), "--rehash" in sys.argv))
