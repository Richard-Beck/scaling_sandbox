"""Inventory tracked numerical inputs after reviewing and staging an intentional update."""
import hashlib
import subprocess
from pathlib import Path

root = Path(__file__).resolve().parents[1]
names = subprocess.check_output(["git", "ls-files", "-z"], cwd=root).decode().split("\0")
with (root / "data/manifest.tsv").open("w") as out:
    print("path", "bytes", "sha256", sep="\t", file=out)
    for name in names:
        if name.endswith((".csv", ".npz", ".json", ".jsonl", ".gz")):
            payload = (root / name).read_bytes()
            print(name, len(payload), hashlib.sha256(payload).hexdigest(), sep="\t", file=out)
