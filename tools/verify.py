"""Run offline checks. Pass --figures for the complete rendering check."""
import argparse
import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "manuscript_coordination/figures"
RENDER = ("render.py", "render_v3.py", "render_v2.py", "render_v3.py")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figures", action="store_true")
    args = parser.parse_args()
    with (ROOT / "data/manifest.tsv").open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            path = ROOT / row["path"]
            if hashlib.sha256(path.read_bytes()).hexdigest() != row["sha256"]:
                raise ValueError(f"Input checksum mismatch for {path}")
    weak = [json.loads(line) for line in (FIG / "fixed-disc-shared/data/weak-256.jsonl").read_text().splitlines()]
    keys = {(r["rule"], r["area"], r["rotation"], r["t"]) for r in weak}
    assert len(keys) == len(weak) == 450
    assert len((FIG / "figure-5/results.csv").read_text().splitlines()) == 1
    for script in (FIG / "figure-1/scripts/test_model.py", ROOT / "examples/ring.py", ROOT / "examples/synthetic_track.py"):
        subprocess.run([sys.executable, script], cwd=ROOT, check=True)
    subprocess.run(["node", "examples/cells.mjs"], cwd=ROOT, check=True)
    if args.figures:
        for num, entry in enumerate(RENDER, 1):
            folder = FIG / f"figure-{num}"
            subprocess.run([sys.executable, entry], cwd=folder, check=True, stdout=subprocess.DEVNULL)
            image = folder / entry.replace("render", "figure").replace(".py", ".png")
            print(image.relative_to(ROOT), image.stat().st_size, "bytes")
        rebuilt = json.loads((folder / "rebuilt.json").read_text())
        expected = json.loads((folder / "summary_v3.json").read_text())
        if rebuilt != expected:
            raise ValueError("Compare figure-4/rebuilt.json against summary_v3.json before interpreting results")
    print("Offline checks passed")


if __name__ == "__main__":
    main()
