"""Repeat the ring arm of Figure 3F from the model's existing baselines."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("figure3_ring", HERE.parent / "figure-3" / "ring_sweeps.py")
original = importlib.util.module_from_spec(spec)
spec.loader.exec_module(original)

PROTOCOLS = [
    ("original", 0.8, 1.25),
    ("broader", 1.6, 1.25),
    ("strong", 1.6, 3.0),
    ("strong-relative", 1.6, 3.0),
    ("broad-strong", 2.4, 3.0),
    ("wide", 3.2, 2.5),
    ("very-wide", 4.25, 3.0),
    ("wide-low", 3.2, 0.75),
    ("very-wide-low", 4.25, 0.75),
]
PILOT_DURATIONS = (.25, .5, 1, 2, 3, 4, 6, 8, 12, 18, 24, 36, 48, 72, 96, 120)


def sweep(model, protocol, durations):
    name, width, peak = protocol
    if name == "strong-relative":
        width *= model.length / 24
    location = model.heading + np.pi
    cue = model.cue(location, width, peak)
    primed = model.initial
    previous = dose = 0
    rows = []
    for duration in durations:
        primed, _ = model.advance(primed, cue, duration - previous)
        dose += model.delivered
        previous = duration
        response = model.trial(location, width, peak, duration, original.STRONG_RECOVERY, primed=primed)
        rows.append({"duration": duration, "dose": dose, "reversed": response["reversal"],
                     "turn": response["angle_deg"]})
        if response["reversal"]:
            break
    return {"protocol": name, "width": width, "peak": peak, "trials": rows}


def one_case(task):
    (scaling, length), profile, chosen, limit = task
    model = original.Ring(length, profile)
    sweeps = []
    if model.polarized:
        protocols = [p for p in PROTOCOLS if chosen is None or p[0] == chosen]
        durations = PILOT_DURATIONS if chosen is None else [i / 4 for i in range(1, int(limit * 4) + 1)]
        sweeps = [sweep(model, protocol, durations) for protocol in protocols]
    return {"rule": scaling, "circumference": length, "eligible": model.polarized, "sweeps": sweeps}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--protocol", choices=[p[0] for p in PROTOCOLS])
    parser.add_argument("--limit", type=float, default=36)
    args = parser.parse_args()
    baselines = original.baseline_profiles()
    tasks = [(key, profile, args.protocol, args.limit) for key, profile in baselines.items()]
    with ProcessPoolExecutor(max_workers=4) as pool:
        output = list(pool.map(one_case, tasks))
    for row in output:
        print(row["rule"], row["circumference"], row["eligible"],
              [(s["protocol"], next((r["duration"] for r in s["trials"] if r["reversed"]), None))
               for s in row["sweeps"]], flush=True)
    target = HERE / "data" / ("rings-" + (args.protocol or "pilot") + ".json")
    target.write_text(json.dumps(output, separators=(",", ":")))


if __name__ == "__main__":
    main()
