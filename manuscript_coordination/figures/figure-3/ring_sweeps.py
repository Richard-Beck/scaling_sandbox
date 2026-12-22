"""Generate matched ring cue experiments from the Figure 2 settled states."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
BASELINES = HERE.parent / "figure-2" / "render.py"
DT = 0.05
WEAK_WIDTH = 0.38
WEAK_DURATION = 50.0
WEAK_RECOVERY = 40.0
WEAK_PEAKS = (0.000125, 0.00025, 0.0005, 0.001, 0.002, 0.004)
SENSITIVITY_PEAK = 0.002
STRONG_WIDTH = 0.8
STRONG_PEAK = 1.25
STRONG_RECOVERY = 55.0
STRONG_STEP = 0.25
STRONG_MAX = 24.0
TAU = 2 * np.pi


def baseline_profiles():
    spec = spec_from_file_location("figure2_renderer", BASELINES)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.ring_baselines()


def wrap(angle):
    return (angle + np.pi) % TAU - np.pi


def state(active, complex_phase):
    cutoff = (active.max() + active.min()) / 2
    weight = np.maximum(active - cutoff, 0)
    first_moment = weight @ complex_phase
    above = active >= cutoff
    patches = np.count_nonzero(above & ~np.roll(above, 1))
    coherent = abs(first_moment) / weight.sum() if weight.sum() > 0 else 0
    return np.angle(first_moment), bool(np.ptp(active) >= .35 and coherent >= .30 and patches == 1)


class Ring:
    def __init__(self, length, profile):
        self.length = length
        self.x = profile[0]
        self.initial = profile[1:]
        self.n = len(self.x)
        self.dx = length / self.n
        self.a = self.x * TAU / length
        self.phase = np.exp(1j * self.a)
        laplacian = -4 * np.sin(np.pi * np.arange(self.n // 2 + 1) / self.n)**2 / self.dx**2
        self.diffusion = 1 / (1 - DT * np.array([0.1, 10])[:, None] * laplacian)
        self.heading, self.polarized = state(self.initial[0], self.phase)
        self.origin = self.heading % TAU
        self.phases = wrap(self.a - self.origin)
        self.order = np.argsort(self.phases)

    def edge(self):
        active = self.initial[0]
        cut = (active.max() + active.min()) / 2
        order = self.order
        x, u = self.phases[order], active[order]
        idx, = np.flatnonzero((x[:-1] > 0) & (u[:-1] >= cut) & (u[1:] < cut))
        return self.origin + np.interp(cut, u[idx:idx + 2][::-1], x[idx:idx + 2][::-1])

    def cue(self, location, width, peak):
        distance = self.length / TAU * wrap(self.a - location)
        return peak * np.exp(-0.5 * (distance / width)**2)

    def advance(self, value, cue, duration, save_interval=None):
        u, v = value
        frames = []
        self.delivered = 0.0
        stride = round(save_interval / DT) if save_interval else 0
        for i in range(round(duration / DT)):
            gain = DT * ((0.067 + u**2 / (1 + u**2) + cue) * v - u)
            self.delivered += DT * float(np.sum(cue * v)) * self.dx
            value = np.stack([u + gain, v - gain])
            u, v = np.fft.irfft(np.fft.rfft(value, axis=1) * self.diffusion, n=self.n, axis=1)
            if stride and ((i + 1) % stride == 0 or i + 1 == round(duration / DT)):
                frames.append({"t": round((i + 1) * DT, 8), "profile": u[self.order].tolist()})
        return np.stack((u, v)), frames

    def trial(self, location, width, peak, duration, recovery, save_interval=None, primed=None):
        frames = [{"t": 0, "profile": self.initial[0, self.order].tolist()}] if save_interval else []
        delivered = None
        if primed is None:
            primed, stimulation = self.advance(self.initial, self.cue(location, width, peak),
                                                duration, save_interval)
            delivered = self.delivered
            frames.extend(stimulation)
        intermediate, first = self.advance(primed, 0, recovery - 3, save_interval)
        final, second = self.advance(intermediate, 0, 3, save_interval)
        for frame in first:
            frame["t"] += duration
        for frame in second:
            frame["t"] += duration + recovery - 3
        frames.extend(first)
        frames.extend(second)
        final_heading, final_single = state(final[0], self.phase)
        intermediate_heading, intermediate_single = state(intermediate[0], self.phase)
        angle = float(wrap(final_heading - self.heading))
        stable = intermediate_single and final_single and abs(wrap(intermediate_heading - final_heading)) < np.pi / 12
        reversal = stable and abs(angle) >= 2 * np.pi / 3 and abs(wrap(final_heading - location)) <= np.pi / 3
        if not np.isclose(final.sum(axis=0).mean(), self.initial.sum(axis=0).mean(), atol=1e-8):
            raise RuntimeError("Ring cue did not conserve total protein")
        return {"arc": self.length / TAU * angle, "delivered": delivered, "angle_deg": float(np.rad2deg(angle)),
                "reversal": bool(reversal), "frames": frames}

    def example(self, location, width, peak, duration, recovery, save_interval):
        result = self.trial(location, width, peak, duration, recovery, save_interval)
        result.update(cue_angle=float(np.rad2deg(wrap(location - self.origin))),
                      position_deg=np.rad2deg(self.phases[self.order]).tolist())
        return result


def condition(args):
    rule, length, profile, pilot = args
    ring = Ring(length, profile)
    metadata = {"circumference": length, "scaling": rule, "baseline_polarized": ring.polarized}
    results = {"baseline": metadata, "weak": [], "strong": []}
    if not ring.polarized:
        return results

    if not pilot:
        edge = ring.edge()
        sham = ring.trial(edge, WEAK_WIDTH, 0, WEAK_DURATION, WEAK_RECOVERY)
        for peak in WEAK_PEAKS:
            response = ring.trial(edge, WEAK_WIDTH, peak, WEAK_DURATION, WEAK_RECOVERY)
            results["weak"].append({**metadata, "peak": peak, "duration": WEAK_DURATION,
                                    "delivered": response["delivered"],
                                    "arc": response["arc"] - sham["arc"],
                                    "angle_deg": response["angle_deg"] - sham["angle_deg"]})
        if rule == "concentration" and length == 24:
            example = ring.example(edge, WEAK_WIDTH, WEAK_PEAKS[-1], WEAK_DURATION, WEAK_RECOVERY,
                                   save_interval=1)
            results["weak_example"] = {**metadata, "peak": WEAK_PEAKS[-1],
                                       "duration": WEAK_DURATION, **example}
            sensitivity = []
            for position_deg in np.arange(-180, 180, 5):
                location = ring.origin + np.deg2rad(position_deg)
                response = ring.trial(location, WEAK_WIDTH, SENSITIVITY_PEAK,
                                      WEAK_DURATION, WEAK_RECOVERY)
                sensitivity.append({"position_deg": int(position_deg),
                                    "delivered": response["delivered"],
                                    "arc_per_dose": (response["arc"] - sham["arc"]) / SENSITIVITY_PEAK,
                                    "angle_per_dose": (response["angle_deg"] - sham["angle_deg"]) / SENSITIVITY_PEAK})
            ordered = ring.initial[0, ring.order]
            results["sensitivity"] = {**metadata, "peak": SENSITIVITY_PEAK,
                                      "duration": WEAK_DURATION, "half_height_flank_deg": float(np.rad2deg(wrap(edge - ring.origin))),
                                      "position_deg": np.rad2deg(ring.phases[ring.order]).tolist(),
                                      "baseline_profile": ordered.tolist(), "samples": sensitivity}

    location = ring.origin + np.pi
    strong_cue = ring.cue(location, STRONG_WIDTH, STRONG_PEAK)
    primed = ring.initial
    durations = np.arange(0, STRONG_MAX + STRONG_STEP / 2, STRONG_STEP) if not pilot else np.array([0, .25, .5, 1, 2, 4, 8, 16, STRONG_MAX])
    previous = 0
    for duration in durations:
        primed, _ = ring.advance(primed, strong_cue, duration - previous)
        response = ring.trial(location, STRONG_WIDTH, STRONG_PEAK, duration,
                              STRONG_RECOVERY, primed=primed)
        results["strong"].append({**metadata, "duration": float(duration), "peak": STRONG_PEAK,
                                  "reversal": response["reversal"]})
        previous = duration
    if not pilot and rule == "concentration":
        results["strong_example_candidates"] = True
    return results


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--pilot", action="store_true")
    options = parser.parse_args()
    baselines = baseline_profiles()
    jobs = [(r, n, p, options.pilot) for (r, n), p in baselines.items()]
    with ProcessPoolExecutor(max_workers=5) as pool:
        computed = list(pool.map(condition, jobs))
    for obj in computed:
        successes = [r["duration"] for r in obj["strong"] if r["reversal"]]
        print(obj["baseline"], "first", min(successes, default=None), "successful", len(successes))
    if options.pilot:
        return

    candidates = [obj for obj in computed if obj.get("strong_example_candidates")]
    strong_examples = []
    matched_duration = None
    candidate_low = min(candidates, key=lambda obj: obj["baseline"]["circumference"])
    candidate_high = max(candidates, key=lambda obj: obj["baseline"]["circumference"])
    for small, large in zip(candidate_low["strong"], candidate_high["strong"]):
        if small["reversal"] and not large["reversal"]:
            matched_duration = small["duration"]
            break
    if matched_duration is None:
        qualified = [row["duration"] for row in candidate_low["strong"] if row["reversal"]]
        matched_duration = min(qualified, default=STRONG_MAX)
    for obj in (candidate_low, candidate_high):
        meta = obj["baseline"]
        length = meta["circumference"]
        model = Ring(length, baselines["concentration", length])
        example = model.example(model.origin + np.pi, STRONG_WIDTH, STRONG_PEAK,
                                matched_duration, STRONG_RECOVERY, save_interval=.25)
        strong_examples.append({**meta, "peak": STRONG_PEAK, "duration": matched_duration,
                                "recovery": STRONG_RECOVERY, **example})
    payload = {
        "baselines": [obj["baseline"] for obj in computed],
        "weak": {
            "width": WEAK_WIDTH, "duration": WEAK_DURATION, "recovery": WEAK_RECOVERY,
            "examples": [obj["weak_example"] for obj in computed if "weak_example" in obj],
            "sensitivity": next(obj["sensitivity"] for obj in computed if "sensitivity" in obj),
            "sweep": [row for obj in computed for row in obj["weak"]],
        },
        "strong": {
            "width": STRONG_WIDTH, "peak": STRONG_PEAK, "recovery": STRONG_RECOVERY,
            "duration_step": STRONG_STEP, "largest_duration": STRONG_MAX, "examples": strong_examples,
            "sweep": [row for obj in computed for row in obj["strong"]],
        },
    }
    (HERE / "ring_sweeps.json").write_text(json.dumps(payload, separators=(",", ":")))


if __name__ == "__main__":
    main()
