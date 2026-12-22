"""Noisy wave-pinning ring at circumferences matched to the deformable cell (fixed concentration).

Noise mirrors the 2D viewer: every 0.1 time units, a periodic lattice of Gaussian ordinates with a
random offset is linearly interpolated, scaled by the strength and added to active protein. The
change is drawn from or returned to the inactive pool locally, so total protein is conserved.
The lattice spacing is a fixed length, scaled so that circumference 24 matches the area-2 disk.
"""

import json
import sys
from concurrent.futures import ProcessPoolExecutor
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
spec = spec_from_file_location("figure2", HERE.parent / "figure-2" / "render.py")
figure2 = module_from_spec(spec)
spec.loader.exec_module(figure2)

DT = 0.05
KICK = 0.1
SAMPLE = 0.1
DISK_CELL = 5 / 12                       # 2D noise lattice spacing
DISK_CIRCUMFERENCE = 2 * np.pi * 0.7964  # area-2 disk
SPACING_FRACTION = DISK_CELL / DISK_CIRCUMFERENCE
TAU = 2 * np.pi


def readout(u, phase, length):
    cut = (u.max() + u.min()) / 2
    w = np.maximum(u - cut, 0)
    moment = w @ phase
    above = u >= cut
    starts = np.flatnonzero(above & ~np.roll(above, 1))
    # Major patches: at least 0.12 * (length / disk circumference) long and 8% of mass.
    major = 0
    if len(starts):
        rolled = np.roll(above, -starts[0])
        wr = np.roll(w, -starts[0])
        edges = np.flatnonzero(np.diff(np.r_[0, rolled.astype(int), 0]))
        for a, b in zip(edges[::2], edges[1::2]):
            if (b - a) * length / len(u) >= 0.12 * length / DISK_CIRCUMFERENCE and wr[a:b].sum() >= .08 * w.sum():
                major += 1
    return dict(heading=float(np.angle(moment)), contrast=float(np.ptp(u)),
                coherence=float(abs(moment) / w.sum()) if w.sum() else 0.0, majorPatches=major)


def run(job):
    length, strength, replicate, seed, horizon = job
    profile = figure2.ring_profile(length, figure2.MEAN_PROTEIN, np.clip((figure2.MEAN_PROTEIN - 1.98) * length / .94, 1, length - 1))
    x, value = profile[0], profile[1:].copy()
    n = len(x)
    dx = length / n
    phase = np.exp(1j * x * TAU / length)
    laplacian = -4 * np.sin(np.pi * np.arange(n // 2 + 1) / n) ** 2 / dx ** 2
    diffusion = 1 / (1 - DT * np.array([0.1, 10])[:, None] * laplacian)
    rng = np.random.default_rng(seed)
    # Fixed physical patch size: ring length 24 corresponds to the area-2 disk circumference.
    cells = max(3, round(length / (SPACING_FRACTION * 24)))
    spacing = length / cells
    samples = []
    steps_per_kick = round(KICK / DT)
    total = value.sum()
    t = 0.0
    for step in range(1, round(horizon / DT) + 1):
        u, v = value
        gain = DT * ((0.067 + u ** 2 / (1 + u ** 2)) * v - u)
        value = np.stack([u + gain, v - gain])
        value = np.fft.irfft(np.fft.rfft(value, axis=1) * diffusion, n=n, axis=1)
        t = step * DT
        if step % steps_per_kick == 0:
            ordinates = rng.standard_normal(cells)
            g = (x / spacing + rng.uniform(0, cells)) % cells
            i = np.floor(g).astype(int)
            f = g - i
            delta = strength * ((1 - f) * ordinates[i % cells] + f * ordinates[(i + 1) % cells])
            u, v = value
            delta = np.clip(delta, -u, v)
            value = np.stack([u + delta, v - delta])
        # Sample halfway between kicks.
        if abs((t / SAMPLE) % 1 - 0.5) < 1e-6:
            r = readout(value[0], phase, length)
            r["t"] = round(t, 6)
            if replicate == 0:
                r["profile"] = np.round(value[0][np.linspace(0, n - 1, 180).astype(int)], 3).tolist()
            samples.append(r)
    assert abs(value.sum() - total) < 1e-6 * total
    return dict(geometry="ring", length=length, strength=strength, replicate=replicate,
                lattice_cells=cells, samples=samples)


def main():
    areas = [float(a) for a in sys.argv[1].split(",")]
    strengths = [float(s) for s in sys.argv[2].split(",")]
    seeds, horizon = int(sys.argv[3]), float(sys.argv[4])
    out = HERE / "sims"
    out.mkdir(exist_ok=True)
    jobs = []
    for area in areas:
        length = round(24 * np.sqrt(area / 2), 3)
        for strength in strengths:
            for r in range(seeds):
                if not (out / f"ring-{area}-{strength}-{r}.json").exists():
                    jobs.append((length, strength, r, 1000 + r, horizon, area))
    with ProcessPoolExecutor(max_workers=int(sys.argv[5]) if len(sys.argv) > 5 else 3) as pool:
        for job, result in zip(jobs, pool.map(run, [j[:5] for j in jobs])):
            result["area"] = job[5]
            (out / f"ring-{job[5]}-{job[1]}-{job[2]}.json").write_text(json.dumps(result))
            print("ring", job[5], job[1], job[2], flush=True)


if __name__ == "__main__":
    main()
