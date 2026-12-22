"""Short seeded ring experiment. The solver checks mass conservation."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "manuscript_coordination/figures/figure-4"))
from ring_noise import run

for amplitude in (0, 0.057):
    trial = run((24, amplitude, 1, 1001, 2))
    angles = np.unwrap([s["heading"] for s in trial["samples"]])
    assert len(angles) == 20 and np.isfinite(angles).all()
    print(f"noise {amplitude:g}, net turn {np.degrees(angles[-1] - angles[0]):.3f} degrees")
