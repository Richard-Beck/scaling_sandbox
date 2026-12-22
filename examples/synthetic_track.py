"""Toy correlated velocities for testing readouts. No experimental observations."""
import numpy as np


def metrics(xy, dt, lag):
    """One equally sampled, gap-free track. Lag counts frames. Uncentered velocity correlation."""
    if dt <= 0 or not 0 < lag < len(xy) - 1 or not np.isfinite(xy).all():
        raise ValueError("Use a finite track, positive frame interval and an interior lag")
    v = np.diff(xy, axis=0) / dt
    norm = np.mean(np.sum(v*v, axis=1))
    delta = xy[lag:] - xy[:-lag]
    return dict(speed=np.linalg.norm(v, axis=1).mean(),
                msd=np.sum(delta**2, axis=1).mean(),
                vacf=np.sum(v[lag:]*v[:-lag], axis=1).mean()/norm if norm else np.nan)


if __name__ == "__main__":
    straight = np.column_stack([np.arange(10), np.zeros(10)])
    assert metrics(straight, 1, 3) == dict(speed=1, msd=9, vacf=1)
    rng = np.random.default_rng(2026)
    velocity = rng.normal(size=(200, 2))
    for k in range(1, len(velocity)):
        velocity[k] = 0.8*velocity[k-1] + 0.6*velocity[k]
    xy = velocity.cumsum(axis=0)
    for lag in (1, 5, 20):
        print("Synthetic only", lag, {k: float(v) for k, v in metrics(xy, 1, lag).items()})
