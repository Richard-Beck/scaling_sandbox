"""Periodic field interpolation for the crawler."""
import numpy as np

SIDE = 5.0


def interpolator(field, n):
    dx = SIDE / n
    field = np.asarray(field, dtype=float).reshape(n, n)

    def sample(x, y):
        gx, gy = np.mod(x, SIDE) / dx, np.mod(y, SIDE) / dx
        ix, iy = np.floor(gx).astype(int) % n, np.floor(gy).astype(int) % n
        fx, fy = gx % 1, gy % 1
        jx, jy = (ix + 1) % n, (iy + 1) % n
        upper = field[iy, ix] * (1 - fx) + field[iy, jx] * fx
        lower = field[jy, ix] * (1 - fx) + field[jy, jx] * fx
        return (1 - fy) * upper + fy * lower

    return sample
