"""Small exhaustive checks of the independent assignment and mask bounds."""
from itertools import product
import numpy as np
from scipy.spatial.distance import cdist
from diagnose import temporal, exterior, upper


def check():
    rng = np.random.default_rng(1337)
    for n, m in product(range(1, 4), repeat=2):
        x, y = np.arange(n+1), np.arange(m+1)
        for _ in range(8):
            left = rng.random(2)*5, rng.random((n+1, 2))*150
            right = rng.random(2)*5, rng.random((m+1, 2))*150
            a = left[1][1:]
            b = right[1][1:]
            d = cdist(a, b)/8
            exits, entries = exterior(a, right[0]), exterior(b, left[0])
            subsets = np.array(list(product((0, 1), repeat=n*m))).reshape(-1, n, m)
            for extra in (0, 10):
                parents = subsets.sum(1)
                prices = ((subsets*d).sum((1, 2))+(parents == 0)@entries
                          +(subsets.sum(2) == 0)@exits+extra*np.maximum(0, parents-1).sum(1))
                assert abs(prices.min()-temporal(left, right, x, y, extra)) < 1e-8
                for force in ([], [1], [1, 2]):
                    if m <= len(force) or n == 1:
                        continue
                    good = (subsets[:, 0].sum(1) == len(force))
                    good &= (subsets[:, 0, :len(force)].sum(1) == len(force))
                    good &= (parents[:, :len(force)] == 1).all(1)
                    actual = temporal(left, right, x, y, extra, (1, force))
                    assert abs(prices[good].min()-actual) < 1e-8

    for n in range(1, 10):
        subsets = np.array(list(product((0, 1), repeat=n)))
        for _ in range(25):
            size = rng.integers(1, 500, n+1)
            hit = rng.integers(size+1)
            inter = subsets@hit[1:]
            truth = (inter/(hit.sum()+subsets@size[1:]-inter)).max()
            assert abs(truth-upper(hit, size)) < 1e-10


if __name__ == '__main__':
    check()
