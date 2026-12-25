"""Check actual links or mask correspondence for each shortlisted alternative."""
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'benchmark'))
import fits
from extract import reference, overlap
from score import match

M = 'merge10_clock_lns'
# These label IDs identify particular regions of the frozen predictions only.
PAIRS = {
    'C107': (M, 'r4', [(0, 115, 89), (1, 115, 185), (0, 107, 108), (1, 107, 108)]),
    'C034': (M, 'joint', [(0, 703, 131)]),
    'C058': ('r4', 'joint', [(0, 885, 65), (0, 894, 70), (1, 906, 70),
                             (1, 910, 75), (1, 894, 72)]),
    'C049': (M, 'r4', [(1, 1526, 394)]),
    'C092': ('kl', 'joint', [(1, 569, 27), (1, 556, 22)]),
    'C113': ('kl', 'joint', [(0, 550, 85), (0, 576, 87), (1, 550, 94), (1, 576, 97)])
}


def main(data, annotations):
    refs, masks = reference(data, annotations)
    for k, (first, second, pairs) in PAIRS.items():
        r = refs[k]
        a, b = [fits.load(data, v, r['field'], r['frame']) for v in (first, second)]
        for side, i, j in pairs:
            x, y = a[side] == i, b[side] == j
            manual = masks[k][side]
            hits = {z: (int(x.flat[px].sum()), int(y.flat[px].sum())) for z, px in manual.items()
                    if x.flat[px].any() or y.flat[px].any()}
            ratio = (x & y).sum()/(x | y).sum()
            print(k, first, second, side, i, j, round(ratio, 4), hits)
            assert ratio >= .5
        for left, right, edges in (a, b):
            if k in ('C107', 'C034'):
                def assign(labels, side):
                    import json
                    return match(json.loads(json.dumps(overlap(labels, masks[k][side]))), .5)
                src, dst = assign(left, 0), assign(right, 1)
                if k == 'C107':
                    assert {(src['B'], dst['A1']), (src['A'], dst['A2'])} <= edges
                    assert {v for u, v in edges if u == src['A']} == {dst['A2']}
                else:
                    assert not any(u == src['A'] for u, _ in edges)
        if k == 'C058':
            assert {(885, 906), (885, 910), (894, 894)} <= a[2]
            assert {(65, 70), (65, 75), (70, 72)} <= b[2]
        if k == 'C049':
            assert {(1256, 1526), (1378, 1526)} <= a[2]
        if k == 'C092':
            assert {(229, 556), (229, 569)} <= a[2] and {(24, 22), (24, 27)} <= b[2]
        if k == 'C113':
            assert {(550, 550), (576, 576)} <= a[2] and {(85, 94), (87, 97)} <= b[2]


if __name__ == '__main__':
    main(*map(Path, sys.argv[1:]))
