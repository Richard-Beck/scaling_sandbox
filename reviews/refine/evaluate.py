"""Evaluate full-movie fits. Only reconstruct dense frames at reviewed times."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np
import pandas as pd
from trials import DEV, HOLD

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'benchmark'))
from extract import reduce_pair, reference, save


def graph(frames, shift):
    index, xy, t, edges = [], [], [], []
    for u, f in enumerate(frames):
        ids = np.zeros(len(f.ids), dtype='i4')
        for j in sorted(f.live, key=f.ids.__getitem__):
            ids[j] = len(t)
            t.append(u)
            pixel = int(f.pixel[j])
            xy.append((pixel % 1408, pixel // 1408))
        index.append(ids)
        edges.extend((index[u-1][i], ids[j]) for i, j, _ in f.edges if i and j)
    t = np.asarray(t)
    return index, t, np.asarray(xy)+shift[t], np.asarray(edges, dtype='i4')


def clock(root, hours, rate, t, xy, original, scale):
    from cycle.refine import lookup, clock_search, neighbors, clock_replay
    active = [np.bincount(col, minlength=len(t)) > 0 for col in original.T]
    arrays = neighbors(t, xy, *active)
    edges, trace = clock_search(root/'src/clock.so', False, lookup(hours, rate)*scale,
                                t, xy, original, *arrays, extra=10.)
    assert len(np.unique(edges, axis=0)) == len(edges)
    for col, mask in zip(edges.T, active):
        assert np.array_equal(np.bincount(col, minlength=len(t)) > 0, mask)
    for e, row in [(original, trace[0]), (edges, trace[-1])]:
        dist, loss, *_ = clock_replay(e, hours, rate, t, xy)
        merges = len(e) - len(np.unique(e[:, 1]))
        np.testing.assert_allclose([dist.sum(), scale*loss.sum()+10*merges], row[:2], atol=1e-5, rtol=1e-10)
    return edges


def run(data, annotations, root, field, trials):
    sys.path.insert(0, str(root/'src'))
    from emit import segments
    refs, masks = reference(data, annotations)
    times = {k: r['frame'] for k, r in refs.items() if r['field'] == field}
    rate = float(pd.read_csv(data/'graph/growth/count_rates.csv', index_col='scope')
                 .at['all', 'rate_per_hour'])/(2**.25-1)
    with h5py.File(data/'graph/prep'/(field+'.h5')) as h:
        shift = np.column_stack([h['shift_x_px'][:], h['shift_y_px'][:]])
        hours = h['elapsed_s'][:].astype(float)/3600
        atoms = {u: h['atoms'][u] for v in times.values() for u in (v, v+1)}
    for trial in trials:
        frames, _ = segments(root/trial/(field+'.bin'))
        index, t, xy, original = graph(frames, shift)
        labels = {u: (index[u]+1)[frames[u].own][a] for u, a in atoms.items()}
        for u in atoms:
            labels[u][frames[u].own[atoms[u]] == 0] = 0
        options = {'': original}
        weights = [('_clock', 1.), ('_half', .5)]
        if field in HOLD:
            assert trial in ('kl_replay', 'lns_replay', 'kl_prior', 'lns_branch')
            if trial == 'lns_replay':
                weights = weights[:1]
            if trial == 'lns_branch':
                options = {}
                weights = weights[1:]
        if trial.startswith('lns_'):
            for suffix, scale in weights:
                options[suffix] = clock(root, hours, rate, t, xy, original, scale)
        for suffix, edges in options.items():
            outgoing = np.bincount(edges[:, 0], minlength=len(t))
            incoming = np.bincount(edges[:, 1], minlength=len(t))
            steps = np.linalg.norm(xy[edges[:, 0]]-xy[edges[:, 1]], axis=1)
            singles = (outgoing[edges[:, 0]] == 1) & (incoming[edges[:, 1]] == 1)
            stats = dict(nodes=len(t), joins=int(sum(incoming > 1)), forks=int(sum(outgoing > 1)),
                         jumps=int(sum(singles & (steps > 100))), ends=int(sum((t < 185) & (outgoing == 0))))
            pred = {}
            for k, u in times.items():
                links = edges[t[edges[:, 0]] == u]+1
                pred[k] = reduce_pair(labels[u], labels[u+1], links.tolist(), masks[k])
            name = trial+suffix
            save(root/trial/(field+suffix+'.json'),
                 dict(name=name, stats=stats, pred=pred))
            print(field, name, stats, flush=True)


if __name__ == '__main__':
    data, ann, root, split, index, *trials = sys.argv[1:]
    run(Path(data), Path(ann), Path(root), {'dev': DEV, 'hold': HOLD}[split][int(index)], trials)
