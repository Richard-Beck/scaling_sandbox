"""Check the legacy inputs and test disputed masks against the saved seed objectives."""
import argparse
import hashlib
from itertools import combinations
import json
from pathlib import Path
import struct
import sys
from zipfile import ZipFile

import h5py
import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist


CASES = {'C107': ('AB', ['A1', 'A2', 'B1', 'B2']),
         'C034': ('A', ['A']), 'C058': ('D', ['D1', 'D2', 'D3']),
         'C049': ('AB', ['A', 'B']), 'C092': ('B', ['B1', 'B2']),
         'C113': ('F', ['F'])}
DEV = 'A1_10 A1_18 A2_18 A2_25 A3_18 A3_25 B1_14 B1_18 B2_18 B2_25 B3_12 B3_18'.split()
ORIGINAL = ('5b99f2338487da6cad8a5608c107dbcc3fca3af334af2f5147dd865e6af02aea',
            '63fbe83c6fa72e412ac74b29ddad96477858e279cedafbe25f855b7724c6b33a',
            '64e794cf49065e27f4327aebb591a1bb2955b0d7284372631a70d17b6d8c0049')


def verify(graph):
    for method in ('kl', 'cycle/clock/kl', 'merge/seed/lns', 'merge/clock/lns'):
        path = graph/method
        archive = 'merge/merge_sources.zip' if method.startswith('merge') else 'checkpoint/tracking_v1.zip'
        rows = [json.loads((path/f'{f}.json').read_bytes()) for f in DEV]
        assert all(r['source'] == rows[0]['source'] for r in rows)
        with ZipFile(graph/archive) as z:
            for key, expected in rows[0]['source'].items():
                k = key.split('/graph/')[-1]
                if method == 'kl' and k in ['search.cpp', 'cover.hpp', 'fit.py']:
                    assert ORIGINAL[['search.cpp', 'cover.hpp', 'fit.py'].index(k)] == expected
                    continue  # KL predates the checkpoint source snapshot.
                src = (graph/k).read_bytes() if k.endswith('.csv') else z.read('tools/incucyte159/graph/'+k)
                assert hashlib.sha256(src).hexdigest() == expected
        print(method, 'consistent source receipts across', len(rows), 'development fields')


def integer(f):
    return struct.unpack('<i', f.read(4))[0]


def read_prep(f, wanted):
    assert integer(f) == 186
    for t in range(max(wanted)+1):
        n = integer(f)
        shift = np.frombuffer(f.read(16), '<f8')
        sites = np.frombuffer(f.read(n*16), '<i4,i4,f8')
        edges = np.frombuffer(f.read((n-1)*8), '<i4').reshape(-1, 2)
        contacts = np.frombuffer(f.read(integer(f)*16), '<i4,i4,f8')
        if t in wanted:
            pix = sites['f0']
            xy = np.c_[pix % 1408, pix // 1408]+shift
            yield t, (shift, xy, sites['f2'], edges.tolist(), contacts)


def read_fit(f, wanted):
    assert integer(f) == 186
    for t in range(max(wanted)+1):
        n = integer(f)
        f.seek(n*4, 1)
        owner = np.frombuffer(f.read(n*4), '<i4')
        edges = np.frombuffer(f.read(integer(f)*16), '<i4,i4,f8')
        if t in wanted:
            yield t, (owner, edges)


def upper(hit, size):
    # Relax the tree to any union of non-background atoms. Sorting by hit
    # fraction gives every prefix needed for the optimal Jaccard index.
    ix = np.flatnonzero(hit[1:])+1
    ix = ix[np.argsort(-hit[ix]/size[ix])]
    overlap = np.cumsum(hit[ix])
    return np.max(overlap/(hit.sum()+np.cumsum(size[ix])-overlap), initial=0.)


def render(tree, active):
    parents = list(range(len(active)))
    labels = [i if on else -1 for i, on in enumerate(active)]

    def root(i):
        while parents[i] != i:
            parents[i] = parents[parents[i]]
            i = parents[i]
        return i

    for i, j in tree:
        x, y = root(i), root(j)
        if min(labels[x], labels[y]) < 0:
            parents[x] = y
            labels[y] = max(labels[x], labels[y])
    return np.array([labels[root(i)] for i in range(len(active))])


def spatial(frame, owner):
    _, _, fg, _, contacts = frame
    x, y = owner[contacts['f0']], owner[contacts['f1']]
    return fg[owner > 0].sum()+contacts['f2'][(x > 0) & (y > 0) & (x != y)].sum()


def exterior(xy, offset):
    q = xy-offset+.5
    return np.maximum(0, np.minimum(q, [1408, 1040]-q).min(axis=1))/8


def temporal(left, right, x, y, penalty, force=None):
    # An uncovered source pays for an additional parent or an exit.
    # An uncovered destination pays for a split arm or an entry.
    a = np.unique(x)[1:]
    b = np.unique(y)[1:]
    charge = 0.
    if force:
        i, js = force
        charge = (cdist(left[1][[i]], right[1][js]).sum()/8 if js
                  else exterior(left[1][[i]], right[0])[0])
        a = a[a != i]
        b = b[~np.isin(b, js)]
    p, q = left[1][a], right[1][b]
    d = cdist(p, q)/8
    out = np.minimum(d.min(1)+penalty, exterior(p, right[0]))
    inc = np.minimum(d.min(0), exterior(q, left[0]))
    savings = np.maximum(0, out[:, None]+inc-d)
    ix = linear_sum_assignment(savings, maximize=True)
    return charge+out.sum()+inc.sum()-savings[ix].sum()


def ious(hit, size, owner):
    overlap = np.bincount(owner, weights=hit, minlength=len(size))
    result = overlap/(hit.sum()+np.bincount(owner, weights=size, minlength=len(size))-overlap)
    result[0] = 0
    return result


def probe(t, prep, fit, penalty, hit, size):
    frame = prep[t]
    tree = frame[3]
    own = fit[t][0]
    active = own == np.arange(len(own))
    assert np.array_equal(render(tree, active), own)
    base = ious(hit, size, own).max()

    def price(o):
        return (spatial(frame, o)+temporal(prep[t-1], frame, fit[t-1][0], o, penalty)
                +temporal(frame, prep[t+1], o, fit[t+1][0], penalty))

    if base >= .5 or upper(hit, size) < .5:
        return f'{base:.4f}'
    options = sorted((set(np.flatnonzero(hit)) | set(own[hit > 0]))-{0})
    initial = price(own)
    results = []
    for count in (1, 2):
        for changed in combinations(options, count):
            trial = active.copy()
            trial[list(changed)] ^= True
            proposed = render(tree, trial)
            value = ious(hit, size, proposed).max()
            if value >= .5:
                results.append((price(proposed)-initial, value, changed))
    if not results:
        return f'{base:.4f} no witness'
    delta, value, changed = min(results)
    changed = tuple(map(int, changed))
    return f'{base:.4f} to {value:.4f}, delta {delta:+.4f}, sites {changed}'


def cycle_delta(graph, field, hours, method, blocks):
    """Restore a component of seed links while holding all other clock links fixed."""
    from scipy.special import gammaincc
    path = graph/('merge/clock/lns' if method.startswith('merge') else 'cycle/clock/kl')
    receipt = json.loads((path/f'{field}.json').read_bytes())
    with (path/f'{field}.bin').open('rb') as f:
        full = dict(read_fit(f, range(186)))

    def links(data):
        return {(t, int(i), int(j)): c for t, (_, edges) in data.items() for i, j, c in edges if i and j}

    def losses(edges):
        t, i, j = np.asarray(list(edges)).T
        nodes, inverse = np.unique(np.r_[(t-1)*65536+i, t*65536+j], return_inverse=True)
        frame = nodes // 65536
        x, y = np.split(inverse, 2)
        degree = np.bincount(x, minlength=len(nodes))
        incoming = np.bincount(y, minlength=len(nodes))
        assert not ((degree[x] > 1) & (incoming[y] > 1)).any()
        single = (degree[x] == 1) & (incoming[y] == 1)
        root = np.arange(len(nodes))
        root[y[single]] = x[single]
        for _ in range(8):
            root = root[root]
        last = np.ones(len(nodes), bool)
        last[x[single]] = False
        known = incoming[root[last]] == 1
        start, stop = frame[root[last]], frame[last]
        split = degree[last] > 1
        weights = 2**(-np.arange(4)/4)

        def survival(end):
            s = gammaincc((4-np.arange(4))[:, None], (hours[end]-hours[start])*receipt['rate'])
            return np.where(known, s[0], weights@s/weights.sum())

        likelihood = survival(stop)-split*survival(np.minimum(185, stop+1))
        return np.array([sum(edges.values()), -np.log(likelihood).sum(),
                         np.maximum(0, incoming-1).sum()*receipt.get('merge_rate', 0)])

    edges = links(full)
    price = losses(edges)
    expected = [receipt['temporal']-receipt['exterior'], receipt['cycle'], receipt.get('merge_cost', 0)]
    np.testing.assert_allclose(price, expected, atol=1e-6, rtol=0)
    for k, t, fit, source in blocks:
        assert np.array_equal(fit[t][0], full[t][0]) and np.array_equal(fit[t-1][0], full[t-1][0])
        before = links({t: fit[t]})
        after = links({t: full[t]})
        src, dst = {source}, set()
        assert {i for _, i, _ in before} == {i for _, i, _ in after}
        assert {j for _, _, j in before} == {j for _, _, j in after}
        while True:
            new = {(u, i, j) for u, i, j in before.keys() | after.keys() if i in src or j in dst}
            p, q = {i for _, i, _ in new}, {j for _, _, j in new}
            if (p, q) == (src, dst):
                break
            src, dst = p, q
        changed = {key: value for key, value in edges.items() if key not in new}
        changed.update({key: value for key, value in before.items() if key in new})
        delta = losses(changed)-price
        print(k, method, 'seed links restored, travel/clock/merger', delta.round(5),
              'total', round(delta.sum(), 5))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ('benchmark', 'data', 'annotations'):
        p.add_argument(key, type=Path)
    a = p.parse_args()
    sys.path.insert(0, str(a.benchmark))
    from extract import reference
    refs, masks = reference(a.data, a.annotations)
    graph = a.data/'graph'
    verify(graph)
    for field in sorted({refs[k]['field'] for k in CASES}):
        assert field in DEV
        cases = [k for k in CASES if refs[k]['field'] == field]
        ts = {refs[k]['frame']+side for k in cases for side in (-1, 0, 1, 2)}
        with (graph/'prep'/f'{field}.bin').open('rb') as f:
            prep = dict(read_prep(f, ts))
        with h5py.File(graph/'prep'/f'{field}.h5') as h:
            for method, penalty in [('kl', 0), ('merge/seed/lns', 10)]:
                print(field, method)
                with (graph/method/f'{field}.bin').open('rb') as f:
                    fit = dict(read_fit(f, ts))
                for t in sorted(ts):
                    if t-1 not in ts:
                        continue
                    saved = fit[t][1]
                    before = saved['f2'].sum()+penalty*(np.count_nonzero(saved['f1'])
                                                       -len(np.unique(fit[t][0]))+1)
                    args = prep[t-1], prep[t], fit[t-1][0], fit[t][0], penalty
                    assert abs(temporal(*args)-before) < 1e-6
                blocks = []
                for k in cases:
                    match, closest = [], {}
                    for side, ids in enumerate(CASES[k]):
                        t = refs[k]['frame']+side
                        shift, xy = prep[t][:2]
                        atoms = h['atoms'][t].ravel()
                        size = np.bincount(atoms, minlength=len(xy))
                        match.append({})
                        for i in ids:
                            px = masks[k][side][i]
                            hit = np.bincount(atoms[px], minlength=len(xy))
                            xy0 = np.rint(xy[1:]-shift).astype(int)
                            inside = np.isin(xy0[:, 0]+1408*xy0[:, 1], px).sum()
                            print(k, t, i, 'inside', inside, 'upper', round(upper(hit, size),4),
                                  probe(t, prep, fit, penalty, hit, size))
                            values = ious(hit, size, fit[t][0])
                            closest[side, i] = values.argmax()
                            if values.max() >= .5:
                                match[-1][i] = values.argmax()
                    if k == 'C034':
                        args = prep[t-1], prep[t], fit[t-1][0], fit[t][0], penalty
                        for js in ([], [closest[1, 'A']]):
                            force = match[0]['A'], js
                            print(k, 'continue' if js else 'end',
                                  round(temporal(*args, force=force)-temporal(*args), 5))
                    if k == 'C107':
                        force = match[0]['A'], [match[1]['A1'], match[1]['A2']]
                        args = prep[t-1], prep[t], fit[t-1][0], fit[t][0], penalty
                        print('C107 enforce A fork', round(temporal(*args, force=force)-temporal(*args), 5))
                    if k in ('C107', 'C092'):
                        blocks.append((k, t, fit, match[0]['A' if k == 'C107' else 'B']))
                if blocks:
                    cycle_delta(graph, field, h['elapsed_s'][:]/3600, method, blocks)


if __name__ == '__main__':
    main()
