"""Reduce saved fields to overlap counts and incident edges. Keep the cache private."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from matplotlib.path import Path as Polygon

BOUNDARIES = 'c9465092812cb12c76f76c1c88cb716ea7c8a0453fb62f5f7d89860f767f3191'
SELECTION = '603c3eac8078396f90bb1e39892068e43cbb34d7f165f1828109683c81a78341'


def pixels(obj):
    p = np.array(obj['polygon'])
    x0, y0 = np.floor(p.min(0)).astype(int)
    x1, y1 = np.ceil(p.max(0)).astype(int)
    assert 0 <= x0 < x1 <= 1408 and 0 <= y0 < y1 <= 1040
    y, x = np.mgrid[y0:y1, x0:x1]
    # Deterministic tie break on boundary pixels.
    test = np.c_[x.ravel()+.50000001, y.ravel()+.500000003]
    mask = Polygon(p).contains_points(test).reshape(y.shape)
    assert mask.any()
    return y[mask]*1408+x[mask]


def reference(data, annotations):
    selection = data/'graph/checkpoint/selection/cases.csv'
    for path, digest in [(selection, SELECTION), (annotations, BOUNDARIES)]:
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f'Wrong input revision: {path.name}')
    with selection.open() as f:
        cases = {r['case_id']: r for r in csv.DictReader(f)}
    rows = {r['case_id']: r for r in json.loads(annotations.read_bytes())['cases']}
    assert len(rows) == 128 and set(rows) == set(cases)
    assert rows['U001']['frames'][1:3] == rows['U002']['frames'][1:3]
    result, masks = {}, {}
    for k, r in sorted(rows.items()):
        if r['identity_grade'] != 'H' or k == 'U002':
            continue
        a, b = r['frames'][1:3]
        c = cases[k]
        assert r['field'] == c['field'] and a['frame'] == int(c['frame'])
        assert b['frame'] == int(c['next_frame']) == a['frame'] + 1
        src, dst = [{o['id']: o['grade'] for o in f['objects']} for f in (a, b)]
        # Exact ID takes precedence. M and M1, M2, M3 coexist in C037.
        children = {i: [i] if i in dst else sorted(
            j for j in dst if j.startswith(i) and j[len(i):].isdigit() and j not in src)
            for i in src}
        assert all(len(js) != 1 or js == [i] for i, js in children.items())
        assert sum(map(len, children.values())) == len(set().union(*children.values()))
        masks[k] = [{o['id']: pixels(o) for o in f['objects']} for f in (a, b)]
        result[k] = dict(group=c['group'], field=r['field'], frame=a['frame'],
                         focal=r['focal_id'], src=src, dst=dst, children=children)
    assert len(result) == 70
    return result, masks


def overlap(labels, masks):
    """Measure intersections at native pixel centers, with uncropped predicted areas."""
    assert labels.shape == (1040, 1408) and labels.dtype.kind in 'iu'
    flat = labels.ravel()
    sizes = np.bincount(flat.astype(np.intp, copy=False))
    pairs, area = {}, {}
    for i, px in masks.items():
        values, counts = np.unique(flat[px], return_counts=True)
        pairs[i] = [len(px), {int(v): int(n) for v, n in zip(values, counts) if v}]
        area.update({int(v): int(sizes[v]) for v in values if v})
    return pairs, area


def reduce_pair(src, dst, edges, masks):
    first, second = overlap(src, masks[0]), overlap(dst, masks[1])
    # Include edges to other cells and all co-parents, even outside the reviewed crop.
    endpoints = set(second[1]) | {y for x, y in edges if x in first[1]}
    links = sorted((int(x), int(y)) for x, y in edges if y in endpoints)
    assert all(x > 0 and y > 0 for x, y in links)
    return [first, second, links]


def save(path, obj):
    temp = path.with_suffix('.tmp')
    temp.write_text(json.dumps(obj, separators=(',', ':'))+'\n')
    temp.replace(path)


def main():
    import fits
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('data', type=Path)
    p.add_argument('annotations', type=Path)
    p.add_argument('cache', type=Path)
    p.add_argument('variants', nargs='*')
    a = p.parse_args()
    a.cache.mkdir(exist_ok=True, parents=True)
    refs, masks = reference(a.data, a.annotations)
    save(a.cache/'reference.json', refs)
    names = list(fits.variants(a.data))
    save(a.cache/'variants.json', names)
    records = {v: {} for v in a.variants or names}
    assert set(records) <= set(names)
    for field in sorted({r['field'] for r in refs.values()}):
        keys = sorted((k for k in refs if refs[k]['field'] == field),
                      key=lambda k: refs[k]['frame'])
        for name, group in records.items():
            for k in keys:
                group[k] = reduce_pair(*fits.load(a.data, name, field, refs[k]['frame']), masks[k])
            save(a.cache/(name+'.json'), group)
        print(field, len(keys), len(records), flush=True)


if __name__ == '__main__':
    main()
