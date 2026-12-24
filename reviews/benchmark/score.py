"""Score reviewed outgoing neighborhoods, keeping unmatched observations in denominators."""
import argparse
from collections import defaultdict
import csv
import json
import lzma
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment


def match(pair, threshold):
    """Maximize eligible pair count, then summed IoU. IDs have no effect on affinity."""
    counts, area = pair
    rows, cols = sorted(counts), sorted(area, key=int)
    iou = np.zeros((len(rows), len(cols)))
    for a, i in enumerate(rows):
        size, hits = counts[i]
        for b, j in enumerate(cols):
            overlap = hits.get(j, 0)
            iou[a, b] = overlap / (size + area[j] - overlap)
    bonus = len(rows) + 1
    ii, jj = linear_sum_assignment(np.where(iou >= threshold, bonus+iou, 0), maximize=True)
    return {rows[a]: int(cols[b]) for a, b in zip(ii, jj) if iou[a, b] >= threshold}


def score(r, prediction, threshold=.5, audit=None):
    left, right, edges = prediction
    src, dst = match(left, threshold), match(right, threshold)
    assert set(r['src']) == set(left[0]) and set(r['dst']) == set(right[0])
    edges = {tuple(e) for e in edges}
    outgoing, incoming = defaultdict(set), defaultdict(set)
    for x, y in edges:
        outgoing[x].add(y)
        incoming[y].add(x)
    truth = r['children']
    linked = set().union(*truth.values())
    sources = set(src.values())
    targets = {dst[j] for j in linked if j in dst}
    # A wrong link can touch two reviewed endpoints. Count it just once.
    pred = {(x, y) for x, y in edges if x in sources or y in targets}
    expected = {(src[i], dst[j]) for i, js in truth.items() if i in src for j in js if j in dst}
    all_links = sum(map(len, truth.values()))
    result = dict(n=len(truth), objects=len(r['src'])+len(r['dst']),
                  found=len(src)+len(dst), missed_src=len(truth)-len(src),
                  missed_dst=len(r['dst'])-len(dst), links=all_links,
                  tp=len(expected & pred), fp=len(pred-expected), fn=all_links-len(expected & pred),
                  link_mask=all_links-len(expected), link_assoc=len(expected-pred),
                  merges=sum(len(incoming[y])>1 for y in targets | {y for x,y in pred if x in sources}))
    # An unmatched prediction mostly inside a single outline is a local extra.
    # Predictions on unlabeled background cannot be judged.
    result['extras'] = sum(
        int(label) not in assignment.values()
        and any(2*hits.get(label, 0) >= size for _, hits in masks.values())
        for (masks, areas), assignment in [(left, src), (right, dst)]
        for label, size in areas.items())
    for name in ('hi_objects', 'hi_found'):
        result[name] = sum(g == 'H' and (name == 'hi_objects' or i in group)
                           for side, group in [('src', src), ('dst', dst)] for i, g in r[side].items())
    for key in ('exact missing_target association wrong_dest extra_out missing_out '
                'event_ok div div_exact div_called div_false div_missed div_unseen '
                'end end_exact end_false merge_src hi_n hi_exact hi_links hi_tp '
                'focal all_exact disputed_b').split():
        result[key] = 0
    # Classification per annotated source, including sources with no visible successor.
    for i, js in truth.items():
        x = src.get(i)
        want = {dst[j] for j in js if j in dst}
        got = outgoing[x]
        observed = x is not None
        complete = observed and len(want) == len(js)
        merged = any(len(incoming[y]) > 1 for y in got)
        exact = complete and got == want and not merged
        if audit is not None:
            audit[i] = (complete, exact)
        result['exact'] += exact
        result['missing_target'] += observed and not complete
        result['association'] += complete and not exact
        result['wrong_dest'] += complete and bool(want-got) and bool(got-want)
        result['extra_out'] += complete and bool(got-want)
        result['missing_out'] += complete and bool(want-got)
        result['merge_src'] += merged
        result['event_ok'] += observed and not merged and len(got) == len(js)
        result['div'] += len(js)>1
        result['div_exact'] += exact and len(js)>1
        result['div_called'] += len(got)>1
        result['div_false'] += len(got)>1 and len(js)<2
        result['div_missed'] += observed and len(got)<2 and len(js)>1
        result['div_unseen'] += not observed and len(js)>1
        result['end'] += not js
        result['end_exact'] += exact and not js
        result['end_false'] += observed and not got and bool(js)
        if i == r['focal']:
            result['focal'] = int(exact)
        if r['group'] == 'nominated' and i == 'B':
            result['disputed_b'] = int(exact)
        if r['src'][i] == 'H':
            high = [j for j in js if r['dst'][j] == 'H']
            result['hi_links'] += len(high)
            result['hi_tp'] += sum(dst.get(j) in got for j in high)
            if len(high) == len(js):
                result['hi_n'] += 1
                result['hi_exact'] += exact
    result['all_exact'] = int(result['exact']==result['n'])
    assert result['exact']+result['missed_src']+result['missing_target']+result['association']==result['n']
    assert result['fn']==result['link_mask']+result['link_assoc']
    assert result['tp']+result['fn']==result['links']
    return result


def compute(cache):
    refs = json.loads((cache/'reference.json').read_bytes())
    for variant in json.loads((cache/'variants.json').read_bytes()):
        raw = json.loads((cache/(variant+'.json')).read_bytes())
        assert raw.keys() == refs.keys()
        for case, ref in refs.items():
            values = score(ref, raw[case])
            for level in (.3, .7):
                values['exact'+str(round(level*100))] = score(ref, raw[case], level)['exact']
            yield dict(variant=variant, group=ref['group'], case=case, field=ref['field'], **values)


def write(rows, stream):
    writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('cache', type=Path)
    p.add_argument('output', type=Path)
    args = p.parse_args()
    rows = list(compute(args.cache))
    with lzma.open(args.output, 'wt', encoding='utf-8', preset=6) as f:
        write(rows, f)


if __name__ == '__main__':
    main()
