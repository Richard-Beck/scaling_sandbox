"""Rescore reduced pairs and audit identities against the frozen benchmark."""
import csv
from collections import Counter
import json
import lzma
from pathlib import Path
import sys

from trials import DEV, HOLD
BASE = Path(__file__).resolve().parents[1]/'benchmark'
sys.path.insert(0, str(BASE))
from score import score, write

REFS = ['kl', 'merge10_clock_lns', 'clock_kl', 'merge10_lns', 'r4', 'conservative']
FIRST = 'replay stop anchor both'.split()
SECOND = 'branch fixed prior open'.split()
PAIRS = {'kl_replay': 'kl', 'lns_replay_clock': 'merge10_clock_lns', 'lns_replay': 'merge10_lns'}
FINAL = ['kl_prior', 'lns_branch_half']


def read(path):
    return json.loads(path.read_bytes())


def new(root, field, name):
    method, option, *part = name.split('_')
    sub = root/'round2' if option in SECOND else root
    if field in HOLD:
        sub = root/'round2'
    directory = sub/(method+'_'+option)
    return read(directory/('_'.join([field]+part)+'.json'))


def results(cache, root, split, variants):
    fields = DEV if split == 'dev' else HOLD
    old = {v: read(cache/(v+'.json')) for v in REFS}
    refs = read(cache/'reference.json')
    with lzma.open(BASE/'cases.csv.xz', 'rt') as f:
        published = {(r['variant'], r['case']): r for r in csv.DictReader(f)}
    for field in fields:
        for v in REFS+variants:
            reduced = old[v] if v in old else new(root, field, v)['pred']
            for k, r in refs.items():
                if r['field'] != field:
                    continue
                audit = {}
                values = score(r, reduced[k], audit=audit)
                for level in (.3, .7):
                    values['exact'+str(round(level*100))] = score(r, reduced[k], level)['exact']
                base = PAIRS.get(v, v)
                if base in old:
                    expected = published[base, k]
                    assert all(int(expected[i]) == n for i, n in values.items()), (v, k)
                    check = {}
                    score(r, old[base][k], audit=check)
                    assert check == audit
                ids = ' '.join(sorted(i for i, (_, ok) in audit.items() if ok))
                yield dict(variant=v, split=split, field=field, group=r['group'], case=k, ids=ids, **values)


def summary(rows, variants, splits):
    keys = 'n exact missed_src missing_target association found objects tp fp fn div div_exact div_false div_missed div_unseen merges end_false end_exact end hi_n hi_exact exact30 exact70'.split()
    for v in variants:
        for split in splits:
            subset = [r for r in rows if r['variant'] == v and (split == 'all' or r['split'] == split)]
            for group in ['all', 'challenge', 'random', 'nominated']:
                counts = {k: sum(int(r[k]) for r in subset if group == 'all' or r['group'] == group)
                          for k in keys}
                if counts['n']:
                    yield dict(variant=v, split=split, group=group, **counts)


def changes(rows, v, baseline, split):
    def good(name):
        return {(r['field'], r['case'], i) for r in rows if r['variant'] == name
                and (split == 'all' or r['split'] == split) for i in r['ids'].split()}
    a, b = good(baseline), good(v)
    gain, loss = Counter(k[0] for k in b-a), Counter(k[0] for k in a-b)
    print(v, split, 'gained', len(b-a), 'lost', len(a-b), 'field deltas',
          [gain[f]-loss[f] for f in {'dev': DEV, 'hold': HOLD, 'all': DEV+HOLD}[split]])
    print('gains', sorted(k+i for f,k,i in b-a), 'losses', sorted(k+i for f,k,i in a-b))


def main(cache, root, out, mode):
    out.mkdir(exist_ok=True, parents=True)
    variants = [m+'_'+cfg+s for cfg in FIRST+SECOND
                for m in ('kl', 'lns') if (m, cfg) != ('kl', 'open')
                for s in ([''] if m == 'kl' else ['', '_clock', '_half'])]
    if mode == 'dev':
        rows = list(results(cache, root, 'dev', variants))
        with (out/'development.csv').open('w') as f:
            write([r for r in summary(rows, variants, ['dev']) if r['group'] == 'all'], f)
        for r in summary(rows, variants, ['dev']):
            if r['group'] == 'all':
                print(r['variant'].ljust(18), *(r[k] for k in 'n exact association missed_src missing_target div_exact div_false merges end_false'.split()))
        return
    assert mode == 'final' and len(FINAL) == 2
    for v in ('kl_replay', 'lns_replay_clock', *FINAL):
        counts = Counter()
        for field in DEV+HOLD:
            counts.update(new(root, field, v)['stats'])
        print(v, 'whole movies', dict(counts))
    variants = list(PAIRS)+FINAL
    rows = [r for split in ['dev', 'hold'] for r in results(cache, root, split, variants)
            if r['variant'] not in PAIRS]
    with lzma.open(out/'cases.csv.xz', 'wt') as f:
        write(rows, f)
    with (out/'totals.csv').open('w') as f:
        write(list(summary(rows, REFS+FINAL, ['all', 'dev', 'hold'])), f)
    for v, base in zip(FINAL, REFS):
        for split in ['dev', 'hold', 'all']:
            changes(rows, v, base, split)


if __name__ == '__main__':
    main(*map(Path, sys.argv[1:4]), sys.argv[4])
