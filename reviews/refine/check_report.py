"""Offline checks and paired changes, using only the standard library."""
import csv
import lzma
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent


def check():
    with lzma.open(HERE/'cases.csv.xz', 'rt') as stream:
        cases = list(csv.DictReader(stream))
    with (HERE/'totals.csv').open() as stream:
        totals = list(csv.DictReader(stream))
    assert len(cases) == 560 and len(totals) == 88
    assert len({(r['variant'], r['case']) for r in cases}) == 560
    for r in cases:
        assert int(r['n']) == sum(int(r[k]) for k in ('exact','association','missed_src','missing_target'))
        assert len(set(r['ids'].split())) == int(r['exact'])
    for r in totals:
        rows = [q for q in cases if q['variant'] == r['variant']
                and r['split'] in ('all', q['split']) and r['group'] in ('all', q['group'])]
        assert rows
        for k in list(r)[3:]:
            assert sum(int(q[k]) for q in rows) == int(r[k])
    with (HERE/'development.csv').open() as stream:
        trials = list(csv.DictReader(stream))
    for base, candidate in [('kl','kl_prior'), ('merge10_clock_lns','lns_branch_half')]:
        eligible = [r for r in trials if (r['variant'].startswith('kl_') if base == 'kl'
                    else r['variant'].endswith(('_half', '_clock')))]
        assert max(eligible, key=lambda r: int(r['exact']))['variant'] == candidate
        for split, n, count in [('dev',174,12),('hold',77,6)]:
            rows = [r for r in cases if r['split'] == split]
            fields = sorted({r['field'] for r in rows})
            assert len(fields) == count
            assert not any(r['field'] in fields and r['split'] != split for r in cases)
            def good(v):
                group = [r for r in rows if r['variant'] == v]
                assert sum(int(r['n']) for r in group) == n
                return {(r['field'], r['case'], i) for r in group for i in r['ids'].split()}
            a, b = good(base), good(candidate)
            up = Counter(k[0] for k in b-a)
            down = Counter(k[0] for k in a-b)
            print(candidate, split, len(a), 'to', len(b), 'gains', len(b-a), 'losses', len(a-b),
                  {f: up[f]-down[f] for f in fields})


if __name__ == '__main__':
    check()
