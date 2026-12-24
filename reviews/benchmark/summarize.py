"""Rebuild the tables using only the public per-case scores and Python 3."""
import csv
import lzma
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read(path):
    with lzma.open(path, 'rt', encoding='utf-8') as f:
        scores = defaultdict(dict)
        for row in csv.DictReader(f):
            variant = row.pop('variant')
            key = row.pop('case')
            group, field = row.pop('group'), row.pop('field')
            assert key not in scores[variant]
            scores[variant][key] = (group, field, Counter({k:int(v) for k,v in row.items()}))
    return scores


def pool(rows, group='all', exclude=None):
    total = Counter()
    for g, f, counts in rows.values():
        if f != exclude and group in ('all', g):
            total.update(counts)
            total['scenes'] += 1
    return total


def aggregate(scores):
    rows = {v:{g:pool(d,g) for g in ('all','challenge','random','nominated')}
            for v,d in scores.items()}
    assert len({tuple(sorted(d)) for d in scores.values()}) == 1
    return dict(sorted(rows.items(), key=lambda item: (-item[1]['all']['exact'], item[0])))


def table(rows):
    def line(values):
        return '| '+' | '.join(map(str,values))+' |'
    result = [line(['Rank','Saved fit','Exact','Challenge','Random','U','Masks','Assoc. errors',
                    'TP / FP / FN','Events','H only'])]
    result.append('|---:|---|'+'---:|'*9)
    prev = None
    for i,(v,groups) in enumerate(rows.items(),1):
        a, c, r, u = groups.values()
        if a['exact'] != prev:
            rank = i
            prev = a['exact']
        def rate(d, k='exact', n='n'):
            return str(d[k])+'/'+str(d[n])
        result.append(line([rank,chr(96)+v+chr(96),rate(a),rate(c),rate(r),rate(u),
                            rate(a,'found','objects'),a['association'],
                            ' / '.join(str(a[k]) for k in ('tp','fp','fn')),
                            rate(a,'event_ok'),rate(a,'hi_exact','hi_n')]))
    return '\n'.join(result)


def run():
    scores = read(HERE/'cases.csv.xz')
    rows = aggregate(scores)
    print(table(rows))
    with (HERE/'totals.csv').open('w',newline='') as f:
        keys = list(next(iter(rows.values()))['all'])
        out = csv.writer(f, lineterminator='\n')
        out.writerow(['variant','group',*keys])
        for v, groups in rows.items():
            for g,a in groups.items():
                out.writerow([v,g,*(a[k] for k in keys)])


if __name__ == '__main__':
    run()
