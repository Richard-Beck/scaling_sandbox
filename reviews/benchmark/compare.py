"""Paired descriptive checks. Run directly after score.py."""
from collections import Counter
from summarize import HERE, aggregate, pool, read


def paired(scores, first, other):
    a, b = scores[first], scores[other]
    changes = {k:a[k][2]['exact'] - b[k][2]['exact'] for k in a}
    by_field = Counter()
    for k,x in changes.items():
        by_field[a[k][1]] += x
    delta = sum(changes.values())
    jack = [delta-x for x in by_field.values()]
    return (sum(x>0 for x in changes.values()), sum(x<0 for x in changes.values()),
            len(changes)-sum(x!=0 for x in changes.values()), min(jack), max(jack))


def analysis(scores):
    rows = aggregate(scores)
    first = next(iter(rows))
    for key in ('exact','exact30','exact70','hi_exact','hi_tp','focal','all_exact','found','event_ok'):
        best = max(groups['all'][key] for groups in rows.values())
        print(key, best, [v for v,a in rows.items() if a['all'][key] == best])
    for g in ('challenge','random','nominated'):
        best = max(a[g]['exact'] for a in rows.values())
        print(g, best, [v for v,a in rows.items() if a[g]['exact']==best])
    print('Excluding one field at a time')
    winners = Counter()
    for field in sorted({f for _,f,_ in scores[first].values()}):
        counts = {v:pool(d,exclude=field)['exact'] for v,d in scores.items()}
        winners[tuple(sorted(v for v,n in counts.items() if n==max(counts.values())))] += 1
    print(winners)
    print('More, fewer, tied scenes and leave-one-field-out range vs',first)
    for v in rows:
        if v != first:
            print(v,*paired(scores,first,v))


if __name__=='__main__':
    analysis(read(HERE/'cases.csv.xz'))
